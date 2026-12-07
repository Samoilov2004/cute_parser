"""Retrieve compound-matched ChEMBL cytotoxicity across publications."""

import argparse
from collections import defaultdict
from contextlib import closing
from dataclasses import asdict
import logging
from pathlib import Path

from rich.progress import TextColumn

from .chembl import ChEMBLSource, as_measurement
from .chembl_client import ChEMBLClient
from .chembl_measurements import ChEMBLMeasurementReader
from .files import load, save
from .interface import counted_progress
from .models import RunConfig, Virus, measurement_identity_errors
from .network import CachedNetwork, SourceError, chunks

log = logging.getLogger("cute_parser.toxicity")


class ChEMBLToxicity:
    def __init__(self, network, directory, taxonomy):
        self.client = ChEMBLClient(network)
        self.directory = directory
        self.taxonomy = taxonomy

    def records(self, compounds):
        ids = sorted(compounds)
        for group in chunks(ids, 12):
            activities = list(
                self.client.pages(
                    "activity",
                    {
                        "molecule_chembl_id__in": ",".join(group),
                        "standard_type__in": "CC50,pCC50",
                        "limit": 500,
                        "order_by": "activity_id",
                    },
                )
            )
            reader = ChEMBLMeasurementReader(self.directory, self.taxonomy)
            for resource, key, destination in (
                ("assay", "assay_chembl_id", reader.assays),
                ("document", "document_chembl_id", reader.docs),
            ):
                related = {row[key] for row in activities if row.get(key)}
                for batch in chunks(sorted(related), 50):
                    for row in self.client.pages(
                        resource, {key + "__in": ",".join(batch)}
                    ):
                        destination[row[key]] = row
            matches = []
            for row in activities:
                try:
                    activity = reader.parse(row)
                except (KeyError, ValueError):
                    continue
                if (
                    activity.endpoint == "CC50"
                    and activity.context == "cytotoxicity"
                    and activity.quality_flag in ("", "Manually validated")
                    and activity.canonical_smiles
                    in compounds.get(activity.compound_id, ())
                ):
                    matches.append(as_measurement(activity))
            yield group, matches


def collect_compound_cc50(directory, virus, measurements):
    compounds = defaultdict(set)
    for row in measurements:
        if (
            row["source"] == "ChEMBL"
            and row["endpoint"] == "IC50"
            and row.get("compound_id")
            and not measurement_identity_errors(
                row["smiles"], row["cell"], row["compound"]
            )
        ):
            compounds[row["compound_id"]].add(row["smiles"])
    output = directory / "chembl_cc50.json"
    previous = load(output, {})
    done = set(previous.get("molecules_checked", []))
    pending = sorted(compounds.keys() - done)
    if not pending:
        return
    directory.mkdir(exist_ok=True, parents=True)
    all_rows = {row["record_id"]: row for row in previous.get("records", [])}
    failures = {}
    deferred = 0
    with (
        closing(CachedNetwork(directory / "requests.sqlite")) as network,
        counted_progress(
            TextColumn(
                "{task.fields[checked]} checked · "
                "{task.fields[records]} CC50 · {task.fields[deferred]} deferred"
            )
        ) as progress,
    ):
        checked = len(compounds.keys() & done)
        task = progress.add_task(
            "ChEMBL CC50", total=len(compounds), completed=checked,
            checked=checked, records=len(all_rows), deferred=deferred,
        )
        matcher = ChEMBLToxicity(network, directory, asdict(virus))
        for ids in chunks(pending, 12):
            try:
                group, rows = next(matcher.records({i: compounds[i] for i in ids}))
            except (SourceError, OSError, ValueError) as exc:
                failures[",".join(ids)] = str(exc)
                deferred += len(ids)
                log.warning(
                    "Deferred %d compounds: %s", len(ids), exc,
                    extra={"shown_with_progress": not progress.disable},
                )
            else:
                done.update(group)
                all_rows.update((row.record_id, asdict(row)) for row in rows)
            save(
                output,
                {
                    "molecules_total": len(compounds),
                    "molecules_checked": sorted(done),
                    "records": list(all_rows.values()),
                    "failures": failures,
                },
            )
            progress.update(
                task, advance=len(ids), checked=len(compounds.keys() & done),
                records=len(all_rows), deferred=deferred,
            )
    log.info(
        "Checked %d/%d compounds, %d CC50 records, %d deferred",
        len(compounds.keys() & done), len(compounds), len(all_rows), deferred,
        extra={"shown_with_progress": not progress.disable},
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--chembl-snapshot", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, required=True)
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    virus = Virus(**load(args.chembl_snapshot / "virus.json"))
    base = ChEMBLSource().collect(
        RunConfig(virus, Path(), args.work_dir, snapshot=args.chembl_snapshot)
    )
    collect_compound_cc50(args.work_dir, virus, (asdict(row) for row in base))


if __name__ == "__main__":
    main()
