"""Query ChEMBL and download a reproducible snapshot of assay records."""

from collections import Counter
import json
import logging
from urllib.parse import urljoin, urlsplit

from .assay_values import CellNames
from .files import save
from .interface import counted_progress
from .network import CHEMBL, SourceError, chunks


log = logging.getLogger("cute_parser")


class ChEMBLClient:
    def __init__(self, net):
        self.net, self.cells, self.counts = net, CellNames(), Counter()
        self.assays = {}
        self.failures = []

    def pages(self, resource, params):
        url = f"{CHEMBL}/{resource}.json"
        params = {"limit": 250, "offset": 0, **params}
        key = {
            "activity": "activities",
            "assay": "assays",
            "molecule": "molecules",
            "target": "targets",
            "cell_line": "cell_lines",
            "document": "documents",
            "compound_record": "compound_records",
        }[resource]
        seen_urls, count, expected = set(), 0, None
        while url:
            request_key = (url, repr(params))
            if request_key in seen_urls:
                raise SourceError("ChEMBL: pagination loop")
            seen_urls.add(request_key)
            data = self.net.json(url, params)
            if key not in data or "page_meta" not in data:
                raise SourceError(f"ChEMBL: invalid {resource} response")
            total = int(data["page_meta"]["total_count"])
            if expected is not None and expected != total:
                raise SourceError("ChEMBL: collection changed during pagination")
            expected = total
            rows = data[key]
            count += len(rows)
            yield from rows
            next_url = data["page_meta"].get("next")
            if next_url and not rows:
                raise SourceError("ChEMBL: empty intermediate page")
            url = urljoin("https://www.ebi.ac.uk", next_url) if next_url else None
            if url and urlsplit(url).netloc != "www.ebi.ac.uk":
                raise SourceError("ChEMBL: unexpected pagination host")
            params = None
        if expected != count:
            raise SourceError(
                f"ChEMBL: incomplete {resource} collection ({count}/{expected})"
            )

    def discover(self, virus, progress):
        targets = []
        taxon_batches = list(chunks(virus.descendants, 100))
        target_task = progress.add_task("ChEMBL target lookup", total=len(taxon_batches))
        for ids in taxon_batches:
            try:
                targets.extend(
                    self.pages(
                        "target",
                        {"tax_id__in": ",".join(ids), "only": "target_chembl_id"},
                    )
                )
            except SourceError as exc:
                self.failures.append(f"ChEMBL target lookup: {exc}")
            progress.advance(target_task)
        queries = [
            {"assay_tax_id__in": ",".join(ids)}
            for ids in chunks(virus.descendants, 100)
        ]
        queries += [
            {"target_chembl_id__in": ",".join(t["target_chembl_id"] for t in batch)}
            for batch in chunks(targets)
        ]
        queries += [
            {"description__icontains": term} for term in virus.names if len(term) >= 4
        ]
        failed_queries = 0
        assay_task = progress.add_task("ChEMBL assay queries", total=len(queries))
        for index, query in enumerate(queries, 1):
            try:
                fields = "assay_chembl_id,description,assay_cell_type,assay_tax_id,assay_type,bao_format,src_id,src_assay_id,target_chembl_id,document_chembl_id"
                for assay in self.pages("assay", {**query, "only": fields}):
                    self.assays[assay["assay_chembl_id"]] = assay
                    self.cells.add(assay.get("assay_cell_type"))
                failed_queries = 0
            except SourceError as exc:
                self.failures.append(
                    f"ChEMBL assay search {index}: {exc}; {len(self.assays)} assays retained"
                )
                failed_queries += 1
            progress.advance(assay_task)
            if failed_queries >= 3:
                break
        # Structured cell names improve deterministic text matching during assay discovery.
        try:
            for record in self.pages("cell_line", {"only": "cell_name"}):
                self.cells.add(record.get("cell_name"))
        except SourceError:
            # Built-in aliases and assay-supplied cell names remain usable.
            self.counts["cell_dictionary_unavailable"] += 1
        return sorted(
            self.assays,
            key=lambda aid: (
                not bool(self.assays[aid].get("assay_cell_type")),
                -int(aid[6:]),
            ),
        )


def activity_files(directory):
    """Read only active ChEMBL partitions, with support for older cached runs."""
    inventory = directory / "partitions.json"
    if not inventory.is_file():
        return sorted(directory.glob("activity_*.json"))
    return [
        directory / f"activity_{int(i):04d}.json"
        for i in json.loads(inventory.read_text())
    ]


class ChEMBLSnapshotDownloader:
    def __init__(self, net):
        self.api = ChEMBLClient(net)

    def fetch(self, virus, directory):
        api = self.api
        status = api.net.json(CHEMBL + "/status.json")
        save(directory / "release.json", status)
        aliases = list(virus.names)
        # Some assays refer to the conventional virus name without its suffix.
        for name in aliases:
            if name.lower().endswith(" virus") and len(name.split()) == 2:
                stem = name.split()[0]
                if len(stem) >= 5:
                    virus.names.append(stem)
        with counted_progress() as progress:
            aids = sorted(api.discover(virus, progress))
        extra_assays = []
        if str(virus.tax_id) == "10245":
            # Some legacy entries index the host cell but name the virus in prose.
            try:
                for assay in api.pages(
                    "assay", {"description__icontains": "DNA virus VV"}
                ):
                    aid = assay["assay_chembl_id"]
                    if aid not in api.assays:
                        api.assays[aid] = assay
                        extra_assays.append(aid)
            except SourceError as exc:
                api.failures.append(f"ChEMBL legacy VV assay lookup: {exc}")
        save(directory / "assays.json", api.assays)
        save(
            directory / "discovery.json",
            {"failures": api.failures.copy(), "names": virus.names},
        )
        partitions = []
        batches = [*chunks(aids, 25), *chunks(sorted(extra_assays), 25)]
        total = sum(len(batch) for batch in batches)
        with counted_progress() as progress:
            assay_task = progress.add_task("ChEMBL assays", total=total)
            for i, batch in enumerate(batches):
                path = directory / f"activity_{i:04d}.json"
                rows = []
                try:
                    rows.extend(
                        api.pages(
                            "activity",
                            {
                                "assay_chembl_id__in": ",".join(batch),
                                "limit": 500,
                                "order_by": "activity_id",
                            },
                        )
                    )
                except SourceError as exc:
                    api.failures.append(f"activity batch {batch[0]}: {exc}")
                    # Preserve earlier successful pages of this same snapshot on retry.
                    prior = json.loads(path.read_text()) if path.exists() else []
                    by_id = {
                        r["activity_id"]: r for r in prior if r["assay_chembl_id"] in batch
                    }
                    by_id.update((r["activity_id"], r) for r in rows)
                    rows = [by_id[k] for k in sorted(by_id)]
                # Retain ALL endpoints so losses at the endpoint filter can be audited.
                save(path, rows)
                partitions.append(i)
                progress.advance(assay_task, len(batch))
        log.info(
            "ChEMBL assay download attempted %d assays",
            total,
            extra={"shown_with_progress": not progress.disable},
        )
        save(directory / "partitions.json", partitions)
        for label, field, resource in [
            ("documents", "document_chembl_id", "document"),
            ("targets", "target_chembl_id", "target"),
        ]:
            path = directory / (label + ".json")
            details = json.loads(path.read_text()) if path.exists() else {}
            base_ids = {api.assays[k][field] for k in aids if api.assays[k].get(field)}
            extra_ids = {
                api.assays[k][field] for k in extra_assays if api.assays[k].get(field)
            }
            for batch in [
                *chunks(sorted(base_ids), 30),
                *chunks(sorted(extra_ids - base_ids), 30),
            ]:
                try:
                    for record in api.pages(
                        resource, {field + "__in": ",".join(batch)}
                    ):
                        details[record[field]] = record
                except SourceError as exc:
                    api.failures.append(f"{resource} batch {batch[0]}: {exc}")
            save(path, details)
        return {
            "assays": len(api.assays),
            "legacy_vv_checked": str(virus.tax_id) == "10245",
            "failures": api.failures,
        }
