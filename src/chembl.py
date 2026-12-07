from dataclasses import asdict
import json
from copy import deepcopy

from .models import Measurement
from .network import CachedNetwork, chunks
from .identifiers import normalize_doi
from .chembl_client import ChEMBLClient, ChEMBLSnapshotDownloader
from .files import save
from .chembl_measurements import ChEMBLMeasurementReader
from .pubmed_metadata import PublicationTypes


class ChEMBLSource:
    def collect(self, config):
        directory = config.snapshot or config.output / "chembl"
        if config.snapshot:
            status = json.loads((directory / "status.json").read_text())
            if not status.get("finished") or status.get("failures"):
                raise ValueError(
                    "A complete ChEMBL snapshot without errors is required."
                )
        else:
            directory.mkdir(exist_ok=True)
            save(directory / "virus.json", asdict(config.virus))
            net = CachedNetwork(directory / "requests.sqlite")
            try:
                status = ChEMBLSnapshotDownloader(net).fetch(
                    deepcopy(config.virus), directory
                )
                if not status["failures"]:
                    status["failures"].extend(
                        PublicationTypes(net).fetch(directory)["failures"]
                    )
            finally:
                net.close()
            if status["failures"]:
                raise RuntimeError(f"ChEMBL: {status['failures'][0]}")
        reader = ChEMBLMeasurementReader(directory)
        rows = []
        toxicity = []
        for record in reader.read():
            if record.quality_flag not in ("", "Manually validated"):
                continue
            if (record.context, record.endpoint) == ("whole_virus", "IC50"):
                rows.append(as_measurement(record))
            elif config.include_cc50 and (record.context, record.endpoint) == (
                "cytotoxicity", "CC50"
            ):
                toxicity.append(as_measurement(record))
        relevant = {row.smiles for row in rows}
        rows.extend(row for row in toxicity if row.smiles in relevant)
        return rows


def as_measurement(record):
    return Measurement(
        "ChEMBL",
        record.record_id,
        record.doi.casefold().strip(),
        record.compound_name or record.compound_id,
        record.canonical_smiles,
        record.culture,
        record.relation,
        record.value_uM,
        record.raw_value,
        record.raw_units,
        record.source_url,
        record.description,
        record.endpoint,
        compound_id=record.compound_id,
        structure_source="ChEMBL",
        pmid=record.pmid,
    )


class ChEMBLDocumentIndex:
    """Match publications against the complete ChEMBL document index."""

    def __init__(self, network):
        self.api = ChEMBLClient(network)

    def exclude(self, papers):
        published_dois, published_pmids = set(), set()
        queries = (
            ("doi", sorted({paper.doi for paper in papers})),
            ("pubmed_id", sorted({paper.pmid for paper in papers})),
        )
        for field, identifiers in queries:
            for batch in chunks(identifiers, 60):
                params = {
                    field + "__in": ",".join(batch),
                    "only": "document_chembl_id,doi,pubmed_id",
                }
                for doc in self.api.pages("document", params):
                    if doc.get("pubmed_id"):
                        published_pmids.add(str(doc["pubmed_id"]))
                    try:
                        published_dois.add(normalize_doi(doc.get("doi") or ""))
                    except ValueError:
                        pass
        blocked = published_dois | {
            paper.doi for paper in papers if paper.pmid in published_pmids
        }
        return [paper for paper in papers if paper.doi not in blocked]
