"""Look up publication types by PMID for the papers indexed by a source."""

from .network import EUTILS, SourceError, chunks
from .files import load, save


class PublicationTypes:
    def __init__(self, network):
        self.network = network

    def fetch(self, directory):
        documents = load(directory / "documents.json", {})
        pmids = sorted(
            {str(d["pubmed_id"]) for d in documents.values() if d.get("pubmed_id")}
        )
        return self.lookup(directory, pmids)

    def lookup(self, directory, pmids):
        pmids = sorted(set(str(p) for p in pmids if p))
        types = load(directory / "publication_types.json", {})
        types.update(self.network.cached_pubmed_summaries(set(pmids) - types.keys()))
        failures = []
        for batch in chunks(sorted(set(pmids) - types.keys()), 100):
            try:
                result = self.network.json(
                    EUTILS + "/esummary.fcgi",
                    {"db": "pubmed", "id": ",".join(batch), "retmode": "json"},
                )
            except SourceError as exc:
                failures.append(str(exc))
                continue
            records = result.get("result", {})
            for identifier in batch:
                record = records.get(identifier, {})
                if record.get("uid") == identifier and record.get("pubtype"):
                    types[identifier] = record["pubtype"]
        save(directory / "publication_types.json", types)
        status = {
            "requested": len(pmids),
            "available": len(set(pmids) & types.keys()),
            "missing_pmids": sorted(set(pmids) - types.keys()),
            "failures": failures,
        }
        save(directory / "publication_types_status.json", status)
        return status
