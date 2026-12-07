"""Look up cell-line names and synonyms without conflating related clones."""

from dataclasses import dataclass
from functools import lru_cache
import re
import unicodedata

from .network import SourceError

API_URL = "https://api.cellosaurus.org"
SEARCH_URL = f"{API_URL}/search/cell-line"
ACCESSION = re.compile(r"CVCL_[A-Z0-9]{4}")


def name_key(name):
    return " ".join(unicodedata.normalize("NFKC", name).casefold().split())


class CellLineReview(ValueError):
    """The source or registry could not establish a unique cell line."""


class CellRegistryUnavailable(CellLineReview):
    """Lookup could not complete and should be retried."""


@dataclass(frozen=True)
class RegisteredCellLine:
    name: str
    accession: str


class Cellosaurus:
    def __init__(self, network):
        self.network = network
        self.matches = lru_cache(maxsize=256)(self._matches)
        self.profile = lru_cache(maxsize=256)(self._profile)

    def _matches(self, name):
        escaped = name.replace("\\", "\\\\").replace('"', '\\"')
        params = {"q": f'idsy:"{escaped}"', "fields": "id,ac,sy", "format": "json", "rows": 2500}
        matches = {}
        visited = set()
        for start in range(0, 10000, params["rows"]):
            result = self.network.json(SEARCH_URL, {**params, "start": start}, missing=True)
            if not result:
                return ()
            records = result["Cellosaurus"].get("cell-line-list", [])
            for record in records:
                names = record["name-list"]
                accession, = (a["value"] for a in record["accession-list"] if a["type"] == "primary")
                if not ACCESSION.fullmatch(accession) or accession in visited:
                    raise ValueError("invalid or repeated Cellosaurus accession")
                visited.add(accession)
                if any(name_key(n["value"]) == name for n in names):
                    identifier, = (n["value"] for n in names if n["type"] == "identifier")
                    matches[accession] = RegisteredCellLine(identifier, accession)
            if len(records) < params["rows"]:
                return tuple(matches.values())
        raise ValueError("Cellosaurus results exceeded the lookup limit")

    def confirm(self, name):
        try:
            records = self.matches(name_key(name))
        except (SourceError, KeyError, TypeError, ValueError) as exc:
            raise CellRegistryUnavailable(f"Cellosaurus lookup unavailable for {name}: {exc}") from exc
        if not records:
            raise CellLineReview(f"No exact Cellosaurus name or synonym for {name}")
        if len(records) != 1:
            ids = ", ".join(sorted(line.accession for line in records))
            raise CellLineReview(f"Cellosaurus name {name} is ambiguous ({ids})")
        return records[0]

    def _profile(self, accession):
        if not ACCESSION.fullmatch(accession):
            raise CellLineReview(f"Invalid Cellosaurus accession {accession}")
        try:
            result = self.network.json(
                f"{API_URL}/cell-line/{accession}",
                {"fields": "ac,id,ox,ca,site,cell,di,hi,prob", "format": "json"},
                missing=True,
            )
            record, = result["Cellosaurus"]["cell-line-list"]
            primary, = (a["value"] for a in record["accession-list"] if a["type"] == "primary")
            name, = (n["value"] for n in record["name-list"] if n["type"] == "identifier")
            if primary != accession:
                raise ValueError(f"received a different accession {primary}")
            return name, record
        except (SourceError, KeyError, TypeError, ValueError) as exc:
            raise CellRegistryUnavailable(f"Cellosaurus description unavailable for {accession}: {exc}") from exc
