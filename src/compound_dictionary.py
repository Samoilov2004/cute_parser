"""Use curated compound labels without using their assay results."""

from collections import defaultdict
from dataclasses import dataclass
import re
import unicodedata

from .assay_values import structure
from .identifiers import normalize_doi


def name_key(name):
    return " ".join(unicodedata.normalize("NFKC", name).casefold().split())


@dataclass(frozen=True)
class CompoundEntry:
    name: str
    smiles: str
    source: str


class CompoundDictionary:
    def __init__(self, doi, entries):
        self.doi = normalize_doi(doi)
        names = defaultdict(set)
        for entry in entries:
            key = name_key(entry.name)
            if not key or re.fullmatch(r"chembl\d+", key):
                continue
            try:
                smiles = structure(entry.smiles)[0]
            except ValueError:
                continue
            names[key].add((smiles, entry.source))
        self.names = {
            key: sorted(hits)[0] for key, hits in names.items()
            if len({smiles for smiles, _ in hits}) == 1
        }

    def get(self, doi, name):
        if normalize_doi(doi) != self.doi:
            return None
        return self.names.get(name_key(name))
