"""Resolve a published compound identity against PubChem without guessing its stereochemistry."""

from dataclasses import replace
import re
from urllib.parse import quote

from rdkit import Chem

from .assay_values import matches_reported_molecular_weight, normalize_value, structure
from .models import local_compound
from .network import SourceError

PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
ID = re.compile(
    r"(?i)\b(?:PubChem\s+CID|CID)\s*[:#]?\s*(\d{2,})\b|\b(?:CAS\s*(?:RN|No\.)?\s*[:#]?\s*)?(\d{2,7}-\d{2}-\d)\b"
)
STEREO_NAME = re.compile(r"(?i)(?:\b(?:cis|trans)\b|\([0-9rsez, -]+\))")


class StructureLookup:
    def __init__(self, network):
        self.network = network
        self.resolved = {}

    def reported_identifier(self, name, document):
        matches = set()
        for line in document.lines:
            for marker in ID.finditer(line):
                nearby = line[max(0, marker.start() - 70) : marker.end() + 40]
                if re.search(r"(?<!\w)" + re.escape(name) + r"(?!\w)", nearby, re.I):
                    matches.add(
                        ("cid", marker[1]) if marker[1] else ("name", marker[2])
                    )
        return next(iter(matches)) if len(matches) == 1 else None

    def lookup(self, name, document):
        name = name.strip()
        if (
            len(name) < 3
            or len(name) > 160
            or local_compound(name)
            or re.fullmatch(r"[A-Za-z]?\d+[A-Za-z]?", name)
        ):
            return None
        identifier = self.reported_identifier(name, document)
        key = identifier or ("name", name)
        if key in self.resolved:
            return self.resolved[key]
        kind, value = key
        path = f"{PUBCHEM}/compound/{kind}/{quote(value, safe='')}"
        try:
            properties = self.network.json(
                path + "/property/SMILES,InChIKey/JSON", missing=True
            )
            rows = properties.get("PropertyTable", {}).get("Properties", [])
            if len(rows) != 1:
                return None
            row = rows[0]
            smiles = row.get("SMILES") or row.get("IsomericSMILES")
            if not smiles:
                return None
            canonical, inchikey, mw = structure(smiles)
            if row.get("InChIKey") and row["InChIKey"] != inchikey:
                return None
            if not identifier:
                if Chem.FindPotentialStereo(
                    Chem.MolFromSmiles(canonical)
                ) and not STEREO_NAME.search(name):
                    return None
                aliases = self.network.json(path + "/synonyms/JSON", missing=True)
                synonyms = {
                    synonym.casefold()
                    for item in aliases.get("InformationList", {}).get(
                        "Information", []
                    )
                    if item.get("CID") == row.get("CID")
                    for synonym in item.get("Synonym", [])
                }
                if name.casefold() not in synonyms:
                    return None
        except (SourceError, ValueError):
            return None
        answer = (
            canonical,
            mw,
            f"https://pubchem.ncbi.nlm.nih.gov/compound/{row['CID']}",
        )
        self.resolved[key] = answer
        return answer

    def enrich(self, rows, document):
        for row in rows:
            match = self.lookup(row.compound, document) if not row.smiles else None
            if not match:
                yield row
                continue
            smiles, mw, provenance = match
            if not matches_reported_molecular_weight(
                smiles, row.reported_molecular_weight
            ):
                yield row
                continue
            value, relation = row.value_uM, row.relation
            if value is None:
                try:
                    value, relation = normalize_value(
                        row.raw_value, row.raw_unit, relation, mw, row.endpoint
                    )
                except ValueError:
                    pass
            yield replace(
                row,
                smiles=smiles,
                value_uM=value,
                relation=relation,
                structure_source=provenance,
            )
