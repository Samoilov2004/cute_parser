"""Resolve table-defined compounds using reviewed, article-scoped scaffolds."""

from collections import defaultdict
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import re

from rdkit import Chem

from .article_structures import ArticleStructure, compound_label
from .document_parser import markdown_divider
from .identifiers import normalize_doi

SITE = re.compile(r"R(?:\^?\{?(\d+)\}?)?", re.I)
COMPOUND_HEADER = re.compile(r"(?:compd\.?|compound(?:s| no\.?)?|entry|no\.?|id)", re.I)
FRAGMENTS = {
    "F": "*F", "Cl": "*Cl", "Br": "*Br", "I": "*I",
    "Me": "*C", "Et": "*CC", "OH": "*O", "OMe": "*OC", "OEt": "*OCC",
    "CF3": "*C(F)(F)F", "CN": "*C#N",
}
SUBSCRIPTS = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")


def split_cells(line):
    return [cell.strip() for cell in re.split(r"(?<!\\)\|", line[1:-1])]


def attachment_sites(mol):
    return [atom for atom in mol.GetAtoms() if atom.GetAtomicNum() == 0]


def caption_key(caption):
    return " ".join(re.sub(r"\s+\[PDF page \d+\]$", "", caption).casefold().split())


@dataclass(frozen=True)
class Scaffold:
    table: str
    mol: Chem.Mol
    fragments: dict[str, str]

    def assemble(self, substitutions):
        mol = Chem.Mol(self.mol)
        hydrogen = []
        for site, value in substitutions.items():
            value = value.translate(SUBSCRIPTS)
            if value == "H" and value not in self.fragments:
                hydrogen.append(site)
                continue
            fragment_smiles = self.fragments.get(value, FRAGMENTS.get(value))
            fragment = Chem.MolFromSmiles(fragment_smiles) if fragment_smiles else None
            if fragment is None:
                return None
            attachment, = attachment_sites(fragment)
            attachment.SetAtomMapNum(site)
            mol = Chem.CombineMols(mol, fragment)
        if hydrogen:
            # Zip explicit H first so removal respects tetrahedral bond ordering.
            params = Chem.SmilesParserParams()
            params.removeHs = False
            for site in hydrogen:
                fragment = Chem.MolFromSmiles(f"[*:{site}][H]", params)
                mol = Chem.CombineMols(mol, fragment)
        try:
            combined = Chem.molzip(mol)
            Chem.SanitizeMol(combined)
            combined = Chem.RemoveHs(combined)
        except (RuntimeError, ValueError):
            return None
        if attachment_sites(combined):
            return None
        return Chem.MolToSmiles(combined, isomericSmiles=True)

    def collect(self, document):
        tables = [
            i for i in range(1, len(document.lines) - 1)
            if document.lines[i].startswith("|")
            and markdown_divider(document.lines[i + 1])
            and caption_key(document.lines[i - 1]) == self.table
        ]
        if len(tables) != 1:
            return []
        start, = tables
        headers = split_cells(document.lines[start])
        labels = [i for i, header in enumerate(headers) if COMPOUND_HEADER.fullmatch(header)]
        if len(labels) != 1:
            return []
        label_column, = labels
        sites = {}
        for i, header in enumerate(headers):
            if match := SITE.fullmatch(header.translate(SUBSCRIPTS)):
                site = int(match[1] or "1")
                if site in sites:
                    return []
                sites[site] = i
        if set(sites) != {atom.GetAtomMapNum() for atom in attachment_sites(self.mol)}:
            return []
        result = []
        for line_num, line in enumerate(document.lines[start + 2:], start + 3):
            if not line.startswith("|"):
                break
            values = split_cells(line)
            if max(label_column, *sites.values()) >= len(values):
                continue
            compound = compound_label(values[label_column])
            if not compound:
                continue
            smiles = self.assemble({site: values[column] for site, column in sites.items()})
            if smiles:
                cells = ", ".join(f"R{site}=L{line_num}:C{column + 1}"
                                  for site, column in sorted(sites.items()))
                result.append((compound, ArticleStructure(
                    smiles, f"Reviewed scaffold and article table L{start} ({cells})"
                )))
        return result


@dataclass(frozen=True)
class ScaffoldMap:
    records: dict[str, tuple[Scaffold, ...]]
    checksum: str

    @classmethod
    def read(cls, path: Path):
        raw = path.read_bytes()
        data = json.loads(raw)
        if not isinstance(data, dict):
            raise ValueError("The scaffold map must be an object keyed by DOI.")
        records = {}
        for doi, items in data.items():
            if not isinstance(items, list):
                raise ValueError("Each DOI in the scaffold map needs a list of tables.")
            scaffolds = []
            for item in items:
                if not isinstance(item, dict):
                    raise ValueError("A scaffold entry must be an object.")
                caption, smiles = item.get("table"), item.get("smiles")
                if not all(isinstance(value, str) and value.strip() for value in (caption, smiles)):
                    raise ValueError("Each scaffold needs the printed table caption and a SMILES.")
                mol = Chem.MolFromSmiles(smiles)
                anchors = attachment_sites(mol) if mol else []
                maps = {atom.GetAtomMapNum() for atom in anchors}
                if (not maps or 0 in maps or len(maps) != len(anchors)
                        or any(atom.GetDegree() != 1 for atom in anchors)):
                    raise ValueError(f"{doi}: use one explicitly mapped dummy atom per R-group.")
                fragments = item.get("fragments", {})
                if not isinstance(fragments, dict):
                    raise ValueError(f"{doi}: fragments must map labels to SMILES.")
                for value in fragments.values():
                    fragment = Chem.MolFromSmiles(value) if isinstance(value, str) else None
                    points = attachment_sites(fragment) if fragment else []
                    if len(points) != 1 or points[0].GetDegree() != 1:
                        raise ValueError(f"{doi}: each fragment needs one dummy atom.")
                scaffolds.append(Scaffold(caption_key(caption), mol, fragments))
            captions = [scaffold.table for scaffold in scaffolds]
            if len(set(captions)) != len(captions):
                raise ValueError(f"{doi}: the same table is listed more than once.")
            records[normalize_doi(doi)] = tuple(scaffolds)
        return cls(records, hashlib.sha256(raw).hexdigest())

    def collect(self, doi, document):
        by_label = defaultdict(list)
        for scaffold in self.records.get(doi, ()):
            for label, structure in scaffold.collect(document):
                by_label[label].append(structure)
        return by_label
