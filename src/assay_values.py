"""Normalize chemical structures, assay endpoints, units and cell names."""

from functools import lru_cache
from html import unescape
import math
import re

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors

RDLogger.DisableLog("rdApp.error")

CELL_ALIASES = {
    "Vero E6": [
        "Vero E6", "Vero-E6", "VeroE6", "Vero E-6", "Vero C1008",
        "Vero 76 clone E6", "Vero 76 clone E-6",
    ],
    "Vero": ["Vero"],
    "Vero 76": ["Vero 76", "Vero-76"],
    "BSC-40": ["BSC-40", "BSC40", "BSC 40"],
    "BSC-1": ["BSC-1", "BSC1"],
    "CV-1": ["CV-1", "CV1"],
    "Huh-7": ["Huh-7", "Huh7", "Huh 7"],
    "Huh-7.5": ["Huh-7.5", "Huh7.5"],
    "HeLa": ["HeLa"],
    "HEK293": ["HEK293", "HEK-293", "HEK 293"],
    "HEK293T": ["HEK293T", "HEK-293T", "293T"],
    "A549": ["A549", "A-549"],
    "MDCK": ["MDCK"],
    "MT-4": ["MT-4", "MT4"],
    "CEM": ["CEM"],
    "CEM-SS": ["CEM-SS"],
    "MRC-5": ["MRC-5", "MRC5"],
    "HEL": ["HEL"],
    "HFF": ["HFF", "human foreskin fibroblasts"],
    "BHK-21": ["BHK-21", "BHK21"],
    "PK-15": ["PK-15", "PK15"],
    "RD": ["RD"],
    "U2OS": ["U2OS", "U-2 OS"],
    "Calu-3": ["Calu-3", "Calu3"],
}


def text(value) -> str:
    if isinstance(value, list):
        return " ".join(text(v) for v in value)
    return " ".join(unescape(str(value or "")).split())


@lru_cache(maxsize=100000)
def structure(smiles):
    """Preserve stereochemistry, charges, fragments and isotopes; no parent/salt guessing."""
    mol = Chem.MolFromSmiles(smiles or "")
    if (
        mol is None
        or mol.GetNumAtoms() == 0
        or any(atom.GetAtomicNum() == 0 for atom in mol.GetAtoms())
    ):
        raise ValueError("invalid_structure")
    return (
        Chem.MolToSmiles(mol, isomericSmiles=True),
        Chem.MolToInchiKey(mol),
        Descriptors.MolWt(mol),
    )


def matches_reported_molecular_weight(smiles, reported):
    if not reported:
        return True
    expected = float(reported)
    precision = len(reported.partition(".")[2])
    tolerance = max(0.05, 0.5 * 10**-precision)
    canonical, _, average = structure(smiles)
    if abs(average - expected) <= tolerance:
        return True
    exact = rdMolDescriptors.CalcExactMolWt(Chem.MolFromSmiles(canonical))
    return abs(exact - expected) <= tolerance


def endpoint_name(value):
    v = re.sub(r"[\s_()]", "", text(value)).upper()
    return v if v in ("IC50", "CC50", "PIC50", "PCC50") else None


def normalize_value(value, unit, relation=None, mw=None, endpoint="IC50"):
    raw = str(value).strip().replace("≤", "<=").replace("≥", ">=").replace("−", "-")
    match = re.fullmatch(
        r"\s*(<=|>=|<|>|=)?\s*([+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?)\s*", raw
    )
    if not match:
        raise ValueError("invalid_numeric_value")
    prefix = match[1]
    rel = text(relation).replace("≤", "<=").replace("≥", ">=") or prefix or "="
    if rel not in ("=", "<", ">", "<=", ">=") or (prefix and prefix != rel):
        raise ValueError("invalid_or_conflicting_relation")
    v = float(match[2])
    if not math.isfinite(v) or v <= 0:
        raise ValueError("nonpositive_or_nonfinite_value")
    u = text(unit).replace("μ", "u").replace("µ", "u").replace("−", "-")
    u = {
        "microM": "uM",
        "nanoM": "nM",
        "micromolar": "uM",
        "nanomolar": "nM",
        "microgram/ml": "ug/ml",
        "micrograms/ml": "ug/ml",
    }.get(u, u)
    molar_alias = re.sub(r"\s", "", u).lower().replace("l-1", "/l").replace(".", "")
    u = {
        "mol/l": "M",
        "mmol/l": "mM",
        "umol/l": "uM",
        "nmol/l": "nM",
        "pmol/l": "pM",
        "fmol/l": "fM",
    }.get(molar_alias, u)
    if endpoint.upper().startswith("P"):
        if u not in ("", "M", "-log M", "-logM"):
            raise ValueError("unsupported_log_units")
        v = 10 ** (6 - v)
        rel = {"=": "=", "<": ">", ">": "<", "<=": ">=", ">=": "<="}[rel]
    elif u in {"M", "mM", "uM", "nM", "pM", "fM"}:
        v *= {"M": 1e6, "mM": 1e3, "uM": 1, "nM": 1e-3, "pM": 1e-6, "fM": 1e-9}[u]
    else:
        u = re.sub(r"[\s.·]", "", u).replace("mL", "ml").replace("L", "l")
        u = u.replace("ml-1", "/ml").replace("l-1", "/l")
        factors = {
            "mg/ml": 1e6,
            "ug/ml": 1e3,
            "ng/ml": 1,
            "pg/ml": 0.001,
            "g/l": 1e6,
            "mg/l": 1e3,
            "ug/l": 1,
        }
        if u not in factors or not mw or mw <= 0:
            raise ValueError("unsupported_units_or_missing_molecular_weight")
        v *= factors[u] / mw
    if not math.isfinite(v) or v <= 0:
        raise ValueError("invalid_normalized_value")
    return v, rel


class CellNames:
    def __init__(self):
        self.aliases = {}
        for canonical, aliases in CELL_ALIASES.items():
            for alias in aliases:
                self.aliases[alias.casefold()] = canonical
        self.pattern = None

    def add(self, name):
        name = text(name)
        if name:
            self.aliases.setdefault(name.casefold(), name)
            self.pattern = None

    def normalize(self, name):
        value = text(name)
        plain = re.sub(r"\s+cells?(?:\s+(?:lines?|cultures?))?$", "", value, flags=re.I)
        return (
            self.aliases.get(value.casefold())
            or self.aliases.get(plain.casefold())
            or value
        )

    def find(self, description):
        if self.pattern is None:
            # Longest-first prevents Vero E6 from also matching Vero, etc.
            names = sorted(self.aliases, key=len, reverse=True)
            self.pattern = re.compile(
                r"(?<![\w-])(?:"
                + "|".join(map(re.escape, names))
                + r")(?![\w-]|\.[\w])",
                re.I,
            )
        return {self.normalize(m[0]) for m in self.pattern.finditer(description)}

    def extract(self, description):
        found = self.find(description)
        return next(iter(found)) if len(found) == 1 else ""
