from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .companion_structures import CompanionNomenclature
    from .scaffold_structures import ScaffoldMap
import re


_MISSING_IDENTIFIERS = {
    "",
    "-",
    "—",
    "?",
    "none",
    "null",
    "na",
    "n/a",
    "unknown",
    "not reported",
    "unspecified",
}
_GENERIC_CELLS = re.compile(
    r"(?:(?:host|infected|uninfected|cultured|human|animal) )?"
    r"(?:cell(?:s| lines?)?|cell culture|host|"
    r"fibroblasts?|macrophages?|epithelial cells?)",
    re.I,
)
_LOCAL_COMPOUND = re.compile(
    r"(?:(?:compound|compd\.?|no\.|№)\s*|image\s+)?\d+(?:\s*[a-z]){0,2}",
    re.I,
)
_CELL_LOOKALIKES = re.compile(
    r"(?i)(?:"
    r"[fpnumµμ]?M|[mnuµμp]?g/(?:m)?l|"
    r"(?:HLA[- ]?)?[A-Z]{1,3}\*\d+(?::\d+)*|"
    r"(?:M[Φφ]|macrophages?)(?:\s*\+.+)?"
    r")"
)
_MIXED_CELL_LABEL = re.compile(r"(?i)\s+(?:and|or|/)\s+")


def local_compound(label: str) -> bool:
    return bool(_LOCAL_COMPOUND.fullmatch(label.strip()))


def measurement_identity_errors(
    smiles: str | None, cell: str | None, compound: str | None = None
) -> list[tuple[str, str]]:
    errors = []
    name = (compound or "").strip().casefold()
    if (smiles or "").strip().casefold() in _MISSING_IDENTIFIERS and (
        name in _MISSING_IDENTIFIERS or local_compound(name)
    ):
        errors.append(("structure", "Missing a confirmed compound name or SMILES"))
    cell_name = (cell or "").strip()
    if (
        cell_name.casefold() in _MISSING_IDENTIFIERS
        or _GENERIC_CELLS.fullmatch(cell_name)
        or _CELL_LOOKALIKES.fullmatch(cell_name)
        or _MIXED_CELL_LABEL.search(cell_name)
    ):
        errors.append(("cell line", "Missing or unconfirmed cell line"))
    return errors


@dataclass
class Virus:
    tax_id: str
    name: str
    names: list[str]
    descendants: list[str]


@dataclass(frozen=True)
class RunConfig:
    virus: Virus | None
    model: Path | None
    output: Path
    snapshot: Path | None = None
    max_papers: int | None = None
    paper_doi: str | None = None
    candidate_inventory: Path | None = None
    priority_dois: tuple[str, ...] = ()
    companion_nomenclature: "CompanionNomenclature | None" = None
    include_cc50: bool = True
    input_dois: tuple[str, ...] | None = None
    scaffold_map: "ScaffoldMap | None" = None
    use_llm: bool = True


@dataclass(frozen=True)
class Paper:
    doi: str
    title: str
    priority: int
    pmid: str = ""
    pmcid: str = ""


@dataclass(frozen=True)
class Measurement:
    source: str
    record_id: str
    doi: str
    compound: str
    smiles: str
    cell: str
    relation: str
    value_uM: float | None
    raw_value: str
    raw_unit: str
    location: str
    evidence: str
    endpoint: str = "IC50"
    compound_id: str = ""
    structure_source: str = ""
    pmid: str = ""
    reported_molecular_weight: str = ""
    cell_line_id: str = ""
    cell_line_evidence: str = ""
