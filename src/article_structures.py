"""Recover a structure from the article's own compound identifiers."""

from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
import re
import shutil
import subprocess
import unicodedata

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from .assay_values import structure

_JAR = Path(__file__).resolve().parents[1] / "tools" / "opsin-cli-2.9.0.jar"
_LOCAL = r"\d{1,4}(?:\s*[a-z]){0,2}"
_NAME_HEADING = re.compile(
    rf"^#{{2,6}}\s+(?P<name>.+?)"
    rf"(?:\s*\((?P<parenthesized_label>{_LOCAL})\)"
    r"|\s+(?P<bare_label>\d{1,4}[a-z]{0,2}))\.?$",
    re.I,
)
_STRUCTURE_COLUMN = re.compile(
    r"(?i)^(?:canonical |isomeric |standard )?(SMILES|InChI)$"
)
_EXPLICIT_STRUCTURE = re.compile(
    r"(?i)^(?:#{2,6}\s+)?(?P<label>[^:;|]{1,100}?)\s*"
    r"(?P<separator>\(|[,;]\s+)\s*(?P<field>SMILES|InChI)\s*[:=]\s*"
    r"(?P<value>\S+)\s*$"
)
_DELIMITER = re.compile(r"^\|[|\-: ]+\|$")
_PREFIXED_RANGE = re.compile(
    r"^compounds\s+(?P<number>\d{1,4})(?P<first>[a-z])\s*[-–−]\s*(?:(?P=number))?(?P<last>[a-z])\b",
    re.I,
)
_AMMONIUM_SCOPE = re.compile(
    r"\b(?:title|target) compounds\s+as (?:their )?ammonium salts\b", re.I
)
_ACIDIC_PHOSPHORUS = Chem.MolFromSmarts("[P](=[O])[O;H1]")
_DUPLICATED_HYDROXY = re.compile(r"\bhydroxyxy(?=propan\b)", re.I)
_SODIUM_ADDUCT = re.compile(r"\b((?:[A-Z][a-z]?\d*){2,})Na\s*\[M\s*\+\s*Na\]\s*\+")


@dataclass(frozen=True)
class ArticleStructure:
    smiles: str
    source: str
    name: str = ""


def compound_label(label):
    cleaned = unicodedata.normalize("NFKC", label).strip().casefold()
    cleaned = re.sub(r"^(?:compound|compd\.?|no\.)\s+", "", cleaned)
    return "".join(cleaned.split()) if re.fullmatch(_LOCAL, cleaned) else cleaned


def normalize_name(name):
    name = unicodedata.normalize("NFKC", name).replace("\N{SOFT HYPHEN}", "")
    name = name.replace("−", "-")
    return re.sub(r"\s*-\s*", "-", name).strip()


def canonical_structure(text, field):
    text = text.strip().strip('`"')
    if field.casefold() == "inchi":
        mol = Chem.MolFromInchi(text) if text.startswith("InChI=") else None
        text = Chem.MolToSmiles(mol, isomericSmiles=True) if mol else ""
    try:
        return structure(text)[0]
    except ValueError:
        return ""


def ammonium_series(lines):
    salts = {}
    for index, line in enumerate(lines, 1):
        series = _PREFIXED_RANGE.match(line.casefold())
        if not series or not _AMMONIUM_SCOPE.search(line):
            continue
        for letter in range(ord(series["first"]), ord(series["last"]) + 1):
            salts[series["number"] + chr(letter)] = index
    return salts


def matching_reported_formula(lines, at, smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return 0
    formula = CalcMolFormula(mol)
    for index, line in enumerate(lines[at : at + 3], at + 1):
        if line.startswith("#"):
            break
        if formula in _SODIUM_ADDUCT.findall(line):
            return index
    return 0


class Opsin:
    """Run the pinned name converter once per article and accept successful rows."""

    def __init__(self, jar=_JAR):
        self.jar = jar

    def convert(self, names):
        if not names or not self.jar.is_file() or not (java := shutil.which("java")):
            return {}
        try:
            process = subprocess.run(
                [java, "-jar", str(self.jar), "-osmi", "-n"],
                input="\n".join(sorted(names)) + "\n",
                text=True,
                capture_output=True,
                check=True,
                timeout=30,
            )
        except (OSError, subprocess.SubprocessError):
            return {}
        warnings = [
            line.casefold()
            for line in process.stderr.splitlines()
            if re.search(r"ambigui|warning|stereochemistry.*ignored", line, re.I)
        ]
        result = {}
        for line in process.stdout.splitlines():
            smiles, _, name = line.partition("\t")
            if (
                name in names
                and smiles
                and not any(name.casefold() in warning for warning in warnings)
            ):
                if canonical := canonical_structure(smiles, "SMILES"):
                    result[name] = canonical
        return result


class ArticleStructures:
    def __init__(self, converter=None):
        self.converter = converter or Opsin()

    def collect(self, document):
        findings = defaultdict(
            list,
            {key: [record] for key, record in document.attached_structures.items()},
        )
        for label, entries in document.scaffold_structures.items():
            findings[label].extend(entries)
        systematic = defaultdict(list)
        salts = ammonium_series(document.lines)
        columns = {}
        for index, line in enumerate(document.lines, 1):
            if explicit := _EXPLICIT_STRUCTURE.fullmatch(line):
                value = explicit["value"]
                if explicit["separator"] == "(":
                    value = value.removesuffix(")")
                if smiles := canonical_structure(value, explicit["field"]):
                    findings[compound_label(explicit["label"])].append(
                        ArticleStructure(
                            smiles, f"Article {explicit['field']} L{index}"
                        )
                    )
            if heading := _NAME_HEADING.fullmatch(line):
                name = heading["name"]
                if re.search(r"\d[-,)]|\[[^]]+\]", name):
                    label = heading["parenthesized_label"] or heading["bare_label"]
                    systematic[compound_label(label)].append(
                        (normalize_name(name), index)
                    )
            if not line.startswith("|"):
                columns = {}
                continue
            cells = [cell.strip() for cell in re.split(r"(?<!\\)\|", line[1:-1])]
            if index < len(document.lines) and _DELIMITER.fullmatch(
                document.lines[index]
            ):
                columns = {
                    position: match[1]
                    for position, field in enumerate(cells)
                    if position and (match := _STRUCTURE_COLUMN.fullmatch(field))
                }
            elif columns and not _DELIMITER.fullmatch(line) and cells[0]:
                for position, field in columns.items():
                    if position < len(cells) and (
                        smiles := canonical_structure(cells[position], field)
                    ):
                        findings[compound_label(cells[0])].append(
                            ArticleStructure(smiles, f"Article {field} L{index}")
                        )

        names = {name for labels in systematic.values() for name, _ in labels}
        corrected = {
            name: re.sub(
                r"\bhydrogen(?=\()",
                "hydrogen ",
                _DUPLICATED_HYDROXY.sub("hydroxy", name),
                flags=re.I,
            )
            for name in names
            if _DUPLICATED_HYDROXY.search(name)
        }
        structures = self.converter.convert(names | set(corrected.values()))
        for label, entries in systematic.items():
            converted = []
            for name, index in entries:
                smiles = structures.get(name)
                source = f"Article IUPAC via OPSIN L{index}"
                if (
                    not smiles
                    and (cleaned := corrected.get(name))
                    and (candidate := structures.get(cleaned))
                ):
                    if formula_line := matching_reported_formula(
                        document.lines, index, candidate
                    ):
                        name, smiles = cleaned, candidate
                        source += f" and author formula L{formula_line}"
                converted.append((name, smiles, source))
            unique = {smiles for _, smiles, _ in converted}
            if None in unique or len(unique) != 1:
                continue
            for name, smiles, source in converted:
                if label in salts and "." not in smiles:
                    mol = Chem.MolFromSmiles(smiles)
                    if mol and len(mol.GetSubstructMatches(_ACIDIC_PHOSPHORUS)) == 1:
                        smiles = canonical_structure(f"{smiles}.N", "SMILES")
                        source += f" and ammonium salt L{salts[label]}"
                findings[label].append(ArticleStructure(smiles, source, name))
        return {
            label: entries[0]
            for label, entries in findings.items()
            if len({entry.smiles for entry in entries}) == 1
        }
