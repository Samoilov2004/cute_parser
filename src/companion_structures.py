"""Resolve compound labels from a separate author document with shared anchors."""

from collections import defaultdict
from dataclasses import dataclass
from hashlib import sha256
import json
import re
from urllib.parse import urlsplit

from bs4 import BeautifulSoup

from .article_structures import (
    ArticleStructure,
    ArticleStructures,
    Opsin,
    compound_label,
    normalize_name,
)
from .identifiers import normalize_doi

_HEADING = re.compile(
    r"(?P<name>.{8,240}?)\s*\((?P<code>\d{1,4}\s*[a-z]{0,2})\)\.?$", re.I
)
_EXAMPLE = re.compile(r"Example\s+(\d+)$", re.I)


@dataclass(frozen=True)
class NomenclatureHeading:
    code: str
    name: str
    location: str


@dataclass(frozen=True)
class CompanionNomenclature:
    doi: str
    source: str
    headings: tuple[NomenclatureHeading, ...]
    checksum: str

    @classmethod
    def read(cls, path, doi):
        with path.open("rb") as file:
            data = file.read(512 * 1024 + 1)
        if len(data) > 512 * 1024:
            raise ValueError("Companion nomenclature exceeds 512 KiB.")
        try:
            content = json.loads(data)
            if normalize_doi(content["doi"]) != doi:
                raise ValueError("Companion nomenclature DOI differs from --paper-doi.")
            source = content["source"]
            uri = urlsplit(source)
            if (
                uri.scheme != "https"
                or not uri.hostname
                or uri.username
                or uri.password
            ):
                raise ValueError(
                    "Companion nomenclature must identify a public HTTPS source."
                )
            headings = tuple(NomenclatureHeading(**row) for row in content["headings"])
            if not headings or any(
                not re.fullmatch(r"\d{1,4}[a-z]{0,2}", row.code)
                or not 1 <= len(row.name) <= 240
                or not 1 <= len(row.location) <= 160
                or "\n" in row.name
                for row in headings
            ):
                raise ValueError("Companion nomenclature contains an invalid heading.")
        except (KeyError, TypeError, UnicodeError) as exc:
            raise ValueError("Invalid companion nomenclature file.") from exc
        return cls(doi, source, headings, sha256(data).hexdigest())

    def attach(self, document):
        labels = {
            compound_label(line.split("|", 2)[1])
            for line in document.lines
            if line.startswith("|")
        }
        anchors = ArticleStructures().collect(document)
        verified = companion_structures(
            (row for row in self.headings if row.code in labels),
            anchors,
            self.source,
        )
        if not verified:
            raise ValueError(
                "Companion nomenclature needs two matching article structures and no conflicting shared code."
            )
        document.attached_structures.update(
            {code: record for code, record in verified.items() if code not in anchors}
        )


def patent_headings(html, allowed_labels):
    allowed = {compound_label(label) for label in allowed_labels}
    example = ""
    for node in BeautifulSoup(html, "html.parser").find_all(["heading", "h3", "h4"]):
        heading = " ".join(node.stripped_strings)
        if match := _EXAMPLE.fullmatch(heading):
            example = match[1]
        elif example and (match := _HEADING.fullmatch(heading)):
            code = compound_label(match["code"])
            if code in allowed:
                yield NomenclatureHeading(
                    code, normalize_name(match["name"]), f"Example {example}"
                )


def companion_structures(headings, anchors, source, converter=None):
    """Use shared labeled structures to test simultaneous code namespace and identity."""
    headings = list(headings)
    resolved = (converter or Opsin()).convert({heading.name for heading in headings})
    findings = defaultdict(list)
    for heading in headings:
        if smiles := resolved.get(heading.name):
            findings[heading.code].append(
                ArticleStructure(smiles, f"{source}; {heading.location}", heading.name)
            )
    shared = findings.keys() & anchors.keys()
    if len(shared) < 2 or any(
        candidate.smiles != anchors[code].smiles
        for code in shared
        for candidate in findings[code]
    ):
        return {}
    structures = {
        code: records[0]
        for code, records in findings.items()
        if len({record.smiles for record in records}) == 1
    }
    return structures
