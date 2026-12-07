from dataclasses import dataclass, field
import hashlib
import re
from pathlib import Path

from .article_structures import ArticleStructure

NUMBER = r"(?:\d+(?:\.\d+)?|\.\d+)(?:[eE][+-]?\d+)?"
READOUT = re.compile(rf"(?P<sign><=|>=|≤|≥|<|>|＝|＜|＞|=)?\s*(?P<value>{NUMBER})")
CONCENTRATION = re.compile(
    rf"(?<![\w.]){READOUT.pattern}\s*(?P<unit>[pnumµμ]?M|[uµμm]g/m[lL])(?!\w)"
)
COMPOUND_HEADER = re.compile(r"(?i)^(?:compd\.?|compounds?|№|no\.?)$")
ASSAY_HEADER = re.compile(r"(?i)\b(?:IC|CC|EC|TC)\s*50\b")
INHIBITION_HEADER = re.compile(r"(?i)\bIC\s*50\b")
INACTIVE_LIMIT = re.compile(
    rf"(?i)(?P<sign>>=|≥|>|＞)\s*(?P<value>{NUMBER})\s*(?P<unit>[pnumµμ]?M)"
    r"\s+(?:were|are|was|is)\s+(?:designated|deemed|considered|classified)\s+"
    r"(?:as\s+)?(?:not active|inactive)\s*\(\s*N\.?A\.?\s*\)"
)
SLOT_SCHEMA = 2


def markdown_divider(line):
    if not (line.startswith("|") and line.endswith("|")):
        return False
    return all(re.fullmatch(r"\s*:?-{3,}:?\s*", cell) for cell in line[1:-1].split("|"))


def inactive_limit(lines, start):
    end = start
    while end < len(lines) and lines[end].startswith("|"):
        end += 1
    limits = {}
    for index, line in enumerate(lines[end : end + 3], end + 1):
        if line.startswith(("|", "#")):
            break
        for match in INACTIVE_LIMIT.finditer(line):
            limits[match.groups()] = (index, match)
    return next(iter(limits.values())) if len(limits) == 1 else None


def numeric_cell(cell):
    match = READOUT.match(cell)
    if match and not re.match(r"[a-zA-Z](?!M\b)", cell[match.end() :]):
        return match
    return None


def legacy_slot_positions(lines):
    """Reconstruct coordinates from audits written before table continuation support."""
    legacy_rule = re.compile(r"[|\-: ]+")
    for i, line in enumerate(lines, 1):
        if line.startswith("|") and line.endswith("|"):
            if (
                i < len(lines) and legacy_rule.fullmatch(lines[i])
            ) or legacy_rule.fullmatch(line):
                continue
            for j, cell in enumerate(re.split(r"(?<!\\)\|", line[1:-1]), 1):
                if numeric_cell(cell.strip()):
                    yield f"L{i}:C{j}"
        else:
            for match in CONCENTRATION.finditer(line):
                yield f"L{i}:{match.start() + 1}"


@dataclass(frozen=True)
class ValueSlot:
    line: int
    position: str
    value: str
    relation: str
    printed_unit: str
    header: str
    table_header: int = 0
    table_caption: int = 0
    raw_text: str = ""
    limit_line: int = 0


@dataclass
class Document:
    lines: list[str]
    numbered_text: str
    slots: dict[int, ValueSlot]
    attached_structures: dict[str, ArticleStructure] = field(default_factory=dict)
    scaffold_structures: dict[str, list[ArticleStructure]] = field(default_factory=dict)


class DocumentParser:
    """Keep the original text, and assign stable addresses to printed numeric results."""

    def read(self, path: Path, checksum: str):
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest() != checksum:
            raise ValueError("The document checksum has changed.")
        lines = [line.strip() for line in data.decode().splitlines() if line.strip()]
        slots = {}
        output = []
        headers = []
        header_line = caption_line = 0
        limit = None

        def mark(match, line, position, unit="", header="", raw_text="", limit_line=0):
            key = len(slots) + 1
            sign = (match["sign"] or "=").translate(str.maketrans({
                "≤": "<=", "≥": ">=", "＜": "<", "＞": ">", "＝": "=",
            }))
            slots[key] = ValueSlot(
                line,
                position,
                match["value"],
                sign,
                unit,
                header,
                header_line,
                caption_line,
                raw_text,
                limit_line,
            )
            return f"[V{key}]" + (raw_text or match[0])

        for i, line in enumerate(lines, 1):
            if line.startswith("|") and line.endswith("|"):
                cells = re.split(r"(?<!\\)\|", line[1:-1])
                if i == 1 or not lines[i - 2].startswith("|"):
                    caption_line = i - 1
                    limit = inactive_limit(lines, i - 1)
                divider = markdown_divider(line)
                explicit_header = COMPOUND_HEADER.fullmatch(cells[0].strip()) and any(
                    ASSAY_HEADER.search(cell) for cell in cells[1:]
                )
                if not divider and (
                    explicit_header or (i < len(lines) and markdown_divider(lines[i]))
                ):
                    headers = cells
                    header_line = i
                elif not divider:
                    for j, cell in enumerate(cells):
                        cell = cell.strip()
                        position = f"L{i}:C{j + 1}"
                        header = headers[j] if j < len(headers) else ""
                        if (
                            limit
                            and re.fullmatch(r"(?i)N\.?A\.?", cell)
                            and INHIBITION_HEADER.search(header)
                        ):
                            bound_line, bound = limit
                            cells[j] = mark(
                                bound,
                                i,
                                position,
                                bound["unit"],
                                header,
                                cell,
                                bound_line,
                            )
                            continue
                        if match := numeric_cell(cell):
                            cells[j] = (
                                mark(match, i, position, header=header)
                                + cell[match.end() :]
                            )
                annotated = "|" + "|".join(cells) + "|"
            else:
                headers = []
                header_line = caption_line = 0
                limit = None
                annotated = CONCENTRATION.sub(
                    lambda m: mark(m, i, f"L{i}:{m.start() + 1}", m["unit"]), line
                )
            output.append(f"L{i} {annotated}")
        return Document(lines, "\n".join(output), slots)
