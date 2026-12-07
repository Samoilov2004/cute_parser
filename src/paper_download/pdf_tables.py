"""Recover table cells from born-digital PDFs using their page geometry."""

import re

import pymupdf

CAPTION = re.compile(r"^Table\s+[A-Z]?\d+[A-Z]?\b", re.I)
ENDPOINT = re.compile(r"\b(?:IC|CC|EC|TC)\s*50", re.I)
COMPOUND = re.compile(r"^(?:compd\.?|compound(?:s| no\.?)?|entry|no\.?|id)$", re.I)
R_GROUP = re.compile(r"^R(?:\d+[a-z]?|['′]+)?$", re.I)
NUMERIC_GLYPHS = re.compile(r"[0-9.<>＜＞≤≥=+±−–eE\-]+")
NUMBERED_HEADING = re.compile(r"^\d+(?:\.\d+){1,5}\.\s+")
NUMBERED_COMPOUND = re.compile(r"\(\s*(\d{1,4})\s*([a-z]{0,2})\s*\)\.?$", re.I)
FOOTNOTE = re.compile(r"^(?:[a-z]\s+|[*†‡]+\s*|Notes?\s*:)")


def tidy(text):
    return " ".join((text or "").split())


def glyphs(page):
    flags = pymupdf.TEXTFLAGS_RAWDICT & ~pymupdf.TEXT_PRESERVE_IMAGES
    for block in page.get_text("rawdict", flags=flags)["blocks"]:
        for line in block.get("lines", ()):
            for span in line["spans"]:
                for char in span["chars"]:
                    left, top, right, bottom = char["bbox"]
                    if not char["c"].isspace():
                        yield (left + right) / 2, (top + bottom) / 2, char["c"]


def table_cells(table, characters):
    rows = table.extract()
    for row, geometry in zip(rows, table.rows, strict=True):
        for index, box in enumerate(geometry.cells):
            raw = row[index]
            if box is None or not NUMERIC_GLYPHS.fullmatch(re.sub(r"\s+", "", raw or "")):
                continue
            left, top, right, bottom = box
            hits = [(x, y, char) for x, y, char in characters
                    if left <= x < right and top <= y < bottom]
            if hits and max(y for _, y, _ in hits) - min(y for _, y, _ in hits) <= 3:
                row[index] = "".join(char for _, _, char in sorted(hits))
    return rows


def headers_and_rows(rows):
    if not rows or len(rows) < 2:
        return [], []
    rows = [[tidy(cell) for cell in row] for row in rows]
    if not COMPOUND.fullmatch(rows[0][0].replace("Compd .", "Compd.")):
        return [], []
    depth = next((i + 1 for i, row in enumerate(rows[:4])
                  if any(ENDPOINT.search(cell) or R_GROUP.fullmatch(cell) for cell in row[1:])), 0)
    if not depth or depth >= len(rows):
        return [], []
    headers = rows[:depth]
    for values in headers[:-1]:
        group = ""
        for j, value in enumerate(values):
            if value:
                group = re.sub(r"(?<=\w)(cells?)$", r" \1", value, flags=re.I)
                values[j] = group
            elif re.search(r"\bcells?$", group, re.I) and (
                ENDPOINT.search(headers[-1][j]) or re.match(r"^TI", headers[-1][j])
            ):
                values[j] = group
    headers[0][0] = headers[0][0].replace("Compd .", "Compd.")
    return headers, rows[depth:]


def compound_headings(page):
    flags = pymupdf.TEXTFLAGS_BLOCKS & ~pymupdf.TEXT_PRESERVE_IMAGES
    for block in page.get_text("blocks", flags=flags):
        text = block[4].strip()
        if not NUMBERED_HEADING.match(text):
            continue
        name = NUMBERED_HEADING.sub("", text)
        name = tidy(re.sub(r"[-‐‑]\s*\n\s*", "-", name))
        label = NUMBERED_COMPOUND.search(name)
        if label and re.search(r"\d[-,)]|\[[^]]+\]", name[:label.start()]):
            yield f"## {name[:label.start()].rstrip()} ({''.join(label.groups())})"


def structured_page(page, render_table, *, tables_only=False):
    blocks = [b for b in page.get_text("blocks", flags=pymupdf.TEXTFLAGS_BLOCKS
                                      & ~pymupdf.TEXT_PRESERVE_IMAGES) if b[6] == 0]
    try:
        tables = page.find_tables().tables
    except (RuntimeError, ValueError):
        return [] if tables_only else [page.get_text()]
    characters = list(glyphs(page)) if tables else []
    rendered = []
    consumed = set()
    for table in tables:
        left, top, right, bottom = table.bbox
        nearby = [i for i, b in enumerate(blocks) if b[0] < right and b[2] > left]
        candidates = [i for i in nearby if 0 <= top - blocks[i][3] <= 65
                      and CAPTION.match(tidy(blocks[i][4]))]
        if not candidates:
            continue
        caption_index = max(candidates, key=lambda i: blocks[i][3])
        try:
            headers, rows = headers_and_rows(table_cells(table, characters))
        except (RuntimeError, ValueError):
            continue
        if not rows:
            continue
        notes = [i for i in nearby if -1 <= blocks[i][1] - bottom <= 24
                 and FOOTNOTE.match(tidy(blocks[i][4]))]
        consumed.update(i for i in nearby if
                        (blocks[i][1] + blocks[i][3]) / 2 >= top
                        and (blocks[i][1] + blocks[i][3]) / 2 <= bottom)
        consumed.update([caption_index, *notes])
        caption = tidy(blocks[caption_index][4])
        rendered.append((caption_index, "\n\n".join(filter(None, [
            f"{caption} [PDF page {page.number + 1}]",
            render_table(headers, rows),
            *(tidy(blocks[i][4]) for i in notes),
        ]))))
    if tables_only:
        return [text for _, text in sorted(rendered)]
    if not rendered:
        return [page.get_text()]
    rendered.extend((i, tidy(b[4])) for i, b in enumerate(blocks) if i not in consumed)
    return [text for _, text in sorted(rendered)]
