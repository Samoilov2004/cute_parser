"""Text, titles and table cells from article documents."""

import html
import itertools
import unicodedata
import re


def cell_text(element):
    def content(node):
        yield node.text or ""
        for child in node:
            if child.tag in {"break", "br"}:
                yield " "
            elif child.tag == "xref" and child.get("ref-type") in {"fn", "bibr"}:
                yield " "
            elif child.tag == "inline-graphic" and re.fullmatch(
                r"\s*\d{1,4}[a-z]{0,2}\s*", child.tail or "", re.I
            ):
                yield " "
            elif child.tag == "sup" and re.fullmatch(
                r"[a-z]", (child.text or "").strip()
            ):
                yield " "
            else:
                yield from content(child)
            yield child.tail or ""

    return " ".join("".join(content(element)).split())


def table_grid(section, read_cell=cell_text):
    occupied = {}
    result = []
    if section is None:
        return result
    for i, tr in enumerate(section.findall("tr")):
        j = 0
        for cell in tr:
            if cell.tag not in ("th", "td"):
                continue
            while (i, j) in occupied:
                j += 1
            value = read_cell(cell)
            nr = int(cell.get("rowspan", "1"))
            nc = int(cell.get("colspan", "1"))
            if not (1 <= nr <= 200 and 1 <= nc <= 200):
                raise ValueError("invalid cell span")
            for di, dj in itertools.product(range(nr), range(nc)):
                if (i + di, j + dj) in occupied:
                    raise ValueError("overlapping table coordinates")
                occupied[i + di, j + dj] = value
            j += nc
        width = max((c for r, c in occupied if r == i), default=-1) + 1
        result.append([occupied.get((i, c), "") for c in range(width)])
    return result


def title_tokens(title):
    clean = re.sub("<[^>]+>", " ", html.unescape(title or ""))
    return set(re.findall(r"[^\W_]+", unicodedata.normalize("NFKC", clean).casefold()))


def title_agreement(a, b):
    left, right = title_tokens(a), title_tokens(b)
    return 2 * len(left & right) / (len(left) + len(right)) if left and right else 0


def plain(node):
    if node is None:
        return ""
    return " ".join("".join(node.itertext()).split())


def narrative(node):
    """Paragraph prose without captions and tables embedded in JATS paragraphs."""

    def parts(element):
        yield element.text or ""
        for child in element:
            if child.tag not in {"table-wrap", "fig", "supplementary-material"}:
                yield from parts(child)
            yield child.tail or ""

    return " ".join("".join(parts(node)).split())
