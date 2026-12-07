"""Validation and extraction run outside the networking worker, with bounded resources."""

from dataclasses import dataclass
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET
import sys
from urllib.parse import urljoin, urlsplit

from bs4 import BeautifulSoup
from defusedxml import ElementTree as XML
import pymupdf
from ..identifiers import normalize_doi

from .document_text import narrative, plain, table_grid, title_agreement
from .pdf_tables import compound_headings, structured_page


class Invalid(ValueError):
    pass


@dataclass
class Inspection:
    fmt: str
    title: str
    links: list | None = None
    delay: int = 0


def identity(doi, ids, title, expected):
    valid = set()
    for raw in ids:
        try:
            valid.add(normalize_doi(raw))
        except ValueError:
            pass
    if doi in valid:
        return
    if valid or not expected or not title or title_agreement(expected, title) < 0.90:
        raise Invalid("document_identity_unconfirmed")


def jats(path, doi, expected):
    root = XML.parse(path).getroot()
    for node in root.iter():
        node.tag = node.tag.split("}")[-1]
    articles = [root] if root.tag == "article" else root.findall(".//article")
    for article in articles:
        meta = article.find("front/article-meta")
        body = article.find("body")
        if meta is None or body is None or not plain(body):
            continue
        title = plain(meta.find("title-group/article-title"))
        try:
            identity(
                doi,
                [plain(n) for n in meta.findall("article-id[@pub-id-type='doi']")],
                title,
                expected,
            )
        except Invalid:
            continue
        return article, title
    raise Invalid("no_matching_article_body")


def elsevier_refresh(path, url):
    """Recognize the static navigation provided by Linking Hub, including relative URLs."""
    if (
        urlsplit(url).hostname != "linkinghub.elsevier.com"
        or path.stat().st_size > 65536
    ):
        return None
    soup = BeautifulSoup(path.read_bytes(), "html.parser")
    for tag in soup.find_all(
        "meta", attrs={"http-equiv": re.compile("^refresh$", re.I)}
    ):
        match = re.fullmatch(
            r"\s*(\d{1,2})\s*;\s*url\s*=\s*(.+?)\s*", str(tag.get("content", "")), re.I
        )
        if not match or int(match[1]) > 10:
            continue
        target = urljoin(url, match[2].strip("\"'"))
        parts = urlsplit(target)
        if (
            parts.scheme == "https"
            and parts.hostname
            in {"linkinghub.elsevier.com", "www.sciencedirect.com", "sciencedirect.com"}
            and parts.username is None
            and parts.password is None
            and parts.port in (None, 443)
        ):
            return Inspection("redirect", "", [target], int(match[1]))
    return None


def pmc_has_article_prose(article):
    main = article.select_one(".main-article-body")
    if main is None:
        return False
    # PMC includes declarations, references and abstracts inside this container.
    for block in main.select(
        ".abstract, .ref-list, .ack, .fn-group, .supplementary-material, .front-matter, .back-matter, [role=doc-bibliography], aside, footer, figcaption, figure, table, .tw"
    ):
        block.decompose()
    for section in main.find_all("section"):
        heading = section.find(["h2", "h3", "h4"], recursive=False)
        if heading and re.fullmatch(
            r"abstract|summary|references|bibliography|acknowledg[e]?ments|footnotes|funding|conflicts? of interest",
            heading.get_text(" ", strip=True),
            re.I,
        ):
            section.decompose()
    lengths = [len(p.get_text(" ", strip=True)) for p in main.find_all("p")]
    return sum(n >= 80 for n in lengths) >= 2 and sum(lengths) >= 400


def html_document(path, doi, title, url, *, extraction=False):
    soup = BeautifulSoup(path.read_bytes(), "html.parser")
    for tag in soup(["script", "style", "nav", "footer", "form", "iframe", "noscript"]):
        tag.decompose()

    def meta(name):
        return [
            str(n.get("content", ""))
            for n in soup.find_all(
                "meta", attrs={"name": re.compile("^" + re.escape(name) + "$", re.I)}
            )
        ]

    heading = next(iter(meta("citation_title")), "") or (
        soup.h1.get_text(" ", strip=True) if soup.h1 else ""
    )
    window_title = soup.title.get_text(" ", strip=True) if soup.title else ""
    if not meta("citation_title") and re.search(
        r"checking your browser|just a moment|captcha|human verification|access denied",
        window_title,
        re.I,
    ):
        raise Invalid("access_challenge")
    identity(doi, meta("citation_doi") + meta("dc.identifier"), heading, title)
    links = [urljoin(url, link) for link in meta("citation_pdf_url") if link]
    for tag in soup.select(
        'link[rel~=alternate][type="application/pdf"][href], a.document-link[href], a[href*="/bitstreams/"][href$="/download"]'
    ):
        label = (
            tag.get_text(" ", strip=True)
            + " "
            + str(tag.get("title", ""))
            + " "
            + tag["href"]
        )
        if not re.search(r"supplement|supporting|appendix|dataset", label, re.I):
            links.append(urljoin(url, tag["href"]))
    links = list(dict.fromkeys(links))
    body = soup.select_one(
        "[itemprop=articleBody], .article-body, .article__body, .fulltext-view, #body, article"
    )
    if body and extraction:
        for value in reversed(
            meta("citation_author") + meta("citation_author_institution")
        ):
            item = soup.new_tag("p")
            item.string = value
            body.insert(0, item)
        return heading, body, links
    if body:
        for tag in body.select(
            ".abstract, #abstract, [role=doc-abstract], .references, #references"
        ):
            tag.decompose()
        if (
            urlsplit(url).hostname == "pmc.ncbi.nlm.nih.gov"
            and re.fullmatch(r"/articles/PMC[0-9]+/?", urlsplit(url).path)
            and doi in [value.strip().casefold() for value in meta("citation_doi")]
            and pmc_has_article_prose(body)
        ):
            return heading, body, links
        headings = body.find_all(["h2", "h3", "h4"])
        # An abstract and a reference list do not constitute a full text.
        if (
            len(body.find_all("p")) >= 2
            and len(body.get_text(" ", strip=True)) >= 250
            and any(
                re.search(
                    r"introduction|background|methods|results|discussion|conclusion|case (report|presentation)",
                    h.get_text(" ", strip=True),
                    re.I,
                )
                and h.find_next_sibling()
                for h in headings
            )
        ):
            return heading, body, links
    if links:
        return heading, None, links
    raise Invalid("landing_or_abstract_only")


def pdf_info(path, doi, title):
    with path.open("rb") as f:
        f.seek(max(0, path.stat().st_size - 2048))
        if b"%%EOF" not in f.read():
            raise Invalid("truncated_pdf")
    with pymupdf.open(path) as doc:
        if (
            doc.needs_pass
            or doc.is_repaired
            or not doc.is_pdf
            or not 1 <= len(doc) <= 3000
        ):
            raise Invalid("unreadable_pdf")
        first = doc[0].get_text()[:10000]
        front = re.split(r"(?im)^\s*(?:references|bibliography)\s*$", first)[0]
        ids = [
            m.rstrip(".,;")
            for m in re.findall(r"10\.\d{4,9}/[^\s<>\"\\]+", front, re.I)
        ]
        heading = (doc.metadata or {}).get("title") or ""
        if not ids and title:
            # Printed titles on the first page are frequently split across lines.
            lines = [s.strip() for s in front.splitlines() if s.strip()][:40]
            if any(
                title_agreement(title, " ".join(lines[i : i + n])) >= 0.95
                for i in range(len(lines))
                for n in (1, 2, 3, 4)
            ):
                heading = title
        identity(doi, ids, heading, title)
        if len(doc) == 1 and (
            len(front.strip()) < 150
            or re.search(r"(?i)abstract only|access denied", front)
        ):
            raise Invalid("full_text_unconfirmed")
        return heading or title or doi


def inspect(path, doi, title, fmt, mime, url):
    with path.open("rb") as f:
        start = f.read(4096).lstrip(b"\xef\xbb\xbf \r\n\t")
    if not start:
        raise Invalid("empty_file")
    if start.startswith(b"%PDF-"):
        if mime not in (
            "application/pdf",
            "application/octet-stream",
            "binary/octet-stream",
        ):
            raise Invalid("pdf_content_type")
        return Inspection("pdf", pdf_info(path, doi, title))
    if mime in ("text/html", "application/xhtml+xml") and start.startswith(b"<"):
        redirect = elsevier_refresh(path, url)
        if redirect:
            return redirect
    if fmt == "pdf":
        raise Invalid("not_pdf")
    if not start.startswith(b"<"):
        raise Invalid("unknown_file_signature")
    if mime in ("text/html", "application/xhtml+xml") or re.match(
        rb"(?is)(<!doctype\s+html|<html\b)", start
    ):
        if mime not in (
            "text/html",
            "application/xhtml+xml",
            "application/octet-stream",
        ):
            raise Invalid("html_content_type")
        heading, body, links = html_document(path, doi, title, url)
        return Inspection("html" if body else "landing", heading, links)
    if mime not in (
        "application/xml",
        "text/xml",
        "application/octet-stream",
        "application/jats+xml",
    ) and not mime.endswith("+xml"):
        raise Invalid("xml_content_type")
    _, heading = jats(path, doi, title)
    return Inspection("xml", heading)


def table_markdown(headers, rows):
    all_rows = headers + rows
    if not all_rows:
        return ""
    width = max(map(len, all_rows))
    if not width:
        return ""

    def line(cells):
        escaped = [str(s).replace("|", r"\|").replace("\n", " ") for s in cells]
        return "| " + " | ".join(escaped + [""] * (width - len(cells))) + " |"

    header = [
        " / ".join(dict.fromkeys(r[i] for r in headers if i < len(r) and r[i]))
        for i in range(width)
    ]
    return "\n".join([line(header), line(["---"] * width), *(line(r) for r in rows)])


def html_markdown(body):
    for table in body.find_all("table"):
        grid = ET.Element("table")
        headers = 0
        for tr in table.find_all("tr"):
            row = ET.SubElement(grid, "tr")
            cells = tr.find_all(["th", "td"], recursive=False)
            if cells and all(c.name == "th" for c in cells):
                headers += 1
            for c in cells:
                n = ET.SubElement(
                    row,
                    c.name,
                    {k: str(c[k]) for k in ("rowspan", "colspan") if c.has_attr(k)},
                )
                n.text = c.get_text(" ", strip=True)
        rows = table_grid(grid)
        formatted = table_markdown(rows[:headers], rows[headers:])
        caption = table.find("caption")
        block = BeautifulSoup("<pre></pre>", "html.parser").pre
        block.string = (
            (caption.get_text(" ", strip=True) + "\n") if caption else ""
        ) + formatted
        table.replace_with(block)
    return [
        ("## " if n.name in ("h2", "h3", "h4") else "") + n.get_text(" ", strip=True)
        for n in body.select("h2,h3,h4,p,pre,figcaption")
        if not n.find_parent(["p", "figcaption"])
    ]


def markdown(path, doi, title, fmt, output, pdf_path=None):
    if fmt == "xml":
        article, title = jats(path, doi, title)
        meta = article.find("front/article-meta")
        lines = ["# " + title]
        for tag in ("contrib", "aff", "abstract"):
            lines.extend(plain(n) for n in meta.iter(tag))

        def append_table(n):
            lines.append(plain(n.find("caption")))
            for table in n.findall(".//table"):
                headers = table_grid(table.find("thead"))
                rows = [
                    r for group in table.findall("tbody") for r in table_grid(group)
                ] or table_grid(table)
                lines.append(table_markdown(headers, rows))
            lines.append(plain(n.find("table-wrap-foot")))

        def walk(node):
            for n in node:
                if n.tag == "title":
                    lines.append("## " + plain(n))
                elif n.tag == "p":
                    lines.append(narrative(n))
                    if (
                        n.find(".//table-wrap") is not None
                        or n.find(".//fig") is not None
                    ):
                        walk(n)
                elif n.tag == "table-wrap":
                    append_table(n)
                elif n.tag == "fig":
                    lines.append(plain(n.find("caption")))
                elif n.tag in ("disp-formula", "inline-formula"):
                    lines.append(plain(n))
                else:
                    walk(n)

        walk(article.find("body"))
        # JATS allows detached tables and captions after the article body.
        for group in article.findall("floats-group"):
            walk(group)
        for table_wrap in article.findall("back//table-wrap"):
            append_table(table_wrap)
        lines.extend(plain(r) for r in article.findall(".//back//ref-list/ref"))
    elif fmt == "tei":
        root = XML.parse(path).getroot()
        for n in root.iter():
            n.tag = n.tag.split("}")[-1]
        if root.tag != "TEI" or root.find(".//text/body") is None:
            raise Invalid("invalid_grobid_tei")
        lines = ["# " + title]
        tables = []
        headings = []
        if pdf_path:
            with pymupdf.open(pdf_path) as doc:
                for page in doc:
                    tables.extend(structured_page(page, table_markdown, tables_only=True))
                    headings.extend(compound_headings(page))
        for n in root.iter():
            if n.tag in (
                "author",
                "affiliation",
                "abstract",
                "head",
                "p",
                "formula",
                "figDesc",
                "row",
                "biblStruct",
            ):
                text = plain(n)
                if text:
                    lines.append(("## " if n.tag == "head" else "") + text)
        lines.extend(tables)
        lines.extend(headings)
    elif fmt == "html":
        title, body, _ = html_document(path, doi, title, "", extraction=True)
        if not body:
            raise Invalid("missing_article_body")
        lines = ["# " + title] + html_markdown(body)
    else:
        with pymupdf.open(path) as doc:
            lines = [block for page in doc for block in structured_page(page, table_markdown)]
            if sum(len(s.strip()) for s in lines) < 100:
                raise Invalid("ocr_required")
            lines.extend(heading for page in doc for heading in compound_headings(page))
    output.write_text("\n\n".join(filter(None, lines)) + "\n")


def main():
    import resource

    # Limit CPU and expansion of hostile compressed streams, independent of job cancellation.
    resource.setrlimit(resource.RLIMIT_CPU, (12, 13))
    resource.setrlimit(resource.RLIMIT_FSIZE, (64 * 1024**2, 64 * 1024**2))
    if sys.platform == "linux":
        resource.setrlimit(resource.RLIMIT_AS, (1024**3, 1024**3))
    req = json.load(sys.stdin)
    req["path"] = Path(req["path"])
    try:
        if req.pop("operation") == "validate":
            from dataclasses import asdict

            result = asdict(inspect(**req))
        else:
            req["output"] = Path(req["output"])
            markdown(**req)
            result = {"ok": True}
    except Exception as exc:
        result = {"error": str(exc) if isinstance(exc, Invalid) else type(exc).__name__}
    print(json.dumps(result))


if __name__ == "__main__":
    main()
