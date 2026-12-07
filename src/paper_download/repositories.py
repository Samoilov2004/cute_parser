"""Public institutional catalogues, routed by the authors' OpenAlex institution IDs."""

import re
from dataclasses import dataclass
from urllib.parse import urlencode, urljoin, urlsplit

from bs4 import BeautifulSoup
from ..identifiers import normalize_doi
from .settings import SourceFailure


def title_key(text):
    return "".join(c for c in text.casefold() if c.isalnum())


@dataclass(frozen=True)
class Catalogue:
    url: str

    async def lookup(self, http, source, doi, title):
        for term in dict.fromkeys((doi, title)):
            if term:
                links = await self.search_term(http, source, doi, title, term)
                if links:
                    return list(dict.fromkeys(links))
        return []

    async def search_term(self, http, source, doi, title, term):
        raise NotImplementedError


@dataclass(frozen=True)
class HtmlCatalogue(Catalogue):
    field: str
    item_path: str

    def params(self, doi, term):
        return {self.field: term}

    def matches_item(self, anchor, doi, title):
        return bool(title) and title_key(anchor.get_text(" ", strip=True)) == title_key(
            title
        )

    async def search_term(self, http, source, doi, title, term):
        url = self.url + "?" + urlencode(self.params(doi, term))
        soup = BeautifulSoup(await http.read(source, url, raw=True), "html.parser")
        if soup.title and re.search(
            r"just a moment|access denied|human verification",
            soup.title.get_text(),
            re.I,
        ):
            raise SourceFailure("access_challenge")
        links = []
        for anchor in soup.select("a[href]"):
            href = urljoin(self.url, anchor["href"])
            parts = urlsplit(href)
            if parts.hostname == urlsplit(self.url).hostname and re.search(
                self.item_path, parts.path
            ):
                if self.matches_item(anchor, doi, title):
                    links.append(href)
        return links


class SciAct(HtmlCatalogue):
    def params(self, doi, term):
        field = "doi" if term == doi else "name"
        return {
            f"g[ds][f][{field}][v]": term,
            f"g[ds][f][{field}][o]": "OPERATOR_EQUALS",
        }

    def matches_item(self, anchor, doi, title):
        if super().matches_item(anchor, doi, title):
            return True
        row = anchor.find_parent("tr")
        return row and any(
            link.get_text(strip=True).lower() == doi
            or link["href"].lower() == "https://doi.org/" + doi
            for link in row.select("a[href]")
        )


class DSpace(Catalogue):
    async def search_term(self, http, source, doi, title, term):
        params = {"query": term, "dsoType": "item", "size": 20}
        result = await http.read(source, self.url + "?" + urlencode(params))
        items = (
            result["_embedded"]["searchResult"].get("_embedded", {}).get("objects", [])
        )
        links = []
        for item in items:
            record = item.get("_embedded", {}).get("indexableObject", {})
            ids = set()
            for key, values in record.get("metadata", {}).items():
                if key.startswith("dc.identifier"):
                    for value in values:
                        try:
                            ids.add(normalize_doi(value["value"]))
                        except ValueError:
                            pass
            exact_title = title and title_key(record.get("name", "")) == title_key(
                title
            )
            if doi in ids or (not ids and exact_title):
                handle = record.get("handle", "")
                if re.fullmatch(r"[\w.-]+/[\w.-]+", handle):
                    links.append("https://hdl.handle.net/" + handle)
        return links


# Extend by institution, independently of any publication or validation dataset.
CATALOGUES = {
    "I4210096179": SciAct(
        "https://sciact.nioch.nsc.ru/public/articles",
        "",
        r"^/public/article/\d+/?$",
    ),
    "I188973947": HtmlCatalogue(
        "https://pure.nsu.ru/portal/ru/searchall.html",
        "searchall",
        r"/publications/[^/]+\([\da-f-]+\)",
    ),
    "I203172682": HtmlCatalogue(
        "https://experts.nau.edu/en/searchAll/", "search", r"^/en/publications/[^/]+/?$"
    ),
    "I32389192": HtmlCatalogue(
        "https://digitalcommons.library.uab.edu/do/search/", "q", r"^/[^/]+/\d+/?$"
    ),
    "I1289490764": HtmlCatalogue(
        "https://stacks.cdc.gov/gsearch", "terms", r"^/view/cdc/\d+"
    ),
    "I17301866": DSpace("https://ir-api.ua.edu/api/discover/search/objects"),
}
