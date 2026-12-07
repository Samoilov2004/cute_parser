"""One adapter per source. Only adapters know the provider's metadata schema."""

from abc import ABC, abstractmethod
import asyncio
import os
import re
from urllib.parse import quote, urlencode, urlsplit
from ..identifiers import normalize_doi
from .settings import Candidate, Metadata, SourceFailure


def matches(raw, doi):
    try:
        return normalize_doi(raw or "") == doi
    except ValueError:
        return False


class Adapter(ABC):
    name: str
    priority = 10

    @abstractmethod
    async def search(self, doi, http):
        """Return a verified matching metadata record, or an empty dict."""

    @abstractmethod
    def get_metadata(self, doi, record) -> Metadata: ...

    @abstractmethod
    def get_fulltext(self, record) -> list[Candidate]: ...

    async def download(self, candidate, http, path):
        return await http.read(self.name, candidate.url, path=path)


class EuropePMC(Adapter):
    name, priority = "europepmc", 0
    base = "https://www.ebi.ac.uk/europepmc/webservices/rest"

    async def search(self, doi, http):
        url = (
            self.base
            + "/search?"
            + urlencode(
                {
                    "query": 'DOI:"' + doi + '"',
                    "format": "json",
                    "resultType": "core",
                    "pageSize": 10,
                }
            )
        )
        result = await http.read(self.name, url)
        return next(
            (
                r
                for r in result.get("resultList", {}).get("result", [])
                if matches(r.get("doi"), doi)
            ),
            {},
        )

    def get_metadata(self, doi, r):
        return Metadata(doi, r.get("title", ""), r.get("pmcid", ""))

    def get_fulltext(self, r):
        out = []
        pid = r.get("pmcid", "")
        if re.fullmatch(r"PMC\d+", pid):
            out.append(
                Candidate(
                    f"{self.base}/{pid}/fullTextXML",
                    "xml",
                    license=r.get("license", ""),
                )
            )
        for link in r.get("fullTextUrlList", {}).get("fullTextUrl", []):
            fmt = link.get("documentStyle", "").lower()
            if (
                fmt in ("pdf", "html")
                and link.get("availabilityCode") in ("OA", "F")
                and link.get("url")
            ):
                out.append(Candidate(link["url"], fmt, license=r.get("license", "")))
        return out


class OpenAlex(Adapter):
    name, priority = "openalex", 1

    async def search(self, doi, http):
        params = {"select": "doi,display_name,locations"}
        if key := os.getenv("OPENALEX_API_KEY"):
            params["api_key"] = key
        r = await http.read(
            self.name,
            "https://api.openalex.org/works/https://doi.org/"
            + quote(doi, safe="/")
            + "?"
            + urlencode(params),
        )
        return r if matches(r.get("doi"), doi) else {}

    def get_metadata(self, doi, r):
        return Metadata(doi, r.get("display_name", ""))

    def get_fulltext(self, r):
        return location_candidates(
            r.get("locations", []), "landing_page_url", "pdf_url", require_oa=True
        )


def location_candidates(locations, landing, pdf, require_oa=False):
    out = []
    for loc in locations or []:
        if require_oa and not loc.get("is_oa"):
            continue
        for key, fmt in [(landing, "html"), (pdf, "pdf")]:
            if loc.get(key):
                out.append(
                    Candidate(
                        loc[key],
                        fmt,
                        loc.get("version") or "unknown",
                        loc.get("license") or "",
                    )
                )
    return out


class Unpaywall(Adapter):
    name, priority = "unpaywall", 1

    async def search(self, doi, http):
        email = os.getenv("UNPAYWALL_EMAIL")
        if not email:
            raise SourceFailure("not_configured: UNPAYWALL_EMAIL")
        r = await http.read(
            self.name,
            "https://api.unpaywall.org/v2/"
            + quote(doi, safe="/")
            + "?"
            + urlencode({"email": email}),
        )
        return r if matches(r.get("doi"), doi) else {}

    def get_metadata(self, doi, r):
        return Metadata(doi, r.get("title", ""))

    def get_fulltext(self, r):
        return location_candidates(
            r.get("oa_locations", []), "url_for_landing_page", "url_for_pdf"
        )


class Crossref(Adapter):
    name, priority = "crossref", 2

    async def search(self, doi, http):
        r = (
            await http.read(
                self.name, "https://api.crossref.org/works/" + quote(doi, safe="")
            )
        ).get("message", {})
        return r if matches(r.get("DOI"), doi) else {}

    def get_metadata(self, doi, r):
        return Metadata(doi, next(iter(r.get("title", [])), ""))

    def get_fulltext(self, r):
        out = []
        from urllib.parse import urlsplit

        authorized = {
            s.strip().lower()
            for s in os.getenv("PAPER_TDM_HOSTS", "").split(",")
            if s.strip()
        }
        types = {
            "application/pdf": "pdf",
            "application/xml": "xml",
            "text/xml": "xml",
            "text/html": "html",
        }
        for link in r.get("link", []):
            url = link.get("URL", "")
            fmt = types.get(link.get("content-type", ""))
            if fmt and urlsplit(url).hostname in authorized:
                out.append(Candidate(url, fmt, "publishedVersion"))
        return out


class Publisher(Adapter):
    """The DOI resolver is an independent route even when all metadata APIs fail."""

    name, priority = "publisher", 3

    async def search(self, doi, http):
        return {"doi": doi}

    def get_metadata(self, doi, r):
        return Metadata(doi)

    def get_fulltext(self, r):
        return (
            [
                Candidate(
                    "https://doi.org/" + quote(r["doi"], safe="/"),
                    "html",
                    "publishedVersion",
                )
            ]
            if r
            else []
        )


class CORE(Adapter):
    name, priority = "core", 3

    async def search(self, doi, http):
        key = os.getenv("CORE_API_KEY")
        if not key:
            raise SourceFailure("not_configured: CORE_API_KEY")
        query = urlencode({"q": 'doi:"' + doi + '"', "limit": 10})
        r = await http.read(
            self.name,
            "https://api.core.ac.uk/v3/search/works/?" + query,
            headers={"Authorization": "Bearer " + key},
        )
        return next((x for x in r.get("results", []) if matches(x.get("doi"), doi)), {})

    def get_metadata(self, doi, r):
        return Metadata(doi, r.get("title", ""))

    def get_fulltext(self, r):
        return [Candidate(r["downloadUrl"], "pdf")] if r.get("downloadUrl") else []


class Repositories(Adapter):
    """DataCite deposits can declare direct content URLs; OA adapters also return repository copies."""

    name, priority = "repositories", 2

    async def search(self, doi, http):
        r = (
            (
                await http.read(
                    self.name, "https://api.datacite.org/dois/" + quote(doi, safe="/")
                )
            )
            .get("data", {})
            .get("attributes", {})
        )
        return r if matches(r.get("doi"), doi) else {}

    def get_metadata(self, doi, r):
        return Metadata(
            doi, next((i["title"] for i in r.get("titles", []) if i.get("title")), "")
        )

    def get_fulltext(self, r):
        from urllib.parse import urlsplit

        locs = r.get("contentUrl") or []
        if isinstance(locs, str):
            locs = [locs]
        out = []
        for url in locs:
            if isinstance(url, str):
                suffix = urlsplit(url).path.lower()
                out.append(
                    Candidate(
                        url,
                        "pdf"
                        if suffix.endswith(".pdf")
                        else "xml"
                        if suffix.endswith(".xml")
                        else "html",
                    )
                )
        return out


class PMC(Adapter):
    name, priority = "pmc", 0
    base = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

    async def search(self, doi, http):
        r = await http.read(
            self.name,
            self.base
            + "/esearch.fcgi?"
            + urlencode(
                {
                    "db": "pmc",
                    "term": '"' + doi + '"[DOI]',
                    "retmode": "json",
                    "retmax": 5,
                }
            ),
        )
        return {
            "ids": [
                s
                for s in r.get("esearchresult", {}).get("idlist", [])
                if re.fullmatch(r"[0-9]+", s)
            ]
        }

    def get_metadata(self, doi, r):
        return Metadata(doi, pmcid=next(("PMC" + s for s in r.get("ids", [])), ""))

    def get_fulltext(self, r):
        out = []

        for num in r.get("ids", []):
            params = {
                "verb": "GetRecord",
                "identifier": "oai:pubmedcentral.nih.gov:" + num,
                "metadataPrefix": "pmc",
            }
            out.extend(
                [
                    Candidate(
                        self.base
                        + "/efetch.fcgi?"
                        + urlencode({"db": "pmc", "id": num, "retmode": "xml"}),
                        "xml",
                    ),
                    Candidate(
                        "https://pmc.ncbi.nlm.nih.gov/api/oai/v1/mh/?"
                        + urlencode(params),
                        "xml",
                    ),
                    Candidate(
                        f"https://pmc.ncbi.nlm.nih.gov/articles/PMC{num}/", "html"
                    ),
                ]
            )
        return out


class OpenAIRE(Adapter):
    name, priority = "openaire", 1
    endpoint = "https://api.openaire.eu/graph/v4/research-products"

    async def search(self, doi, http):
        url = (
            self.endpoint
            + "?"
            + urlencode({"filter": "ids.doi:" + doi, "pageSize": 100})
        )
        result = await http.read(self.name, url)
        records = [
            r
            for r in result["results"]
            if any(
                p.get("scheme") == "doi" and matches(p.get("value"), doi)
                for p in r.get("pids", [])
            )
        ]
        instances = [i for r in records for i in r.get("instances", [])]
        return {
            "title": next((r["mainTitle"] for r in records if r.get("mainTitle")), ""),
            "instances": instances,
            "discovery_notes": [
                f"matching records={len(records)}, instances={len(instances)}"
            ],
        }

    def get_metadata(self, doi, r):
        return Metadata(doi, r["title"])

    def get_fulltext(self, r):
        choices = {}
        for instance in r["instances"]:
            access = (instance.get("accessRight") or {}).get("label", "")
            for url in instance.get("urls") or []:
                if not isinstance(url, str):
                    continue
                parts = urlsplit(url)
                if parts.scheme not in ("http", "https") or not parts.hostname:
                    continue
                if parts.hostname in {
                    "doi.org",
                    "dx.doi.org",
                    "pubmed.ncbi.nlm.nih.gov",
                } or (
                    parts.hostname in {"europepmc.org", "www.ncbi.nlm.nih.gov"}
                    and re.match(
                        r"/(?:abstract/MED|article/MED|pubmed)/", parts.path, re.I
                    )
                ):
                    continue
                url = parts._replace(scheme="https", fragment="").geturl()
                fmt = "pdf" if parts.path.lower().endswith(".pdf") else "html"
                if (
                    access.upper() in {"CLOSED", "RESTRICTED", "EMBARGO"}
                    and fmt == "pdf"
                ):
                    continue
                choices[url] = Candidate(
                    url, fmt, license=instance.get("license") or ""
                )
        return list(choices.values())


class AuthorRepositories(Adapter):
    name, priority = "author_repositories", 2

    async def search(self, doi, http):
        from .repositories import CATALOGUES

        params = {"select": "doi,display_name,authorships,locations"}
        if key := os.getenv("OPENALEX_API_KEY"):
            params["api_key"] = key
        work = await http.read(
            self.name,
            "https://api.openalex.org/works/https://doi.org/"
            + quote(doi, safe="/")
            + "?"
            + urlencode(params),
        )
        if not matches(work.get("doi"), doi):
            return {}
        ids = {
            i["id"].rsplit("/", 1)[-1]
            for a in work.get("authorships", [])
            for i in a.get("institutions", [])
            if i.get("id")
        }
        title = work.get("display_name") or ""
        locations = []
        for loc in work.get("locations", []):
            owner = loc.get("source") or {}
            if (
                owner.get("type") == "repository"
                and (owner.get("host_organization") or "").rsplit("/", 1)[-1] in ids
            ):
                locations.append(loc)
        catalogues = [CATALOGUES[i] for i in sorted(ids & CATALOGUES.keys())]
        notes = [
            f"institutions={len(ids)}, native catalogues={len(catalogues)}, indexed repository locations={len(locations)}"
        ]
        incomplete = False
        for cat, outcome in zip(
            catalogues,
            await asyncio.gather(
                *(cat.lookup(http, self.name, doi, title) for cat in catalogues),
                return_exceptions=True,
            ),
        ):
            host = urlsplit(cat.url).hostname
            if isinstance(outcome, Exception):
                detail = (
                    str(outcome)
                    if isinstance(outcome, SourceFailure)
                    else type(outcome).__name__
                )
                notes.append(f"{host}: {detail}")
                incomplete = True
                continue
            notes.append(f"{host}: matched items={len(outcome)}")
            locations.extend({"landing_page_url": link} for link in outcome)
        return {
            "title": title,
            "locations": locations,
            "discovery_notes": notes,
            "partial": incomplete,
        }

    def get_metadata(self, doi, r):
        return Metadata(doi, r.get("title", ""))

    def get_fulltext(self, r):
        return list(
            dict.fromkeys(
                location_candidates(
                    r.get("locations", []), "landing_page_url", "pdf_url"
                )
            )
        )


BUILTINS = (
    EuropePMC,
    PMC,
    OpenAlex,
    OpenAIRE,
    AuthorRepositories,
    Unpaywall,
    Crossref,
    Publisher,
    Repositories,
    CORE,
)
