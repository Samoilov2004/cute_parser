"""Discover publication metadata for a virus through complementary indexes."""

from collections import defaultdict
import csv
from datetime import date
import html
import re
from xml.etree import ElementTree

from .models import Paper
from .identifiers import normalize_doi
from .network import EUTILS, EUROPE_PMC, SourceError, chunks


def paper_from_record(record):
    try:
        doi = normalize_doi(record.get("doi") or "")
    except ValueError:
        return None
    pmid = str(record.get("pmid") or "").strip()
    if not pmid.isascii() or not pmid.isdecimal() or int(pmid) == 0:
        pmid = ""
    pmcid = record.get("pmcid") or ""
    return Paper(doi, record.get("title") or "", 0 if pmcid else 4, pmid, pmcid)


class LiteratureSource:
    CROSSREF = "https://api.crossref.org/works"
    ENDPOINT_TERMS = (
        'IC50 OR "IC 50" OR "inhibitory concentration" OR '
        '"selectivity index" OR "antiviral activity" OR "antiviral activities"'
    )
    CITATION_SEEDS = 60

    def __init__(self, virus, network):
        self.virus = virus
        self.network = network
        self.names = list(
            dict.fromkeys(
                name.replace('"', "").strip()
                for name in [virus.name, *virus.names]
                if len(name.replace('"', "").strip()) >= 3
            )
        )

    def records(self, query):
        cursor = "*"
        seen = set()
        while cursor not in seen:
            seen.add(cursor)
            payload = self.network.json(
                EUROPE_PMC + "/search",
                {
                    "query": query,
                    "format": "json",
                    "resultType": "lite",
                    "pageSize": 500,
                    "cursorMark": cursor,
                },
            )
            records = payload["resultList"].get("result", [])
            yield from records
            following = payload.get("nextCursorMark")
            if len(records) < 500 or not following:
                return
            cursor = following
        raise SourceError("Europe PMC returned a repeated search cursor.")

    def broad_query(self):
        params = {"db": "taxonomy", "id": self.virus.tax_id, "retmode": "xml"}
        taxonomy = ElementTree.fromstring(
            self.network.get(EUTILS + "/efetch.fcgi", params).content
        )
        genus = next(
            (
                taxon.findtext("ScientificName", "")
                for taxon in taxonomy.findall(".//LineageEx/Taxon")
                if taxon.findtext("Rank") == "genus"
            ),
            "",
        )
        names = " OR ".join(f'"{name}"' for name in self.names)
        scope = f"TITLE_ABS:({names})"
        if genus.isalpha() and genus.casefold().endswith("virus"):
            # Genus expands recall when combined with an explicit antiviral term.
            scope += f" OR (TITLE_ABS:{genus[:-5]}vir* AND (antiviral OR inhibitor OR inhibition OR cytotoxicity))"
        return (
            f"({scope}) AND ({self.ENDPOINT_TERMS}) AND HAS_DOI:Y NOT PUB_TYPE:Review"
        )

    def mesh_ids(self, query, dates=None):
        bounded = query
        if dates:
            lo, hi = dates
            bounded += f' AND ("{lo:%Y/%m/%d}"[dp] : "{hi:%Y/%m/%d}"[dp])'
        data = self.network.json(
            EUTILS + "/esearch.fcgi",
            {
                "db": "pubmed",
                "term": bounded,
                "retmode": "json",
                "retmax": 9999,
            },
        )["esearchresult"]
        total = int(data["count"])
        ids = data["idlist"]
        if total == len(ids):
            return set(ids)
        if total < 9999:
            raise SourceError(
                "PubMed returned an incomplete PMID list for the MeSH query."
            )
        lo, hi = dates or (date(1700, 1, 1), date(date.today().year + 2, 12, 31))
        if lo >= hi:
            raise SourceError(f"PubMed returned more than 9,999 MeSH results for {lo}.")
        mid = date.fromordinal((lo.toordinal() + hi.toordinal()) // 2)
        return self.mesh_ids(query, (lo, mid)) | self.mesh_ids(
            query, (date.fromordinal(mid.toordinal() + 1), hi)
        )

    def pubmed_mesh(self):
        names = [name for name in self.names if " " in name] or self.names
        terms = " OR ".join(
            f'("{name}/drug effects"[MeSH Terms] OR '
            f'("{name}"[MeSH Terms] AND "Antiviral Agents"[MeSH Terms]))'
            for name in names
        )
        for batch in chunks(
            sorted(self.mesh_ids(f"({terms}) NOT Review[Publication Type]")), 80
        ):
            query = " OR ".join("EXT_ID:" + pmid for pmid in batch)
            yield from (
                rec
                for rec in self.records(f"SRC:MED AND ({query}) AND HAS_DOI:Y")
                if str(rec.get("pmid") or rec.get("id")) in batch
            )

    def sections(self):
        names = list(
            dict.fromkeys(
                [
                    *self.names,
                    *(
                        name[:-6]
                        for name in self.names
                        if len(name.split()) == 2
                        and name.casefold().endswith(" virus")
                        and len(name) >= 11
                    ),
                ]
            )
        )
        mentions = " OR ".join(
            f'{field}:"{name}"' for field in ("TABLE", "RESULTS") for name in names
        )
        endpoints = 'TABLE:"IC50" OR TABLE:"IC 50" OR TABLE:"inhibitory concentration"'
        return self.records(
            f"({mentions}) AND ({endpoints}) AND IN_PMC:Y AND HAS_DOI:Y NOT PUB_TYPE:Review"
        )

    def citation_records(self, pmids):
        linked = set()
        for relation in ("pubmed_pubmed_refs", "pubmed_pubmed_citedin"):
            for batch in chunks(pmids, 20):
                params = [
                    ("dbfrom", "pubmed"),
                    ("db", "pubmed"),
                    ("linkname", relation),
                    ("retmode", "xml"),
                    *(("id", pmid) for pmid in batch),
                ]
                result = ElementTree.fromstring(
                    self.network.get(EUTILS + "/elink.fcgi", params).content
                )
                if result.findtext(".//ERROR") or result.findtext(".//Error"):
                    raise SourceError(f"PubMed ELink returned an error for {relation}.")
                for group in result.findall(".//LinkSetDb"):
                    if group.findtext("LinkName") == relation:
                        linked.update(
                            link.text
                            for link in group.findall("Link/Id")
                            if (link.text or "").isdigit()
                        )
        linked.difference_update(pmids)
        terms = " OR ".join(f'"{name}"' for name in self.names)
        scope = f'TITLE_ABS:({terms} OR antiviral OR inhibitor OR nucleoside OR "drug discovery")'
        for batch in chunks(sorted(linked), 100):
            ids = " OR ".join("EXT_ID:" + pmid for pmid in batch)
            query = f"SRC:MED AND IN_PMC:Y AND HAS_DOI:Y AND ({ids}) AND {scope} NOT PUB_TYPE:Review"
            yield from (
                rec
                for rec in self.records(query)
                if str(rec.get("pmid") or rec.get("id")) in batch
            )

    def crossref(self):
        name = next(
            (name for name in self.names if name.casefold().endswith(" virus")),
            self.virus.name,
        )
        variants = (
            "synthesis antiviral activity derivatives",
            "cytotoxicity inhibitory concentration small molecules",
            "nucleoside antiviral inhibitors IC50",
        )
        pattern = re.compile(
            r"(?<!\w)(?:" + "|".join(map(re.escape, self.names)) + r")(?!\w)", re.I
        )
        endpoints = re.compile(
            r"antiviral|anti.viral|cytotoxic|inhibitor|IC\s*50|\u043f\u0440\u043e\u0442\u0438\u0432\u043e\u0432\u0438\u0440\u0443\u0441\u043d|\u0446\u0438\u0442\u043e\u0442\u043e\u043a\u0441|\u0438\u043d\u0433\u0438\u0431\u0438\u0442\u043e\u0440",
            re.I,
        )
        dois = {}
        for variant in variants:
            data = self.network.json(
                self.CROSSREF,
                {
                    "query.bibliographic": f"{name} {variant}",
                    "filter": "type:journal-article",
                    "select": "DOI,title,abstract",
                    "rows": 200,
                },
            )["message"]
            for rec in data["items"]:
                title = " ".join(rec.get("title") or [])
                text = html.unescape(
                    re.sub(r"<[^>]+>", " ", f"{title} {rec.get('abstract') or ''}")
                )
                if not pattern.search(text) or not endpoints.search(text):
                    continue
                try:
                    doi = normalize_doi(rec["DOI"])
                except ValueError:
                    continue
                if '"' not in doi:
                    dois[doi] = title
        indexed = set()
        for batch in chunks(sorted(dois), 35):
            query = " OR ".join(f'DOI:"{doi}"' for doi in batch)
            for record in self.records(f"({query}) NOT PUB_TYPE:Review"):
                paper = paper_from_record(record)
                if paper and paper.doi in batch:
                    indexed.add(paper.doi)
                    yield record
        for doi in dois.keys() - indexed:
            yield {"doi": doi, "title": dois[doi]}

    def sources(self):
        broad = self.broad_query()
        yield "pmc", self.records(f"({broad}) AND IN_PMC:Y")
        yield "outside_pmc", self.records(f"({broad}) NOT IN_PMC:Y")
        yield "pubmed_mesh", self.pubmed_mesh()
        yield "crossref", self.crossref()
        seeds = []

        def sections_with_seeds():
            for record in self.sections():
                paper = paper_from_record(record)
                if (
                    paper
                    and paper.pmid
                    and paper.pmid not in seeds
                    and len(seeds) < self.CITATION_SEEDS
                ):
                    seeds.append(paper.pmid)
                yield record

        yield "pmc_sections", sections_with_seeds()
        yield "pubmed_citations", self.citation_records(seeds)


def prior_inventory(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        if not {"doi", "pmid", "title"} <= set(reader.fieldnames or ()):
            raise ValueError("The inventory must contain doi, pmid, and title columns.")
        return list(reader)


class PublicationInventory:
    """Track all source hits while deduplicating by DOI."""

    def __init__(self):
        self.routes = {}
        self.hits = defaultdict(list)

    def add(self, source, records):
        self.routes[source] = set()
        for record in records:
            paper = paper_from_record(record)
            if paper:
                self.routes[source].add(paper.doi)
                self.hits[paper.doi].append(paper)

    def identified(self):
        return {
            doi: {
                paper.pmid: paper
                for paper in sorted(papers, key=lambda paper: -paper.priority)
                if paper.pmid
            }
            for doi, papers in self.hits.items()
            if any(paper.pmid for paper in papers)
        }

    def report(self, selected):
        selected = {paper.doi: paper for paper in selected}
        return {
            "unique_dois": len(self.hits),
            "with_pmid": len(self.identified()),
            "selected": len(selected),
            "routes": {
                name: {
                    "unique_dois": len(dois),
                    "selected": len(dois & selected.keys()),
                }
                for name, dois in self.routes.items()
            },
            "papers": [
                {
                    "doi": paper.doi,
                    "pmid": paper.pmid,
                    "pmcid": paper.pmcid,
                    "title": paper.title,
                    "sources": [
                        name for name, dois in self.routes.items() if paper.doi in dois
                    ],
                }
                for paper in sorted(selected.values(), key=lambda paper: paper.doi)
            ],
        }
