"""HTTP transport and on-disk request cache for publication and activity metadata."""

from email.utils import parsedate_to_datetime
import hashlib
import json
import math
from pathlib import Path
import sqlite3
import time
from urllib.parse import urlsplit
import zlib
from xml.etree import ElementTree as ET

import httpx

CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
EUROPE_PMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"


class SourceError(RuntimeError):
    def __init__(self, message, *, status=None):
        super().__init__(message)
        self.status = status


class SourceUnavailable(SourceError):
    """A small availability probe failed; do not retry every query this run."""


def chunks(items, size=50):
    items = list(items)
    for start in range(0, len(items), size):
        yield items[start : start + size]


class Network:
    """Bounded retries and per-host throttling; responses are never written to disk."""

    def __init__(
        self,
        client=None,
        sleep=time.sleep,
        clock=time.monotonic,
        *,
        probe_services=True,
    ):
        self.client = client or httpx.Client(
            timeout=60,
            follow_redirects=True,
            headers={"User-Agent": "AntiviralCollector/0.1"},
        )
        self.sleep, self.clock = sleep, clock
        self.last = {}
        self.on_retry = None
        self.probe_services = probe_services
        self.checked_services, self.unavailable_services = set(), {}

    def close(self):
        self.client.close()

    @staticmethod
    def service(url):
        # These APIs share a hostname, but a slow ChEMBL query must not disable PMC.
        for base, label in ((CHEMBL, "ChEMBL"), (EUROPE_PMC, "Europe PMC")):
            if url == base or url.startswith(base + "/"):
                return base, label
        return None

    def ensure_available(self, url, *, recheck=False):
        service = self.service(url)
        if not self.probe_services or service is None:
            return
        base, label = service
        if base in self.unavailable_services:
            raise SourceUnavailable(self.unavailable_services[base])
        if base in self.checked_services and not recheck:
            return
        if self.on_retry:
            self.on_retry(f"Checking {label} availability (10s timeout)")
        probe_url, params = (
            (base + "/status.json", None)
            if base == CHEMBL
            else (
                base + "/search",
                {
                    "query": "EXT_ID:1",
                    "format": "json",
                    "resultType": "lite",
                    "pageSize": 1,
                },
            )
        )
        try:
            response = self.get(
                probe_url,
                params,
                attempts=2,
                timeout=httpx.Timeout(10, connect=5),
                _probe=True,
            )
            data = response.json()
            valid = isinstance(data, dict) and bool(data) and not data.get("error")
            if base == EUROPE_PMC:
                valid = valid and "hitCount" in data and "resultList" in data
            if not valid:
                raise SourceError(f"{label}: invalid availability response")
        except (SourceError, ValueError) as exc:
            reason = (
                str(exc)
                if isinstance(exc, SourceError)
                else "invalid availability JSON"
            )
            message = f"{label} unavailable: {reason}. Skipped for this run; coverage is incomplete."
            self.unavailable_services[base] = message
            if self.on_retry:
                self.on_retry(f"{label} unavailable; continuing with other sources")
            raise SourceUnavailable(message) from None
        self.checked_services.add(base)

    def get(
        self, url, params=None, missing=False, *, attempts=4, timeout=None, _probe=False
    ):
        if not _probe:
            self.ensure_available(url)
        host = urlsplit(url).netloc
        service = self.service(url)
        resource = urlsplit(url).path.rstrip("/").rsplit("/", 1)[-1]
        label = f"{service[1]} {resource}" if service else host
        for attempt in range(attempts):
            delay = 0.38 - (self.clock() - self.last.get(host, -math.inf))
            if delay > 0:
                self.sleep(delay)
            self.last[host] = self.clock()
            try:
                options = {"timeout": timeout} if timeout is not None else {}
                response = self.client.get(url, params=params, **options)
            except httpx.TransportError as exc:
                if attempt == attempts - 1:
                    if not _probe:
                        self.ensure_available(url, recheck=True)
                    raise SourceError(f"{label}: {type(exc).__name__}") from exc
                if self.on_retry:
                    self.on_retry(
                        f"{label}: {type(exc).__name__}; retry {attempt + 2}/{attempts}"
                    )
                self.sleep(2**attempt)
                continue
            if response.status_code == 404 and missing:
                return None
            if response.status_code in (429, 500, 502, 503, 504):
                if attempt < attempts - 1:
                    if self.on_retry:
                        self.on_retry(
                            f"{label}: HTTP {response.status_code}; retry {attempt + 2}/{attempts}"
                        )
                    retry = response.headers.get("Retry-After", "")
                    try:
                        delay = float(retry)
                    except ValueError:
                        try:
                            delay = (
                                parsedate_to_datetime(retry).timestamp() - time.time()
                            )
                        except (ValueError, TypeError, OverflowError):
                            delay = 2**attempt
                    self.sleep(max(0, min(delay, 2 if _probe else 30)))
                    continue
                if response.status_code != 429 and not _probe:
                    self.ensure_available(url, recheck=True)
            if (
                response.status_code == 400
                and url == "https://pmc.ncbi.nlm.nih.gov/api/oai/v1/mh/"
            ):
                try:
                    error = ET.fromstring(response.content).find(".//{*}error")
                except ET.ParseError:
                    error = None
                if error is not None and error.get("code") in (
                    "cannotDisseminateFormat",
                    "idDoesNotExist",
                ):
                    raise SourceError("PMC OAI: " + error.get("code"), status=400)
            if response.status_code != 200:
                raise SourceError(
                    f"{host}: HTTP {response.status_code} ({urlsplit(url).path})",
                    status=response.status_code,
                )
            return response
        raise SourceError(f"{host}: retry limit reached")

    def json(self, url, params=None, missing=False):
        response = self.get(url, params, missing)
        if response is None:
            return {}
        try:
            data = response.json()
        except ValueError as exc:
            raise SourceError(f"{urlsplit(url).netloc}: invalid JSON response") from exc
        if data.get("Fault") or data.get("error"):
            raise SourceError(f"{urlsplit(url).netloc}: API returned an error")
        return data

    def search_ids(self, database, term):
        found, total = [], None
        while total is None or len(found) < total:
            data = self.json(
                f"{EUTILS}/esearch.fcgi",
                {
                    "db": database,
                    "term": term,
                    "retmode": "json",
                    "retmax": 10000,
                    "retstart": len(found),
                },
            ).get("esearchresult", {})
            if (
                "count" not in data
                or data.get("ERROR")
                or data.get("errorlist", {}).get("fieldsnotfound")
            ):
                raise SourceError(f"NCBI: invalid {database} search")
            expected = int(data["count"])
            if total is not None and expected != total:
                raise SourceError(
                    "NCBI: search changed during pagination; please retry"
                )
            total = expected
            page = list(map(str, data.get("idlist", [])))
            if not page and len(found) < total:
                raise SourceError("NCBI: incomplete search results")
            found.extend(page)
        if len(set(found)) != total:
            raise SourceError("NCBI: duplicate or incomplete search pages")
        return found


class CachedNetwork(Network):
    def __init__(self, path: Path, offline=False):
        super().__init__(probe_services=False)
        self.offline = offline
        self.directory = path.parent
        self.db = sqlite3.connect(path, timeout=30)
        self.db.execute("PRAGMA journal_mode=WAL")
        self.db.execute("""CREATE TABLE IF NOT EXISTS response
                        (url TEXT PRIMARY KEY, fetched REAL, sha256 TEXT, body BLOB)""")

        self.db.execute("""CREATE TABLE IF NOT EXISTS missing_response
                        (url TEXT PRIMARY KEY, fetched REAL)""")

        self.db.execute("""CREATE TABLE IF NOT EXISTS oai_error
                        (url TEXT PRIMARY KEY, fetched REAL, reason TEXT)""")

    def has_response(self, url, params=None):
        key = str(self.client.build_request("GET", url, params=params).url)
        return bool(
            self.db.execute("SELECT 1 FROM response WHERE url=?", (key,)).fetchone()
        )

    def get(self, url, params=None, missing=False, **options):
        request = self.client.build_request("GET", url, params=params)
        key = str(request.url)
        hit = self.db.execute(
            "SELECT sha256, body FROM response WHERE url=?", (key,)
        ).fetchone()
        if hit:
            body = zlib.decompress(hit[1])
            if hashlib.sha256(body).hexdigest() != hit[0]:
                raise SourceError("Cache checksum mismatch: " + key)
            return httpx.Response(200, content=body, request=request)
        if self.db.execute(
            "SELECT 1 FROM missing_response WHERE url=?", (key,)
        ).fetchone():
            if missing:
                return None
            raise SourceError("Cached HTTP 404: " + key, status=404)
        if "/api/oai/" in url:
            oai = self.db.execute(
                "SELECT reason FROM oai_error WHERE url=?", (key,)
            ).fetchone()
            if oai:
                raise SourceError(oai[0], status=400)
        if self.offline:
            raise SourceError("Offline cache miss: " + key)
        try:
            response = super().get(url, params, missing=False, **options)
        except SourceError as exc:
            if exc.status == 400 and str(exc) in (
                "PMC OAI: cannotDisseminateFormat",
                "PMC OAI: idDoesNotExist",
            ):
                with self.db:
                    self.db.execute(
                        "INSERT OR REPLACE INTO oai_error VALUES(?,?,?)",
                        (key, time.time(), str(exc)),
                    )
            if exc.status == 404:
                with self.db:
                    self.db.execute(
                        "INSERT OR REPLACE INTO missing_response VALUES (?,?)",
                        (key, time.time()),
                    )
                if missing:
                    return None
            raise
        if response is not None:
            body = response.content
            with self.db:
                self.db.execute(
                    "INSERT OR REPLACE INTO response VALUES (?, ?, ?, ?)",
                    (
                        key,
                        time.time(),
                        hashlib.sha256(body).hexdigest(),
                        zlib.compress(body),
                    ),
                )
        return response

    def close(self):
        self.db.close()
        super().close()

    def cached_pubmed_summaries(self, pmids):
        """Recover individual records even when an earlier request used other batches."""
        remaining = set(pmids)
        if not remaining:
            return
        prefix = EUTILS + "/esummary.fcgi?db=pubmed&"
        rows = self.db.execute(
            "SELECT url,sha256,body FROM response WHERE url >= ? AND url < ? ORDER BY fetched DESC",
            (prefix, prefix + "\uffff"),
        )
        for url, checksum, compressed in rows:
            body = zlib.decompress(compressed)
            if hashlib.sha256(body).hexdigest() != checksum:
                raise SourceError("Cache checksum mismatch: " + url)
            records = json.loads(body).get("result", {})
            for uid in remaining.intersection(records):
                record = records[uid]
                if record.get("uid") == uid and record.get("pubtype"):
                    yield uid, record["pubtype"]
                    remaining.remove(uid)
            if not remaining:
                break
