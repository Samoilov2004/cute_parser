"""Source-independent scheduling, verified acquisition, and independent extraction."""

import asyncio
from contextlib import contextmanager
from dataclasses import asdict, replace
import json
import os
from pathlib import Path
import sys
import tempfile
import time
from urllib.parse import urlsplit
from ..identifiers import normalize_doi
from .http import Http
from .providers import BUILTINS
from .storage import Store
from .settings import (
    Candidate,
    FORMATS,
    Metadata,
    ProviderConfig,
    Settings,
    SourceFailure,
)


def location(url):
    from urllib.parse import urlunsplit, urlencode, parse_qsl

    u = urlsplit(url)
    keep = {"db", "id", "retmode", "verb", "identifier", "metadataPrefix", "pmcid"}
    params = urlencode([(k, v) for k, v in parse_qsl(u.query) if k in keep])
    return urlunsplit((u.scheme, u.hostname or "", u.path, params, ""))


@contextmanager
def temporary(store):
    with tempfile.NamedTemporaryFile(dir=store.root / "tmp", delete=False) as f:
        path = Path(f.name)
    try:
        yield path
    finally:
        path.unlink(missing_ok=True)


async def processor(operation, **params):
    proc = await asyncio.create_subprocess_exec(
        sys.executable,
        "-m",
        "src.paper_download.documents",
        stdin=asyncio.subprocess.PIPE,
        stdout=asyncio.subprocess.PIPE,
        stderr=asyncio.subprocess.DEVNULL,
        cwd=Path(__file__).resolve().parents[2],
    )
    import psutil

    communication = asyncio.create_task(
        proc.communicate(
            json.dumps({"operation": operation, **params}, default=str).encode()
        )
    )
    try:
        async with asyncio.timeout(25):
            while not communication.done():
                await asyncio.wait([communication], timeout=0.2)
                if not communication.done():
                    try:
                        rss = psutil.Process(proc.pid).memory_info().rss
                    except (psutil.AccessDenied, psutil.NoSuchProcess):
                        continue
                    if rss > 768 * 1024**2:
                        raise SourceFailure("document_memory_limit")
            out, _ = communication.result()
        if proc.returncode:
            raise SourceFailure("document_processor_failed")
        result = json.loads(out)
        if "error" in result:
            raise SourceFailure(result["error"])
        return result
    finally:
        if proc.returncode is None:
            proc.kill()
            await proc.wait()
        await asyncio.gather(communication, return_exceptions=True)


def extractor_id(fmt):
    engine = "grobid" if fmt == "pdf" and os.getenv("PAPER_GROBID_URL") else fmt
    revision = {"xml": 4, "pdf": 3, "grobid": 3}.get(engine, 2)
    return f"markdown-v{revision}-{engine}"


class PaperService:
    def __init__(self, settings=None, adapters=None, http=None):
        self.settings = settings or Settings()
        items = [a() for a in BUILTINS] if adapters is None else list(adapters)
        self.policies = {
            a.name: self.settings.providers.get(
                a.name, ProviderConfig(priority=a.priority)
            )
            for a in items
        }
        unknown = set(self.settings.providers) - self.policies.keys()
        if unknown:
            raise ValueError(f"Unknown providers: {sorted(unknown)}")
        self.sources = sorted(
            [a for a in items if self.policies[a.name].enabled],
            key=lambda a: self.policies[a.name].priority,
        )
        self.http = http or Http(self.settings, self.policies)
        self.jobs = asyncio.Semaphore(self.settings.concurrency)
        self.store = Store(self.settings.root)

    async def __aenter__(self):
        await self.http.__aenter__()
        return self

    async def __aexit__(self, *exc):
        for (source, kind), count in getattr(self.http, "counts", {}).items():
            unit_cost = (
                self.policies[source].usd_per_request if kind == "request" else None
            )
            for _ in range(count):
                self.store.event(
                    "", source, kind, "" if unit_cost is None else str(unit_cost)
                )
        await self.http.__aexit__(*exc)
        await self.store.close()

    def submit(self, doi, fmt="best"):
        if fmt not in ("best", *FORMATS):
            raise ValueError("Invalid format")
        return self.store.register(normalize_doi(doi), fmt)

    def enqueue(self, doi, fmt="best", *, offline=False, extract=True):
        key = self.submit(doi, fmt)
        self.store.db.execute(
            """UPDATE job SET offline=?,want_extract=?,
          state=CASE WHEN state IN ('FAILED','NOT_FOUND','PARTIAL_SUCCESS') OR (state='DOWNLOADED' AND ?) THEN 'PENDING' ELSE state END
          WHERE id=?""",
            (int(offline), int(extract), int(extract), key),
        )
        return key

    async def discover(self, a, doi, key, delay):
        await asyncio.sleep(delay)
        start = time.monotonic()
        prefix = a.name + ":" + doi
        cached = await self.store.cached("search:" + prefix)
        meta = await self.store.cached("meta:" + prefix)
        if cached is not None and meta is not None:
            self.store.event(key, a.name, "search_hit")
            return Metadata(**meta), [Candidate(**x) for x in cached]
        r = await a.search(doi, self.http)
        meta = a.get_metadata(doi, r)
        choices = a.get_fulltext(r)
        await self.store.cache(
            "meta:" + prefix, asdict(meta), self.settings.metadata_ttl
        )
        for note in r.get("discovery_notes", ()):
            self.store.event(key, a.name, "discovery_detail", note)
        if not r.get("partial"):
            await self.store.cache(
                "search:" + prefix,
                [asdict(x) for x in choices],
                self.settings.search_ttl,
            )
        self.store.event(
            key,
            a.name,
            "discovered",
            str(len(choices)),
            1000 * (time.monotonic() - start),
        )
        return meta, choices

    async def acquire(self, key, doi, fmt, a, candidate, title, path):
        self.store.event(key, a.name, "download_started", location(candidate.url))
        seen_redirects = set()
        for hop in range(4):
            mime, url = await a.download(candidate, self.http, path)
            result = await processor(
                "validate",
                path=path,
                doi=doi,
                title=title,
                fmt=candidate.fmt,
                mime=mime,
                url=url,
            )
            if result["fmt"] != "redirect":
                break
            target = result["links"][0]
            if hop == 3 or target in seen_redirects:
                raise SourceFailure("html_redirect_limit")
            seen_redirects.add(target)
            self.store.event(
                key, a.name, "html_redirect", location(url) + " -> " + location(target)
            )
            await asyncio.sleep(result["delay"])
            candidate = replace(candidate, url=target)
        found = result["fmt"]
        if found == "landing" or (fmt != "best" and fmt != found):
            return None, [
                replace(candidate, url=link, fmt="pdf")
                for link in (result.get("links") or [])
            ]
        return dict(
            fmt=found,
            path=path,
            source=a.name,
            url=location(url),
            version=candidate.version,
            license=candidate.license,
            title=result["title"] or title,
        ), []

    async def online(self, key, doi, fmt):
        from contextlib import ExitStack

        tasks = {}
        seen = set()
        queue = []
        failure = not bool(self.sources)
        known_title = ""
        start = time.monotonic()
        last_download = start
        for i, a in enumerate(self.sources):
            delay = min(i, 3) * self.settings.hedge / 3
            tasks[asyncio.create_task(self.discover(a, doi, key, delay))] = (
                "search",
                a,
                None,
            )

        def add(a, items, title):
            for c in items:
                if c.fmt not in FORMATS or (
                    fmt != "best"
                    and fmt != c.fmt
                    and not (fmt == "pdf" and c.fmt == "html")
                ):
                    continue
                rank = 0 if c.fmt == fmt else FORMATS.index(c.fmt) + 1
                queue.append((rank, self.policies[a.name].priority, a, c, title))

        with ExitStack() as scratch:
            try:
                while queue or tasks:
                    timeout = None
                    if queue:
                        queue.sort(key=lambda x: x[:2])
                        _, _, a, c, title = queue[0]
                        active = [
                            candidate
                            for op, _, candidate in tasks.values()
                            if op == "download"
                        ]
                        delay = 0
                        if (
                            fmt == "best"
                            and c.fmt != "xml"
                            and any(op == "search" for op, _, _ in tasks.values())
                        ):
                            delay = start + self.settings.hedge - time.monotonic()
                        if active:
                            delay = max(
                                delay,
                                last_download + self.settings.hedge - time.monotonic(),
                            )
                        higher_active = (
                            any(
                                FORMATS.index(prev.fmt) < FORMATS.index(c.fmt)
                                for prev in active
                            )
                            if fmt == "best"
                            else False
                        )
                        if not higher_active and len(active) < 2:
                            if delay > 0:
                                timeout = delay
                            else:
                                queue.pop(0)
                                if (c.url, c.fmt) in seen:
                                    continue
                                seen.add((c.url, c.fmt))
                                self.store.state(key, "DOWNLOADING")
                                last_download = time.monotonic()
                                path = scratch.enter_context(temporary(self.store))
                                task = asyncio.create_task(
                                    self.acquire(
                                        key, doi, fmt, a, c, title or known_title, path
                                    )
                                )
                                tasks[task] = ("download", a, c)
                                continue
                    if not tasks:
                        continue
                    done, _ = await asyncio.wait(
                        tasks, timeout=timeout, return_when=asyncio.FIRST_COMPLETED
                    )
                    for task in done:
                        op, a, c = tasks.pop(task)
                        try:
                            result, more = task.result()
                        except Exception as exc:
                            reason = (
                                str(exc)
                                if isinstance(exc, SourceFailure)
                                else type(exc).__name__
                            )
                            if reason.startswith("not_configured:"):
                                self.store.event(
                                    key, a.name, "provider_skipped", reason
                                )
                                continue
                            self.store.event(
                                key,
                                a.name,
                                op + "_error",
                                ((location(c.url) + " ") if c else "") + reason,
                            )
                            if "HTTP 404" not in reason:
                                failure = True
                            continue
                        if op == "download":
                            if result:
                                for pending in tasks:
                                    pending.cancel()
                                info = await self.store.publish(doi, **result)
                                self.store.event(
                                    key, a.name, "verified", info["format"]
                                )
                                return info, ""
                            add(a, more, known_title)
                            if not more:
                                self.store.event(key, a.name, "format_unavailable")
                        else:
                            known_title = known_title or result.title
                            add(a, more, result.title)
                return None, "sources_incomplete" if failure else "no_verified_location"
            finally:
                for task in tasks:
                    task.cancel()
                await asyncio.gather(*tasks, return_exceptions=True)

    async def extract(self, key, original, offline=False):
        self.store.state(key, "EXTRACTING")
        try:
            with temporary(self.store) as output, temporary(self.store) as tei:
                path, fmt = Path(original["path"]), original["format"]
                extraction_options = {}
                if fmt == "pdf" and (endpoint := os.getenv("PAPER_GROBID_URL")):
                    from .grobid import fulltext

                    await fulltext(path, endpoint, tei, self.settings.max_bytes)
                    extraction_options["pdf_path"] = str(path)
                    path, fmt = tei, "tei"
                await processor(
                    "extract",
                    path=path,
                    doi=original["doi"],
                    title=original["title"],
                    fmt=fmt,
                    output=output,
                    **extraction_options,
                )
                await self.store.publish(
                    original["doi"],
                    "md",
                    output,
                    remote=not offline,
                    source=original["source"],
                    url=original["url"],
                    version=original["version"],
                    license=original["license"],
                    title=original["title"],
                    parent=original["sha256"],
                    extractor=extractor_id(original["format"]),
                )
        except (SourceFailure, OSError, TimeoutError) as exc:
            self.store.event(key, "extract", "extraction_error", str(exc))
            self.store.state(key, "PARTIAL_SUCCESS", str(exc))
            return
        self.store.state(key, "COMPLETED")

    async def run(self, key, *, offline=False, extract=True, reprocess=False):
        job = self.store.status(key)
        doi, fmt = job["doi"], job["format"]
        before = time.monotonic()
        # A waiter timing out cannot overwrite the state owned by another worker.
        async with asyncio.timeout(self.settings.deadline) as deadline:
            async with self.jobs, self.store.lock(doi):
                try:
                    self.store.db.execute(
                        "UPDATE job SET offline=?,want_extract=? WHERE id=?",
                        (int(offline), int(extract), key),
                    )
                    self.store.state(key, "DISCOVERING")
                    original = await self.store.existing(doi, fmt, remote=not offline)
                    if original:
                        self.store.event(key, "cache", "artifact_hit")
                    if not original:
                        if offline:
                            self.store.state(key, "NOT_FOUND", "offline_cache_miss")
                            return self.store.status(key)
                        original, reason = await self.online(key, doi, fmt)
                        if not original:
                            self.store.state(
                                key,
                                "FAILED"
                                if reason == "sources_incomplete"
                                else "NOT_FOUND",
                                reason,
                            )
                            return self.store.status(key)
                    self.store.state(key, "DOWNLOADED")
                    if extract:
                        md = await self.store.existing(doi, "md")
                        if (
                            reprocess
                            or not md
                            or md.get("extractor") != extractor_id(original["format"])
                            or md.get("parent") != original["sha256"]
                        ):
                            await self.extract(key, original, offline)
                        else:
                            self.store.state(key, "COMPLETED")
                    return self.store.status(key)
                except asyncio.CancelledError:
                    # A queued or interrupted job can be claimed after restart.
                    if deadline.expired():
                        state = (
                            "PARTIAL_SUCCESS"
                            if self.store.status(key)["state"] == "EXTRACTING"
                            else "FAILED"
                        )
                        self.store.state(key, state, "job_timeout")
                    else:
                        self.store.state(key, "PENDING", "interrupted")
                    raise
                except Exception as exc:
                    self.store.state(key, "FAILED", type(exc).__name__)
                    raise
                finally:
                    self.store.event(
                        key,
                        "service",
                        "finished",
                        ms=1000 * (time.monotonic() - before),
                    )

    async def get(self, doi, fmt="best", **options):
        return await self.run(self.submit(doi, fmt), **options)
