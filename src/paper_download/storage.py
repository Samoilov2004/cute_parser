"""Durable job state, content-addressed artifacts and DOI locks on a shared filesystem."""

import asyncio
from contextlib import asynccontextmanager
import fcntl
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import time
import uuid

from .settings import FORMATS


def sha(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


class Store:
    def __init__(self, root):
        self.root = Path(root).resolve()
        for sub in ("locks", "objects", "tmp"):
            (self.root / sub).mkdir(parents=True, exist_ok=True)
        self.db = sqlite3.connect(
            self.root / "jobs.sqlite", timeout=5, isolation_level=None
        )
        self.db.row_factory = sqlite3.Row
        self.db.executescript("""
        PRAGMA journal_mode=WAL;
        CREATE TABLE IF NOT EXISTS job(id TEXT PRIMARY KEY,doi TEXT,format TEXT,state TEXT,reason TEXT,updated REAL);
        CREATE TABLE IF NOT EXISTS artifact(doi TEXT,fmt TEXT,info TEXT,PRIMARY KEY(doi,fmt));
        CREATE TABLE IF NOT EXISTS cache(k TEXT PRIMARY KEY,v TEXT,expires REAL);
        CREATE TABLE IF NOT EXISTS event(id TEXT,source TEXT,kind TEXT,note TEXT,ms REAL,ts REAL);
        CREATE INDEX IF NOT EXISTS event_job ON event(id);
        CREATE TABLE IF NOT EXISTS dead(id TEXT PRIMARY KEY,reason TEXT,ts REAL);
        """)
        columns = {r[1] for r in self.db.execute("PRAGMA table_info(job)")}
        for column, default in [("want_extract", 1), ("offline", 0)]:
            if column not in columns:
                try:
                    self.db.execute(
                        f"ALTER TABLE job ADD COLUMN {column} INTEGER DEFAULT {default}"
                    )
                except sqlite3.OperationalError as exc:
                    if "duplicate column" not in str(exc):
                        raise
        self.redis = None
        if url := os.getenv("PAPER_REDIS_URL"):
            from redis.asyncio import Redis

            self.redis = Redis.from_url(
                url,
                decode_responses=True,
                socket_timeout=1,
                socket_connect_timeout=1,
                retry_on_timeout=False,
            )
        self.bucket = os.getenv("PAPER_S3_BUCKET", "")
        self.s3 = None

    async def close(self):
        if self.redis:
            await self.redis.aclose()
        self.db.close()

    def register(self, doi, fmt):
        key = uuid.uuid5(uuid.NAMESPACE_URL, doi + "\n" + fmt).hex
        self.db.execute(
            "INSERT OR IGNORE INTO job(id,doi,format,state,reason,updated) VALUES(?,?,?,'PENDING','',?)",
            (key, doi, fmt, time.time()),
        )
        return key

    def state(self, key, state, reason=""):
        self.db.execute(
            "UPDATE job SET state=?,reason=?,updated=? WHERE id=?",
            (state, reason, time.time(), key),
        )
        if state in ("NOT_FOUND", "FAILED", "PARTIAL_SUCCESS"):
            self.db.execute(
                "INSERT OR REPLACE INTO dead VALUES(?,?,?)", (key, reason, time.time())
            )
        elif state in ("DOWNLOADED", "COMPLETED"):
            self.db.execute("DELETE FROM dead WHERE id=?", (key,))

    def event(self, key, source, kind, note="", ms=0):
        self.db.execute(
            "INSERT INTO event VALUES(?,?,?,?,?,?)",
            (key, source, kind, note, ms, time.time()),
        )

    def status(self, key):
        row = self.db.execute("SELECT * FROM job WHERE id=?", (key,)).fetchone()
        if not row:
            raise KeyError("Unknown job_id")
        records = self.db.execute(
            "SELECT info FROM artifact WHERE doi=?", (row["doi"],)
        )
        return {**dict(row), "artifacts": [json.loads(r[0]) for r in records]}

    def attempts(self, key):
        return [
            dict(r)
            for r in self.db.execute(
                "SELECT source,kind,note,ms,ts FROM event WHERE id=? ORDER BY rowid",
                (key,),
            )
        ]

    @asynccontextmanager
    async def lock(self, doi):
        key = hashlib.sha256(doi.encode()).hexdigest()
        with (self.root / "locks" / key).open("a") as f:
            while True:
                try:
                    fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    break
                except BlockingIOError:
                    await asyncio.sleep(0.075)
            try:
                yield
            finally:
                fcntl.flock(f, fcntl.LOCK_UN)

    async def cached(self, k):
        if self.redis:
            from redis.exceptions import RedisError

            try:
                raw = await self.redis.get("paper:v1:" + k)
                if raw is not None:
                    return json.loads(raw)
            except RedisError:
                pass
        row = self.db.execute(
            "SELECT v FROM cache WHERE k=? AND expires>?", (k, time.time())
        ).fetchone()
        return json.loads(row[0]) if row else None

    async def cache(self, k, value, ttl):
        raw = json.dumps(value)
        self.db.execute(
            "INSERT OR REPLACE INTO cache VALUES(?,?,?)", (k, raw, time.time() + ttl)
        )
        if self.redis:
            from redis.exceptions import RedisError

            try:
                await self.redis.set("paper:v1:" + k, raw, ex=ttl)
            except RedisError:
                pass

    def _client(self):
        if self.s3 is None:
            import boto3
            from botocore.config import Config

            self.s3 = boto3.client(
                "s3",
                endpoint_url=os.getenv("PAPER_S3_ENDPOINT"),
                config=Config(
                    connect_timeout=4,
                    read_timeout=12,
                    retries={"total_max_attempts": 2},
                ),
            )
        return self.s3

    def _upload(self, path, key):
        from botocore.exceptions import ClientError

        client = self._client()
        try:
            client.head_object(Bucket=self.bucket, Key=key)
        except ClientError as exc:
            if exc.response.get("ResponseMetadata", {}).get("HTTPStatusCode") != 404:
                raise
            client.upload_file(str(path), self.bucket, key)

    async def publish(self, doi, fmt, path, remote=True, **provenance):
        digest = await asyncio.to_thread(sha, path)
        size = path.stat().st_size
        obj = self.root / "objects" / digest[:2] / digest
        obj.parent.mkdir(exist_ok=True)
        if not obj.exists() or await asyncio.to_thread(sha, obj) != digest:
            path.replace(obj)
        info = dict(
            doi=doi,
            format=fmt,
            path=str(obj),
            sha256=digest,
            bytes=size,
            s3="",
            **provenance,
        )
        self.db.execute(
            "INSERT OR REPLACE INTO artifact VALUES(?,?,?)",
            (doi, fmt, json.dumps(info)),
        )
        if remote and self.bucket:
            await self.mirror(info)
        return info

    async def mirror(self, info):
        from botocore.exceptions import BotoCoreError, ClientError

        key = "sha256/" + info["sha256"]
        try:
            await asyncio.to_thread(self._upload, Path(info["path"]), key)
            info["s3"] = f"s3://{self.bucket}/{key}"
            info.pop("s3_error", None)
        except (BotoCoreError, ClientError, OSError) as exc:
            info["s3_error"] = type(exc).__name__
        self.db.execute(
            "UPDATE artifact SET info=? WHERE doi=? AND fmt=?",
            (json.dumps(info), info["doi"], info["format"]),
        )

    async def existing(self, doi, fmt, remote=False):
        kinds = FORMATS if fmt == "best" else [fmt]
        for kind in kinds:
            row = self.db.execute(
                "SELECT info FROM artifact WHERE doi=? AND fmt=?", (doi, kind)
            ).fetchone()
            if row:
                info = json.loads(row[0])
                path = Path(info["path"])
                if (
                    path.is_file()
                    and path.stat().st_size == info["bytes"]
                    and await asyncio.to_thread(sha, path) == info["sha256"]
                ):
                    if remote and self.bucket and not info.get("s3"):
                        await self.mirror(info)
                    return info
                if (
                    remote
                    and self.bucket
                    and info.get("s3") == f"s3://{self.bucket}/sha256/{info['sha256']}"
                ):
                    from tempfile import NamedTemporaryFile

                    with NamedTemporaryFile(dir=self.root / "tmp", delete=False) as f:
                        tmp = Path(f.name)
                    try:
                        await asyncio.to_thread(
                            self._client().download_file,
                            self.bucket,
                            "sha256/" + info["sha256"],
                            str(tmp),
                        )
                        if await asyncio.to_thread(sha, tmp) == info["sha256"]:
                            path.parent.mkdir(parents=True, exist_ok=True)
                            tmp.replace(path)
                            return info
                    finally:
                        tmp.unlink(missing_ok=True)
        return None

    def stats(self):
        import math
        from collections import Counter, defaultdict
        from statistics import mean

        events = list(self.db.execute("SELECT source,kind,note,ms FROM event"))
        kinds = Counter(r["kind"] for r in events)
        elapsed = [r["ms"] for r in events if r["kind"] == "finished"]
        elapsed.sort()
        sources = defaultdict(Counter)
        for e in events:
            sources[e["source"]][e["kind"]] += 1
        jobs = list(self.db.execute("SELECT state FROM job"))
        sizes = [
            json.loads(r[0])["bytes"]
            for r in self.db.execute("SELECT info FROM artifact WHERE fmt!='md'")
        ]
        completed = sum(
            r[0] in ("COMPLETED", "PARTIAL_SUCCESS", "DOWNLOADED") for r in jobs
        )
        rates = {
            name: c["verified"] / c["download_started"]
            for name, c in sources.items()
            if c["download_started"]
        }
        costs = [r["note"] for r in events if r["kind"] == "request"]
        estimated = sum(map(float, costs)) if costs and all(costs) else None
        return {
            "jobs": len(jobs),
            "fulltext_fraction": completed / len(jobs) if jobs else None,
            "artifact_cache_hit_rate": kinds["artifact_hit"] / len(elapsed)
            if elapsed
            else None,
            "mean_bytes": mean(sizes) if sizes else None,
            "mean_ms": mean(elapsed) if elapsed else None,
            "latency_ms": {
                f"p{q}": elapsed[math.ceil(q * len(elapsed) / 100) - 1]
                if elapsed
                else None
                for q in (50, 95, 99)
            },
            "by_source": dict(sources),
            "verified_per_download_started": rates,
            "estimated_total_usd": estimated,
            "estimated_usd_per_success": estimated / completed
            if estimated is not None and completed
            else None,
        }
