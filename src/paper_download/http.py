"""Pooled HTTPS with address validation at connect time, including redirects."""

import asyncio
from collections import Counter
from contextlib import asynccontextmanager
from ipaddress import ip_address, ip_network
import json
from contextlib import nullcontext
import random
import socket
import time
import zlib
from urllib.parse import urljoin

import aiohttp
from yarl import URL
from .settings import ProviderConfig, SourceFailure


def public_ip(value):
    ip = ip_address(value.split("%")[0])
    if (
        str(ip) == "168.63.129.16"
        or not ip.is_global
        or ip.is_multicast
        or getattr(ip, "ipv4_mapped", None)
        or (
            ip.version == 6
            and any(
                ip in ip_network(net)
                for net in ("2002::/16", "64:ff9b::/96", "2001::/32")
            )
        )
    ):
        raise SourceFailure("non_public_address")
    return str(ip)


def safe_url(raw):
    try:
        url = URL(raw)
        host = url.raw_host or ""
        if (
            url.scheme != "https"
            or not host
            or url.user is not None
            or url.port != 443
            or "%" in host
        ):
            raise SourceFailure("unsafe_url")
        try:
            ip_address(host)
        except ValueError:
            if (
                host.replace(".", "").isdigit()
                or ":" in host
                or "." not in host.rstrip(".")
                or host.rstrip(".").endswith((".localhost", ".local", ".internal"))
            ):
                raise SourceFailure("non_public_domain")
        else:
            public_ip(host)
        return url
    except (ValueError, UnicodeError) as exc:
        raise SourceFailure("invalid_url") from exc


class PublicResolver(aiohttp.abc.AbstractResolver):
    async def resolve(self, host, port=0, family=socket.AF_UNSPEC):
        infos = await asyncio.get_running_loop().getaddrinfo(
            host, port, family=family, type=socket.SOCK_STREAM
        )
        # Pass only the checked numeric results to the connector. TLS still uses host for SNI.
        return [
            dict(
                hostname=host,
                host=public_ip(addr[0]),
                port=port,
                family=af,
                proto=proto,
                flags=socket.AI_NUMERICHOST,
            )
            for af, _, proto, _, addr in infos
        ]

    async def close(self):
        pass


class Gate:
    def __init__(self, policy):
        self.policy = policy
        self.sem = asyncio.Semaphore(policy.concurrency)
        self.clock = asyncio.Lock()
        self.next = self.open_until = 0.0
        self.failures = 0

    async def pace(self):
        async with self.clock:
            if time.monotonic() < self.open_until:
                raise SourceFailure("circuit_open")
            while self.next > time.monotonic():
                await asyncio.sleep(max(0, self.next - time.monotonic()))
                if time.monotonic() < self.open_until:
                    raise SourceFailure("circuit_open")
            self.next = time.monotonic() + 1 / self.policy.rps


class Transient(SourceFailure):
    def __init__(self, reason, delay=0.0):
        super().__init__(reason)
        self.delay = delay


class Http:
    def __init__(self, settings, policies):
        self.settings = settings
        self.gates = {k: Gate(v) for k, v in policies.items()}
        self.hosts = {}
        self.host_policy = ProviderConfig(
            concurrency=settings.host_concurrency, rps=settings.host_rps
        )
        self.counts = Counter()

    async def __aenter__(self):
        self.session = aiohttp.ClientSession(
            connector=aiohttp.TCPConnector(
                resolver=PublicResolver(),
                limit=self.settings.concurrency,
                limit_per_host=self.settings.host_concurrency,
            ),
            auto_decompress=False,
            trust_env=False,
            cookie_jar=aiohttp.DummyCookieJar(),
            headers={
                "Accept-Encoding": "identity",
                "User-Agent": "AntiviralCollector/1.0 (DOI full-text retrieval)",
            },
        )
        return self

    async def __aexit__(self, *exc):
        await self.session.close()

    @asynccontextmanager
    async def host_slot(self, source, url):
        host = url.raw_host.lower().rstrip(".")
        if host not in self.hosts:
            self.hosts[host] = Gate(self.host_policy)
        gate = self.hosts[host]
        async with gate.sem:
            try:
                await gate.pace()
            except SourceFailure as exc:
                raise SourceFailure(f"{host} {exc}") from None
            try:
                yield
            except (aiohttp.ClientError, TimeoutError, Transient, OSError) as exc:
                gate.failures += 1
                now = time.monotonic()
                gate.next = max(gate.next, now + getattr(exc, "delay", 0))
                if gate.failures >= 5:
                    gate.open_until = now + 30
                    gate.failures = 0
                    self.counts[source, "circuit_open"] += 1
                raise
            else:
                gate.failures = 0

    @asynccontextmanager
    async def response(self, source, url, headers, limit):
        original = safe_url(url)
        current = original
        for _ in range(6):
            if current.origin() != original.origin() and headers:
                # A credentialed API must not forward its credentials to another origin.
                headers = None
            self.counts[source, "request"] += 1
            async with (
                self.host_slot(source, current),
                self.session.get(
                    current,
                    headers=headers,
                    allow_redirects=False,
                    timeout=aiohttp.ClientTimeout(
                        total=self.gates[source].policy.timeout
                    ),
                ) as r,
            ):
                if r.status in (301, 302, 303, 307, 308):
                    if not r.headers.get("Location"):
                        raise SourceFailure("redirect_without_location")
                    current = safe_url(urljoin(str(current), r.headers["Location"]))
                    continue
                if r.status == 429 or 500 <= r.status < 600:
                    wait = r.headers.get("Retry-After", "")
                    raise Transient(
                        f"{current.host} HTTP {r.status}",
                        float(wait) if wait.isdecimal() and len(wait) < 8 else 0.0,
                    )
                if r.status != 200:
                    detail = ""
                    if r.status in (401, 403):
                        snippet = (await r.content.read(2048)).lower()
                        for marker, label in [
                            (b"captcha", "challenge"),
                            (b"verify you are human", "challenge"),
                            (b"subscription required", "subscription_required"),
                            (b"sign in to access", "login_required"),
                        ]:
                            if marker in snippet:
                                detail = " " + label
                                break
                    raise SourceFailure(
                        f"{current.origin()}{current.path} HTTP {r.status}" + detail
                    )
                if r.headers.get("Content-Encoding", "identity").lower() not in (
                    "",
                    "identity",
                    "gzip",
                ):
                    raise SourceFailure("unsupported_content_encoding")
                if r.content_length is not None and r.content_length > limit:
                    raise SourceFailure("document_too_large")
                yield r
                return
        raise SourceFailure("too_many_redirects")

    async def read(self, source, url, *, path=None, headers=None, raw=False):
        gate = self.gates[source]
        limit = self.settings.max_bytes if path else 2 * 1024**2
        for attempt in range(self.settings.retries + 1):
            try:
                async with gate.sem:
                    await gate.pace()
                    async with self.response(source, url, headers, limit) as r:
                        total = wire = 0
                        decoder = (
                            zlib.decompressobj(16 + zlib.MAX_WBITS)
                            if r.headers.get("Content-Encoding", "").lower() == "gzip"
                            else None
                        )
                        data = bytearray()
                        with path.open("wb") if path else nullcontext() as handle:
                            async for chunk in r.content.iter_chunked(65536):
                                wire += len(chunk)
                                if wire > limit:
                                    raise SourceFailure("document_too_large")
                                if decoder:
                                    chunk = decoder.decompress(chunk, limit - total + 1)
                                total += len(chunk)
                                if total > limit:
                                    raise SourceFailure("document_too_large")
                                if handle:
                                    handle.write(chunk)
                                else:
                                    data.extend(chunk)
                            if decoder and (not decoder.eof or decoder.unused_data):
                                raise SourceFailure("invalid_gzip_content")
                        if path:
                            return r.content_type, str(
                                r.url.with_query(None).with_fragment(None)
                            )
                        if raw:
                            return bytes(data)
                        try:
                            return json.loads(data)
                        except (UnicodeError, ValueError) as exc:
                            raise SourceFailure("invalid_metadata") from exc
            except (aiohttp.ClientError, TimeoutError, Transient, OSError) as exc:
                if attempt == self.settings.retries:
                    raise SourceFailure(
                        str(exc) if isinstance(exc, Transient) else type(exc).__name__
                    ) from None
                self.counts[source, "retry"] += 1
                await asyncio.sleep(
                    max(getattr(exc, "delay", 0), random.uniform(0.1, 0.4) * 2**attempt)
                )
