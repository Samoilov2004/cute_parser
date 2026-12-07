"""Optional extraction via an explicitly configured local GROBID installation."""

import asyncio
from ipaddress import ip_address
from pathlib import Path
from urllib.parse import urlsplit
import aiohttp
from .settings import SourceFailure


async def fulltext(pdf: Path, endpoint: str, dest: Path, max_bytes: int):
    origin = urlsplit(endpoint)
    if (
        origin.scheme not in ("http", "https")
        or origin.username
        or origin.password
        or origin.query
        or origin.fragment
    ):
        raise SourceFailure("invalid_grobid_endpoint")
    # This is a trusted local processor, never a URL from a paper or provider response.
    try:
        local = ip_address(origin.hostname or "").is_loopback
    except ValueError:
        local = False
    if not local:
        raise SourceFailure("grobid_requires_local_ip")
    async with aiohttp.ClientSession(
        timeout=aiohttp.ClientTimeout(total=30), trust_env=False, auto_decompress=False
    ) as session:
        with pdf.open("rb") as src:
            form = aiohttp.FormData()
            form.add_field(
                "input", src, filename="paper.pdf", content_type="application/pdf"
            )
            try:
                async with session.post(
                    endpoint.rstrip("/") + "/api/processFulltextDocument",
                    data=form,
                    allow_redirects=False,
                ) as r:
                    if r.status != 200:
                        raise SourceFailure(f"grobid_http_{r.status}")
                    size = 0
                    with dest.open("wb") as out:
                        async for chunk in r.content.iter_chunked(65536):
                            size += len(chunk)
                            if size > max_bytes:
                                raise SourceFailure("grobid_response_too_large")
                            out.write(chunk)
            except (aiohttp.ClientError, asyncio.TimeoutError) as exc:
                raise SourceFailure("grobid_unavailable") from exc
