"""Normalize publication identifiers across bibliographic sources."""

import re
from urllib.parse import unquote


def normalize_doi(value: str) -> str:
    value = value.strip()
    if re.match(r"^https?://(?:dx\.)?doi\.org/", value, re.I):
        value = unquote(
            re.sub(r"^https?://(?:dx\.)?doi\.org/", "", value, flags=re.I)
            .split("#")[0]
            .split("?")[0]
        )
    else:
        value = re.sub(r"^doi:\s*", "", value, flags=re.I)
    if len(value) > 1024 or not re.fullmatch(
        r"10\.\d{4,9}/[^\s\x00-\x1f\x7f]+", value, re.I
    ):
        raise ValueError("Invalid DOI")
    return value.casefold()
