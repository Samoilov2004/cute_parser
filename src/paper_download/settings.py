"""Public records and configurable limits for DOI acquisition."""

from dataclasses import dataclass, field
from pathlib import Path
import math
import tomllib

FORMATS = ("xml", "html", "pdf")


class SourceFailure(Exception):
    """Sanitized, attributable error. Never persist raw request headers or URLs."""


@dataclass(frozen=True)
class Candidate:
    url: str
    fmt: str
    version: str = "unknown"
    license: str = ""


@dataclass
class Metadata:
    doi: str
    title: str = ""
    pmcid: str = ""


@dataclass(frozen=True)
class ProviderConfig:
    enabled: bool = True
    priority: int = 10
    timeout: float = 12
    concurrency: int = 3
    rps: float = 3
    usd_per_request: float | None = None

    def __post_init__(self):
        if self.usd_per_request is not None and not (
            0 <= self.usd_per_request < math.inf
        ):
            raise ValueError("Invalid request cost")
        if not (
            0 < self.timeout <= 300
            and 0 < self.rps <= 1000
            and 1 <= self.concurrency <= 128
            and self.priority >= 0
        ):
            raise ValueError("Invalid provider limits")


@dataclass
class Settings:
    root: Path = Path("runs/doi-documents")
    concurrency: int = 8
    host_concurrency: int = 3
    host_rps: float = 3
    deadline: float = 60
    hedge: float = 0.6
    max_bytes: int = 32 * 1024**2
    search_ttl: int = 86400
    metadata_ttl: int = 604800
    retries: int = 2
    providers: dict[str, ProviderConfig] = field(default_factory=dict)

    @classmethod
    def load(cls, path=None):
        data = tomllib.loads(path.read_text()) if path else {}
        options = dict(data.get("download", {}))
        if "root" in options:
            options["root"] = Path(options["root"])
        return cls(
            **options,
            providers={
                k: ProviderConfig(**v) for k, v in data.get("providers", {}).items()
            },
        )

    def __post_init__(self):
        if not (
            1 <= self.concurrency <= 128
            and 1 <= self.host_concurrency <= 128
            and 0 < self.host_rps <= 1000
            and 0 < self.deadline <= 3600
            and math.isfinite(self.hedge)
            and 0 <= self.hedge <= 30
            and 1024 <= self.max_bytes <= 256 * 1024**2
            and 0 <= self.retries <= 5
            and min(self.search_ttl, self.metadata_ttl) > 0
        ):
            raise ValueError("Invalid download limits")
