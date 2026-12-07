"""Atomically publish a complete file or JSON snapshot."""

from contextlib import contextmanager
import json
from pathlib import Path
from tempfile import NamedTemporaryFile


class RunDirectoryUnavailable(OSError):
    def __init__(self, path):
        super().__init__(
            f"The output directory moved or is unavailable. Restore {path} "
            "or select the folder containing run.sqlite3 and resume the run."
        )


@contextmanager
def atomic_output(path):
    """Publish a complete file in one rename, even when two runs overlap."""
    with NamedTemporaryFile(
        dir=path.parent, suffix=path.suffix, delete=False
    ) as handle:
        temporary = Path(handle.name)
    try:
        yield temporary
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def save(path, data):
    with atomic_output(path) as temporary:
        temporary.write_text(
            json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8"
        )


def load(path, default=None):
    if path.exists():
        return json.loads(path.read_text())
    return default
