from pathlib import Path
from .paper_download.service import PaperService
from .paper_download.settings import Settings


class PaperDownloader(PaperService):
    def __init__(self, output):
        super().__init__(Settings(root=output / "documents", deadline=100))

    async def download(self, doi):
        result = await self.get(doi)
        if result["state"] != "COMPLETED":
            raise ValueError(result.get("reason") or result["state"])
        md = next(a for a in result["artifacts"] if a["format"] == "md")
        original = next(a for a in result["artifacts"] if a["sha256"] == md["parent"])
        return Path(md["path"]), md["sha256"], original
