from contextlib import redirect_stdout
import io
import os
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import time
from unittest import TestCase
from unittest.mock import Mock, patch

from rich.console import Console

from src.chembl_client import ChEMBLSnapshotDownloader
from src.chembl_toxicity import collect_compound_cc50
from src.interface import configure_logging
from src.models import RunConfig, Virus
from src.network import SourceError
from src.pipeline import CollectionPipeline
from src.run_store import RunStore

ANSI = re.compile(r"\x1b\[[0-?]*[ -/]*[@-~]")


class SearchProgressTests(TestCase):
    def test_assay_and_compound_batches_share_live_progress_with_eta(self):
        for terminal in (True, False):
            with self.subTest(terminal=terminal), TemporaryDirectory() as work:
                folder = Path(work)
                transcript = io.StringIO()
                console = Console(
                    file=transcript, force_terminal=terminal, force_interactive=terminal, width=120
                )
                downloader = ChEMBLSnapshotDownloader(Mock())
                downloader.api.net.json.return_value = {}
                virus = Virus("123", "Example virus", [], [])

                def discover(*args):
                    assays = {f"CHEMBL{i}": {} for i in range(26)}
                    downloader.api.assays.update(assays)
                    return sorted(assays)

                rows = [
                    {
                        "source": "ChEMBL", "endpoint": "IC50", "compound_id": f"CHEMBL{i}",
                        "smiles": "CCO", "cell": "Vero", "compound": "Ethanol",
                    }
                    for i in range(13)
                ]

                def pages(resource, params):
                    if terminal and resource == "activity":
                        time.sleep(0.15)
                    return []

                def cc50_records(compounds):
                    if len(compounds) == 1:
                        raise SourceError("fixture failure")
                    yield list(compounds), []

                with (
                    patch.dict(os.environ, {"TERM": "xterm"}),
                    redirect_stdout(transcript),
                    patch("src.interface.console", console),
                    patch.object(downloader.api, "discover", side_effect=discover),
                    patch.object(downloader.api, "pages", side_effect=pages),
                    patch("src.chembl_toxicity.ChEMBLToxicity") as matcher,
                ):
                    configure_logging(folder)
                    result = downloader.fetch(virus, folder)
                    matcher.return_value.records.side_effect = cc50_records
                    collect_compound_cc50(folder / "enrichment", virus, rows)

                rendered = ANSI.sub("", transcript.getvalue())
                logfile = (folder / "logs/run.log").read_text()
                self.assertEqual(result["assays"], 26)
                self.assertIn("ChEMBL assay download attempted 26 assays", logfile)
                self.assertIn("Checked 12/13 compounds, 0 CC50 records, 1 deferred", logfile)
                if terminal:
                    self.assertRegex(rendered, r"ChEMBL assays\s+.*26/26 ETA")
                    self.assertRegex(rendered, r"ChEMBL CC50\s+.*13/13 ETA")
                    self.assertIn("12 checked · 0 CC50 · 1 deferred", rendered)
                    self.assertNotIn("Checked 12/13 compounds", rendered)
                    self.assertIn("\r", transcript.getvalue())
                else:
                    self.assertNotIn("\x1b", transcript.getvalue())
                    self.assertIn("Checked 12/13 compounds", rendered)

    def test_doi_search_shows_active_source_while_it_waits(self):
        with TemporaryDirectory() as work:
            folder = Path(work)
            transcript = io.StringIO()
            console = Console(file=transcript, force_terminal=True, force_interactive=True, width=100)
            virus = Virus("123", "Example virus", [], [])

            class FixtureLiterature:
                def __init__(self, virus, network):
                    pass

                def sources(self):
                    def delayed():
                        time.sleep(0.25)
                        yield {"doi": "10.1234/one", "pmid": "123", "title": "Fixture"}
                    yield "crossref", delayed()
                    yield "pmc_sections", []

            with (
                patch.dict(os.environ, {"TERM": "xterm"}),
                redirect_stdout(transcript),
                patch("src.interface.console", console),
                patch("src.pipeline.LiteratureSource", FixtureLiterature),
                RunStore(folder).open() as store,
            ):
                configure_logging(folder)
                report = CollectionPipeline(
                    RunConfig(virus, None, folder), store
                ).discover_candidates()

            rendered = ANSI.sub("", transcript.getvalue())
            self.assertEqual(report["selected"], 1)
            self.assertGreater(rendered.count("Searching crossref for DOIs"), 1, repr(transcript.getvalue()))
            self.assertIn("Searching pmc_sections for DOIs", rendered)
            self.assertEqual(rendered.count("crossref found 1 unique DOIs"), 1)
            self.assertIn("crossref found 1 unique DOIs", (folder / "logs/run.log").read_text())
