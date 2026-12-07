import asyncio
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase
from unittest.mock import patch

from src.export_excel import ExcelExporter
from src.files import RunDirectoryUnavailable
from src.models import RunConfig
from src.pipeline import CollectionPipeline
from src.run_store import RunStore


class MissingOutputDirectoryTests(TestCase):
    def test_export_reports_missing_folder_before_reading_measurements(self):
        with TemporaryDirectory() as work:
            folder = Path(work) / "missing"
            store = SimpleNamespace(directory=folder)
            with self.assertRaisesRegex(RunDirectoryUnavailable, "run.sqlite3"):
                ExcelExporter().write(store)

    def test_export_explains_a_folder_moved_during_workbook_creation(self):
        with TemporaryDirectory() as work:
            folder = Path(work) / "run"
            moved = Path(work) / "moved"
            folder.mkdir()

            def measurements():
                folder.rename(moved)
                return ()

            store = SimpleNamespace(
                directory=folder, measurements=measurements, paper_errors=lambda: (),
            )
            with self.assertRaises(RunDirectoryUnavailable):
                ExcelExporter().write(store)
            self.assertFalse((moved / "measurements.xlsx").exists())
            self.assertFalse(folder.exists())

    def test_downloader_stops_instead_of_deferring_the_remaining_queue(self):
        with TemporaryDirectory() as work:
            folder = Path(work) / "run"
            moved = Path(work) / "moved"
            calls = []

            class MovingDownloader:
                def __init__(self, path):
                    self.path = path

                async def __aenter__(self):
                    return self

                async def __aexit__(self, *exc):
                    pass

                async def download(self, doi):
                    calls.append(doi)
                    self.path.rename(moved)
                    raise FileNotFoundError(self.path)

            dois = ("10.1234/one", "10.1234/two")
            config = RunConfig(None, folder / "model", folder, input_dois=dois)
            with RunStore(folder).open() as store, patch(
                "src.pipeline.PaperDownloader", MovingDownloader
            ):
                store.configure(config, "fixture")
                with self.assertRaises(RunDirectoryUnavailable):
                    asyncio.run(CollectionPipeline(config, store).run())
            self.assertEqual(calls, [dois[0]])
            with RunStore(moved).open() as restored:
                self.assertEqual(restored.counts(), {"queued": 2})
                self.assertEqual(list(restored.paper_errors()), [])
