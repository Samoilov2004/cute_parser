import hashlib
import io
from contextlib import redirect_stdout
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

from openpyxl import Workbook, load_workbook

import main
from src.cellosaurus import RegisteredCellLine
from src.interface import read_doi_list
from src.models import Measurement, Paper, Virus
from src.run_store import RunStore


class FixtureDownloader:
    def __init__(self, directory):
        self.directory = directory

    async def __aenter__(self):
        return self

    async def __aexit__(self, *exc):
        pass

    async def download(self, doi):
        path = self.directory / f"{doi.split('/')[-1]}.md"
        path.write_text(
            "| Compound | IC50 (uM), Vero |\n| --- | --- |\n| Ethanol | 12 |"
        )
        return path, hashlib.sha256(path.read_bytes()).hexdigest(), {"format": "html"}


class CLIModeTests(TestCase):
    def test_reads_doi_column_from_excel(self):
        with TemporaryDirectory() as work:
            path = Path(work) / "dois.xlsx"
            book = Workbook()
            book.active.append(["Title", "DOI"])
            book.active.append(["One", "https://doi.org/10.1234/ONE"])
            book.active.append(["Duplicate", "10.1234/one"])
            book.active.append(["Two", "10.1234/two"])
            book.save(path)
            book.close()
            self.assertEqual(read_doi_list(path), ("10.1234/one", "10.1234/two"))

    def test_list_mode_skips_chembl_and_resumes_without_the_input_file(self):
        with TemporaryDirectory() as work:
            root = Path(work)
            output = root / "output"
            source = root / "dois.csv"
            source.write_text(
                "Name,DOI\nOne,https://doi.org/10.1234/ONE\nDuplicate,10.1234/one\nTwo,10.1234/two\n"
            )
            self.assertEqual(read_doi_list(source), ("10.1234/one", "10.1234/two"))

            def extract(doi, document, structures):
                row = Measurement(
                    "Qwen",
                    doi,
                    doi,
                    "Ethanol",
                    "CCO",
                    "Vero",
                    "=",
                    12,
                    "12",
                    "uM",
                    "L3:C2",
                    "Fixture",
                )
                return [row], "measurements", {"rejected": []}

            with (
                patch.object(main, "use_project_python"),
                patch("src.qwen_extractor.fingerprint", return_value="fixture"),
                patch("src.virus_taxonomy.resolve", side_effect=AssertionError),
                patch("src.pipeline.ChEMBLSource.collect", side_effect=AssertionError),
                patch("src.pipeline.collect_compound_cc50", side_effect=AssertionError),
                patch("src.pipeline.StructureLookup", side_effect=AssertionError),
                patch("src.pipeline.PaperDownloader", FixtureDownloader),
                patch("src.pipeline.Cellosaurus") as registry,
                patch(
                    "src.pipeline.QwenExtractor.extract", side_effect=extract
                ) as qwen,
                patch.object(sys, "argv", ["main.py", "--max-papers", "1"]),
                patch(
                    "builtins.input",
                    side_effect=[
                        "2",
                        str(output),
                        "",
                        str(source),
                        "1",
                        "",
                        "2",
                        str(output),
                        "",
                        "",
                        "",
                    ],
                ),
            ):
                registry.return_value.confirm.return_value = RegisteredCellLine("Vero", "CVCL_0059")
                registry.return_value.profile.return_value = ("Vero", {})
                self.assertEqual(main.main(), 0)
                self.assertEqual(qwen.call_count, 1)
                source.unlink()
                self.assertEqual(main.main(), 0)
                self.assertEqual(
                    [call.args[0] for call in qwen.call_args_list],
                    ["10.1234/one", "10.1234/two"],
                )
            with RunStore(output).open() as store:
                self.assertEqual(store.counts(), {"done": 2})
                self.assertEqual(len(list(store.measurements())), 2)
            book = load_workbook(output / "measurements.xlsx", read_only=True)
            try:
                self.assertEqual(book.sheetnames, ["only_IC50", "cell_lines", "errors"])
            finally:
                book.close()

    def test_database_only_search_does_not_use_model_or_article_queue(self):
        with TemporaryDirectory() as work:
            folder = Path(work)
            row = Measurement(
                "ChEMBL", "fixture", "10.1234/assay", "Ethanol", "CCO",
                "Vero", "=", 12, "12", "uM", "", "Fixture", compound_id="CHEMBL1",
            )
            virus = Virus("123", "Example virus", [], [])
            transcript = io.StringIO()
            with (
                patch.object(main, "use_project_python"),
                patch("src.virus_taxonomy.resolve", return_value=virus),
                patch("src.pipeline.ChEMBLSource.collect", return_value=[row]) as collect,
                patch("src.pipeline.collect_compound_cc50") as collect_cc50,
                patch("src.pipeline.CollectionPipeline.discover_candidates", side_effect=AssertionError),
                patch("src.qwen_extractor.fingerprint", side_effect=AssertionError),
                patch("src.pipeline.QwenExtractor", side_effect=AssertionError),
                patch("src.pipeline.PaperDownloader", side_effect=AssertionError),
                patch("src.pipeline.Cellosaurus") as registry,
                patch.object(sys, "argv", ["main.py"]),
                patch("builtins.input", side_effect=[
                    "1", "123", str(folder), "", "2", "2",
                    "1", "123", str(folder), "", "",
                ]),
                redirect_stdout(transcript),
            ):
                registry.return_value.confirm.return_value = RegisteredCellLine("Vero", "CVCL_0059")
                registry.return_value.profile.return_value = ("Vero", {})
                self.assertEqual(main.main(), 0)
                self.assertEqual(main.main(), 0)
                collect.assert_called_once()
                self.assertEqual(collect_cc50.call_count, 2)
            with RunStore(folder).open() as store:
                self.assertEqual(store.get("settings")["use_llm"], False)
                self.assertIsNone(store.get("settings")["model"])
                self.assertEqual(store.counts(), {})
            summary = json.loads((folder / "run_summary.json").read_text())
            self.assertFalse(summary["article_annotation_enabled"])
            book = load_workbook(folder / "measurements.xlsx", read_only=True)
            try:
                self.assertEqual(len(list(book["only_IC50"].values)), 2)
                self.assertEqual(len(list(book["cell_lines"].values)), 2)
            finally:
                book.close()

    def test_virus_search_shows_discovered_count_before_asking_for_limit(self):
        class FixturePipeline:
            def __init__(self, config, store):
                self.store = store

            def discover(self):
                with self.store.db:
                    self.store.queue(
                        [Paper("10.1234/one", "", 0), Paper("10.1234/two", "", 1)]
                    )
                return {"unique_dois": 2}

            async def run(self, *, prepared, max_papers):
                assert prepared and max_papers == 1

        with TemporaryDirectory() as directory:
            prompts = iter(["1", "123", directory, "", "", "", "", "1"])
            transcript = io.StringIO()

            def ask(message):
                transcript.write(message + "\n")
                return next(prompts)

            with (
                patch.object(main, "use_project_python"),
                patch(
                    "src.virus_taxonomy.resolve",
                    return_value=Virus("123", "Example virus", [], []),
                ),
                patch("src.qwen_extractor.fingerprint", return_value="fixture"),
                patch("src.pipeline.CollectionPipeline", FixturePipeline),
                patch.object(sys, "argv", ["main.py"]),
                patch("builtins.input", side_effect=ask),
                redirect_stdout(transcript),
            ):
                self.assertEqual(main.main(), 0)
        rendered = transcript.getvalue()
        self.assertRegex(
            rendered,
            r"Workflow\n\s*1\s+Search by virus TaxID[^\n]*\n[^\n]*\n\s*2\s+Process a DOI list",
        )
        self.assertIn("Use this folder for a new run?", rendered)
        self.assertIn("Workflow  Search by virus TaxID", rendered)
        self.assertLess(
            rendered.index("https://www.ncbi.nlm.nih.gov/datasets/taxonomy/"),
            rendered.index("Virus NCBI TaxID"),
        )
        self.assertRegex(rendered, r"Unique DOIs\s+2")
        self.assertRegex(rendered, r"Pending papers\s+2")
        self.assertLess(rendered.index("Unique DOIs"), rendered.index("How many of"))
