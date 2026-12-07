from dataclasses import replace
import hashlib
from pathlib import Path
import tempfile
import unittest

from openpyxl import load_workbook

from src.document_parser import DocumentParser
from src.export_excel import ExcelExporter
from src.json_sampler import GRAMMAR, decision_grammar
from src.models import Measurement, Paper, Virus
from src.qwen_extractor import QwenExtractor, candidate_slots
from src.run_store import RunStore


class EndpointTests(unittest.TestCase):
    def test_extract_both_endpoints_and_reject_swapped_columns(self):
        doi = "10.1234/paired"
        text = b"| Compound | IC50 (uM) in Vero | CC50 (uM) in Vero |\n| --- | --- | --- |\n| Drug A | 2 | >50 |"
        with tempfile.TemporaryDirectory() as work:
            source = Path(work) / "article.md"
            source.write_bytes(text)
            document = DocumentParser().read(source, hashlib.sha256(text).hexdigest())
        response = '{"verdict":"measurements","rows":[[1,"IC50","Drug A","Vero","uM",""],[2,"CC50","Drug A","Vero","uM",""],[2,"IC50","Drug A","Vero","uM",""]]}'
        self.assertIsNotNone(GRAMMAR.fullmatch(response))
        import json

        rows, _, audit = QwenExtractor.parse(
            doi, document, {"drug a": "C"}, json.loads(response)
        )
        self.assertEqual(
            [(r.endpoint, r.value_uM, r.relation) for r in rows],
            [("IC50", 2, "="), ("CC50", 50, ">")],
        )
        self.assertEqual(audit["rejected"][0]["location"], "L3:C3")

    def test_host_cell_ic50_is_excluded_before_model_invocation(self):
        text = b"| Compound | IC50 (uM) in Vero | CC50 (uM) in Vero |\n| --- | --- | --- |\n| Drug A | 2 | >50 |\nIC50, 50% inhibition of cell proliferation."
        with tempfile.TemporaryDirectory() as work:
            source = Path(work) / "article.md"
            source.write_bytes(text)
            document = DocumentParser().read(source, hashlib.sha256(text).hexdigest())
        candidates = candidate_slots(document)
        self.assertEqual(candidates, {2: {"CC50"}})
        grammar = decision_grammar(candidates.values())
        self.assertIsNotNone(
            grammar.fullmatch(
                '{"verdict":"measurements","decisions":[["CC50","Drug A","Vero","uM",""]]}'
            )
        )
        self.assertIsNone(
            grammar.fullmatch(
                '{"verdict":"measurements","decisions":[["IC50","Drug A","Vero","uM",""]]}'
            )
        )
        self.assertIsNone(
            grammar.fullmatch('{"verdict":"no_data","decisions":[null,null]}')
        )

    def test_table_context_recovers_cell_and_rejects_other_virus(self):
        text = b"Inhibitory effect of Drug A on VACV\n| Cells | IC50 (uM) | CC50 (uM) |\n| --- | --- | --- |\n| Vero | 2 | >50 |\nInhibitory effect of Drug A on MPXV\n| Strains | IC50 (uM) |\n| --- | --- |\n| ROC | 8 |"
        with tempfile.TemporaryDirectory() as work:
            source = Path(work) / "article.md"
            source.write_bytes(text)
            document = DocumentParser().read(source, hashlib.sha256(text).hexdigest())
        rows, _, audit = QwenExtractor.parse(
            "10.1234/paired",
            document,
            {"drug a": "C"},
            {
                "verdict": "measurements",
                "rows": [
                    [1, "IC50", "label", "MPXV-WA", "uM", ""],
                    [2, "CC50", "label", "VACV", "uM", ""],
                    [3, "IC50", "Drug A", "VACV", "uM", ""],
                ],
            },
            Virus("10245", "Vaccinia virus", ["Vaccinia virus", "VACV"], ["10245"]),
        )
        self.assertEqual(
            [(row.cell, row.compound) for row in rows], [("Vero", "Drug A")] * 2
        )
        self.assertIn("different virus", audit["rejected"][0]["reason"])

    def test_workbook_joins_only_comparable_cc50_and_records_errors(self):
        doi = "10.1234/paired"
        ic = Measurement(
            "Qwen", "i", doi, "Drug A", "C", "Vero", "=", 2, "2", "uM", "L3:C2", "quote"
        )
        ic_unpaired = replace(ic, record_id="i2", cell="BSC-1")
        cc = replace(
            ic,
            record_id="c",
            endpoint="CC50",
            relation=">",
            value_uM=50,
            raw_value="50",
            location="L3:C3",
        )
        unrelated_cc = replace(cc, record_id="c2", doi="10.1234/other", value_uM=20)
        with tempfile.TemporaryDirectory() as work:
            directory = Path(work)
            with RunStore(directory).open() as store:
                with store.db:
                    store.insert([ic, ic_unpaired, cc, unrelated_cc])
                    store.queue([Paper("10.1234/failure", "Paper", 0)])
                store.failed(
                    "10.1234/failure",
                    ValueError("Malformed response"),
                    "Qwen extraction",
                )
                ExcelExporter().write(store)
            book = load_workbook(directory / "measurements.xlsx")
            self.assertEqual(
                book.sheetnames, ["IC50_CC50", "only_IC50", "only_CC50", "cell_lines", "errors"]
            )
            main = list(book.worksheets[0].values)
            self.assertNotIn("Reported value", main[0])
            self.assertEqual(
                [(row[5], row[6]) for row in main[1:]], [(50, ">"), (None, None)]
            )
            cc50_sheet = book["only_CC50"]
            self.assertEqual(
                list(cc50_sheet.values), [("Download CC50 data from ChEMBL",)]
            )
            self.assertEqual(
                cc50_sheet["A1"].hyperlink.target,
                "https://www.ebi.ac.uk/chembl/explore/activities/QUERYSTRING:standard_type%3ACC50",
            )
            self.assertIn("Malformed response", list(book["errors"].values)[1])
            book.close()

    def test_incomplete_measurements_are_written_to_errors_only(self):
        ic50 = Measurement(
            "ChEMBL",
            "i",
            "10.1234/paired",
            "Drug A",
            "C",
            "Vero",
            "=",
            2,
            "2",
            "uM",
            "L3:C2",
            "quote",
        )
        no_cell = replace(ic50, record_id="i2", cell="  ")
        no_smiles = replace(
            ic50, record_id="c", endpoint="CC50", smiles="", compound=""
        )
        placeholder = replace(ic50, record_id="c2", endpoint="CC50", cell="unknown")
        with tempfile.TemporaryDirectory() as work:
            directory = Path(work)
            with RunStore(directory).open() as store:
                with store.db:
                    store.insert([ic50, no_cell, no_smiles, placeholder])
                ExcelExporter().write(store)
            book = load_workbook(directory / "measurements.xlsx", read_only=True)
            self.assertEqual(len(list(book["IC50_CC50"].values)), 2)
            self.assertEqual(len(list(book["only_IC50"].values)), 2)
            self.assertEqual(len(list(book["only_CC50"].values)), 1)
            stages = [row[3] for row in list(book["errors"].values)[1:]]
            self.assertCountEqual(stages, ["cell line", "cell line", "structure"])
            book.close()

    def test_qwen_allows_verified_name_and_rejects_missing_cell(self):
        text = b"| Compound | IC50 (uM) in Vero |\n| --- | --- |\n| Drug A | 2 |"
        with tempfile.TemporaryDirectory() as work:
            source = Path(work) / "article.md"
            source.write_bytes(text)
            document = DocumentParser().read(source, hashlib.sha256(text).hexdigest())
        rows, _, audit = QwenExtractor.parse(
            "10.1234/paired",
            document,
            {},
            {
                "verdict": "measurements",
                "rows": [[1, "IC50", "Drug A", "Vero", "uM", ""]],
            },
        )
        self.assertEqual([(row.compound, row.smiles) for row in rows], [("Drug A", "")])
        self.assertEqual(audit["rejected"], [])
        text = text.replace(b" in Vero", b"")
        with tempfile.TemporaryDirectory() as work:
            source = Path(work) / "article.md"
            source.write_bytes(text)
            document = DocumentParser().read(source, hashlib.sha256(text).hexdigest())
        rows, _, audit = QwenExtractor.parse(
            "10.1234/paired",
            document,
            {"drug a": "C"},
            {
                "verdict": "measurements",
                "rows": [[1, "IC50", "Drug A", "cell", "uM", ""]],
            },
        )
        self.assertEqual(rows, [])
        self.assertIn("cell line", audit["rejected"][0]["reason"])
