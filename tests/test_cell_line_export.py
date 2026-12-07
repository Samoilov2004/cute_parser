from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase

from openpyxl import load_workbook

from src.export_excel import ExcelExporter


class Profiles:
    def profile(self, accession):
        return "A-549", {
            "category": "Cancer cell line",
            "species-list": [{"accession": "9606", "label": "Homo sapiens (Human)"}],
            "derived-from-site-list": [{"site": {"value": "Lung"}}],
            "disease-list": [{"label": "Lung adenocarcinoma"}],
        }


def measurement(endpoint, *, accession="", evidence="", smiles="CCO", compound="Ethanol"):
    return {
        "source": "Qwen", "record_id": f"{compound}:{endpoint}",
        "doi": "10.1234/fixture", "compound": compound, "smiles": smiles,
        "endpoint": endpoint, "cell": "A549", "value_uM": 12,
        "relation": "=", "cell_line_id": accession, "cell_line_evidence": evidence,
        "location": "L4:C2", "evidence": "",
    }


class CellLineExportTests(TestCase):
    def test_check_flag_and_bilingual_profiles(self):
        validated = {"accession": "CVCL_0023", "evidence": "L2:C2 (column header)"}
        rows = [
            measurement("IC50", **validated), measurement("CC50"),
            measurement("IC50", **validated, smiles="CC", compound="Ethane"),
            measurement("CC50", **validated, smiles="CC", compound="Ethane"),
        ]
        with TemporaryDirectory() as work:
            folder = Path(work)
            store = SimpleNamespace(directory=folder,
                                    measurements=lambda: iter(rows), paper_errors=lambda: ())
            ExcelExporter().write(store, cell_registry=Profiles())
            book = load_workbook(folder / "measurements.xlsx")
            try:
                self.assertEqual(
                    book.sheetnames, ["IC50_CC50", "only_IC50", "only_CC50", "cell_lines", "errors"]
                )
                main = list(book["IC50_CC50"].values)
                self.assertEqual(main[0][-1], "is_checked")
                self.assertIs(main[1][-1], False)
                self.assertIs(main[2][-1], True)
                _, profile = list(book["cell_lines"].values)
                self.assertEqual(profile[:2], ("A549", "CVCL_0023"))
                self.assertIn("опухолевая клеточная линия", profile[2])
                self.assertIn("аденокарцинома лёгкого", profile[2])
                self.assertIn("lung adenocarcinoma", profile[3])
                self.assertEqual(book["cell_lines"]["E2"].hyperlink.target,
                                 "https://www.cellosaurus.org/CVCL_0023")
            finally:
                book.close()
