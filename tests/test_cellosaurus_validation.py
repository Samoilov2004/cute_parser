import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from src.cellosaurus import CellLineReview, Cellosaurus
from src.document_parser import DocumentParser
from src.qwen_extractor import QwenExtractor


def record(accession, name, *aliases):
    return {
        "accession-list": [{"type": "primary", "value": accession}],
        "name-list": [
            {"type": "identifier", "value": name},
            *({"type": "synonym", "value": value} for value in aliases),
        ],
    }


class FixtureRegistry:
    def json(self, url, params, missing):
        records = [
            record("CVCL_0059", "Vero"),
            record("CVCL_0574", "Vero C1008", "Vero E6", "E6", "Shared"),
            record("CVCL_0023", "A-549", "A549", "Shared"),
        ]
        return {"Cellosaurus": {"cell-line-list": records}}


def parse(source, values):
    with TemporaryDirectory() as work:
        path = Path(work) / "prepared.md"
        path.write_text(source)
        doc = DocumentParser().read(path, hashlib.sha256(path.read_bytes()).hexdigest())
        selections = [
            [key, "CC50" if "CC50" in slot.header else "IC50", "Ethanol", "Vero", "uM", ""]
            for key, slot in doc.slots.items() if slot.value in values
        ]
        return QwenExtractor.parse(
            "10.1234/fixture", doc, {"ethanol": "CCO"},
            {"verdict": "measurements", "rows": selections},
            cell_registry=Cellosaurus(FixtureRegistry()),
        )


class CellosaurusValidationTests(TestCase):
    def test_exact_synonyms_preserve_clone_and_report_collisions(self):
        registry = Cellosaurus(FixtureRegistry())
        self.assertEqual(registry.confirm("Vero").accession, "CVCL_0059")
        self.assertEqual(registry.confirm("Vero E6").accession, "CVCL_0574")
        with self.assertRaisesRegex(CellLineReview, "ambiguous"):
            registry.confirm("Shared")
        with self.assertRaisesRegex(CellLineReview, "No exact"):
            registry.confirm("Ver0 E6")

    def test_correct_line_is_grounded_in_header_and_not_model_label(self):
        rows, _, audit = parse(
            "Table 1. Values.\n"
            "| Compound | A549 cells / IC50 (uM) |\n"
            "| --- | --- |\n"
            "| Ethanol | 17 |\n", {"17"}
        )
        self.assertEqual(audit["rejected"], [])
        self.assertEqual((rows[0].cell, rows[0].cell_line_id), ("A549", "CVCL_0023"))
        self.assertEqual(rows[0].cell_line_evidence, "L2:C2 (column header)")

    def test_primary_cells_keep_the_description_without_a_registry_id(self):
        rows, _, audit = parse(
            "Table 1. Values.\n"
            "| Compound | primary human fibroblasts / IC50 (uM) |\n"
            "| --- | --- |\n"
            "| Ethanol | 17 |\n", {"17"}
        )
        self.assertEqual(audit["rejected"], [])
        self.assertEqual(rows[0].cell, "primary human fibroblasts")
        self.assertEqual(rows[0].cell_line_id, "")

    def test_missing_or_ambiguous_evidence_is_reviewed(self):
        for caption in ("Table 1. Values.", "Table 1. Values for A549 and Vero."):
            with self.subTest(caption=caption):
                rows, _, audit = parse(
                    caption + "\n| Compound | IC50 (uM) |\n| --- | --- |\n| Ethanol | 17 |\n",
                    {"17"},
                )
                self.assertEqual(rows, [])
                self.assertEqual(audit["rejected"][0]["stage"], "cell_line")

    def test_linked_antiviral_context_does_not_transfer_to_cc50(self):
        rows, _, audit = parse(
            "The activity against the assay marker was measured in A549 cells.\n"
            "Anti-AdV5 activity was measured in A549 cells. Results are given in Table 2.\n"
            "Table 2. Activity against AdV5 and cytotoxicity.\n"
            "| Compound | IC50 (uM) | CC50 (uM) |\n"
            "| --- | --- | --- |\n"
            "| Ethanol | 17 | 28 |\n", {"17", "28"}
        )
        self.assertEqual([(row.endpoint, row.cell) for row in rows], [("IC50", "A549")])
        self.assertEqual(audit["rejected"][0]["selection"]["endpoint"], "CC50")

    def test_prose_repeated_in_the_table_is_only_counted_once(self):
        rows, _, audit = parse(
            "Ethanol had IC50 = 17 uM.\n"
            "Table 1. Values.\n"
            "| Compound | Vero cells / IC50 (uM) |\n"
            "| --- | --- |\n"
            "| Ethanol | 17 |\n", {"17"}
        )
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0].location, "L5:C2")
        self.assertEqual(audit["stages"]["duplicate_prose_rows"], 1)
