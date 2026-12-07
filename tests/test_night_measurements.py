from dataclasses import replace
from unittest import TestCase
from unittest.mock import Mock

from src.models import Measurement
from src.reconcile import deduplicate
from src.structure_lookup import StructureLookup


class NightMeasurementTests(TestCase):
    def setUp(self):
        self.base = Measurement(
            "ChEMBL",
            "1",
            "10.1234/paired",
            "Drug A",
            "C",
            "Vero",
            "<",
            2.0,
            "2",
            "uM",
            "activity/1",
            "48 hours",
        )

    def test_merge_one_cross_source_match_with_both_provenance_records(self):
        from dataclasses import asdict

        qwen = replace(self.base, source="Qwen", record_id="2", location="L3:C2")
        merged = deduplicate([asdict(self.base), asdict(qwen)])
        self.assertEqual(len(merged), 1)
        self.assertEqual(merged[0]["source"], "ChEMBL + Qwen")
        self.assertIn("ChEMBL:1", merged[0]["record_id"])
        self.assertIn("Qwen:2", merged[0]["record_id"])

    def test_do_not_collapse_independent_assays_or_ambiguous_repeats(self):
        from dataclasses import asdict

        qwen = replace(self.base, source="Qwen", record_id="2", evidence="24 hours")
        self.assertEqual(len(deduplicate([asdict(self.base), asdict(qwen)])), 2)
        qwen = replace(qwen, evidence="48 hours")
        replicate = replace(self.base, record_id="3")
        self.assertEqual(
            len(deduplicate([asdict(self.base), asdict(replicate), asdict(qwen)])), 3
        )

    def test_name_is_preserved_if_pubchem_returns_unconfirmed_stereo(self):
        molecule = replace(self.base, smiles="", compound="resveratrol")
        network = Mock()
        network.json.return_value = {
            "PropertyTable": {
                "Properties": [
                    {"CID": 445154, "SMILES": "Oc1ccc(/C=C/c2cc(O)cc(O)c2)cc1"}
                ]
            }
        }
        document = Mock(lines=["Resveratrol was purchased from the vendor."])
        self.assertEqual(
            list(StructureLookup(network).enrich([molecule], document)), [molecule]
        )

    def test_reported_cid_links_to_a_structure_with_source(self):
        molecule = replace(self.base, smiles="", compound="ethanol")
        network = Mock()
        network.json.return_value = {
            "PropertyTable": {"Properties": [{"CID": 702, "SMILES": "CCO"}]}
        }
        document = Mock(lines=["Reagent ethanol (PubChem CID 702)."])
        result = next(StructureLookup(network).enrich([molecule], document))
        self.assertEqual(result.smiles, "CCO")
        self.assertTrue(result.structure_source.endswith("/702"))

    def test_compound_cc50_collection_reuses_completed_batches(self):
        from dataclasses import asdict
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from unittest.mock import patch

        from src.chembl_toxicity import collect_compound_cc50
        from src.files import load
        from src.models import Virus

        base = replace(self.base, compound_id="CHEMBL123")
        toxicity = replace(base, record_id="2", endpoint="CC50")
        virus = Virus("1", "Test virus", [], [])
        with TemporaryDirectory() as work:
            path = Path(work)
            with patch("src.chembl_toxicity.ChEMBLToxicity") as matcher:
                matcher.return_value.records.return_value = iter(
                    [(["CHEMBL123"], [toxicity])]
                )
                collect_compound_cc50(path, virus, [asdict(base)])
                collect_compound_cc50(path, virus, [asdict(base)])
                matcher.return_value.records.assert_called_once_with(
                    {"CHEMBL123": {"C"}}
                )
            result = load(path / "chembl_cc50.json")
            self.assertEqual(result["molecules_checked"], ["CHEMBL123"])
            self.assertEqual(result["records"], [asdict(toxicity)])

    def test_numeric_columns_with_footnotes_and_subscripts_are_kept(self):
        import hashlib
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from src.document_parser import DocumentParser
        from src.qwen_extractor import candidate_slots, known_unit

        text = "| Compound | IC50a | CC₅₀b (µM) |\n| --- | --- | --- |\n| Drug A | 2 nM | >50 |"
        with TemporaryDirectory() as work:
            path = Path(work) / "article.md"
            path.write_text(text)
            document = DocumentParser().read(
                path, hashlib.sha256(text.encode()).hexdigest()
            )
        self.assertEqual(candidate_slots(document), {1: {"IC50"}, 2: {"CC50"}})
        self.assertEqual(known_unit(document.slots[1], document, "uM"), "nM")
        self.assertEqual(known_unit(document.slots[2], document, "nM"), "uM")

    def test_keep_column_compound_and_confirm_cell_from_assay(self):
        import hashlib
        from pathlib import Path
        from tempfile import TemporaryDirectory

        from src.document_parser import DocumentParser
        from src.qwen_extractor import QwenExtractor

        text = """## Viral Spread Assay
HeLa cells were used for this assay.
## Results
The effect of the measured signal on the readout.
| Test panel | Drug A / IC50 (uM) |
| --- | --- |
| Series A | 2 |
"""
        with TemporaryDirectory() as work:
            path = Path(work) / "article.md"
            path.write_text(text)
            document = DocumentParser().read(
                path, hashlib.sha256(text.encode()).hexdigest()
            )
        rows, _, audit = QwenExtractor.parse(
            "10.1234/paired",
            document,
            {},
            {
                "verdict": "measurements",
                "rows": [[1, "IC50", "Drug A", "cell", "uM", ""]],
            },
        )
        self.assertEqual(audit["rejected"], [])
        self.assertEqual(
            [(row.compound, row.cell) for row in rows], [("Drug A", "HeLa")]
        )

    def test_truncated_output_preserves_only_complete_decisions(self):
        from src.qwen_extractor import completed_decisions

        prefix = (
            '{"verdict":"measurements","decisions":[null,'
            '["IC50","Drug A","Vero","uM",""],["CC50","Drug B'
        )
        self.assertEqual(
            completed_decisions(prefix), [None, ["IC50", "Drug A", "Vero", "uM", ""]]
        )

    def test_context_reduction_keeps_table_labels_values_and_footnotes(self):
        import hashlib
        from pathlib import Path
        from tempfile import TemporaryDirectory

        from src.document_parser import DocumentParser
        from src.qwen_extractor import candidate_slots, compact_article

        text = "\n".join(
            [
                "# Title",
                "Introduction.",
                "Background.",
                *(["Unrelated paragraph."] * 6),
                "## Results",
                "Table caption",
                "| Compound | IC50 (uM) in Vero |",
                "| --- | --- |",
                "| Drug A | 2 |",
                "Measurement footnote.",
            ]
        )
        with TemporaryDirectory() as work:
            path = Path(work) / "article.md"
            path.write_text(text)
            document = DocumentParser().read(
                path, hashlib.sha256(text.encode()).hexdigest()
            )
        excerpt = compact_article(document, candidate_slots(document))
        for expected in (
            "## Results",
            "Table caption",
            "IC50 (uM) in Vero",
            "[V1]2",
            "Measurement footnote.",
        ):
            self.assertIn(expected, excerpt)
        self.assertNotIn("Unrelated paragraph.", excerpt)
