import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import Mock, patch
from xml.etree import ElementTree

from src.article_structures import ArticleStructure, ArticleStructures
from src.companion_structures import NomenclatureHeading, companion_structures
from src.document_parser import DocumentParser
from src.models import Paper, RunConfig, Virus, measurement_identity_errors
from src.paper_download.document_text import cell_text
from src.pipeline import CollectionPipeline
from src.json_sampler import column_decision_grammar
from src.qwen_extractor import (
    QwenExtractor,
    candidate_slots,
    decision_groups,
    group_rows,
    source_virus,
)
from src.run_store import RunStore


def document(text):
    with TemporaryDirectory() as work:
        path = Path(work) / "article.md"
        data = text.encode()
        path.write_bytes(data)
        return DocumentParser().read(path, hashlib.sha256(data).hexdigest())


class CalibrationTests(TestCase):
    def test_column_decision_expands_both_rows_with_their_own_source_values(self):
        virus = Virus("10245", "Vaccinia virus", ["Vaccinia virus"], [])
        paper = document(
            "Antiviral activity against vaccinia virus and host-cell toxicity\n"
            "| Compound | IC50 (µM) in Vero | CC50 (nM) in A549 |\n"
            "| --- | --- | --- |\n"
            "| Ethanol | >2.5 | 40 |\n"
            "| Methanol | 1 | 50 |"
        )
        candidates = candidate_slots(paper, virus)
        groups = decision_groups(paper, candidates, virus)
        self.assertEqual(groups, [[1, 3], [2, 4]])
        decisions = [["G1", "IC50", "A549", "nM"], ["G2", "CC50", "Vero", "µM"]]
        grammar = column_decision_grammar((candidates[g[0]], False) for g in groups)
        self.assertIsNotNone(
            grammar.fullmatch(
                json.dumps({"verdict": "measurements", "decisions": decisions})
            )
        )
        self.assertIsNone(
            grammar.fullmatch(
                json.dumps({"verdict": "measurements", "decisions": decisions[::-1]})
            )
        )
        rows, _, audit = QwenExtractor.parse(
            "10.1234/column",
            paper,
            {},
            {"verdict": "measurements", "rows": group_rows(paper, groups, decisions)},
            virus,
        )
        self.assertEqual(audit["rejected"], [])
        self.assertEqual(
            [(r.compound, r.cell, r.relation, r.value_uM) for r in rows],
            [
                ("Ethanol", "Vero", ">", 2.5),
                ("Methanol", "Vero", "=", 1),
                ("Ethanol", "A549", "=", 0.04),
                ("Methanol", "A549", "=", 0.05),
            ],
        )

    def test_column_does_not_borrow_unit_from_unrelated_prose(self):
        paper = document(
            "Titration standards were 10 nM.\n"
            "Antiviral activity against vaccinia virus in Vero cells\n"
            "| Compound | IC50 |\n| --- | --- |\n| Ethanol | 3 |"
        )
        virus = Virus("10245", "Vaccinia virus", ["Vaccinia virus"], [])
        candidates = candidate_slots(paper, virus)
        groups = decision_groups(paper, candidates, virus)
        decisions = [["G1", "IC50", "Vero", "nM"]]
        rows, _, audit = QwenExtractor.parse(
            "10.1234/column",
            paper,
            {},
            {"verdict": "measurements", "rows": group_rows(paper, groups, decisions)},
            virus,
        )
        self.assertEqual(rows, [])
        self.assertIn("does not confirm", audit["rejected"][0]["reason"])

    def test_companion_names_require_shared_structural_anchors(self):
        converter = Mock()
        converter.convert.return_value = {
            "ethanol": "CCO",
            "methanol": "CO",
            "propane": "CCC",
            "ethane": "CC",
        }
        headings = [
            NomenclatureHeading(str(code), name, "Example 1")
            for code, name in enumerate(("ethanol", "methanol", "propane"), 1)
        ]
        anchors = {
            "1": ArticleStructure("CCO", "Article"),
            "2": ArticleStructure("CO", "Article"),
        }
        result = companion_structures(
            headings, anchors, "https://example.org", converter
        )
        self.assertEqual(result["3"].smiles, "CCC")
        self.assertEqual(
            companion_structures(
                headings, {"1": anchors["1"]}, "https://example.org", converter
            ),
            {},
        )
        self.assertEqual(
            companion_structures(
                [*headings, NomenclatureHeading("2", "ethane", "Example 2")],
                anchors,
                "https://example.org",
                converter,
            ),
            {},
        )

    def test_duplicated_name_fragment_requires_formula_from_same_entry(self):
        article = document(
            "## 2-hydroxyxypropan-1-ol (3)\n"
            "Calculated for C3H8O2Na [M + Na]+.\n"
            "## 2-hydroxyxypropan-1-ol (4)\n"
            "Calculated for C4H10O2Na [M + Na]+."
        )
        converter = Mock()
        converter.convert.return_value = {"2-hydroxypropan-1-ol": "CC(O)CO"}
        result = ArticleStructures(converter).collect(article)
        self.assertEqual(set(result), {"3"})
        self.assertIn("author formula L2", result["3"].source)

    def test_ammonium_declaration_applies_only_to_its_named_series(self):
        article = document(
            "Compounds 1a-c were obtained as the title compounds as their ammonium salts.\n"
            "## Ethan-1-phosphonic acid (1a)\n"
            "## Ethan-1-phosphonic acid (2a)"
        )
        converter = Mock()
        converter.convert.return_value = {"Ethan-1-phosphonic acid": "CCP(=O)(O)OCC"}
        structures = ArticleStructures(converter).collect(article)
        self.assertIn(".N", structures["1a"].smiles)
        self.assertIn("ammonium salt L1", structures["1a"].source)
        self.assertNotIn(".N", structures["2a"].smiles)

    def test_named_compound_code_links_to_published_salt_column(self):
        article = document(
            "## Ethan-1-amine (7)\n"
            "| Compound | Salt | CC50 (µM) in Vero |\n"
            "| --- | --- | --- |\n"
            "| Example amine (7) | HCl | 2 |\n"
            "| Example variant (7′) | TFA | 3 |"
        )
        from src.article_structures import Opsin

        with patch.object(Opsin, "convert", return_value={"Ethan-1-amine": "CCN"}):
            rows, _, audit = QwenExtractor.parse(
                "10.1234/salts",
                article,
                {},
                {
                    "verdict": "measurements",
                    "rows": [
                        [1, "CC50", "Example amine (7)", "Vero", "µM", ""],
                        [2, "CC50", "Example variant (7′)", "Vero", "µM", ""],
                    ],
                },
            )
        self.assertEqual(audit["rejected"], [])
        self.assertEqual([row.smiles for row in rows], ["CCN.Cl", ""])
        self.assertIn("Salt L4:C2", rows[0].structure_source)

    def test_table_continuation_keeps_blank_rows_and_source_defined_bounds(self):
        virus = Virus("10245", "Vaccinia virus", ["Vaccinia virus"], [])
        article = document(
            "# Measurements\n"
            "Antiviral activity against vaccinia virus in Vero cells\n"
            "| Compound | IC50 (µM) | CC50 (µM) |\n"
            "| --- | --- | --- |\n"
            "| Ethanol | 12 | NA |\n"
            "| | | |\n"
            "| Compd. | Other | IC50 (nM) |\n"
            "| Methanol | 2 | NA |\n"
            "Values ≥ 100 µM were designated as not active (NA)."
        )
        slots = {
            slot.position: (number, slot) for number, slot in article.slots.items()
        }
        first, _ = slots["L5:C2"]
        limit, slot = slots["L8:C3"]
        self.assertNotIn("L5:C3", slots)
        self.assertEqual(
            (slot.value, slot.relation, slot.raw_text), ("100", ">=", "NA")
        )
        self.assertEqual(
            candidate_slots(article, virus), {first: {"IC50"}, limit: {"IC50"}}
        )
        rows, _, audit = QwenExtractor.parse(
            "10.1234/paired",
            article,
            {},
            {
                "verdict": "measurements",
                "rows": [[limit, "IC50", "Methanol", "Vero", "nM", ""]],
            },
            virus,
        )
        self.assertEqual(audit["rejected"], [])
        self.assertEqual(
            (rows[0].value_uM, rows[0].relation, rows[0].raw_value), (100, ">=", "NA")
        )

    def test_na_is_not_interpreted_without_a_source_bound(self):
        article = document(
            "| Compound | IC50 (µM) |\n| --- | --- |\n| Ethanol | NA |\n"
            "NA means not available."
        )
        self.assertEqual(article.slots, {})

    def test_paired_concentration_and_selectivity_index_use_the_first_value(self):
        virus = Virus("10245", "Vaccinia virus", ["Vaccinia virus"], [])
        article = document(
            "# Measurements\n"
            "Antiviral activity against vaccinia virus in Vero cells\n"
            "| Compound | IC50 (µM)/SI (CC50/IC50) | SI (CC50/IC50) |\n"
            "| --- | --- | --- |\n"
            "| Ethanol | >2.5/48 | 48 |"
        )
        self.assertEqual(candidate_slots(article, virus), {1: {"IC50"}})
        rows, _, audit = QwenExtractor.parse(
            "10.1234/paired",
            article,
            {},
            {
                "verdict": "measurements",
                "rows": [[1, "IC50", "Ethanol", "Vero", "µM", ""]],
            },
            virus,
        )
        self.assertEqual(audit["rejected"], [])
        self.assertEqual((rows[0].value_uM, rows[0].relation), (2.5, ">"))

    def test_image_placeholder_does_not_confirm_compound_identity(self):
        self.assertTrue(measurement_identity_errors("", "Vero", "Image 25"))
        self.assertFalse(measurement_identity_errors("CCO", "Vero", "Image 25"))

    def test_scoped_abbreviation_and_explicit_foreign_column(self):
        virus = Virus("10245", "Vaccinia virus", ["Vaccinia virus"], [])
        article = document(
            "# Antiviral measurements\n"
            "The paper defines vaccinia virus (VV).\n"
            "Potency measurements against vaccinia virus and cowpox virus.\n"
            "| Compd. | IC50 (uM) in Vero / VV | IC50 (uM) in Vero / CPXV |\n"
            "| --- | --- | --- |\n"
            "| Ethanol | 2 | 4 |"
        )
        self.assertIn("VV", source_virus(article, virus).names)
        self.assertEqual(
            candidate_slots(article, source_virus(article, virus)), {1: {"IC50"}}
        )
        rows, _, audit = QwenExtractor.parse(
            "10.1234/paired",
            article,
            {},
            {
                "verdict": "measurements",
                "rows": [[1, "IC50", "unknown", "Vero", "uM", "C"]],
            },
            virus,
        )
        self.assertEqual(audit["rejected"], [])
        self.assertEqual((rows[0].compound, rows[0].smiles), ("Ethanol", ""))

    def test_structure_table_and_local_name_are_bound_to_label(self):
        article = document(
            "## (R)-butan-2-ol(12 a)\n"
            "| Compd. | SMILES |\n"
            "| --- | --- |\n"
            "| Ethanol | CCO |"
        )
        converter = Mock()
        converter.convert.return_value = {"(R)-butan-2-ol": "CC[C@@H](C)O"}
        structures = ArticleStructures(converter).collect(article)
        self.assertEqual(structures["ethanol"].smiles, "CCO")
        self.assertIn("@", structures["12a"].smiles)
        self.assertTrue(structures["12a"].source.endswith("L1"))

    def test_conflicting_structures_for_one_label_are_omitted(self):
        article = document("## (R)-butan-2-ol (12a)\n## (S)-butan-2-ol (12a)")
        converter = Mock()
        converter.convert.return_value = {"(R)-butan-2-ol": "CC[C@@H](C)O"}
        self.assertEqual(ArticleStructures(converter).collect(article), {})

    def test_explicit_smiles_preserves_a_terminal_branch(self):
        article = document(
            "Compound 12a; SMILES: C(F)(Cl)\n"
            "Compound 12b (SMILES: C(F)(Cl))\n"
            "Compound 12c, SMILES: C(F)(Cl)"
        )
        structures = ArticleStructures().collect(article)
        self.assertEqual(
            {label: record.smiles for label, record in structures.items()},
            {"12a": "FCCl", "12b": "FCCl", "12c": "FCCl"},
        )

    def test_named_structure_is_recovered_before_identity_check(self):
        article = document(
            "## (R)-butan-2-ol 3a\n"
            "## Supplementary Figure 4b\n"
            "| № | CC50 (M ± SD) µM in Vero |\n"
            "| --- | --- |\n"
            "| 3a | 63 |"
        )
        with patch(
            "src.article_structures.Opsin.convert",
            return_value={"(R)-butan-2-ol": "CC[C@@H](C)O"},
        ) as convert:
            rows, _, audit = QwenExtractor.parse(
                "10.1234/paired",
                article,
                {},
                {
                    "verdict": "measurements",
                    "rows": [[1, "CC50", "wrong", "Vero", "M", ""]],
                },
            )
        convert.assert_called_once_with({"(R)-butan-2-ol"})
        self.assertEqual(audit["rejected"], [])
        self.assertEqual((rows[0].compound, rows[0].value_uM), ("(R)-butan-2-ol", 63))
        self.assertIn("@", rows[0].smiles)

    def test_table_citation_does_not_change_compound_label(self):
        node = ElementTree.fromstring('<td>1a<xref ref-type="bibr">53</xref></td>')
        self.assertEqual(cell_text(node), "1a")

    def test_paper_local_compound_never_uses_an_external_alias(self):
        article = document(
            "| Compd. | CC50 (uM) in Vero |\n| --- | --- |\n| Compd. 3a | 63 |"
        )
        rows, _, audit = QwenExtractor.parse(
            "10.1234/paired",
            article,
            {"compd. 3a": "CCO"},
            {
                "verdict": "measurements",
                "rows": [[1, "CC50", "Compd. 3a", "Vero", "uM", ""]],
            },
        )
        self.assertEqual(rows, [])
        self.assertIn(
            "Missing a confirmed compound name or SMILES",
            audit["rejected"][0]["reason"],
        )

    def test_resume_refreshes_only_cached_xml_with_table_citations(self):
        virus = Virus("10245", "Vaccinia virus", ["Vaccinia virus"], [])
        with TemporaryDirectory() as work:
            path = Path(work)
            article = path / "article.xml"
            article.write_text(
                '<article><table><xref ref-type="bibr">5</xref></table></article>'
            )
            other = path / "other.xml"
            other.write_text('<article><p><xref ref-type="bibr">5</xref></p></article>')
            prepared = path / "cached.md"
            prepared.write_text("Cached document")
            with RunStore(path).open() as store:
                with store.db:
                    store.queue(
                        [Paper("10.1234/changed", "", 0), Paper("10.1234/other", "", 1)]
                    )
                    store.set("extraction_revision", 3)
                for doi, source in [
                    ("10.1234/changed", article),
                    ("10.1234/other", other),
                ]:
                    store.ready(
                        doi,
                        prepared,
                        "checksum",
                        {"format": "xml", "path": str(source)},
                    )
                CollectionPipeline(
                    RunConfig(virus, path, path), store
                ).requeue_changed_documents()
                states = dict(store.db.execute("SELECT doi,state FROM paper"))
                self.assertEqual(
                    states, {"10.1234/changed": "queued", "10.1234/other": "ready"}
                )
                self.assertEqual(store.get("extraction_revision"), 5)

    def test_explicit_assay_sections_can_establish_cell_and_target(self):
        virus = Virus("10245", "Vaccinia virus", ["Vaccinia virus", "VACV"], [])
        article = document(
            "## Results\n"
            "Potency measurements\n"
            "| Compound | IC50 (uM) | IC50 (uM) / MPXV |\n"
            "| --- | --- | --- |\n"
            "| Ethanol | 2 | 4 |\n"
            "## Reagents, Cells, and Viruses.\n"
            "Vaccinia virus was the virus used in the assay.\n"
            "## Viral Plaque Reduction Assay and Cytotoxicity.\n"
            "The assay used Vero cells."
        )
        rows, _, audit = QwenExtractor.parse(
            "10.1234/paired",
            article,
            {},
            {
                "verdict": "measurements",
                "rows": [
                    [1, "IC50", "Ethanol", "", "uM", ""],
                    [2, "IC50", "Ethanol", "Vero", "uM", ""],
                ],
            },
            virus,
        )
        self.assertEqual([(row.cell, row.value_uM) for row in rows], [("Vero", 2)])
        self.assertIn("different virus", audit["rejected"][0]["reason"])

    def test_published_weight_does_not_allow_a_conflicting_structure(self):
        article = document(
            "| Compound | M.W. | CC50 (uM) in Vero |\n"
            "| --- | --- | --- |\n"
            "| Ethanol | 46 | 20 |\n"
            "| 1a | 78 | 50 |"
        )
        article.attached_structures = {
            "ethanol": ArticleStructure("CCO", "Article SMILES"),
            "1a": ArticleStructure("CCO", "PMC supplement mol.zip/Compound1a.mol"),
        }
        rows, _, audit = QwenExtractor.parse(
            "10.1234/paired",
            article,
            {},
            {
                "verdict": "measurements",
                "rows": [
                    [2, "CC50", "Ethanol", "Vero", "uM", ""],
                    [4, "CC50", "1a", "Vero", "uM", ""],
                ],
            },
        )
        self.assertEqual(
            [(row.smiles, row.reported_molecular_weight) for row in rows],
            [("CCO", "46")],
        )
        self.assertIn("reported molecular weight", audit["rejected"][0]["reason"])

    def test_only_cellular_target_column_survives_mixed_antiviral_table(self):
        virus = Virus("10245", "Vaccinia virus", ["Vaccinia virus", "VACV"], [])
        article = document(
            "Antiviral activity and protease inhibition measurements.\n"
            "| Compound | VACV IC50 (uM) in Vero | Mpr IC50 (uM) | "
            "IC50 against rdMPXVΔlabel (uM) | DNA Synthesis IC50 (uM) |\n"
            "| --- | --- | --- | --- | --- |\n"
            "| Ethanol | 2 | 4 | 8 | 12 |"
        )
        self.assertEqual(
            candidate_slots(article, source_virus(article, virus)), {1: {"IC50"}}
        )
        rows, _, audit = QwenExtractor.parse(
            "10.1234/paired",
            article,
            {},
            {
                "verdict": "measurements",
                "rows": [
                    [1, "IC50", "Ethanol", "Vero", "uM", ""],
                    [2, "IC50", "Ethanol", "Vero", "uM", ""],
                    [3, "IC50", "Ethanol", "Vero", "uM", ""],
                    [4, "IC50", "Ethanol", "Vero", "uM", ""],
                ],
            },
            virus,
        )
        self.assertEqual([(row.cell, row.value_uM) for row in rows], [("Vero", 2)])
        self.assertIn("different virus", audit["rejected"][1]["reason"])

    def test_cell_identity_excludes_units_alleles_and_mixed_cultures(self):
        for value in ("µg/mL", "A*0201", "MΦ + IFNγ", "PBMC and H9"):
            self.assertIn(
                "cell line",
                [
                    stage
                    for stage, _ in measurement_identity_errors("CCO", value, "Ethanol")
                ],
            )
        self.assertEqual(measurement_identity_errors("CCO", "Vero", "Ethanol"), [])

    def test_summary_separates_prescreen_from_saved_qwen_responses(self):
        virus = Virus("10245", "Vaccinia virus", ["Vaccinia virus"], [])
        responses = {
            "10.1234/skip": {"response": {"rows": []}},
            "10.1234/complete": {"response": {"rows": [], "verdict": "no_data"}},
            "10.1234/partial": {
                "response": {"rows": [], "verdict": "uncertain"},
                "generation": {"status": "truncated"},
            },
        }
        with TemporaryDirectory() as work:
            path = Path(work)
            with RunStore(path).open() as store:
                with store.db:
                    store.queue([Paper(doi, "", 0) for doi in responses])
                for doi, audit in responses.items():
                    store.finish(doi, [], "no_data", audit)
                CollectionPipeline(RunConfig(virus, path, path), store).write_summary()
                summary = json.loads((path / "run_summary.json").read_text())
        self.assertEqual(
            summary["qwen_article_outcomes"],
            {"prescreen": 1, "complete_response": 1, "partial_response": 1},
        )

    def test_paper_specific_alias_does_not_depend_on_the_virus_taxid(self):
        virus = Virus("99", "Example virus", ["Example virus"], [])
        article = document("Antiviral activity was tested with Example virus (ExV).")
        self.assertIn("ExV", source_virus(article, virus).names)
