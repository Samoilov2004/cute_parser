import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from src.compound_dictionary import CompoundDictionary, CompoundEntry
from src.document_parser import DocumentParser
from src.json_sampler import paired_column_grammar
from src.qwen_extractor import (
    QwenExtractor,
    candidate_slots,
    cell_group_context,
    cited_group_rows,
    decision_groups,
)


class CellEvidenceTests(TestCase):
    def test_paired_grammar_preserves_order_and_requires_citation_field(self):
        grammar = paired_column_grammar([({"CC50"}, False)])
        old = {"verdict": "measurements", "decisions": [["G1", "CC50", "Vero", "uM"]]}
        new = {"verdict": "measurements", "decisions": [["G1", "CC50", "Vero", "uM", "L5"]]}
        self.assertIsNotNone(grammar.fullmatch(json.dumps([old, new])))
        self.assertIsNone(grammar.fullmatch(json.dumps([old, old])))

    def test_only_linked_cell_line_and_unambiguous_dictionary_are_applied(self):
        source = (
            "Table 1. Compound measurements\n"
            "| Compound | CC50 (uM) |\n"
            "| --- | --- |\n"
            "| 4b | >12 |\n"
            "# Other evidence\n"
            "The CC50 in Table 1 was evaluated in HeLa cells.\n"
            "The CC50 in Table 2 was evaluated in Vero cells."
        ).encode()
        with TemporaryDirectory() as root:
            path = Path(root) / "article.md"
            path.write_bytes(source)
            paper = DocumentParser().read(path, hashlib.sha256(source).hexdigest())
        candidates = candidate_slots(paper)
        groups = decision_groups(paper, candidates, None)
        context, citations = cell_group_context(paper, groups, candidates, None)
        self.assertIn("L4:C2 [4b | >12]", context)
        decision = [["G1", "CC50", "HeLa", "uM", "L6"]]
        rows, cells = cited_group_rows(paper, groups, decision, citations)
        self.assertEqual(list(cells.values()), ["HeLa"])
        self.assertEqual(cited_group_rows(
            paper, groups, [["G1", "CC50", "Vero", "uM", "L7"]], citations
        )[1], {})
        dictionary = CompoundDictionary("10.1234/fixture", [
            CompoundEntry("4b", "CCO", "ChEMBL compound record"),
            CompoundEntry("9", "C", "Source A"),
            CompoundEntry("9", "CC", "Source B"),
        ])
        self.assertIsNone(dictionary.get("10.1234/fixture", "9"))
        self.assertIsNone(dictionary.get("10.1234/other", "4b"))
        parsed, _, audit = QwenExtractor.parse(
            "10.1234/fixture", paper, {}, {"verdict": "measurements", "rows": rows},
            extra_cells=cells, dictionary=dictionary,
        )
        self.assertEqual(audit["rejected"], [])
        self.assertEqual(
            (parsed[0].smiles, parsed[0].cell, parsed[0].relation, parsed[0].value_uM),
            ("CCO", "HeLa", ">", 12),
        )
