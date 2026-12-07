import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from src.models import Paper, Measurement
from src.run_store import RunStore
from src.paper_download.documents import markdown
from src.json_sampler import GRAMMAR


class ResumeTests(unittest.TestCase):
    def test_interruption_rolls_back_measurements_and_state(self):
        with (
            tempfile.TemporaryDirectory() as name,
            RunStore(Path(name)).open() as store,
        ):
            doi = "10.1234/one"
            row = Measurement(
                "Qwen", "one", doi, "A", "C", "cell", "=", 1, "1", "uM", "L1", "row"
            )
            with store.db:
                store.queue([Paper(doi, "Test", 0)])
            insert = store.insert

            def interrupted(rows):
                insert(rows)
                raise KeyboardInterrupt

            with (
                patch.object(store, "insert", interrupted),
                self.assertRaises(KeyboardInterrupt),
            ):
                store.finish(doi, [row], "IC50")
            self.assertEqual(list(store.measurements()), [])
            self.assertEqual(len(store.pending()), 1)
            store.finish(doi, [row], "IC50")
            store.finish(doi, [row], "IC50")
            self.assertEqual(len(list(store.measurements())), 1)
            self.assertEqual(store.pending(), [])

    def test_detached_jats_table_reaches_model_input(self):
        xml = """<article><front><article-meta><article-id pub-id-type="doi">10.1234/one</article-id>
        <title-group><article-title>Title</article-title></title-group></article-meta></front>
        <body><p>Results printed below.</p></body><floats-group><table-wrap>
        <caption>Values</caption><table><thead><tr><th>Agent</th><th>IC50</th></tr></thead>
        <tbody><tr><td>A</td><td>12</td></tr></tbody></table>
        <table-wrap-foot>Units in nM</table-wrap-foot></table-wrap></floats-group></article>"""
        with tempfile.TemporaryDirectory() as name:
            path = Path(name) / "doc.xml"
            dest = Path(name) / "doc.md"
            path.write_text(xml)
            markdown(path, "10.1234/one", "Title", "xml", dest)
            for s in ("| A | 12 |", "IC50", "Units in nM"):
                self.assertIn(s, dest.read_text())

    def test_empty_model_verdict(self):
        self.assertTrue(GRAMMAR.fullmatch('{"verdict":"no_data","rows":[]}'))
        self.assertFalse(GRAMMAR.fullmatch('{"verdict":"CC50","rows":[]}'))

    def test_numeric_addresses_distinguish_two_equal_values_in_different_columns(self):
        import hashlib
        from src.document_parser import DocumentParser

        with tempfile.TemporaryDirectory() as name:
            path = Path(name) / "paper.md"
            path.write_text(
                "| Drug | IC50 (uM) | CC50 (uM) |\n| --- | --- | --- |\n| drug A | <2 | 2 |"
            )
            doc = DocumentParser().read(
                path, hashlib.sha256(path.read_bytes()).hexdigest()
            )
            self.assertEqual(
                [s.position for s in doc.slots.values()], ["L3:C2", "L3:C3"]
            )
            self.assertEqual(doc.slots[1].relation, "<")
            self.assertIn("CC50", doc.slots[2].header)
