import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

import pymupdf
from rdkit import Chem

from src.document_parser import DocumentParser
from src.paper_download.documents import table_markdown
from src.paper_download.pdf_tables import structured_page
from src.qwen_extractor import QwenExtractor
from src.scaffold_structures import ScaffoldMap


def read_document(path):
    return DocumentParser().read(path, hashlib.sha256(path.read_bytes()).hexdigest())


class PdfAndScaffoldTests(TestCase):
    def test_pdf_table_keeps_glyph_order_and_source_page(self):
        with TemporaryDirectory() as work, pymupdf.open() as pdf:
            page = pdf.new_page()
            page.insert_text((50, 80), "Table 1. Assay values and cytotoxicity.")
            for x in (50, 150, 300, 450):
                page.draw_line((x, 95), (x, 145))
            for y in (95, 120, 145):
                page.draw_line((50, y), (450, y))
            for x, label in ((60, "Compound"), (160, "Vero cells IC50 (uM)"),
                             (310, "Vero cells CC50 (uM)")):
                page.insert_text((x, 110), label)
            page.insert_text((60, 135), "Ethanol")
            page.insert_text((160, 135), "0")
            page.insert_text((170, 135), "1963")
            page.insert_text((166, 135), ".")
            page.insert_text((315, 135), ">200")
            prepared = Path(work) / "prepared.md"
            prepared.write_text("\n\n".join(structured_page(page, table_markdown)))
            document = read_document(prepared)
            values = [slot for slot in document.slots.values() if ":C" in slot.position]
            self.assertEqual([(s.value, s.relation) for s in values],
                             [("0.1963", "="), ("200", ">")])
            self.assertIn("PDF page 1", document.lines[values[0].table_caption - 1])

    def test_reviewed_scaffold_joins_to_assay_and_reports_stages(self):
        with TemporaryDirectory() as work:
            root = Path(work)
            prepared = root / "prepared.md"
            prepared.write_text(
                "Table 1. Substituent definitions.\n"
                "| Compound | R1 | R2 |\n"
                "| --- | --- | --- |\n"
                "| 7a | Cl | Me |\n"
                "| 7b | H | Et |\n"
                "| 7c | aryl | H |\n"
                "Table 2. Cytotoxicity.\n"
                "| Compound | Vero cells / CC50 (uM) |\n"
                "| --- | --- |\n"
                "| 7a | ＞200 |\n"
                "| 7b | 40 |\n"
                "| 7c | 70 |\n"
            )
            doi = "10.1234/fixture"
            manifest = root / "scaffolds.json"
            manifest.write_text(json.dumps({doi: [{
                "table": "Table 1. Substituent definitions.",
                "smiles": "c1c([*:1])ccc([*:2])c1",
            }]}))
            doc = read_document(prepared)
            scaffold_map = ScaffoldMap.read(manifest)
            self.assertFalse(scaffold_map.collect("10.1234/other", doc))
            doc.scaffold_structures = scaffold_map.collect(doi, doc)
            response = {"verdict": "measurements", "rows": [
                [number, "CC50", doc.lines[slot.line - 1].split("|")[1].strip(),
                 "Vero", "uM", ""]
                for number, slot in doc.slots.items() if "CC50" in slot.header
            ]}
            rows, _, audit = QwenExtractor.parse(doi, doc, {}, response)
            self.assertEqual(len(rows), 2)
            self.assertEqual(rows[0].relation, ">")
            self.assertEqual(rows[0].smiles, Chem.MolToSmiles(Chem.MolFromSmiles("Cc1ccc(Cl)cc1")))
            self.assertEqual(rows[1].smiles, Chem.MolToSmiles(Chem.MolFromSmiles("CCc1ccccc1")))
            self.assertIn("R1=L4:C2", rows[0].structure_source)
            self.assertEqual(audit["stages"]["model_selected_values"], 3)
            self.assertEqual(audit["stages"]["cell_line_confirmed"], 3)
            self.assertEqual(audit["stages"]["accepted_with_smiles"], 2)
            self.assertEqual(audit["stages"]["rejected_by_stage"], {"compound_identity": 1})
