import hashlib
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import Mock
from zipfile import ZipFile

from rdkit import Chem

from src.chemdraw_attachments import labeled_drawings
from src.document_parser import DocumentParser
from src.molecule_files import (
    CLOUD,
    PmcMoleculeFiles,
    article_files,
    attachment_records,
)
from src.qwen_extractor import QwenExtractor


def mol_block(smiles, title):
    mol = Chem.MolFromSmiles(smiles)
    mol.SetProp("_Name", title)
    return Chem.MolToMolBlock(mol)


class MoleculeFileTests(TestCase):
    def test_graphic_code_links_to_an_explicit_word_caption(self):
        compressed = BytesIO()
        with ZipFile(compressed, "w") as archive:
            archive.writestr(
                "word/document.xml",
                '<w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main" '
                'xmlns:o="urn:schemas-microsoft-com:office:office" '
                'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
                '<w:p><o:OLEObject ProgID="ChemDraw.Document.6.0" r:id="rId1"/></w:p>'
                "<w:p><w:r><w:t>5 / 13097</w:t></w:r></w:p></w:document>",
            )
            archive.writestr(
                "word/_rels/document.xml.rels",
                '<Relationships><Relationship Id="rId1" Target="embeddings/test.bin"/></Relationships>',
            )
        with ZipFile(compressed) as archive:
            self.assertEqual(
                list(labeled_drawings(archive)), [("5", "embeddings/test.bin", 1)]
            )
        with TemporaryDirectory() as work:
            path = Path(work) / "paper.xml"
            path.write_text(
                '<article xmlns:xlink="http://www.w3.org/1999/xlink"><front><article-meta>'
                '<article-id pub-id-type="doi">10.1234/paired</article-id>'
                '<article-id pub-id-type="pmc">123</article-id></article-meta></front>'
                "<body><table-wrap><table><tbody><tr><td><inline-graphic><alt-text>Image 2</alt-text>"
                "</inline-graphic>5</td></tr></tbody></table></table-wrap>"
                '<supplementary-material><media xlink:href="structures.docx"/></supplementary-material>'
                "</body></article>"
            )
            self.assertEqual(
                article_files("10.1234/paired", path),
                ("PMC123", {"structures.docx"}, {"image 25": "5"}),
            )

    def test_archive_resolves_label_using_same_article_metadata(self):
        compressed = BytesIO()
        with ZipFile(compressed, "w") as archive:
            archive.writestr("Export_Compound1a.mol", mol_block("CCO", "Compound 1a"))
        contents = compressed.getvalue()
        checksum = hashlib.md5(contents, usedforsecurity=False).hexdigest()
        url = f"{CLOUD}/PMC123.2/mol.zip?md5={checksum}"
        network = Mock()
        network.get.side_effect = [
            Mock(
                content=b"<ListBucketResult><CommonPrefixes><Prefix>PMC123.2/</Prefix></CommonPrefixes></ListBucketResult>"
            ),
            Mock(content=contents),
        ]
        network.json.return_value = {
            "doi": "10.1234/paired",
            "is_pmc_openaccess": True,
            "media_urls": [
                "https://unrelated.example/PMC123.2/mol.zip",
                f"s3://pmc-oa-opendata/PMC123.2/mol.zip?md5={checksum}",
            ],
        }
        with TemporaryDirectory() as work:
            root = Path(work)
            path = root / "paper.xml"
            path.write_text(
                '<article xmlns:xlink="http://www.w3.org/1999/xlink">'
                '<front><article-meta><article-id pub-id-type="doi">10.1234/paired</article-id>'
                '<article-id pub-id-type="pmc">123</article-id></article-meta></front>'
                '<body><supplementary-material><media xlink:href="mol.zip"/>'
                "</supplementary-material></body></article>"
            )
            attachments = PmcMoleculeFiles(network).collect(
                "10.1234/paired", {"format": "xml", "path": str(path)}
            )
            network.get.assert_called_with(url, missing=True)
            self.assertEqual(list(attachments), ["1a"])
            markdown = root / "paper.md"
            data = b"| Compound | CC50 (uM) in Vero |\n| --- | --- |\n| 1a | 63 |"
            markdown.write_bytes(data)
            article = DocumentParser().read(markdown, hashlib.sha256(data).hexdigest())
            article.attached_structures = attachments
            rows, _, audit = QwenExtractor.parse(
                "10.1234/paired",
                article,
                {},
                {
                    "verdict": "measurements",
                    "rows": [[1, "CC50", "1a", "Vero", "uM", ""]],
                },
            )
        self.assertEqual(audit["rejected"], [])
        self.assertEqual(rows[0].smiles, "CCO")
        self.assertEqual(
            rows[0].structure_source, "PMC supplement mol.zip/Export_Compound1a.mol"
        )

    def test_conflicting_title_does_not_inherit_the_filename_code(self):
        mol = mol_block("CCO", "Compound 2b").encode()
        self.assertEqual(list(attachment_records(mol, "Compound1a.mol")), [])
