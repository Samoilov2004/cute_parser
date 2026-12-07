"""Read explicitly labeled ChemDraw molecules embedded in a Word supplement."""

from io import BytesIO
import re
from zipfile import ZipFile

from defusedxml import ElementTree
from rdkit import Chem

from .article_structures import ArticleStructure, canonical_structure

MAX_WORD_ATTACHMENT_BYTES = 32 * 1024 * 1024
MAX_WORD_XML_BYTES = 16 * 1024 * 1024
MAX_OLE_BYTES = 1024 * 1024
WORD = "http://schemas.openxmlformats.org/wordprocessingml/2006/main"
REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
OFFICE = "urn:schemas-microsoft-com:office:office"
CAPTION = re.compile(r"(?P<code>\d{1,4}[a-z]{0,2})\s*/\s*\d{3,8}", re.I)
EMBEDDING = re.compile(r"embeddings/[A-Za-z0-9._-]+\.bin")
PROGID = re.compile(r"ChemDraw\.Document(?:\.\d+)+", re.I)


def bounded_xml(archive, name, maximum):
    info = archive.getinfo(name)
    if info.file_size > maximum:
        raise ValueError(f"Oversize Word member: {name}")
    return ElementTree.fromstring(archive.read(info))


def labeled_drawings(archive):
    rels = bounded_xml(archive, "word/_rels/document.xml.rels", 1024 * 1024)
    targets = {
        item.get("Id"): item.get("Target")
        for item in rels
        if item.get("TargetMode") != "External"
        and EMBEDDING.fullmatch(item.get("Target", ""))
    }
    document = bounded_xml(archive, "word/document.xml", MAX_WORD_XML_BYTES)
    paragraphs = []
    for node in document.iter(f"{{{WORD}}}p"):
        text = "".join(part.text or "" for part in node.iter(f"{{{WORD}}}t")).strip()
        objects = [
            targets.get(part.get(f"{{{REL}}}id"))
            for part in node.iter(f"{{{OFFICE}}}OLEObject")
            if PROGID.fullmatch(part.get("ProgID", ""))
        ]
        paragraphs.append((text, objects))
    for index, (text, objects) in enumerate(paragraphs):
        if len(objects) != 1 or not objects[0]:
            continue
        if not text:
            for following, following_objects in paragraphs[index + 1 : index + 4]:
                if following_objects or following:
                    text = following if not following_objects else ""
                    break
        if caption := CAPTION.fullmatch(text):
            yield caption["code"].casefold(), objects[0], index + 1


def word_compound_records(data, name):
    if len(data) > MAX_WORD_ATTACHMENT_BYTES or not Chem.HasChemDrawCDXSupport():
        return
    try:
        import olefile
    except ImportError:
        return

    params = Chem.CDXMLParserParams()
    params.format = Chem.CDXMLFormat.CDX
    with ZipFile(BytesIO(data)) as archive:
        for code, target, paragraph in labeled_drawings(archive):
            try:
                member = archive.getinfo(f"word/{target}")
                if member.file_size > MAX_OLE_BYTES:
                    continue
                with olefile.OleFileIO(BytesIO(archive.read(member))) as ole:
                    if (
                        not ole.exists("CONTENTS")
                        or ole.get_size("CONTENTS") > MAX_OLE_BYTES
                    ):
                        continue
                    binary = ole.openstream("CONTENTS").read()
                if not binary.startswith(b"VjCD0100"):
                    continue
                molecules = Chem.MolsFromCDXML(binary, params)
            except (KeyError, OSError, RuntimeError, ValueError):
                continue
            if len(molecules) != 1:
                continue
            smiles = canonical_structure(
                Chem.MolToSmiles(molecules[0], isomericSmiles=True), "SMILES"
            )
            if smiles:
                yield (
                    code,
                    ArticleStructure(
                        smiles,
                        f"PMC supplement {name}, ChemDraw {target}, paragraph {paragraph}",
                    ),
                )
