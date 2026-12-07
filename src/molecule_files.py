"""Read article-linked molecule files from the public PMC Cloud dataset."""

from collections import defaultdict
from hashlib import md5
from io import BytesIO
from itertools import islice
import logging
from pathlib import Path, PurePosixPath
import re
from urllib.parse import parse_qs, unquote, urlsplit, urlunsplit
from zipfile import BadZipFile, ZipFile

from defusedxml import ElementTree
from rdkit import Chem

from .article_structures import ArticleStructure, canonical_structure, compound_label
from .chemdraw_attachments import word_compound_records
from .identifiers import normalize_doi
from .network import SourceError

log = logging.getLogger("cute_parser.structures")
CLOUD = "https://pmc-oa-opendata.s3.amazonaws.com"
MOLECULE_EXTENSIONS = {".mol", ".sdf"}
MAX_ATTACHMENT_BYTES = 8 * 1024 * 1024
MAX_MOLECULE_BYTES = 1024 * 1024
MAX_MOLECULES = 256
_CODE = r"\d{1,4}[a-z]{0,2}"
_COMPOUND_CODE = re.compile(rf"(?:^|[_. -])(?:compound|compd)[_. -]*({_CODE})$", re.I)


def canonical_code(value):
    label = compound_label(PurePosixPath(value.strip()).stem)
    if re.fullmatch(_CODE, label, re.I):
        return label
    if match := _COMPOUND_CODE.search(label):
        return match[1]
    return ""


def article_files(doi, path):
    root = ElementTree.parse(path).getroot()
    article = next(
        (node for node in root.iter() if node.tag.rsplit("}", 1)[-1] == "article"),
        None,
    )
    if article is None:
        return "", set(), {}
    for node in article.iter():
        node.tag = node.tag.rsplit("}", 1)[-1]
    ids = {
        node.get("pub-id-type"): (node.text or "").strip()
        for node in article.findall("front/article-meta/article-id")
    }
    if not ids.get("doi") or normalize_doi(ids["doi"]) != normalize_doi(doi):
        return "", set(), {}
    pmcid = (ids.get("pmc") or ids.get("pmcid") or "").upper()
    if pmcid.isdecimal():
        pmcid = "PMC" + pmcid
    if not re.fullmatch(r"PMC\d+", pmcid):
        return "", set(), {}
    names = set()
    for supplement in article.iter("supplementary-material"):
        for node in supplement.iter():
            for key, value in node.attrib.items():
                if key.rsplit("}", 1)[-1] != "href":
                    continue
                name = PurePosixPath(unquote(urlsplit(value).path)).name
                extension = Path(name).suffix.casefold()
                if extension in MOLECULE_EXTENSIONS | {".docx"} or (
                    extension == ".zip" and re.search(r"mol|sdf|struct", name, re.I)
                ):
                    names.add(name)
    aliases = defaultdict(set)
    for cell in article.findall(".//table-wrap//td"):
        objects = cell.findall("inline-graphic")
        if len(objects) == 1 and not (cell.text or "").strip():
            code = canonical_code(objects[0].tail or "")
            legacy = " ".join("".join(cell.itertext()).split())
            if code and legacy:
                aliases[compound_label(legacy)].add(code)
    if not aliases:
        names = {name for name in names if Path(name).suffix.casefold() != ".docx"}
    return (
        pmcid,
        names,
        {
            label: next(iter(codes))
            for label, codes in aliases.items()
            if len(codes) == 1
        },
    )


def molecule_records(data, name):
    extension = Path(name).suffix.casefold()
    if extension == ".mol":
        mol = Chem.MolFromMolBlock(data.decode("utf-8-sig", errors="replace"))
        records = [mol] if mol else []
    else:
        records = list(
            islice(Chem.ForwardSDMolSupplier(BytesIO(data)), MAX_MOLECULES + 1)
        )
        if len(records) > MAX_MOLECULES:
            return
    file_code = canonical_code(name)
    for mol in records:
        if mol is None:
            continue
        title_code = (
            canonical_code(mol.GetProp("_Name")) if mol.HasProp("_Name") else ""
        )
        if title_code and file_code and title_code != file_code:
            continue
        code = title_code or (file_code if len(records) == 1 else "")
        if code and (
            smiles := canonical_structure(
                Chem.MolToSmiles(mol, isomericSmiles=True), "SMILES"
            )
        ):
            yield code, ArticleStructure(smiles, f"PMC supplement {name}")


def attachment_records(data, name):
    if Path(name).suffix.casefold() == ".docx":
        yield from word_compound_records(data, name)
        return
    if len(data) > MAX_ATTACHMENT_BYTES:
        return
    if Path(name).suffix.casefold() in MOLECULE_EXTENSIONS:
        yield from molecule_records(data, name)
        return
    with ZipFile(BytesIO(data)) as archive:
        members = [
            item
            for item in archive.infolist()
            if not item.is_dir()
            and Path(item.filename).suffix.casefold() in MOLECULE_EXTENSIONS
            and item.file_size <= MAX_MOLECULE_BYTES
        ]
        if (
            len(members) > MAX_MOLECULES
            or sum(m.file_size for m in members) > MAX_ATTACHMENT_BYTES
        ):
            return
        for member in members:
            for code, record in molecule_records(
                archive.read(member), PurePosixPath(member.filename).name
            ):
                yield (
                    code,
                    ArticleStructure(
                        record.smiles,
                        f"PMC supplement {name}/{PurePosixPath(member.filename).name}",
                    ),
                )


class PmcMoleculeFiles:
    def __init__(self, network):
        self.network = network

    def media(self, pmcid, doi, names):
        response = self.network.get(
            CLOUD, {"list-type": "2", "prefix": f"{pmcid}.", "delimiter": "/"}
        )
        root = ElementTree.fromstring(response.content)
        versions = {
            entry.text.rstrip("/")
            for entry in root.iter()
            if entry.tag.rsplit("}", 1)[-1] == "Prefix"
            and entry.text
            and re.fullmatch(rf"{pmcid}\.\d+/?", entry.text)
        }
        for version in sorted(
            versions, key=lambda value: int(value.rsplit(".", 1)[1]), reverse=True
        ):
            metadata = self.network.json(
                f"{CLOUD}/metadata/{version}.json", missing=True
            )
            if not (metadata.get("is_pmc_openaccess") and metadata.get("doi")):
                continue
            if metadata.get("pmcid", pmcid) != pmcid:
                continue
            if metadata.get("is_retracted") or normalize_doi(
                metadata["doi"]
            ) != normalize_doi(doi):
                continue
            for url in metadata.get("media_urls") or ():
                if not isinstance(url, str):
                    continue
                parts = urlsplit(url)
                if parts.scheme == "s3" and parts.netloc == "pmc-oa-opendata":
                    url = urlunsplit(
                        ("https", urlsplit(CLOUD).netloc, parts.path, parts.query, "")
                    )
                    parts = urlsplit(url)
                name = PurePosixPath(unquote(parts.path)).name
                if (
                    name in names
                    and parts.scheme == "https"
                    and parts.netloc == urlsplit(CLOUD).netloc
                    and parts.path.startswith(f"/{version}/")
                ):
                    yield name, url
            return

    def collect(self, doi, original):
        if original.get("format") != "xml" or not original.get("path"):
            return {}
        findings = defaultdict(list)
        aliases = {}
        try:
            pmcid, names, aliases = article_files(doi, Path(original["path"]))
            if not names:
                return {}
            for name, url in self.media(pmcid, doi, names):
                response = self.network.get(url, missing=True)
                checksum = parse_qs(urlsplit(url).query).get("md5", [""])[0]
                if response is None or (
                    checksum
                    and md5(response.content, usedforsecurity=False).hexdigest()
                    != checksum
                ):
                    continue
                for code, record in attachment_records(response.content, name):
                    findings[code].append(record)
        except (
            ElementTree.ParseError,
            SourceError,
            BadZipFile,
            OSError,
            RuntimeError,
            ValueError,
        ) as exc:
            log.debug("Compound supplements unavailable for %s: %s", doi, exc)
        accepted = {
            name: records[0]
            for name, records in findings.items()
            if len({record.smiles for record in records}) == 1
        }
        for alias, code in aliases.items():
            if code in accepted and alias not in findings:
                accepted[alias] = accepted[code]
        return accepted
