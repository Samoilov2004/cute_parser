import json
from dataclasses import asdict
from pathlib import Path
import re
from xml.etree import ElementTree as ET

from .models import Virus
from .network import CachedNetwork, EUTILS, SourceError
from .files import save


def resolve(taxid: str, cache: Path, snapshot: Path | None):
    taxid = "10245" if taxid.upper() == "VACV" else taxid
    if not taxid.isdecimal() or int(taxid) < 1:
        raise ValueError("Enter a numeric NCBI TaxID or VACV.")
    cache.mkdir(parents=True, exist_ok=True)
    record = cache / f"{taxid}.json"
    if snapshot:
        virus = Virus(**json.loads((snapshot / "virus.json").read_text()))
        if str(virus.tax_id) != taxid:
            raise ValueError("The ChEMBL snapshot uses a different TaxID.")
    elif record.is_file():
        return Virus(**json.loads(record.read_text()))
    else:
        network = CachedNetwork(cache / "taxonomy.sqlite")
        try:
            virus = resolve_virus(network, taxid)
        finally:
            network.close()
    save(record, asdict(virus))
    return virus


def resolve_virus(net, value):
    value = value.strip()
    if value.casefold() == "vacv":
        value = "10245"
    value = re.sub(r"^(?:taxid:|ncbitaxon:)", "", value, flags=re.I)
    if not re.fullmatch(r"[1-9]\d*", value):
        raise ValueError("Enter a numeric NCBI Taxonomy ID, e.g. 10245 for VACV.")
    response = net.get(
        f"{EUTILS}/efetch.fcgi", {"db": "taxonomy", "id": value, "retmode": "xml"}
    )
    try:
        root = ET.fromstring(response.content)
    except ET.ParseError as exc:
        raise SourceError("NCBI: invalid taxonomy response") from exc
    taxon = root.find("Taxon")
    if taxon is None:
        raise ValueError(f"Taxonomy ID {value} was not found.")
    lineage = {n.text for n in taxon.findall("LineageEx/Taxon/TaxId")}
    if "10239" not in lineage:
        raise ValueError(
            "The ID must identify a virus, not a cellular organism or the Viruses root."
        )
    name = taxon.findtext("ScientificName", "")
    names = [name]
    for tag in ("EquivalentName", "Synonym", "GenbankCommonName", "CommonName"):
        names.extend(n.text for n in taxon.findall(f"OtherNames/{tag}") if n.text)
    if value == "10245":
        names += ["Vaccinia virus", "VACV"]
    names = list(dict.fromkeys(names))
    descendants = net.search_ids("taxonomy", f"txid{value}[Subtree]")
    return Virus(value, name, names, sorted(set(descendants + [value]), key=int))


def virus_mentioned(description, virus):
    return any(
        re.search(r"(?<!\w)" + re.escape(name) + r"(?!\w)", description, re.I)
        for name in virus.names
    )
