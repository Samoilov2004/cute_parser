"""Interpret records from a ChEMBL activity snapshot."""

from collections import Counter
from dataclasses import dataclass
import re

from .assay_values import CellNames, endpoint_name, normalize_value, structure
from .chembl_client import activity_files
from .files import load
from .models import Virus
from .virus_taxonomy import virus_mentioned

CELLS = CellNames()
for alias, name in {
    "human foreskin fibroblast": "HFF",
    "prk": "PRK",
    "primary rabbit kidney": "PRK",
    "e6sm": "E6SM",
    "bsc 1": "BSC-1",
    "vero76": "Vero 76",
    "vero c1008": "Vero E6",
    "hff": "HFF",
    "hela g": "HeLa G",
    "hela s3": "HeLa S3",
    "helas3": "HeLa S3",
    "jurkat": "Jurkat",
    "llc-mk2": "LLC-MK2",
    "llc mk2": "LLC-MK2",
    "hfff": "HFFF",
    "l929": "L929",
    "l-929": "L929",
    "human embryonic lung": "HEL",
}.items():
    CELLS.aliases[alias] = name


def cell_name(value):
    clean = re.sub(r"\bcells?\b", "", value or "", flags=re.I).strip()
    return CELLS.normalize(clean) or ""


@dataclass
class ChEMBLActivity:
    source: str
    record_id: str
    assay_id: str
    compound_id: str
    document: str
    doi: str
    pmid: str
    taxid: str
    context: str
    culture: str
    smiles: str
    canonical_smiles: str
    inchikey: str
    endpoint: str
    relation: str
    value_uM: float
    raw_type: str
    raw_relation: str
    raw_value: str
    raw_units: str
    description: str
    source_url: str
    origin: str
    quality_flag: str = ""
    assay_taxid: str = ""
    target_taxid: str = ""
    patent_id: str = ""
    source_potential_duplicate: bool = False
    compound_name: str = ""


class ChEMBLMeasurementReader:
    def __init__(self, path, taxonomy=None):
        self.path = path
        self.assays = load(path / "assays.json", {})
        self.assays.update(load(path / "toxicity_assays.json", {}))
        self.docs = load(path / "documents.json", {})
        self.publication_types = load(path / "publication_types.json", {})
        self.targets = load(path / "targets.json", {})
        self.virus = Virus(**(load(path / "virus.json") or taxonomy or {}))
        self.virus.names = load(path / "discovery.json", {}).get(
            "names", self.virus.names
        )
        self.reasons = Counter()
        self.endpoints = Counter()

    def context(self, row, assay):
        target = self.targets.get(row["target_chembl_id"], {})
        description = (assay.get("description") or "").lower()
        matched = (
            str(target.get("tax_id") or row.get("target_tax_id"))
            in self.virus.descendants
        )
        assay_match = str(assay.get("assay_tax_id")) in self.virus.descendants
        textual_match = virus_mentioned(description, self.virus)
        legacy_vv = False
        if str(self.virus.tax_id) == "10245" and re.search(
            r"\bDNA virus VV\b", description, re.I
        ):
            doc = self.docs.get(row.get("document_chembl_id"), {})
            legacy_vv = bool(
                re.search(
                    r"\bvaccinia\b",
                    " ".join(doc.get(k) or "" for k in ("title", "abstract")),
                    re.I,
                )
            )
        if not (matched or assay_match or textual_match or legacy_vv):
            return "unconfirmed"
        protein = target.get("target_type") in {
            "SINGLE PROTEIN",
            "PROTEIN COMPLEX",
            "PROTEIN FAMILY",
        }
        if re.search(
            r"selectivity (?:index|ratio)|ratio of|assessed as (?:a |the )?ratio",
            description,
        ):
            return "ratio_requires_review"
        if re.search(
            r"in (?:mice|mouse|rabbits|animals)\b", description
        ) and not re.search(r"cells?|fibroblast|culture", description):
            return "in_vivo"
        if re.search(
            r"expression system|system.induced|hybrid [^.;]{0,40}virus|recombinant vaccinia.*expressing",
            description,
        ):
            return "review"
        cell_evidence = bool(
            assay.get("assay_cell_type")
            or CELLS.extract(description)
            or re.search(r"\bcells?\b|fibroblast|cellular|cell culture", description)
        )
        phenotype = re.search(
            r"antiviral|anti.viral|cytopath|plaque (?:formation|reduction)|virus.induced|viral (?:growth|replication|yield|reproduction)",
            description,
        )
        biochemical = re.search(
            r"rapid plate assay|purified (?:enzyme|protein)|polarization assay|cell.free|cell lysate|processive DNA synthesis|polymerase activity",
            description,
            re.I,
        )
        if biochemical and not (cell_evidence and phenotype and not protein):
            return "viral_protein" if matched else "review"
        if (
            legacy_vv
            and cell_evidence
            and not protein
            and re.search(
                r"inhibitory effect on (?:replication of )?dna virus vv\b", description
            )
        ):
            return "whole_virus"
        if not phenotype and re.search(
            r"inhibition of [^.;]{0,60}(?:hydrolase|kinase|protease|polymerase|phosphatase)",
            description,
        ):
            return "review"
        if protein and not matched:
            return "review"
        if protein and (not phenotype or assay.get("bao_format") == "BAO_0000357"):
            return "viral_protein"
        if re.search(r"cytotoxicity|cytotoxic activity", description) and not phenotype:
            return "review"
        if phenotype and (matched or assay_match or textual_match):
            return "whole_virus"
        if (
            matched
            and target.get("target_type") == "ORGANISM"
            and cell_evidence
            and re.search(r"infect|inhibit|inhibition|active against", description)
        ):
            return "whole_virus"
        return "review"

    def read(self):
        seen = set()
        files = activity_files(self.path)
        if (self.path / "toxicity.json").exists():
            files.append(self.path / "toxicity.json")
        for path in files:
            for row in load(path):
                if row["activity_id"] in seen:
                    continue
                seen.add(row["activity_id"])
                if row["assay_chembl_id"] not in self.assays:
                    self.reasons["missing_assay_metadata"] += 1
                    continue
                try:
                    yield self.parse(row)
                except ValueError as exc:
                    self.reasons[str(exc)] += 1

    def parse(self, row):
        self.endpoints[row.get("standard_type") or row.get("type")] += 1
        assay = self.assays[row["assay_chembl_id"]]
        ep = endpoint_name(row.get("standard_type"))
        if (
            ep not in ("IC50", "PIC50", "CC50", "PCC50")
            or row.get("standard_value") is None
        ):
            ep = endpoint_name(row.get("type"))
            prefix = ""
        else:
            prefix = "standard_"
        if ep is None:
            raise ValueError("other_endpoint")
        if (
            row.get("standard_upper_value") is not None
            or row.get("upper_value") is not None
        ):
            raise ValueError("interval_requires_review")
        context = self.context(row, assay)
        if ep.endswith("CC50") and context != "ratio_requires_review":
            description = (assay.get("description") or "").lower()
            context = (
                "cytotoxicity"
                if re.search(r"cytotoxic|cell viability|cell survival", description)
                else "review"
            )
        smi = row.get("canonical_smiles") or ""
        canonical, key, mw = structure(smi)
        val, rel = normalize_value(
            row.get(prefix + "value"),
            row.get(prefix + "units"),
            row.get(prefix + "relation"),
            mw,
            ep,
        )
        docid = row.get("document_chembl_id") or ""
        doc = self.docs.get(docid, {})
        description = assay.get("description") or ""
        types = self.publication_types.get(str(doc.get("pubmed_id") or ""), [])
        compiled = re.search(
            r"multi.target QSAR modeling|training (?:set|data)|compiled dataset",
            doc.get("title") or "",
            re.I,
        )
        if context == "whole_virus" and (
            "Review" in types or "Systematic Review" in types or compiled
        ):
            context = "secondary_source"
        cell = CELLS.extract(description) or cell_name(assay.get("assay_cell_type"))
        aid = row["assay_chembl_id"]
        origin = "chembl:" + aid
        if (
            str(assay.get("src_id")) == "7"
            and str(assay.get("src_assay_id", "")).isdigit()
        ):
            origin = "pubchem:" + str(assay["src_assay_id"])
        if str(assay.get("src_id")) == "37":
            match = re.fullmatch(
                r"(\d+)_(\d+)(?:_pol_\d+)?", str(assay.get("src_assay_id") or "")
            )
            if match:
                origin = f"bindingdb:{match[1]}:{match[2]}"
        return ChEMBLActivity(
            "ChEMBL",
            str(row["activity_id"]),
            aid,
            row["molecule_chembl_id"],
            docid,
            doc.get("doi") or "",
            str(doc.get("pubmed_id") or ""),
            self.virus.tax_id,
            context,
            cell,
            smi,
            canonical,
            key,
            ep.removeprefix("P"),
            rel,
            val,
            row.get("type") or "",
            row.get("relation") or "",
            str(row.get("value") or ""),
            row.get("units") or "",
            description,
            f"https://www.ebi.ac.uk/chembl/api/data/activity/{row['activity_id']}.json",
            origin,
            row.get("data_validity_comment") or "",
            str(assay.get("assay_tax_id") or ""),
            str(row.get("target_tax_id") or ""),
            source_potential_duplicate=str(row.get("potential_duplicate") or "0")
            == "1",
            compound_name=row.get("molecule_pref_name") or "",
        )
