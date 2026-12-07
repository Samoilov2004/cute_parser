"""Generate bilingual cell-line descriptions from structured registry fields."""

from collections import defaultdict
import re

from .cellosaurus import ACCESSION, CellLineReview, name_key

CATEGORIES_RU = {
    "Cancer cell line": "опухолевая клеточная линия",
    "Conditionally immortalized cell line": "условно иммортализованная клеточная линия",
    "Embryonic stem cell": "линия эмбриональных стволовых клеток",
    "Factor-dependent cell line": "фактор-зависимая клеточная линия",
    "Finite cell line": "клеточная линия с ограниченным сроком жизни",
    "Hybrid cell line": "гибридная клеточная линия",
    "Hybridoma": "гибридома",
    "Induced pluripotent stem cell": "линия индуцированных плюрипотентных стволовых клеток",
    "Somatic stem cell": "линия соматических стволовых клеток",
    "Spontaneously immortalized cell line": "спонтанно иммортализованная клеточная линия",
    "Stromal cell line": "линия стромальных клеток",
    "Telomerase immortalized cell line": "клеточная линия, иммортализованная теломеразой",
    "Transformed cell line": "трансформированная клеточная линия",
}
SPECIES_RU = {
    "9606": "человек",
    "60711": "зелёная мартышка",
    "9615": "домашняя собака",
    "9685": "домашняя кошка",
    "10090": "домовая мышь",
    "10116": "серая крыса",
    "10036": "сирийский хомяк",
    "9986": "кролик",
    "9823": "свинья",
}
TISSUES_RU = {
    "kidney": "почка",
    "kidney, epithelium": "эпителий почки",
    "lung": "лёгкое",
    "lung, epithelium": "эпителий лёгкого",
    "cervix": "шейка матки",
    "uterine cervix": "шейка матки",
    "uterus, cervix": "шейка матки",
    "liver": "печень",
    "foreskin": "крайняя плоть",
    "foreskin, skin": "кожа крайней плоти",
    "skin": "кожа",
    "bone marrow": "костный мозг",
    "peripheral blood": "периферическая кровь",
    "blood": "кровь",
    "embryo": "эмбриональная ткань",
    "muscle": "мышечная ткань",
    "colon": "ободочная кишка",
    "brain": "головной мозг",
    "breast": "молочная железа",
    "lymph node": "лимфатический узел",
    "epithelial cell of kidney": "эпителиальные клетки почки",
    "fibroblast": "фибробласты",
}
DISEASES_RU = {"Lung adenocarcinoma": "аденокарцинома лёгкого"}
PRIMARY = re.compile(
    r"(?P<primary>primary )?human (?:(?P<tissue>foreskin|lung|embryonic) )?fibroblasts",
    re.I,
)


def descriptions(name, record):
    category = record.get("category") or "Cell line"
    article = "an" if category[0].lower() in "aeiou" else "a"
    en = [f"{name} is {article} {category.lower()}."]
    ru = [f"{name} — {CATEGORIES_RU.get(category, 'клеточная линия')}."]
    species = record.get("species-list", [])
    en_details = [
        "donor organism — " + ", ".join(item["label"] for item in species)
    ] if species else []
    ru_details = [
        "организм-донор — " + ", ".join(
            SPECIES_RU.get(item["accession"], item["label"].split(" (", 1)[0])
            for item in species
        )
    ] if species else []
    sites = record.get("derived-from-site-list", [])
    tissue = next(
        (item["site"]["value"] for item in sites if item["site"].get("value")), ""
    )
    if not tissue:
        tissue = record.get("cell-type", {}).get("value", "")
    if tissue:
        en_details.append(f"tissue or cell type {tissue.lower()}")
        if translated := TISSUES_RU.get(tissue.casefold()):
            ru_details.append(f"ткань или тип клеток — {translated}")
    conditions = {item["label"] for item in record.get("disease-list", [])}
    if len(conditions) == 1 and conditions <= DISEASES_RU.keys():
        condition, = conditions
        en_details.append(f"recorded diagnosis {condition.lower()}")
        ru_details.append(f"указанный диагноз — {DISEASES_RU[condition]}")
    parents = [item["label"] for item in record.get("derived-from", []) if item.get("label")]
    if any(item.get("category") == "Problematic cell line"
           for item in record.get("comment-list", [])):
        en_details.append("Cellosaurus flags this line")
        ru_details.append("линия отмечена в Cellosaurus как проблемная")
        if parents:
            en_details.append("parent line — " + ", ".join(parents))
            ru_details.append("родительская линия — " + ", ".join(parents))
    if en_details:
        detail = ", ".join(en_details)
        en.append(detail[0].upper() + detail[1:] + ".")
    if ru_details:
        detail = ", ".join(ru_details)
        ru.append(detail[0].upper() + detail[1:] + ".")
    return " ".join(ru), " ".join(en)


def primary_descriptions(name):
    match = PRIMARY.fullmatch(name)
    if not match:
        return None
    tissue = match["tissue"]
    ru_tissue = {
        None: "",
        "foreskin": "крайняя плоть",
    "foreskin, skin": "кожа крайней плоти",
        "lung": "лёгкое",
        "embryonic": "эмбриональная ткань",
    }[tissue.casefold() if tissue else None]
    ru = "Фибробласты человека."
    if ru_tissue:
        ru += f" Указанная ткань — {ru_tissue}."
    en = f"The article reports {name.lower()}. This label describes the cell type."
    return ru, en


def description_rows(measurements, registry):
    labels = defaultdict(set)
    for row in measurements:
        name = row["cell"]
        accession = row.get("cell_line_id") or ""
        if name and ACCESSION.fullmatch(accession):
            labels[name_key(name)].add(accession)

    # Resolve each exported label once and collapse true aliases by accession.
    resolved = {}
    groups = defaultdict(set)
    for row in measurements:
        name = row["cell"].strip()
        accession = row.get("cell_line_id") or ""
        if not ACCESSION.fullmatch(accession):
            accession = ""
        key = name_key(name)
        if not accession and len(labels[key]) == 1:
            accession, = labels[key]
        if not accession and registry and not primary_descriptions(name) and not labels[key]:
            if key not in resolved:
                try:
                    resolved[key] = registry.confirm(name).accession
                except CellLineReview:
                    resolved[key] = ""
            accession = resolved[key]
        groups[(accession, "" if accession else key)].add(name)

    for (accession, _), names in sorted(groups.items(), key=lambda item: min(item[1]).casefold()):
        name = min(names, key=lambda value: (len(value), value.casefold(), value))
        source = f"https://www.cellosaurus.org/{accession}" if accession else ""
        if accession and registry:
            try:
                profile = registry.profile(accession)
            except CellLineReview:
                profile = None
            if profile:
                canonical, record = profile
                yield name, accession, *descriptions(canonical, record), source
                continue
        if not accession and (primary := primary_descriptions(name)):
            yield name, "", *primary, "Article / Статья"
            continue
        yield (
            name, accession,
            "Описание в справочнике недоступно." if accession else "Линия требует уточнения по статье.",
            "Registry description unavailable." if accession else "Cell line requires article review.",
            source,
        )
