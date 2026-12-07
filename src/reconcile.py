"""Conservative cross-source measurement reconciliation for the workbook."""

from collections import defaultdict
import re

from .chembl_measurements import cell_name
from .identifiers import normalize_doi

EXPOSURE = re.compile(r"(?i)\b(\d+(?:\.\d+)?)\s*(hours?|hrs?|h|days?|d)\b")


def exposure_hours(row):
    values = {
        float(value) * (24 if unit.lower().startswith("d") else 1)
        for value, unit in EXPOSURE.findall(row.get("evidence", ""))
    }
    return next(iter(values)) if len(values) == 1 else None


def compatible_cells_and_exposure(first, second):
    cultures = [cell_name(row["cell"]).casefold().strip() for row in (first, second)]
    if not cultures[0] or cultures[0] != cultures[1]:
        return False
    first_id, second_id = (row.get("cell_line_id") for row in (first, second))
    if first_id and second_id and first_id != second_id:
        return False
    a, b = exposure_hours(first), exposure_hours(second)
    return a is None or b is None or a == b


def deduplicate(rows):
    groups = defaultdict(list)
    for position, row in enumerate(rows):
        if not (row["smiles"] and row["cell"] and row["value_uM"] is not None):
            continue
        try:
            doi = normalize_doi(row["doi"])
        except ValueError:
            continue
        key = (
            doi,
            row["smiles"],
            cell_name(row["cell"]).casefold(),
            row["endpoint"],
            row["value_uM"],
            row["relation"],
        )
        groups[key].append((position, row))

    merged, removed = {}, set()
    for group in groups.values():
        if len(group) != 2 or {row["source"] for _, row in group} != {"ChEMBL", "Qwen"}:
            continue
        (i, first), (j, second) = group
        if not compatible_cells_and_exposure(first, second):
            continue
        primary = second if second["source"] == "Qwen" else first
        merged[i] = {
            **primary,
            "source": "ChEMBL + Qwen",
            "record_id": f"{first['source']}:{first['record_id']} | {second['source']}:{second['record_id']}",
            "location": f"{first['source']}: {first['location']} | {second['source']}: {second['location']}",
            "evidence": f"{first['source']}: {first['evidence']} | {second['source']}: {second['evidence']}",
        }
        removed.add(j)
    return [merged.get(i, row) for i, row in enumerate(rows) if i not in removed]
