from collections import defaultdict

from openpyxl import Workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

from .cell_line_descriptions import description_rows
from .cellosaurus import ACCESSION
from .files import RunDirectoryUnavailable, atomic_output
from .identifiers import normalize_doi
from .models import measurement_identity_errors
from .reconcile import compatible_cells_and_exposure, deduplicate

ENDPOINT_FIELDS = (
    "smiles",
    "compound",
    "cell",
    "value_uM",
    "relation",
    "raw_value",
    "raw_unit",
    "doi",
    "source",
    "record_id",
    "location",
    "evidence",
    "structure_source",
    "cell_line_id",
    "cell_line_evidence",
)
MAIN_HEADERS = (
    "SMILES",
    "Name",
    "Cell line",
    "IC50 (µM)",
    "IC50 relation",
    "CC50 (µM)",
    "CC50 relation",
    "DOI",
    "Source",
    "is_checked",
)
CELL_HEADERS = ("Cell line", "Cellosaurus ID", "Description (RU)", "Description (EN)", "Source")
ERROR_HEADERS = ("DOI", "Compound", "Endpoint", "Stage", "Location", "Details")
CHEMBL_CC50_URL = "https://www.ebi.ac.uk/chembl/explore/activities/QUERYSTRING:standard_type%3ACC50"


def append(sheet, values, *, header=False):
    cells = []
    for value in values:
        cell = WriteOnlyCell(
            sheet, value=value[:32767] if isinstance(value, str) else value
        )
        if isinstance(value, str):
            cell.data_type = "s"
        if header:
            cell.font = Font(bold=True, color="FFFFFF")
            cell.fill = PatternFill("solid", fgColor="25374F")
        cells.append(cell)
    sheet.append(cells)


def start_sheet(sheet, headers, widths):
    sheet.freeze_panes = "C2"
    for column, width in enumerate(widths, 1):
        sheet.column_dimensions[get_column_letter(column)].width = width
    append(sheet, headers, header=True)


def compound_key(row):
    try:
        doi = normalize_doi(row["doi"])
        smiles = (row["smiles"] or "").strip()
        name = " ".join(row["compound"].split()).casefold()
        return (doi, "structure", smiles) if smiles else (doi, row["source"], name)
    except ValueError:
        return None


def checked_cell(row):
    return bool(
        ACCESSION.fullmatch(row.get("cell_line_id") or "")
        and row.get("cell_line_evidence")
    )


def append_description(sheet, row):
    name, accession, russian, english, source = row
    descriptions = [WriteOnlyCell(sheet, value=text) for text in (russian, english)]
    for cell in descriptions:
        cell.data_type = "s"
        cell.alignment = Alignment(wrap_text=True, vertical="top")
    source_cell = WriteOnlyCell(sheet, value=source)
    if source.startswith("https://www.cellosaurus.org/"):
        source_cell.hyperlink = source
        source_cell.style = "Hyperlink"
    labels = [WriteOnlyCell(sheet, value=text) for text in (name, accession)]
    for cell in labels:
        cell.data_type = "s"
    sheet.append([*labels, *descriptions, source_cell])


class ExcelExporter:
    def __init__(self, *, include_cc50=True):
        self.include_cc50 = include_cc50

    def write(self, store, *, cell_registry=None):
        destination = store.directory / "measurements.xlsx"
        try:
            with atomic_output(destination) as temporary:
                book = Workbook(write_only=True)
                try:
                    self.populate(book, store, cell_registry)
                    for sheet in book.worksheets:
                        sheet.close()
                    book.save(temporary)
                finally:
                    for sheet in book.worksheets:
                        if not sheet.closed:
                            sheet.close()
        except FileNotFoundError as exc:
            if not destination.parent.is_dir():
                raise RunDirectoryUnavailable(destination.parent) from exc
            raise

    def populate(self, book, store, cell_registry):
        main = book.create_sheet("IC50_CC50") if self.include_cc50 else None
        ic50 = book.create_sheet("only_IC50")
        if self.include_cc50:
            cc50 = book.create_sheet("only_CC50")
            cc50.column_dimensions["A"].width = 38
            link = WriteOnlyCell(cc50, value="Download CC50 data from ChEMBL")
            link.hyperlink = CHEMBL_CC50_URL
            link.style = "Hyperlink"
            cc50.append([link])
        cells = book.create_sheet("cell_lines")
        errors = book.create_sheet("errors")
        if main is not None:
            start_sheet(main, MAIN_HEADERS, (38, 29, 16, 15, 15, 15, 15, 34, 13, 14))
        start_sheet(cells, CELL_HEADERS, (25, 16, 68, 68, 42))
        cells.sheet_format.defaultRowHeight = 42
        start_sheet(errors, ERROR_HEADERS, (34, 29, 13, 22, 18, 68))
        start_sheet(
            ic50,
            (
                "SMILES",
                "Name",
                "Cell line",
                "IC50 (µM)",
                "Relation",
                "Reported value",
                "Reported unit",
                "DOI",
                "Source",
                "Record ID",
                "Location in source",
                "Quote or description",
                "Structure source",
                "Cellosaurus ID",
                "Cell-line evidence",
            ),
            (38, 29, 16, 15, 12, 16, 15, 34, 13, 23, 24, 60, 33, 17, 35),
        )

        measurements = []
        cc_by_compound = defaultdict(list)
        endpoints = {"IC50", "CC50"} if self.include_cc50 else {"IC50"}
        for row in store.measurements():
            if row["endpoint"] not in endpoints:
                continue
            missing = measurement_identity_errors(
                row.get("smiles"), row.get("cell"), row.get("compound")
            )
            if missing:
                for stage, reason in missing:
                    append(
                        errors,
                        (
                            row["doi"],
                            row["compound"],
                            row["endpoint"],
                            stage,
                            row["location"],
                            reason,
                        ),
                    )
                continue

            measurements.append(row)
            if row["value_uM"] is None:
                append(
                    errors,
                    (
                        row["doi"],
                        row["compound"],
                        row["endpoint"],
                        "units",
                        row["location"],
                        "Cannot convert the reported value to µM",
                    ),
                )

        measurements = deduplicate(measurements)
        for row in measurements:
            if row["endpoint"] == "IC50":
                append(ic50, (row.get(key, "") for key in ENDPOINT_FIELDS))
                continue
            key = compound_key(row)
            if key and row["value_uM"] is not None:
                cc_by_compound[key].append(row)

        for row in measurements if main is not None else ():
            if row["endpoint"] != "IC50" or row["value_uM"] is None:
                continue
            compatible = [
                cc for cc in cc_by_compound[compound_key(row)]
                if compatible_cells_and_exposure(row, cc)
            ]
            matches = {(cc["value_uM"], cc["relation"]) for cc in compatible}
            if len(matches) > 1:
                append(
                    errors,
                    (
                        row["doi"],
                        row["compound"],
                        "CC50",
                        "join",
                        row["location"],
                        "Multiple distinct CC50 values match this IC50.",
                    ),
                )
            cc_value, cc_relation = (
                next(iter(matches)) if len(matches) == 1 else (None, None)
            )
            is_checked = checked_cell(row) and (
                not matches or (len(matches) == 1 and any(
                    checked_cell(cc) and cc["cell_line_id"] == row["cell_line_id"]
                    for cc in compatible
                ))
            )
            append(
                main,
                (
                    row["smiles"],
                    row["compound"],
                    row["cell"],
                    row["value_uM"],
                    row["relation"],
                    cc_value,
                    cc_relation,
                    row["doi"],
                    row["source"],
                    is_checked,
                ),
            )

        for profile in description_rows(measurements, cell_registry):
            append_description(cells, profile)

        for issue in store.paper_errors():
            append(errors, issue)
