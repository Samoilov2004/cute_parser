"""Argument parsing, interactive prompts, and logging for the terminal."""

import argparse
import csv
import logging
from pathlib import Path
import sys

from rich.console import Console
from rich.panel import Panel
from rich.progress import (
    BarColumn,
    MofNCompleteColumn,
    Progress,
    SpinnerColumn,
    TextColumn,
    TimeElapsedColumn,
    TimeRemainingColumn,
)
from rich.table import Column, Table
from rich.text import Text

from .identifiers import normalize_doi

console = Console(highlight=False, emoji=False)
TAXONOMY_URL = "https://www.ncbi.nlm.nih.gov/datasets/taxonomy/"


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Collect published cellular IC50 and CC50 measurements"
    )
    parser.add_argument(
        "--chembl-snapshot", type=Path, help="Path to a completed ChEMBL snapshot"
    )
    parser.add_argument(
        "--max-papers", type=int, help="Maximum number of papers attempted in this run"
    )
    parser.add_argument(
        "--candidates-only",
        action="store_true",
        help="Build and save the DOI queue without downloading articles or running Qwen",
    )
    parser.add_argument(
        "--paper-doi", help="Process only this DOI in the literature step"
    )
    parser.add_argument(
        "--doi-list",
        type=Path,
        help="Process a DOI list with Qwen only (.txt, .csv, .tsv, .xlsx)",
    )
    parser.add_argument(
        "--companion-nomenclature",
        type=Path,
        help="Use verified compound headings from a companion publication for --paper-doi",
    )
    parser.add_argument(
        "--candidate-inventory",
        type=Path,
        help="Reuse a prior literature inventory for this TaxID",
    )
    parser.add_argument(
        "--priority-doi",
        action="append",
        default=[],
        help="Prioritize a DOI already in the queue; may be repeated",
    )
    parser.add_argument(
        "--scaffold-map",
        type=Path,
        help="Reviewed scaffold SMILES and their article table captions (JSON)",
    )
    args = parser.parse_args()
    if args.doi_list and (
        args.candidates_only
        or args.paper_doi
        or args.chembl_snapshot
        or args.candidate_inventory
        or args.priority_doi
    ):
        parser.error("--doi-list cannot be combined with virus search options")
    if args.candidates_only and args.paper_doi:
        parser.error("--paper-doi cannot be combined with --candidates-only")
    if args.companion_nomenclature and not args.paper_doi:
        parser.error("--companion-nomenclature requires --paper-doi")
    if args.max_papers is not None and args.max_papers < 1:
        parser.error("--max-papers must be a positive integer")
    return args


def ask(message, default):
    return input(f"  {message} [{default}]: ").strip() or str(default)


def ask_taxid():
    console.print(
        Text.assemble(
            ("  Find your virus in NCBI Taxonomy: ", "dim"),
            (TAXONOMY_URL, f"cyan underline link {TAXONOMY_URL}"),
        )
    )
    return input("  Virus NCBI TaxID: ").strip()


def clear_terminal():
    if sys.stdin.isatty() and console.is_terminal and not console.is_dumb_terminal:
        console.clear()


def show_banner():
    clear_terminal()
    console.print(Text("  cute_parser", style="bold bright_cyan"))


def show_workflow(mode):
    clear_terminal()
    label = "Search by virus TaxID" if mode == "virus" else "Process a DOI list"
    console.print(Text.assemble(("  Workflow  ", "dim"), (label, "bold cyan")))


def choose_option(title, options, default, *, summary=None):
    console.print()
    console.print(Text(f"  {title}", style="bold"))
    if summary:
        console.print(Text(f"  {summary}", style="dim"))
    for key, (label, detail) in options.items():
        console.print(
            Text.assemble(("  ", ""), (key, "bold cyan"), ("  ", ""), (label, "bold"))
        )
        if detail:
            console.print(Text(f"     {detail}", style="dim"))
    while True:
        choice = ask("Choice", default)
        if choice in options:
            return choice
        console.print(Text(f"  Choose {', '.join(options)}.", style="yellow"))


def choose_mode(args):
    if args.doi_list:
        return "list"
    if any(
        (
            args.candidates_only,
            args.paper_doi,
            args.chembl_snapshot,
            args.candidate_inventory,
            args.priority_doi,
        )
    ):
        return "virus"
    chosen = choose_option(
        "Workflow",
        {
            "1": (
                "Search by virus TaxID",
                "Discover papers and collect ChEMBL records.",
            ),
            "2": (
                "Process a DOI list",
                "Extract measurements from your list with local Qwen.",
            ),
        },
        "1",
    )
    return "virus" if chosen == "1" else "list"


def choose_article_extraction():
    chosen = choose_option(
        "Use local Qwen to annotate articles?",
        {
            "1": ("Yes", "Collect database records and extract measurements from articles."),
            "2": ("No", "Collect measurements from databases only."),
        },
        "1",
    )
    return chosen == "1"


def choose_endpoints(saved=None):
    default = "1" if saved == "IC50" else "2"
    chosen = choose_option(
        "Measurements",
        {"1": ("IC50 only", ""), "2": ("IC50 + CC50", "")},
        default,
    )
    return chosen == "2"


def show_queue(total, pending):
    summary = Table.grid(padding=(0, 2, 0, 0))
    summary.add_column()
    summary.add_column(justify="right", style="bold cyan")
    summary.add_row("Unique DOIs", str(total))
    summary.add_row("Pending papers", str(pending))
    console.print(
        Panel(
            summary,
            title="DOI queue",
            title_align="left",
            border_style="cyan",
            expand=False,
        )
    )


def choose_paper_count(pending):
    while True:
        value = ask(
            f"How many of the {pending} pending papers to process (or all)",
            min(pending, 10),
        )
        if value.casefold() == "all":
            return pending
        if value.isascii() and value.isdecimal() and len(value) <= len(str(pending)):
            count = int(value)
            if 1 <= count <= pending:
                return count
        print(f"Enter a number from 1 to {pending}, or all.")


def doi_column(rows):
    nonempty = (
        (i, tuple(row))
        for i, row in enumerate(rows, 1)
        if any(value is not None and str(value).strip() for value in row)
    )
    first = next(nonempty, None)
    if not first:
        return
    line, values = first
    headers = [str(value or "").strip().casefold() for value in values]
    if "doi" in headers:
        index = headers.index("doi")
    elif len(values) == 1:
        index = 0
        yield line, values[0]
    else:
        raise ValueError("A multi-column file must have a column named DOI.")
    for line, values in nonempty:
        if index < len(values) and values[index] is not None:
            yield line, values[index]


def read_doi_list(path):
    suffix = path.suffix.casefold()
    if suffix == ".xlsx":
        from zipfile import BadZipFile

        from openpyxl import load_workbook
        from openpyxl.utils.exceptions import InvalidFileException

        try:
            book = load_workbook(path, read_only=True, data_only=True)
        except (BadZipFile, InvalidFileException) as exc:
            raise ValueError(f"{path.name}: invalid Excel workbook.") from exc
        try:
            values = list(doi_column(book.active.values))
        finally:
            book.close()
    elif suffix in {".txt", ".csv", ".tsv"}:
        with path.open(encoding="utf-8-sig", newline="") as stream:
            if suffix == ".txt":
                rows = ((line,) for line in stream)
            elif suffix == ".tsv":
                rows = csv.reader(stream, delimiter="\t")
            else:
                sample = stream.readline()
                stream.seek(0)
                delimiter = ";" if sample.count(";") > sample.count(",") else ","
                rows = csv.reader(stream, delimiter=delimiter)
            values = list(doi_column(rows))
    else:
        raise ValueError("Use a .txt, .csv, .tsv, or .xlsx DOI list.")
    dois = {}
    for line, value in values:
        text = str(value).strip()
        if text:
            try:
                dois[normalize_doi(text)] = None
            except ValueError as exc:
                raise ValueError(f"{path.name}, row {line}: invalid DOI.") from exc
    if not dois:
        raise ValueError("The DOI list is empty.")
    return tuple(dois)


def choose_output(root, taxid):
    default = "./DOI_output"
    if taxid:
        default = (
            "./VACV_output" if str(taxid) == "10245" else f"./taxid_{taxid}_output"
        )
    while True:
        output = (root / Path(ask("Output directory", default)).expanduser()).resolve()
        if output.exists() and not output.is_dir():
            print("The output path must be a directory.")
        elif (
            output.is_dir()
            and not (output / "run.sqlite3").is_file()
            and any(path.name != ".DS_Store" for path in output.iterdir())
        ):
            print("Choose an empty directory or a directory with a saved run.")
        else:
            return output


def confirm_run(saved_run, counts, candidates_only):
    if saved_run:
        done = counts.get("done", 0)
        pending = counts.get("queued", 0) + counts.get("ready", 0)
        action = choose_option(
            "Saved run",
            {
                "1": ("Resume", "Continue with pending papers in this folder."),
                "2": ("Choose another folder", ""),
                "3": ("Exit", ""),
            },
            "1",
            summary=f"{done} completed  ·  {pending} pending",
        )
        return {"1": "run", "2": "change_directory", "3": "exit"}[action]
    message = (
        "Build the DOI queue here?"
        if candidates_only
        else "Use this folder for a new run?"
    )
    return "run" if ask(message, "Y").lower() in ("y", "yes") else "exit"


def counted_progress(*detail_columns):
    return Progress(
        SpinnerColumn(),
        TextColumn("{task.description}", markup=False),
        BarColumn(bar_width=None),
        MofNCompleteColumn(),
        TextColumn("ETA"),
        TimeRemainingColumn(),
        *detail_columns,
        console=console,
        disable=not console.is_terminal or console.is_dumb_terminal,
    )


def literature_progress():
    return Progress(
        SpinnerColumn("dots"),
        TextColumn("{task.description}", markup=False),
        TimeElapsedColumn(),
        console=console,
        transient=True,
        disable=not console.is_terminal or console.is_dumb_terminal,
    )


def doi_progress(enabled):
    return Progress(
        TextColumn("DOI list"),
        BarColumn(bar_width=None),
        MofNCompleteColumn(),
        TextColumn("ETA"),
        TimeRemainingColumn(),
        TextColumn(
            "{task.fields[review]} to review · {task.fields[deferred]} deferred"
        ),
        TextColumn(
            "{task.fields[stage]}",
            markup=False,
            table_column=Column(no_wrap=True, overflow="ellipsis"),
        ),
        console=console,
        disable=not enabled or not console.is_terminal or console.is_dumb_terminal,
    )


def configure_logging(output, *, doi_list=False):
    directory = output / "logs"
    directory.mkdir(exist_ok=True)
    logger = logging.getLogger("cute_parser")
    logger.setLevel(logging.INFO)
    logger.propagate = False
    for handler in logger.handlers[:]:
        logger.removeHandler(handler)
        handler.close()
    logfile = logging.FileHandler(directory / "run.log", encoding="utf-8")
    logfile.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(message)s"))
    logger.addHandler(logfile)
    terminal = logging.StreamHandler(sys.stdout)
    terminal.addFilter(
        lambda record: not getattr(record, "shown_with_progress", False)
        and not (doi_list and getattr(record, "doi_progress_detail", False))
    )
    logger.addHandler(terminal)
