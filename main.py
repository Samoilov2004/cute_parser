"""Start or resume a virus search or a DOI-list collection from the terminal."""

import asyncio
import os
from pathlib import Path
import signal
import sys

ROOT = Path(__file__).resolve().parent


def use_project_python():
    """Switch to the local virtual environment before importing dependencies."""
    environment = ROOT / ".venv"
    python = environment / "bin" / "python"
    if python.is_file() and Path(sys.prefix).resolve() != environment.resolve():
        os.execv(python, [str(python), str(ROOT / "main.py"), *sys.argv[1:]])


async def run_collection(pipeline, max_papers):
    previous = signal.signal(signal.SIGINT, signal.default_int_handler)
    try:
        await pipeline.run(prepared=True, max_papers=max_papers)
    finally:
        signal.signal(signal.SIGINT, previous)


def main():
    use_project_python()
    from jsonschema.exceptions import ValidationError

    from src.companion_structures import CompanionNomenclature
    from src.interface import (
        ask,
        ask_taxid,
        choose_article_extraction,
        choose_endpoints,
        choose_mode,
        choose_output,
        choose_paper_count,
        configure_logging,
        confirm_run,
        parse_arguments,
        read_doi_list,
        show_banner,
        show_queue,
        show_workflow,
    )
    from src.identifiers import normalize_doi
    from src.models import RunConfig
    from src.network import SourceError
    from src.pipeline import CollectionPipeline
    from src.qwen_extractor import fingerprint
    from src.run_store import RunStore
    from src.scaffold_structures import ScaffoldMap
    from src.virus_taxonomy import resolve

    args = parse_arguments()
    try:
        show_banner()
        paper_doi = normalize_doi(args.paper_doi) if args.paper_doi else None
        mode = choose_mode(args)
        show_workflow(mode)
        virus = None
        if mode == "virus":
            virus = resolve(
                ask_taxid(), ROOT / ".cache" / "taxonomy", args.chembl_snapshot
            )
            print(f"Resolved {virus.name} (TaxID {virus.tax_id})")

        while True:
            output = choose_output(ROOT, virus.tax_id if virus else None)
            with RunStore(output).open() as store:
                saved = store.get("settings", {})
                saved_taxid = store.get("candidate_taxid")
                action = confirm_run(
                    saved or saved_taxid, store.counts(), args.candidates_only
                )
                if action == "change_directory":
                    continue
                if action == "exit":
                    return 0
                if (saved or saved_taxid) and (saved.get("mode") == "doi_list") != (
                    mode == "list"
                ):
                    print(
                        "This directory belongs to a different mode. Choose another directory."
                    )
                    continue

                dois = None
                if mode == "list":
                    if args.doi_list:
                        dois = read_doi_list(args.doi_list.expanduser())
                    elif (saved_dois := store.get("input_dois")) is not None:
                        dois = tuple(saved_dois)
                    else:
                        path = Path(
                            input("  DOI list file (.txt, .csv, .tsv, .xlsx): ").strip()
                        )
                        dois = read_doi_list(path.expanduser())
                include_cc50 = args.candidates_only or choose_endpoints(
                    saved.get("endpoint") if saved.get("schema") == 2 else None
                )
                use_llm = not args.candidates_only
                if mode == "virus" and use_llm:
                    use_llm = saved.get("use_llm", True) if saved else choose_article_extraction()
                article_options = use_llm or args.candidates_only
                model = companion = scaffold_map = None
                if use_llm:
                    model_path = ask("Local model directory", "./models/qwen3-8b-4bit")
                    model = (ROOT / Path(model_path).expanduser()).resolve()
                    if args.companion_nomenclature:
                        companion = CompanionNomenclature.read(
                            args.companion_nomenclature, paper_doi
                        )
                    if args.scaffold_map:
                        scaffold_map = ScaffoldMap.read(args.scaffold_map.expanduser())
                config = RunConfig(
                    virus=virus,
                    model=model,
                    output=output,
                    snapshot=args.chembl_snapshot,
                    max_papers=args.max_papers,
                    paper_doi=paper_doi if article_options else None,
                    candidate_inventory=args.candidate_inventory if article_options else None,
                    priority_dois=tuple(
                        normalize_doi(doi) for doi in (args.priority_doi if article_options else ())
                    ),
                    companion_nomenclature=companion,
                    include_cc50=include_cc50,
                    input_dois=dois,
                    scaffold_map=scaffold_map,
                    use_llm=use_llm,
                )
                if args.candidates_only:
                    store.check_taxid(virus.tax_id)
                else:
                    store.configure(config, fingerprint(model) if model else None)
                configure_logging(output, doi_list=mode == "list")
                pipeline = CollectionPipeline(config, store)
                if args.candidates_only:
                    pipeline.discover_candidates()
                else:
                    report = pipeline.discover()
                    if not use_llm:
                        asyncio.run(run_collection(pipeline, 0))
                        return 0
                    pending = len(store.pending(paper_doi))
                    show_queue(report["unique_dois"], pending)
                    if not pending:
                        if pipeline.needs_saved_validation():
                            asyncio.run(run_collection(pipeline, 0))
                        else:
                            pipeline.export_existing()
                            print(f"Workbook updated: {output / 'measurements.xlsx'}")
                        return 0
                    limit = (
                        min(pending, args.max_papers) if args.max_papers else pending
                    )
                    if mode == "virus" and not args.max_papers:
                        limit = choose_paper_count(pending)
                    asyncio.run(run_collection(pipeline, limit))
                return 0
    except (KeyboardInterrupt, EOFError):
        print("\nRun interrupted. Select the same output directory to resume.")
        return 130
    except (ValueError, SourceError, OSError, RuntimeError, ValidationError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
