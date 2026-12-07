import hashlib
import json
import logging
import re
import sqlite3
from contextlib import AsyncExitStack, closing
from dataclasses import replace
from pathlib import Path
from defusedxml import ElementTree
from .cellosaurus import Cellosaurus
from .document_parser import DocumentParser, SLOT_SCHEMA, legacy_slot_positions
from .export_excel import ExcelExporter
from .get_paper_by_doi import PaperDownloader
from .interface import doi_progress, literature_progress
from .qwen_extractor import QwenExtractor
from .chembl import ChEMBLSource
from .chembl_toxicity import collect_compound_cc50
from .network import CachedNetwork
from .get_literature_queue import (
    LiteratureSource,
    PublicationInventory,
    prior_inventory,
)
from .files import load, save
from .models import Measurement, Paper, measurement_identity_errors
from .molecule_files import PmcMoleculeFiles
from .reconcile import deduplicate
from .structure_lookup import StructureLookup
from .virus_taxonomy import virus_mentioned

log = logging.getLogger("cute_parser")
paper_log = logging.LoggerAdapter(log, {"doi_progress_detail": True})


class CollectionPipeline:
    def __init__(self, config, store):
        self.store = store
        self.exporter = ExcelExporter(include_cc50=config.include_cc50)
        self.extractor = QwenExtractor(config) if config.use_llm else None
        self.config = config
        if config.input_dois is not None:
            return
        saved = store.get("chembl_input")
        requested = str(config.snapshot.resolve()) if config.snapshot else None
        if saved and requested and requested != saved:
            raise ValueError("This run uses a different ChEMBL source.")
        if not saved:
            saved = requested or "API"
            with store.db:
                store.set("chembl_input", saved)
        inventory = (
            str(config.candidate_inventory.resolve())
            if config.candidate_inventory
            else store.get("candidate_inventory")
        )
        if inventory:
            with store.db:
                store.set("candidate_inventory", inventory)
        self.config = replace(
            config,
            snapshot=Path(saved) if saved != "API" else None,
            candidate_inventory=Path(inventory) if inventory else None,
        )

    def discover(self):
        if self.config.use_llm:
            self.requeue_changed_documents()
        store = self.store
        if self.config.input_dois is not None:
            papers = [Paper(doi, "", i) for i, doi in enumerate(self.config.input_dois)]
            report = {"unique_dois": len(papers), "selected": len(papers)}
            with store.db:
                store.queue(papers)
            return report
        if not store.get("chembl_done"):
            log.info(
                "Collecting ChEMBL records%s",
                f" from snapshot {self.config.snapshot}"
                if self.config.snapshot
                else "",
            )
            rows = ChEMBLSource().collect(self.config)
            with store.db:
                store.insert(rows)
                store.set("chembl_input", str(self.config.snapshot or "API"))
                store.set("chembl_done", True)
            self.exporter.write(store)
            self.write_summary()
            log.info("Saved %d ChEMBL measurements", len(rows))
        if not self.config.use_llm:
            return {"unique_dois": 0, "selected": 0}
        if self.config.paper_doi:
            with store.db:
                store.queue([Paper(self.config.paper_doi, "", 0)])
            return {"unique_dois": 1, "selected": 1}
        return self.discover_candidates()

    def discover_candidates(self):
        store = self.store
        report = store.get("literature_report")
        input_path = self.config.candidate_inventory
        inventory_source = str(input_path) if input_path else "live"
        supplement = store.directory / "literature_inventory_supplement.csv"
        supplement_sha = (
            hashlib.sha256(supplement.read_bytes()).hexdigest()
            if supplement.is_file()
            else ""
        )
        if (
            not report
            or report.get("search_version") != 4
            or report.get("inventory") != inventory_source
            or report.get("supplement_sha", "") != supplement_sha
        ):
            inventory = PublicationInventory()
            cached_fulltext = set()
            if input_path:
                records = prior_inventory(input_path)
                inventory.add("audited_inventory", records)
                cached_fulltext = {
                    row["doi"].casefold()
                    for row in records
                    if row.get("checked_pmc_full_text") == "True"
                }
            else:
                with (
                    closing(CachedNetwork(store.directory / "literature_requests.sqlite")) as network,
                    literature_progress() as progress,
                ):
                    task = progress.add_task("Preparing DOI search", total=None)
                    for route, records in LiteratureSource(
                        self.config.virus, network
                    ).sources():
                        progress.update(
                            task, description=f"Searching {route} for DOIs", refresh=True
                        )
                        inventory.add(route, records)
                        count = len(inventory.routes[route])
                        if not progress.disable:
                            progress.console.print(
                                f"{route} found {count} unique DOIs", markup=False
                            )
                        log.info(
                            "%s found %d unique DOIs",
                            route,
                            count,
                            extra={"shown_with_progress": not progress.disable},
                        )
            if supplement_sha:
                extra = prior_inventory(supplement)
                if any(
                    row.get("taxid") != str(self.config.virus.tax_id) for row in extra
                ):
                    raise ValueError(
                        "The supplemental inventory contains a different TaxID."
                    )
                inventory.add("live_inventory", extra)
            inventory.add(
                "chembl_activity",
                (
                    {"doi": row["doi"], "pmid": row.get("pmid", ""), "title": ""}
                    for row in store.measurements()
                    if row["source"] == "ChEMBL" and row["endpoint"] == "IC50"
                ),
            )
            identified = inventory.identified()
            selected = {
                doi: min(
                    variants.values(), key=lambda paper: (paper.priority, paper.pmid)
                )
                for doi, variants in identified.items()
            }
            selected = {
                doi: replace(
                    paper,
                    priority=(0 if doi in cached_fulltext else paper.priority + 3)
                    + (0 if virus_mentioned(paper.title, self.config.virus) else 2),
                )
                for doi, paper in selected.items()
            }
            report = {
                "search_version": 4,
                "inventory": inventory_source,
                "supplement_sha": supplement_sha,
                "taxid": str(self.config.virus.tax_id),
                **inventory.report(selected.values()),
            }
            store.replace_literature_selection(selected.values(), report)
        if self.config.priority_dois:
            with store.db:
                store.db.executemany(
                    "UPDATE paper SET priority=? WHERE doi=? AND eligible=1",
                    (
                        (index - len(self.config.priority_dois) - 20, doi)
                        for index, doi in enumerate(self.config.priority_dois)
                    ),
                )
        path = store.directory / "literature_candidates.json"
        save(path, report)
        log.info(
            "Queued %d of %d DOIs for Qwen. Candidate list: %s",
            report["selected"],
            report["unique_dois"],
            path,
        )
        return report

    def known_structures(self):
        aliases = {}
        for row in self.store.measurements():
            if row["source"] == "ChEMBL" and row["smiles"]:
                aliases.setdefault(row["compound"].casefold(), set()).add(row["smiles"])
        return {k: next(iter(v)) for k, v in aliases.items() if len(v) == 1}

    async def run(self, *, prepared=False, max_papers=None):
        store = self.store
        if not self.config.use_llm:
            try:
                if not prepared:
                    self.discover()
                self.collect_database_cc50()
            finally:
                store.ensure_output_directory()
                self.refresh_cc50()
                self.export_existing()
                self.write_summary()
            log.info("Database results saved. Workbook: %s", store.directory / "measurements.xlsx")
            return

        structure_network = CachedNetwork(store.directory / "structure_requests.sqlite")
        self.extractor.cell_registry = Cellosaurus(structure_network)
        literature_only = self.config.input_dois is not None
        structures_api = None if literature_only else StructureLookup(structure_network)
        molecule_files = PmcMoleculeFiles(structure_network)
        try:
            if not prepared:
                self.discover()
            self.collect_database_cc50()
            structures = {} if literature_only else self.known_structures()
            self.requeue_changed_documents()
            self.revalidate_saved_extractions(
                structures, structures_api, molecule_files
            )
            self.exporter.write(store, cell_registry=self.extractor.cell_registry)
            self.write_summary()
            self.retry_model_limit_errors()
            pending = store.pending(self.config.paper_doi)
            log.info("Paper queue: %s", store.counts())
            limit = self.config.max_papers if max_papers is None else max_papers
            batch = pending[:limit]
            async with AsyncExitStack() as stack:
                downloader = await stack.enter_async_context(
                    PaperDownloader(store.directory)
                )
                progress = stack.enter_context(doi_progress(literature_only))
                task = progress.add_task(
                    "DOI list", total=len(batch), review=0, deferred=0, stage=""
                )
                review = deferred = 0
                for index, paper in enumerate(batch, 1):
                    store.ensure_output_directory()
                    doi = paper["doi"]
                    stage = "download"
                    try:
                        path = store.directory / (paper["md"] or "")
                        if not path.is_file() or paper["state"] != "ready":
                            progress.update(
                                task, stage=f"Downloading {doi}", refresh=True
                            )
                            paper_log.info("Downloading paper %s", doi)
                            path, sha, original = await downloader.download(doi)
                            store.ensure_output_directory()
                            store.ready(doi, path, sha, original)
                        else:
                            sha = paper["sha"]
                            original = json.loads(paper["original"] or "{}")
                        stage = "document preparation"
                        progress.update(
                            task, stage=f"Preparing {doi}", refresh=True
                        )
                        try:
                            document = DocumentParser().read(path, sha)
                        except (OSError, ValueError):
                            with store.db:
                                store.db.execute(
                                    "UPDATE paper SET state='queued',md=NULL WHERE doi=?",
                                    (doi,),
                                )
                            raise
                        stage = "Qwen extraction"
                        progress.update(
                            task, stage=f"Qwen · {doi}", refresh=True
                        )
                        paper_log.info("Qwen is reading %s", doi)
                        document.attached_structures = molecule_files.collect(
                            doi, original
                        )
                        if self.config.scaffold_map:
                            document.scaffold_structures = self.config.scaffold_map.collect(
                                doi, document
                            )
                        if (
                            self.config.companion_nomenclature
                            and doi == self.config.companion_nomenclature.doi
                        ):
                            self.config.companion_nomenclature.attach(document)
                        rows, verdict, audit = self.extractor.extract(
                            doi, document, structures
                        )
                        if structures_api:
                            rows = list(structures_api.enrich(rows, document))
                        if "stages" in audit:
                            audit["stages"]["accepted_with_smiles_after_lookup"] = sum(
                                bool(row.smiles) for row in rows
                            )
                        if audit.get("generation") or (audit["rejected"] and not rows):
                            verdict = "needs_review"
                        store.ensure_output_directory()
                        store.finish(doi, rows, verdict, audit)
                        review += bool(audit["rejected"] or verdict == "needs_review")
                        if audit["rejected"]:
                            paper_log.warning(
                                "Paper %s has %d model selections that need review",
                                doi,
                                len(audit["rejected"]),
                            )
                        if generation := audit.get("generation"):
                            paper_log.warning(
                                "Incomplete Qwen output for %s: %s", doi, generation
                            )
                    except sqlite3.Error:
                        store.ensure_output_directory()
                        raise
                    except (ValueError, RuntimeError, OSError, TimeoutError) as exc:
                        store.ensure_output_directory()
                        store.failed(doi, exc, stage)
                        deferred += 1
                        paper_log.warning("Deferred paper %s: %s", doi, exc)
                    else:
                        paper_log.info(
                            "Saved paper %s: %s, %d IC50 and %d CC50 rows",
                            doi,
                            verdict,
                            sum(row.endpoint == "IC50" for row in rows),
                            sum(row.endpoint == "CC50" for row in rows),
                        )
                    progress.update(
                        task, advance=1, review=review, deferred=deferred, stage=""
                    )
                    if index % 10 == 0 and index < len(batch):
                        store.ensure_output_directory()
                        self.refresh_cc50()
                        self.exporter.write(store, cell_registry=self.extractor.cell_registry)
                        self.write_summary()
        finally:
            try:
                store.ensure_output_directory()
                self.refresh_cc50()
                self.exporter.write(store, cell_registry=self.extractor.cell_registry)
                self.write_summary()
                log.info(
                    "Run status: %s. Workbook: %s",
                    store.counts(),
                    store.directory / "measurements.xlsx",
                )
            finally:
                structure_network.close()

    def export_existing(self):
        self.store.ensure_output_directory()
        with closing(CachedNetwork(self.store.directory / "structure_requests.sqlite")) as network:
            self.exporter.write(self.store, cell_registry=Cellosaurus(network))

    def requeue_changed_documents(self):
        store = self.store
        previous = store.get("extraction_revision", 0)
        if previous >= 5:
            return
        footnotes, reformat = [], []
        for doi, filename, metadata in store.db.execute(
            """SELECT doi, md, original FROM paper
               WHERE eligible=1 AND state IN ('done','ready') AND md IS NOT NULL"""
        ):
            try:
                lines = (store.directory / filename).read_text().splitlines()
            except OSError:
                continue
            original = json.loads(metadata or "{}")
            if original.get("format") == "pdf" and original.get("path"):
                reformat.append((doi,))
                continue
            if previous < 4 and original.get("format") == "xml" and original.get("path"):
                source = Path(original["path"])
                try:
                    xml = ElementTree.parse(source).getroot()
                    for node in xml.iter():
                        node.tag = node.tag.rsplit("}", 1)[-1]
                    detached_tables = previous < 3 and any(
                        article.find("back//table-wrap") is not None
                        for article in xml.iter("article")
                    )
                    citations_in_tables = (
                        xml.find(".//table//xref[@ref-type='bibr']") is not None
                    )
                    if detached_tables or citations_in_tables:
                        reformat.append((doi,))
                        continue
                except (ElementTree.ParseError, OSError):
                    pass
            if any(
                ("＞" in line or "＜" in line or "＝" in line)
                or (previous < 2 and line.startswith("|")
                    and re.search(r"(?i)\b(?:IC|CC)50[a-z]\b", line))
                for line in lines
            ):
                footnotes.append((doi,))
        with store.db:
            store.db.executemany(
                "UPDATE paper SET state='ready' WHERE doi=?", footnotes
            )
            store.db.executemany(
                "UPDATE paper SET state='queued',md=NULL,error='',error_stage='' WHERE doi=?",
                reformat,
            )
            store.set("extraction_revision", 5)
        if footnotes or reformat:
            log.info(
                "Queued %d saved papers to refresh article tables or footnote headers",
                len(footnotes) + len(reformat),
            )

    def needs_saved_validation(self):
        return bool(self.store.db.execute(
            """SELECT 1 FROM paper WHERE eligible=1 AND state='done'
               AND json_array_length(audit, '$.response.rows') > 0
               AND (? < 3 OR json_extract(audit, '$.cell_registry_unavailable') = 1)
               LIMIT 1""",
            (self.store.get("qwen_validation_revision", 0),),
        ).fetchone())

    def revalidate_saved_extractions(
        self, structures, structures_api, molecule_files=None
    ):
        store = self.store
        revision = store.get("qwen_validation_revision", 0)
        incomplete = False
        papers = store.db.execute(
            """SELECT doi, md, sha, audit, original FROM paper
               WHERE eligible=1 AND state='done' AND md IS NOT NULL
               AND audit IS NOT NULL
               AND (? < 3 OR json_extract(audit, '$.cell_registry_unavailable') = 1)""",
            (revision,),
        ).fetchall()
        reviewed = 0
        for doi, filename, checksum, raw_audit, original in papers:
            previous = json.loads(raw_audit) or {}
            response = previous.get("response")
            if not response or not response.get("rows"):
                continue
            try:
                document = DocumentParser().read(store.directory / filename, checksum)
            except (OSError, ValueError):
                with store.db:
                    store.db.execute(
                        "UPDATE paper SET state='queued',md=NULL WHERE doi=?", (doi,)
                    )
                continue
            if previous.get("slot_schema", 1) != SLOT_SCHEMA and tuple(
                legacy_slot_positions(document.lines)
            ) != tuple(slot.position for slot in document.slots.values()):
                with store.db:
                    store.db.execute(
                        "UPDATE paper SET state='ready' WHERE doi=?", (doi,)
                    )
                continue
            if molecule_files:
                document.attached_structures = molecule_files.collect(
                    doi, json.loads(original or "{}")
                )
            if self.config.scaffold_map:
                document.scaffold_structures = self.config.scaffold_map.collect(
                    doi, document
                )
            if (
                self.config.companion_nomenclature
                and doi == self.config.companion_nomenclature.doi
            ):
                self.config.companion_nomenclature.attach(document)
            rows, verdict, audit = self.extractor.parse(
                doi, document, structures, response, self.config.virus,
                cell_registry=self.extractor.cell_registry,
            )
            if audit.get("cell_registry_unavailable"):
                incomplete = True
                log.warning("Cellosaurus lookup incomplete for %s. Saved rows retained.", doi)
                continue
            if structures_api:
                rows = list(structures_api.enrich(rows, document))
            audit["stages"]["accepted_with_smiles_after_lookup"] = sum(
                bool(row.smiles) for row in rows
            )
            if generation := previous.get("generation"):
                audit["generation"] = generation
            if "candidate_count" in previous:
                audit["candidate_count"] = previous["candidate_count"]
                audit["stages"]["candidate_values"] = previous["candidate_count"]
            if "candidate_table_cells" in previous.get("stages", {}):
                audit["stages"]["candidate_table_cells"] = previous["stages"]["candidate_table_cells"]
            if "inference" in previous:
                audit["inference"] = previous["inference"]
            store.finish(
                doi,
                rows,
                "needs_review"
                if generation or (audit["rejected"] and not rows)
                else verdict,
                audit,
            )
            reviewed += 1
        if not incomplete:
            with store.db:
                store.set("qwen_validation_revision", 3 if self.extractor.cell_registry else 2)
        if reviewed:
            log.info("Revalidated %d saved Qwen responses against the source", reviewed)

    def retry_model_limit_errors(self):
        store = self.store
        if store.get("model_limit_retry") == 1:
            return
        with store.db:
            modified = store.db.execute(
                """UPDATE paper SET error='',error_stage=''
                   WHERE state='ready' AND error_stage='Qwen extraction'
                   AND (error LIKE '%model context window%' OR error LIKE '%token limit%')"""
            ).rowcount
            store.set("model_limit_retry", 1)
        if modified:
            log.info(
                "Queued %d papers after recovering from model size limits", modified
            )

    def collect_database_cc50(self):
        if self.config.input_dois is None and self.config.include_cc50:
            collect_compound_cc50(
                self.store.directory / "chembl_enrichment",
                self.config.virus,
                self.store.measurements(),
            )
            self.refresh_cc50()

    def refresh_cc50(self):
        if self.config.input_dois is not None or not self.config.include_cc50:
            return
        data = load(self.store.directory / "chembl_enrichment" / "chembl_cc50.json", {})
        if not data:
            return
        stats = {
            "molecules_total": data["molecules_total"],
            "molecules_checked": len(data["molecules_checked"]),
            "records": len(data["records"]),
            "failed_batches": len(data["failures"]),
        }
        if self.store.get("chembl_toxicity") == stats:
            return
        with self.store.db:
            self.store.insert(Measurement(**record) for record in data["records"])
            self.store.set("chembl_toxicity", stats)
        log.info("ChEMBL compound CC50 progress: %s", stats)

    def write_summary(self):
        from collections import Counter
        from datetime import datetime, timezone

        store = self.store
        accepted = [
            row
            for row in store.measurements()
            if not measurement_identity_errors(
                row.get("smiles"), row.get("cell"), row.get("compound")
            )
        ]
        records = Counter(f"{row['source']} {row['endpoint']}" for row in accepted)
        final_rows = deduplicate(accepted)
        final_counts = Counter(row["endpoint"] for row in final_rows)
        name_only = Counter(row["endpoint"] for row in final_rows if not row["smiles"])
        pubchem = Counter(
            row["endpoint"]
            for row in final_rows
            if (row.get("structure_source") or "").startswith(
                "https://pubchem.ncbi.nlm.nih.gov/"
            )
        )
        outcomes = dict(
            store.db.execute(
                "SELECT verdict,count(*) FROM paper WHERE eligible=1 AND state='done' GROUP BY verdict"
            )
        )
        failures = dict(
            store.db.execute(
                "SELECT error_stage,count(*) FROM paper WHERE eligible=1 AND error!='' GROUP BY error_stage"
            )
        )
        qwen_outcomes = dict(
            store.db.execute(
                """SELECT CASE
                       WHEN json_type(audit, '$.response.verdict') IS NULL THEN 'prescreen'
                       WHEN json_type(audit, '$.generation') IS NOT NULL THEN 'partial_response'
                       ELSE 'complete_response'
                   END AS outcome, count(*)
                   FROM paper
                   WHERE eligible=1 AND state='done' AND audit IS NOT NULL
                   GROUP BY outcome"""
            )
        )
        extraction_stages = {}
        for doi, audit_text in store.db.execute(
            "SELECT doi,audit FROM paper WHERE eligible=1 AND state='done' AND audit IS NOT NULL"
        ):
            audit = json.loads(audit_text)
            if stages := audit.get("stages"):
                extraction_stages[doi] = stages
        save(
            store.directory / "run_summary.json",
            {
                "updated_utc": datetime.now(timezone.utc).isoformat(),
                "taxid": str(self.config.virus.tax_id) if self.config.virus else None,
                "article_annotation_enabled": self.config.use_llm,
                "paper_states": store.counts(),
                "validated_source_records_before_dedup": dict(records),
                "deferred_by_stage": failures,
                "workbook_counts_after_dedup": dict(final_counts),
                "name_only_rows": dict(name_only),
                "pubchem_structure_rows": dict(pubchem),
                "paper_outcomes": outcomes,
                "qwen_article_outcomes": qwen_outcomes,
                "qwen_extraction_stages_by_doi": extraction_stages,
                "chembl_toxicity": store.get("chembl_toxicity", {}),
            },
        )
