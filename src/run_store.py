import fcntl
import json
import sqlite3
from contextlib import contextmanager, closing
from dataclasses import asdict

from .files import RunDirectoryUnavailable


class RunStore:
    def __init__(self, directory):
        self.directory = directory

    @contextmanager
    def open(self):
        self.directory.mkdir(parents=True, exist_ok=True)
        with (self.directory / ".run.lock").open("a") as lock:
            identity = self.directory.stat()
            self._directory_identity = (identity.st_dev, identity.st_ino)
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError as exc:
                raise ValueError(
                    "Another process is using this output directory."
                ) from exc
            with closing(sqlite3.connect(self.directory / "run.sqlite3")) as self.db:
                self.db.row_factory = sqlite3.Row
                self.db.executescript("""
                    PRAGMA journal_mode=WAL;
                    CREATE TABLE IF NOT EXISTS meta(key TEXT PRIMARY KEY, value TEXT NOT NULL);
                    CREATE TABLE IF NOT EXISTS paper(doi TEXT PRIMARY KEY, title TEXT NOT NULL,
                        priority INTEGER NOT NULL, state TEXT DEFAULT 'queued', error TEXT DEFAULT '', error_stage TEXT DEFAULT '',
                        md TEXT, sha TEXT, original TEXT, verdict TEXT, audit TEXT,
                        eligible INTEGER NOT NULL DEFAULT 1);
                    CREATE TABLE IF NOT EXISTS measurement(source TEXT, record_id TEXT, payload TEXT NOT NULL,
                        PRIMARY KEY(source,record_id));
                """)
                if "eligible" not in {
                    row["name"] for row in self.db.execute("PRAGMA table_info(paper)")
                }:
                    with self.db:
                        self.db.execute(
                            "ALTER TABLE paper ADD COLUMN eligible INTEGER NOT NULL DEFAULT 1"
                        )
                if "error_stage" not in {
                    row["name"] for row in self.db.execute("PRAGMA table_info(paper)")
                }:
                    with self.db:
                        self.db.execute(
                            "ALTER TABLE paper ADD COLUMN error_stage TEXT DEFAULT ''"
                        )
                yield self

    def ensure_output_directory(self):
        try:
            current = self.directory.stat()
        except (FileNotFoundError, NotADirectoryError) as exc:
            raise RunDirectoryUnavailable(self.directory) from exc
        if (current.st_dev, current.st_ino) != self._directory_identity:
            raise RunDirectoryUnavailable(self.directory)


    def get(self, key, default=None):
        row = self.db.execute("SELECT value FROM meta WHERE key=?", (key,)).fetchone()
        return json.loads(row[0]) if row else default

    def set(self, key, value):
        self.db.execute(
            "INSERT OR REPLACE INTO meta VALUES (?,?)", (key, json.dumps(value))
        )

    def check_taxid(self, taxid):
        existing = self.get("settings", {}).get("taxid") or self.get("candidate_taxid")
        if existing and existing != str(taxid):
            raise ValueError(
                f"This directory contains a run for TaxID {existing}. Choose a different directory."
            )
        with self.db:
            self.set("candidate_taxid", str(taxid))

    def configure(self, config, model_hash):
        list_mode = config.input_dois is not None
        if list_mode and not config.use_llm:
            raise ValueError("DOI-list runs require local Qwen annotation.")
        if not list_mode and config.virus is None:
            raise ValueError("Virus search requires an NCBI TaxID.")
        taxid = str(config.virus.tax_id) if config.virus else None
        settings = {
            "taxid": taxid,
            "endpoint": "IC50+CC50" if config.include_cc50 else "IC50",
            "model": model_hash,
            "schema": 2,
        }
        if list_mode:
            settings["mode"] = "doi_list"
        if not config.use_llm:
            settings["use_llm"] = False
        if config.companion_nomenclature:
            settings["companion_nomenclature"] = config.companion_nomenclature.checksum
        if config.scaffold_map:
            settings["scaffold_map"] = config.scaffold_map.checksum
        old = self.get("settings")
        previous = (
            {**settings, "endpoint": "IC50", "schema": 1}
            if not list_mode and config.include_cc50 and config.use_llm
            else None
        )
        if old is not None and old not in (settings, previous):
            raise ValueError(
                "The saved run uses a different mode, TaxID, endpoint, model, "
                "or compound evidence. Choose a different directory."
            )
        if list_mode:
            if self.get("candidate_taxid"):
                raise ValueError(
                    "This directory contains a virus search. Choose a different directory."
                )
            saved_dois = self.get("input_dois")
            if saved_dois is not None and tuple(saved_dois) != config.input_dois:
                raise ValueError(
                    "The DOI list differs from the saved list. Choose a different directory."
                )
        else:
            self.check_taxid(taxid)
        with self.db:
            if previous is not None and old == previous:
                self.db.execute("UPDATE paper SET state='ready' WHERE state='done'")
            self.set("settings", settings)
            if list_mode:
                self.set("input_dois", config.input_dois)

    def replace_literature_selection(self, papers, report):
        with self.db:
            self.db.execute("UPDATE paper SET eligible=0")
            self.queue(papers)
            self.set("literature_report", report)

    def queue(self, papers):
        self.db.executemany(
            """INSERT INTO paper(doi,title,priority) VALUES (?,?,?)
            ON CONFLICT(doi) DO UPDATE SET
                eligible=1, priority=excluded.priority, title=excluded.title""",
            ((p.doi, p.title, p.priority) for p in papers),
        )

    def insert(self, rows):
        self.db.executemany(
            """INSERT INTO measurement VALUES(?,?,?)
                ON CONFLICT(source,record_id) DO NOTHING""",
            (
                (r.source, r.record_id, json.dumps(asdict(r), ensure_ascii=False))
                for r in rows
            ),
        )

    def ready(self, doi, path, sha, original):
        with self.db:
            self.db.execute(
                "UPDATE paper SET state='ready',md=?,sha=?,original=?,error='',error_stage='' WHERE doi=?",
                (str(path.relative_to(self.directory)), sha, json.dumps(original), doi),
            )

    def finish(self, doi, rows, verdict, audit=None):
        with self.db:
            self.db.execute(
                "DELETE FROM measurement WHERE source='Qwen' AND json_extract(payload, '$.doi')=?",
                (doi,),
            )
            self.insert(rows)
            self.db.execute(
                "UPDATE paper SET state='done',error='',error_stage='',verdict=?,audit=? WHERE doi=?",
                (verdict, json.dumps(audit, ensure_ascii=False), doi),
            )

    def failed(self, doi, exc, stage="paper"):
        with self.db:
            self.db.execute(
                "UPDATE paper SET error=?,error_stage=? WHERE doi=?",
                (str(exc) or type(exc).__name__, stage, doi),
            )

    def counts(self):
        return dict(
            self.db.execute("""SELECT CASE WHEN eligible=1 THEN state ELSE 'excluded' END AS selection, count(*)
                                      FROM paper GROUP BY selection""")
        )

    def measurements(self):
        for row in self.db.execute(
            "SELECT payload FROM measurement ORDER BY source,record_id"
        ):
            record = json.loads(row[0])
            record.setdefault("endpoint", "IC50")
            record.setdefault("compound_id", "")
            record.setdefault("structure_source", "")
            yield record

    def paper_errors(self):
        for paper in self.db.execute(
            "SELECT doi, error, error_stage, verdict, audit FROM paper WHERE eligible=1"
        ):
            doi = paper["doi"]
            if paper["error"]:
                yield (doi, "", "", paper["error_stage"] or "paper", "", paper["error"])
                continue
            audit = json.loads(paper["audit"] or "{}") or {}
            if generation := audit.get("generation"):
                complete = generation["complete_decisions"]
                total = generation["candidates"]
                yield (
                    doi,
                    "",
                    "",
                    "Qwen",
                    "",
                    f"Token limit reached after {complete} of {total} source decisions.",
                )
            for issue in audit.get("rejected", []):
                selection = issue.get("selection", {})
                slot = selection.get("slot", "")
                yield (
                    doi,
                    selection.get("compound", ""),
                    selection.get("endpoint", ""),
                    "validation",
                    issue.get("location") or (f"V{slot}" if slot else ""),
                    issue["reason"],
                )
            if paper["verdict"] == "uncertain":
                yield (
                    doi,
                    "",
                    "",
                    "Qwen",
                    "",
                    "The model marked the source evidence as inadequate.",
                )

    def pending(self, doi=None):
        where = "WHERE eligible=1 AND state!='done'"
        params = ()
        if doi:
            where += " AND doi=?"
            params = (doi,)
        return self.db.execute(
            f"SELECT * FROM paper {where} ORDER BY (error!=''), (state='ready') DESC, priority, rowid",
            params,
        ).fetchall()
