import sqlite3
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

from src.models import Paper
from src.run_store import RunStore
from src.chembl import ChEMBLDocumentIndex


class LiteratureSelectionTests(unittest.TestCase):
    def test_document_index_excludes_matches_by_either_identifier(self):
        index = ChEMBLDocumentIndex(Mock())
        papers = [
            Paper("10.1234/one", "DOI match", 0, "101"),
            Paper("10.1234/two", "PMID match", 0, "102"),
            Paper("10.1234/three", "Discovered outside ChEMBL", 0, "103"),
        ]
        with patch.object(
            index.api,
            "pages",
            side_effect=[
                [{"doi": "10.1234/ONE", "pubmed_id": None}],
                [{"doi": None, "pubmed_id": 102}],
            ],
        ) as pages:
            self.assertEqual(index.exclude(papers), [papers[2]])
        self.assertIn("doi__in", pages.call_args_list[0].args[1])
        self.assertIn("pubmed_id__in", pages.call_args_list[1].args[1])

    def test_reselection_retains_processing_state_and_disables_old_candidates(self):
        with tempfile.TemporaryDirectory() as name:
            path = Path(name)
            with sqlite3.connect(path / "run.sqlite3") as db:
                db.execute("""CREATE TABLE paper(doi TEXT PRIMARY KEY, title TEXT NOT NULL,
                    priority INTEGER NOT NULL, state TEXT DEFAULT 'queued', error TEXT DEFAULT '',
                    md TEXT, sha TEXT, original TEXT, verdict TEXT, audit TEXT)""")
            with RunStore(path).open() as store:
                first = Paper("10.1234/one", "Old ChEMBL candidate", 2)
                second = Paper("10.1234/two", "Selected again", 0)
                with store.db:
                    store.queue([first, second])
                    store.set("cursor", None)
                store.ready(second.doi, path / "paper.md", "hash", {})
                store.replace_literature_selection([second], {"selected": 1})
                self.assertEqual(store.get("literature_report"), {"selected": 1})
                rows = store.pending()
                self.assertEqual([row["doi"] for row in rows], [second.doi])
                self.assertEqual(rows[0]["state"], "ready")
                self.assertEqual(store.counts(), {"excluded": 1, "ready": 1})


class BroadSearchTests(unittest.TestCase):
    def test_pmc_and_crossref_routes_share_a_normalized_doi(self):
        from src.get_literature_queue import PublicationInventory

        inventory = PublicationInventory()
        inventory.add(
            "pmc",
            [
                {
                    "doi": "https://doi.org/10.1234/ONE",
                    "title": "Article",
                    "pmid": 101,
                    "pmcid": "PMC1234",
                },
                {"doi": "10.1234/two", "title": "No PMID"},
            ],
        )
        inventory.add("crossref", [{"doi": "10.1234/one", "title": "Article"}])
        selected = [
            next(iter(papers.values())) for papers in inventory.identified().values()
        ]
        report = inventory.report(selected)
        self.assertEqual(
            (report["unique_dois"], report["with_pmid"], report["selected"]), (2, 1, 1)
        )
        self.assertEqual(report["papers"][0]["sources"], ["pmc", "crossref"])
        self.assertEqual(report["papers"][0]["pmcid"], "PMC1234")

    def test_query_uses_the_supplied_virus(self):
        from src.models import Virus
        from src.get_literature_queue import LiteratureSource

        network = Mock()
        network.get.return_value.content = b"<TaxaSet/>"
        literature = LiteratureSource(
            Virus("11320", "Influenza A virus", ["Influenza A virus"], ["11320"]),
            network,
        )
        query = literature.broad_query()
        self.assertIn("Influenza A virus", query)
        self.assertNotIn("VACV", query)
        self.assertEqual(network.get.call_args.args[1]["id"], "11320")
