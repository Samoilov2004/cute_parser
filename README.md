# cute_parser

Collect published cellular IC50 and CC50 measurements from a virus search or a DOI list.

## Run

```sh
cd ~/Desktop/cute_parser
python3 main.py
```

The launcher uses the project's `.venv` when present. On a new checkout, use Python 3.11 on Apple Silicon with macOS 26 or later for the pinned MLX version. From the project directory, set up the environment and download the local model once.

```sh
python3.11 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/hf download mlx-community/Qwen3-8B-4bit \
  --revision 545dc4251c05440727734bcd94334791f6ab0192 \
  --local-dir models/qwen3-8b-4bit
```

For optional systematic-name conversion, install Java 8 or later. The project includes the [OPSIN CLI 2.9.0 release](https://github.com/dan2097/opsin/releases/tag/2.9.0) at `tools/opsin-cli-2.9.0.jar` and its [MIT license](tools/opsin-LICENSE.txt).

Choose a mode in the terminal:

1. **Virus TaxID**. Enter a numeric NCBI TaxID or `VACV` for TaxID 10245. The search reports the number of unique DOIs and pending papers before you choose how many to process. Enter a number or `all`. This mode also collects ChEMBL records.
2. **DOI list**. Supply a `.txt` file with one DOI per line, or a `.csv`, `.tsv`, or `.xlsx` file with a DOI column. The CLI normalizes DOI URLs and removes duplicates. It downloads those articles and uses local Qwen for extraction, without calling ChEMBL or PubChem. No TaxID is required. The same mode is available via `python3 main.py --doi-list /path/to/dois.xlsx`.

Both modes ask for IC50 alone or IC50 with CC50, the output directory, and the local model. Network access is required for article downloads and live discovery. Qwen runs locally.

Article SMILES and InChI columns can supply structures directly. Printed systematic names can be converted locally when Java and the bundled [OPSIN CLI 2.9.0](https://github.com/dan2097/opsin/releases/tag/2.9.0) are available at `tools/opsin-cli-2.9.0.jar`. A paper's XML can also link to public PMC Cloud molecule files. The output records the supporting source, and a paper-local code requires evidence from that paper.

In workflow 1, select whether to annotate articles with local Qwen. Choose **No** to collect database measurements and export Excel without building the article queue. The selected mode is reused when resuming the folder.

Use `python3 main.py --candidates-only` to build the DOI queue before downloading papers or running Qwen. The search combines PMC, Europe PMC records outside PMC, PubMed MeSH, Crossref, PMC tables and results, and PubMed citations. The queue retains unique DOIs with a PMID, including publications indexed by ChEMBL.

Press Ctrl+C to pause. To resume, select the same mode and directory, then choose **Resume**. A paper interrupted during generation is retried. A DOI-list run can resume from its saved list through the menu. Use `--max-papers 5` to limit the number of papers attempted in a session. Use `--paper-doi DOI --max-papers 1` for one targeted literature extraction in virus mode. A first virus run can also use `--chembl-snapshot /path/to/chembl` to read a complete existing snapshot.

For one paper, `--companion-nomenclature PATH` adds verified structural names from a cited supplementary publication. The JSON file has `doi`, `source` (its HTTPS URL) and `headings` with `code`, `name` and `location` for each entry. At least two labeled structures must agree with the article and each new code must appear in its table. Reuse the same file when resuming the run.

## Code

- `main.py` selects the Python environment, opens the run, and starts the requested mode.
- `src/interface.py` owns command-line arguments, prompts, and terminal logging.
- `src/get_literature_queue.py` finds publication candidates. `src/chembl.py` handles ChEMBL measurements and document lookups.
- `src/get_paper_by_doi.py` exposes the downloader. Its providers, HTTP client, validation, and cache are in `src/paper_download/`.
- `src/pipeline.py` coordinates the work. `src/run_store.py` saves progress and measurements.

## Run output

- `literature_candidates.json` lists queued publications and their discovery sources.
- `run.sqlite3` stores the queue, article status, and measurements.
- `documents/` stores original articles and prepared text. `logs/run.log` records run events.
- `chembl_enrichment/` checkpoints the compound-based ChEMBL CC50 search across publications. `run_summary.json` reports current coverage and deferred papers.
- `measurements.xlsx` contains **only_IC50**, **cell_lines**, and **errors** in IC50-only mode. When CC50 is enabled, it also contains **only_CC50** and **IC50_CC50**. **only_CC50** links to the CC50 results page in ChEMBL. Each exported measurement requires a named cell line and either SMILES or a confirmed compound name. **only_IC50** includes reported values, units, and structure provenance. The combined sheet keeps IC50 values that can be expressed in µM and joins an unambiguous CC50 from the same publication and compatible assay context.

### PDF tables and compound scaffolds

For text PDFs, the downloader locates table cells on the page and passes their
headers, caption, and footnotes through the same parser as XML. The Excel source
evidence identifies the PDF page. The article-specific extraction counters are
available under `qwen_extraction_stages_by_doi` in `run_summary.json`.

Use `python main.py --scaffold-map scaffolds.json` to supply a reviewed core
structure for a table whose compound rows define R groups. The JSON is keyed by
DOI, and each entry uses the table's printed caption and one mapped dummy atom
per R group. Here is a synthetic example.

```json
{
  "10.1234/example": [
    {
      "table": "Table 1. Substituent definitions.",
      "smiles": "c1c([*:1])ccc([*:2])c1",
      "fragments": {"ExampleFragment": "*OC"}
    }
  ]
}
```

The parser reads the `Compound`, `R1`, and `R2` columns, then joins the resulting
structure to measurements by compound label inside that DOI. The optional
`fragments` mapping gives an explicitly reviewed SMILES with one dummy attachment
atom for labels outside the built-in abbreviations. Use the same map when
resuming the run. Review the scaffold and attachment points against the figure
before supplying them.

### Cell-line validation

The parser uses the relevant value's table header, caption, assay note or
supporting text to establish its cell line. It checks named lines against
Cellosaurus by exact name or synonym and caches the lookup. The detailed Excel
sheets include the Cellosaurus accession and source coordinates. Ambiguous or
unconfirmed assignments appear on the errors sheet. A source that specifies
primary human fibroblasts may retain that description without an accession.

### Cell lines in the workbook

The `cell_lines` worksheet lists the unique cell lines from the exported
measurements. It includes a Cellosaurus ID, a link, and short English and
Russian descriptions assembled from the registry's species, origin and
category fields. Primary cell descriptions are kept as reported by the article.

In `IC50_CC50`, `is_checked` is an automatic flag. It is true when the source
and Cellosaurus corroborate the line for the IC50 and any displayed CC50.
A conflicting CC50 join or missing evidence produces false.
