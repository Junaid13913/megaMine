# megaMine

[![tests](https://github.com/Junaid13913/megaMine/actions/workflows/tests.yml/badge.svg)](https://github.com/Junaid13913/megaMine/actions/workflows/tests.yml)
![python](https://img.shields.io/badge/python-3.10%2B-0a7d72)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24963899.svg)](https://doi.org/10.5281/zenodo.24963899)

**Literature evidence for precision oncology, from PubMed.**

megaMine reads PubMed abstracts and pulls out *gene - drug - cancer* evidence: which drug was
tested for which altered gene in which cancer, and whether the paper reports benefit (efficacy)
or **resistance**. Every result keeps its PubMed ID and the sentence it came from.

On top of the extracted evidence it can

- track how evidence for a gene-drug pair changes over time (e.g. resistance appearing),
- flag gene-drug pairs where papers disagree (efficacy vs resistance),
- link drugs to ClinicalTrials.gov,
- build a gene-drug-cancer knowledge graph,
- make a **patient report** from a tumour mutation file (MAF), and
- write everything to Excel and a stand-alone HTML report.

> Research use only. megaMine summarises published literature; it does not give treatment advice.

---

## Install (5 minutes)

You need Python 3.10 or newer.

```bash
conda create -n megamine python=3.11 -y
conda activate megamine
pip install "git+https://github.com/Junaid13913/megaMine.git@v2.4.0"
```

To reproduce the paper exactly, install the frozen version instead: `...megaMine.git@v2.3-benchmark`.

## First run

```bash
megaMine setup      # asks for your email (required by NCBI) and an optional NCBI API key — once
megaMine doctor     # checks that everything works
megaMine demo            # example 1: a patient report (invented data), opens the report when done
megaMine demo --search   # example 2: a literature search (EGFR and osimertinib), a few minutes
```

You need an internet connection (PubMed, HGNC, ClinicalTrials.gov). Run time grows with the number of
papers searched; an NCBI API key makes every run faster.

Your settings are saved in `~/.config/megamine/config.json`, readable only by you.
A free NCBI API key makes runs faster: <https://account.ncbi.nlm.nih.gov/settings/> → *API Key Management*.

---

## Everyday use

### A patient's mutation file (MAF)

```bash
megaMine patient my_patient.maf --cancer NSCLC
```

The report and an Excel file are written to `megamine_results/my_patient/`.
Known cancer types: NSCLC, breast cancer, colorectal cancer, acute myeloid leukemia,
cholangiocarcinoma, gastrointestinal stromal tumor, thyroid cancer, urothelial carcinoma, lymphoma, glioma.

Papers are spread over the publication years (use `--newest-only` for only the newest).
Useful options: `--years 2015-2025`, `--max-records 500` (more papers per variant; slower),
`--vaf-min 0.05`, `--out folder`, `--no-open`.
OncoKB annotation is added automatically if you enter an OncoKB token in `megaMine setup`
(free for academic use: <https://www.oncokb.org/account/register>).

> **Privacy.** The MAF file stays on computer. megaMine only sends gene, variant, drug and cancer
> names (e.g. "KRAS G12C", "NSCLC") to PubMed, ClinVar and ClinicalTrials.gov (and OncoKB if you added
> a token) — never sample IDs or the file itself. Keep real patient files out of git (`*.maf` is in `.gitignore`).

### A literature search

```bash
megaMine search "EGFR AND osimertinib" --years 2015-2025
megaMine search "ALK AND lorlatinib" --all-modules     # adds knowledge graph + ClinicalTrials.gov
```

Results: `megamine_results/<query>_report.xlsx` and `..._HTML_REPORT.html`.

Each row of the Excel file is one evidence sentence, for example:

| biomarker | drug_primary | canonical_cancer_type | evidence_type | resistance_evidence | pmid |
|---|---|---|---|---|---|
| EGFR | osimertinib | Non-Small Cell Lung Cancer | efficacy | no | ... |
| EGFR | osimertinib | Non-Small Cell Lung Cancer | resistance | yes | ... |

(The full table also has the alteration, study design, year, the sentence itself and more.)

From Python, see `examples/literature_search_example.py` and `examples/maf_analysis_example.py`.

### What comes out

| File | What it is |
|---|---|
| `*.xlsx` | one row per evidence sentence (gene, drug, cancer, efficacy/resistance, PMID, sentence) + summary sheets |
| `*_HTML_REPORT.html` / `*_megaMine_report.html` | readable report; open in any browser, works offline |
| `*_graph_nodes.csv`, `*_graph_edges.csv`, `*.graphml` | knowledge graph (with `--all-modules`) for Cytoscape / Neo4j |

---

## When something goes wrong

megaMine explains problems in plain words and suggests a fix. Common ones:

| Message | Fix |
|---|---|
| *Your email is not set yet* | `megaMine setup` |
| *Cannot reach PubMed/NCBI* | check internet/VPN, then `megaMine doctor` |
| *NCBI is limiting requests* | add an NCBI API key in `megaMine setup`, or wait a minute |
| *missing column(s)* | a MAF needs `Hugo_Symbol`, `Variant_Classification`, `HGVSp_Short` |

---

## For advanced users

The original commands still work and accept every option:

```bash
megaMine --q "EGFR AND erlotinib AND NSCLC" --years 2020-2024 --max-records 500 --out my_run \
         --year-binned --output-graph --link-trials
megaMine-extract --q "..." --years 2015-2025 --out rows        # extractor only
megaMine-maf --maf patient.maf --cancer NSCLC --out results/   # patient pipeline
```

Email, API key and gene-list cache are filled in from `megaMine setup` when not given.
Environment variables `NCBI_EMAIL`, `NCBI_API_KEY`, `ONCOKB_TOKEN`, `MEGAMINE_HGNC_CACHE` override the saved settings.
Outputs are reproducible: the same input gives the same output (fixed hash seed).

## How it works (short)

1. **Search** PubMed and fetch abstracts (newest first, or spread over the years with `--year-binned`;
   patient reports always spread them).
2. **Normalise** genes to HGNC symbols and drugs to a ChEMBL-based vocabulary (2,305 drugs, 20,823 synonyms).
3. **Pair** genes, drugs and cancers that occur in the same sentence and classify the sentence as efficacy,
   resistance, review or background with transparent rules.
4. **Check** each pair with an offline rule-based verifier (relation present, negation, speculation).
   An optional LLM verifier can be switched on (`--llm-verify`); it is off by default and was not used in the paper.
5. **Analyse** time trends, disagreements, trials and the graph; **report** to Excel and HTML.

## Benchmarks and paper

All benchmark code is in [`benchmarks/`](benchmarks/README.md): CIViC external validation, temporal
rediscovery of resistance mechanisms, ablation, a 121,852-paper scale run, knowledge-graph link prediction,
patient-level drug ranking and the public CIViCmine gold standard. The results reported in the paper were
produced with the frozen tag **`v2.3-benchmark`**; v2.4 adds the easy commands and report fixes and leaves
extraction unchanged.

## Tests

```bash
git clone https://github.com/Junaid13913/megaMine.git && cd megaMine
pip install -e ".[test]" && pytest -q      # runs offline
```

## Citation

If you use megaMine, please cite the software:

> Junaid M. *megaMine: literature evidence mining for precision oncology.* Zenodo. https://doi.org/10.5281/zenodo.24963899

- All versions (always the latest): [10.5281/zenodo.24963899](https://doi.org/10.5281/zenodo.24963899)
- **v2.3-benchmark**, the frozen version behind every result in the manuscript: [10.5281/zenodo.24963900](https://doi.org/10.5281/zenodo.24963900)
- v2.4.0: [10.5281/zenodo.24963901](https://doi.org/10.5281/zenodo.24963901)

The manuscript describing megaMine is in preparation.

## License

See `LICENSE`.

## Author

Muhammad Junaid · Ajou Precision Medicine Lab (APML), Ajou University School of Medicine, South Korea ·
junaidm@ajou.ac.kr
