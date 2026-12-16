# megaMine benchmark & validation suite

Eight benchmarks, the ones reported in the paper. All of them run
megaMine through its command-line tools and read the Excel it writes, so they keep
working when megaMine's internal code changes. Every random step uses a fixed seed.
All paper results were produced with release v2.3-benchmark (DOI 10.5281/zenodo.24963900).

| # | Benchmark | Question | Ground truth |
|---|---|---|---|
| B0 | Clinical areas | Does megaMine work beyond EGFR? How fast is it? | — (descriptive) |
| B1 | CIViC validation | Does it recover expert-curated gene–drug evidence and its direction? | CIViC curators |
| B2 | Rediscovery | When would its resistance signal have surfaced known resistance mechanisms? | Landmark publications |
| B3 | Ablation | What does each component add? | Same data, one component replaced |
| B6 | Corpus analysis | What does it find across 121,852 PubMed abstracts? | — (descriptive) |
| B7 | Knowledge graph | Does the evidence graph predict gene–drug relations reported later? | Relations first reported 2021–2023 |
| B8 | Patient ranking | Does it rank CIViC-supported drugs high and resistant drugs low for real patients? | CIViC, 150 CPTAC patients |
| B9 | CIViCmine corpus | Sentence-level precision and recall on an independent annotated corpus | CIViCmine annotators |

## Setup (inside the megaMine repository)

```bash
cd megaMine   # the repository folder
export NCBI_API_KEY="your-key"  NCBI_EMAIL="you@example.org"
export MEGAMINE_HGNC_CACHE="$PWD/tests/output/hgnc_cache.json"
pip install -e .   # makes `megaMine` and `megaMine-extract` available
```

`benchmark_results/` is created automatically; add it to `.gitignore`.
Runs are cached: re-running a benchmark reuses finished megaMine outputs.

## Run order and rough runtime

```bash
# B0 — 7 clinical areas (~20 papers/year); produces reports for B3   [~3–5 h]
python benchmarks/b0_case_studies.py --out benchmark_results/b0_cases --scaling

# B3 — ablation on the B0 reports (minutes)
python benchmarks/b3_ablation.py --reports benchmark_results/b0_cases/*_report.xlsx \
       --out benchmark_results/b3_ablation

# B1 — CIViC validation                                                         [~1–2 h for 300 PMIDs]
curl -L -o civic_evidence.tsv https://civicdb.org/downloads/nightly/nightly-ClinicalEvidenceSummaries.tsv
python benchmarks/b1_civic_validation.py --civic civic_evidence.tsv --n 300 --pubtator \
       --out benchmark_results/b1_civic

# B2 — temporal rediscovery of 8 resistance mechanisms                           [~3–4 h]
python benchmarks/b2_temporal_rediscovery.py --out benchmark_results/b2_temporal --per-year 30

# B6 — corpus analysis (PubMed 2005–2025, sharded and resumable)              [days]
python benchmarks/b6_big_run.py --count-only
python benchmarks/b6_big_run.py --out benchmark_results/b6_big_run
python benchmarks/b6_postprocess.py --run benchmark_results/b6_big_run --out figures

# B7 — knowledge graph and link prediction on the B6 evidence (minutes)
python benchmarks/b7_knowledge_graph.py --reports <B6 evidence: b6_evidence_clean.csv.gz> \
       --split-year 2021 --neg-sampling both --out benchmark_results/b7_kg
python benchmarks/b7_export_for_R.py --reports <same file> --out figures/Fig4_knowledge_graph_source_data.xlsx

# B8 — patient ranking (CPTAC mutations from cBioPortal, 30 patients per cohort)
python benchmarks/fetch_cbioportal_maf.py brca_cptac_2020 coad_cptac_2019 ... --out cptac
python benchmarks/b8_patient_level.py --civic civic_evidence.tsv \
       --cohort breast:cptac/brca_cptac_2020/data_mutations.txt ... --n-per-cancer 30 \
       --out benchmark_results/b8_patient                   # per-patient PubMed searches
python benchmarks/b8v2_knowledge_base.py --run benchmark_results/b6_big_run --civic civic_evidence.tsv \
       --cohort breast:cptac/brca_cptac_2020/data_mutations.txt ... --out benchmark_results/b8v2   # B6 evidence

# B9 — CIViCmine annotated corpus (test split)
python benchmarks/b9_public_gold.py --corpus <civicmine test corpus> \
       --civicmine civicmine_sentences.tsv.gz --out benchmark_results/b9_public_gold
```

Try any benchmark small first, e.g. `b1 … --n 20`, `b2 … --events T790M --per-year 10`,
`b0 … --cases egfr_nsclc --per-year 5`.

Each benchmark writes an Excel workbook with full detail and a `SUMMARY.md` with the
headline numbers and 95% confidence intervals.

## Methodological choices to report in the paper

- **Confidence intervals**: percentile bootstrap, 2,000 resamples, over independent units
  (PMIDs in B1, patients in B8, items in B9).
- **B1**: CIViC is incomplete, so megaMine relations missing from CIViC are not
  necessarily wrong; the "CIViC-supported fraction" is a lower bound on precision.
  Co-occurrence there is a recall ceiling, not a competing extractor.
- **B2**: queries never contain the mechanism name; landmark years are listed with
  references in the script — confirm them before publishing.
- **B3**: one transparent contradiction rule is applied identically to every configuration.
- **B8**: patients split into development and test halves within each cohort; the
  primary setting is chosen on development patients and only test results are reported.
- **B9**: only the CIViCmine test split is used to compare with CIViCmine, because its
  classifier was trained on the training split.

## Known limitation found while building this

`modules/temporal.py` defines year bins starting at 2018, so megaMine's own trend
classification cannot analyse earlier literature. B2 therefore builds its yearly series
directly from megaMine's extracted rows (its resistance refinement is still used). Making
the bins configurable would let the temporal module itself run on historical windows.
