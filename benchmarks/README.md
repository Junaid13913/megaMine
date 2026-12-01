# megaMine benchmark & validation suite

Six benchmarks, each answering one question a reviewer will ask. All of them run
megaMine through its command-line tools and read the Excel it writes, so they keep
working when megaMine's internal code changes. Every random step uses a fixed seed.

| # | Benchmark | Question | Ground truth | Supports which claim |
|---|---|---|---|---|
| B0 | Case studies | Does megaMine generalise beyond EGFR? How fast is it? | — (descriptive) | Generality, scalability |
| B1 | CIViC external validation | Does it recover expert-curated gene–drug–cancer evidence and its direction? | CIViC curators | Accuracy at scale, independent of us |
| B2 | Temporal rediscovery | Would its resistance signal have surfaced known resistance mechanisms, and when? | Landmark publications | **Novel**: temporal resistance tracking |
| B3 | Ablation | What does each component add? | Same data, components switched off | **Novel**: refinement prevents false contradictions; normalization |
| B4 | Gold standard v2 sampler | — builds a blinded, stratified, double-annotation set | Two human annotators | Sentence-level precision **and** recall |
| B5 | Gold standard scoring | Precision/recall/F1 vs baselines, inter-annotator κ | B4 annotations | Core extraction accuracy |

## Setup (on your Mac, inside the megaMine repo)

```bash
cp -r benchmarks /Volumes/LaCie/megamine_v2/megaMine/
cd /Volumes/LaCie/megamine_v2/megaMine
export NCBI_API_KEY="your-key"  NCBI_EMAIL="you@ajou.ac.kr"
export MEGAMINE_HGNC_CACHE="$PWD/tests/output/hgnc_cache.json"
pip install -e .   # makes `megaMine` and `megaMine-extract` available
```

`benchmark_results/` is created automatically; add it to `.gitignore`.
Runs are cached: re-running a benchmark reuses finished megaMine outputs.

## Run order and rough runtime

```bash
# B0 — 7 clinical areas (~20 papers/year); produces reports for B3 and B4   [~3–5 h]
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

# B4 — build the annotation set from the B0 reports (minutes)
python benchmarks/b4_gold_sampler.py --reports benchmark_results/b0_cases/*_report.xlsx \
       --n 400 --out benchmark_results/b4_gold
#   -> two annotators fill gold_v2_ANNOTATE.xlsx following ANNOTATION_GUIDELINE.md

# B5 — score once annotation is done (minutes)
python benchmarks/b5_score_gold.py --annotations benchmark_results/b4_gold/gold_v2_ANNOTATE.xlsx \
       --key benchmark_results/b4_gold/gold_v2_KEY.xlsx --rescore-verifier \
       --out benchmark_results/b5_gold
```

Try any benchmark small first, e.g. `b1 … --n 20`, `b2 … --events T790M --per-year 10`,
`b0 … --cases egfr_nsclc --per-year 5`.

Each benchmark writes an Excel workbook with full detail and a `SUMMARY.md` with the
headline numbers and 95% confidence intervals.

## Methodological choices to report in the paper

- **Confidence intervals**: percentile bootstrap, 2,000 resamples, over independent units
  (PMIDs in B1, items in B5).
- **B1**: CIViC is incomplete, so megaMine relations missing from CIViC are not
  necessarily wrong; the "CIViC-supported fraction" is a lower bound on precision.
  Co-occurrence there is a recall ceiling, not a competing extractor.
- **B2**: queries never contain the mechanism name; landmark years are listed with
  references in the script — confirm them before publishing.
- **B3**: one transparent contradiction rule is applied identically to every configuration.
- **B4/B5**: strata are reweighted by their sampling fractions, so precision and recall
  estimate the whole candidate population; dev/test are split by paper; any threshold is
  tuned on dev only and reported on test only; gold labels come from two independent
  annotators with adjudication, and κ is reported.

## Known limitation found while building this

`modules/temporal.py` defines year bins starting at 2018, so megaMine's own trend
classification cannot analyse earlier literature. B2 therefore builds its yearly series
directly from megaMine's extracted rows (its resistance refinement is still used). Making
the bins configurable would let the temporal module itself run on historical windows.
