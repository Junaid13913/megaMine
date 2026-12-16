# Changelog

## v2.4.5 - 2026-12-16
- Benchmark scripts numbered B0–B7, matching the manuscript; README updated.
- No change to megaMine itself: extraction and ranking are identical to v2.3-benchmark.

## v2.4.4 - 2026-12-16
- Benchmarks: unused benchmark scripts removed; benchmarks/README now lists the
  eight benchmarks reported in the paper (B0–B3, B6–B9) with run commands.
- `benchmarks/b7_export_for_R.py`: exports the Figure 4 source data for the R figure scripts.
- No change to megaMine itself: extraction and ranking are identical to v2.3-benchmark.

## v2.4.3 - 2026-12-08
- `megaMine demo --search`: a short literature-search example (EGFR and osimertinib, knowledge graph and trial linkage).
- `examples/literature_search_example.py` (Python) and a sample of the evidence table in the README.

## v2.4.2 — 2026-12-08
- Zenodo DOIs in README and CITATION.cff (all versions: 10.5281/zenodo.24963899; v2.3-benchmark: 10.5281/zenodo.24963900).
- Python 3.10 or newer (3.9 is end-of-life); tests run on Python 3.10 and 3.13, Ubuntu and macOS.
- Internal planning notes and old figure drafts removed from the repository.

## v2.4.1 — 2026-12-08
- Same code as v2.4.0 plus the repository tidy-up and CI (released before the DOI files were added).

## v2.4.0 — 2026-12-08
Everyday-use release. **Extraction is identical to v2.3-benchmark.**

- Easy commands: `megaMine setup`, `doctor`, `demo`, `patient`, `search`; settings saved once
  (`~/.config/megamine/config.json`, private); plain-language error messages.
- Bundled invented demo patient (KRAS G12C, STK11 Q37*, TP53 R273H).
- Patient (MAF) report: trials table restored; evidence class follows the final cancer match;
  temporal-trend and efficacy/resistance agreement section; "OncoKB not queried" wording;
  verifier described as rule-based; list of drugs named with the gene but not verified;
  "sentence also mentions resistance" label; megaMine colours.
- Patient search spreads papers over the publication years (`--newest-only` for the old behaviour),
  300 papers per variant by default, stricter gene check, non-therapeutic compounds removed.
- Offline test suite (21 tests) and continuous integration.

## v2.3-benchmark — 2026-11
Frozen version used for every result in the manuscript.

- About 5x faster fusion detection with identical output.
- Deterministic output (fixed Python hash seed when started from the terminal commands).
- Patient pipeline gene-gate regular-expression fix.

## v2.2-benchmark
- Keep every evidence-bearing gene–drug sentence (the best sentence is always kept).

## v2.1-benchmark
- Network retries in the benchmark scripts.

## v2.0
- Temporal tracking, contradiction detection, ClinicalTrials.gov linkage, knowledge-graph export,
  patient (MAF) pipeline, HTML reports, ChEMBL drug vocabulary.
