# Changelog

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
