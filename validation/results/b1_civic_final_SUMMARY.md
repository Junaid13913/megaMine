# B1 — CIViC external validation

CIViC predictive evidence, 300 PMIDs sampled (seed 20261201), 15 cancer groups. PMID-level bootstrap 95% CIs.

## megaMine (all rows)
- **retrieved**: 66.7% (95% CI 61.3–71.7)
- **gene_found**: 58.7% (95% CI 53.3–64.0)
- **drug_found**: 63.3% (95% CI 58.0–68.7)
- **pair_any**: 55.7% (95% CI 50.3–61.3)
- **pair_recall**: 48.6% (95% CI 43.2–53.9)
- **triplet_any**: 38.7% (95% CI 33.0–44.3)
- **direction_accuracy**: 82.5% (95% CI 76.5–88.1) — 205/248 pairs
- **civic_supported_fraction (precision lower bound)**: 46.0% — 263/572 predicted pairs

## megaMine (verified rows)
- **retrieved**: 28.0% (95% CI 23.0–33.0)
- **gene_found**: 25.3% (95% CI 20.7–30.3)
- **drug_found**: 26.3% (95% CI 21.3–31.3)
- **pair_any**: 23.7% (95% CI 19.0–28.7)
- **pair_recall**: 20.7% (95% CI 16.3–25.2)
- **triplet_any**: 17.7% (95% CI 13.3–22.0)
- **direction_accuracy**: 84.8% (95% CI 76.2–92.9) — 87/103 pairs
- **civic_supported_fraction (precision lower bound)**: 48.4% — 106/219 predicted pairs

## Co-occurrence baseline
- **retrieved**: 100.0% (95% CI 100.0–100.0)
- **gene_found**: 84.3% (95% CI 80.0–88.3)
- **drug_found**: 77.3% (95% CI 72.3–82.0)
- **pair_any**: 66.0% (95% CI 60.3–71.0)
- **pair_recall**: 60.1% (95% CI 54.5–65.1)

## PubTator3 relations
- **retrieved**: 100.0% (95% CI 100.0–100.0)
- **gene_found**: 86.3% (95% CI 82.3–90.3)
- **drug_found**: 73.3% (95% CI 68.3–78.3)
- **pair_any**: 51.0% (95% CI 45.3–57.3)
- **pair_recall**: 43.1% (95% CI 37.8–48.7)
- **civic_supported_fraction (precision lower bound)**: 17.0% — 213/1254 predicted pairs

## CIViCmine
- **retrieved**: 7.0% (95% CI 4.3–10.0)
- **gene_found**: 6.3% (95% CI 3.7–9.3)
- **drug_found**: 4.0% (95% CI 2.0–6.3)
- **pair_any**: 3.3% (95% CI 1.3–5.7)
- **pair_recall**: 2.6% (95% CI 1.1–4.5)
- **triplet_any**: 3.3% (95% CI 1.3–5.7)
- **civic_supported_fraction (precision lower bound)**: 40.0% — 12/30 predicted pairs

## CIViCmine (abstract only)
- **retrieved**: 1.7% (95% CI 0.3–3.3)
- **gene_found**: 1.7% (95% CI 0.3–3.3)
- **drug_found**: 1.0% (95% CI 0.0–2.3)
- **pair_any**: 1.0% (95% CI 0.0–2.3)
- **pair_recall**: 0.7% (95% CI 0.0–1.7)
- **triplet_any**: 1.0% (95% CI 0.0–2.3)
- **civic_supported_fraction (precision lower bound)**: 50.0% — 3/6 predicted pairs

Notes:
- Co-occurrence only checks whether the curated names appear in the abstract; it is a recall ceiling, not a competing extractor (it would also 'find' every unrelated gene–drug pair).
- CIViC-supported fraction is a lower bound on precision because CIViC is not exhaustive.
- CIViCmine was built to assist CIViC curation and reads full texts; its scores on CIViC-cited papers may be favoured. It has no sensitivity/resistance label, so direction is not scored for it.
