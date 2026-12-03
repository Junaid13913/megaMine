# B3 — Component ablation

Contradiction-eligible = ≥3 efficacy and ≥3 resistance papers, minority direction ≥30%. Same rule in every configuration.

## alk_nsclc_report.xlsx

| Configuration | Triplets | Median papers/triplet | Triplets ≥3 papers | Contradiction-eligible | Papers with resistance |
|---|---|---|---|---|---|
| FULL megaMine | 103 | 1.0 | 15 | 1 | 15% |
| − cancer normalization (raw labels) | 260 | 1.0 | 3 | 0 | 15% |
| − resistance refinement (keyword 'resistance') | 103 | 1.0 | 15 | 5 | 36% |
| resistance = context tier | 103 | 1.0 | 15 | 3 | 29% |
| + verifier (verified rows only) | 55 | 1.0 | 8 | 0 | 10% |
| − normalization − refinement | 260 | 1.0 | 3 | 0 | 36% |

## bcr_abl_cml_report.xlsx

| Configuration | Triplets | Median papers/triplet | Triplets ≥3 papers | Contradiction-eligible | Papers with resistance |
|---|---|---|---|---|---|
| FULL megaMine | 48 | 1.0 | 3 | 0 | 21% |
| − cancer normalization (raw labels) | 78 | 1.0 | 1 | 0 | 21% |
| − resistance refinement (keyword 'resistance') | 48 | 1.0 | 3 | 2 | 60% |
| resistance = context tier | 48 | 1.0 | 3 | 2 | 33% |
| + verifier (verified rows only) | 9 | 1.0 | 0 | 0 | 9% |
| − normalization − refinement | 78 | 1.0 | 1 | 0 | 60% |

## braf_mel_report.xlsx

| Configuration | Triplets | Median papers/triplet | Triplets ≥3 papers | Contradiction-eligible | Papers with resistance |
|---|---|---|---|---|---|
| FULL megaMine | 83 | 1.0 | 6 | 0 | 12% |
| − cancer normalization (raw labels) | 187 | 1.0 | 0 | 0 | 12% |
| − resistance refinement (keyword 'resistance') | 83 | 1.0 | 6 | 2 | 44% |
| resistance = context tier | 83 | 1.0 | 6 | 0 | 22% |
| + verifier (verified rows only) | 32 | 1.0 | 1 | 0 | 20% |
| − normalization − refinement | 187 | 1.0 | 0 | 0 | 44% |

## brca_parp_report.xlsx

| Configuration | Triplets | Median papers/triplet | Triplets ≥3 papers | Contradiction-eligible | Papers with resistance |
|---|---|---|---|---|---|
| FULL megaMine | 110 | 1.0 | 11 | 0 | 6% |
| − cancer normalization (raw labels) | 184 | 1.0 | 0 | 0 | 6% |
| − resistance refinement (keyword 'resistance') | 110 | 1.0 | 11 | 0 | 32% |
| resistance = context tier | 110 | 1.0 | 11 | 0 | 14% |
| + verifier (verified rows only) | 44 | 1.0 | 0 | 0 | 0% |
| − normalization − refinement | 184 | 1.0 | 0 | 0 | 32% |

## egfr_nsclc_report.xlsx

| Configuration | Triplets | Median papers/triplet | Triplets ≥3 papers | Contradiction-eligible | Papers with resistance |
|---|---|---|---|---|---|
| FULL megaMine | 85 | 1.0 | 8 | 0 | 18% |
| − cancer normalization (raw labels) | 173 | 1.0 | 6 | 0 | 18% |
| − resistance refinement (keyword 'resistance') | 85 | 1.0 | 8 | 6 | 47% |
| resistance = context tier | 85 | 1.0 | 8 | 2 | 35% |
| + verifier (verified rows only) | 27 | 1.0 | 4 | 0 | 9% |
| − normalization − refinement | 173 | 1.0 | 6 | 2 | 47% |

## her2_breast_report.xlsx

| Configuration | Triplets | Median papers/triplet | Triplets ≥3 papers | Contradiction-eligible | Papers with resistance |
|---|---|---|---|---|---|
| FULL megaMine | 58 | 1.0 | 9 | 0 | 4% |
| − cancer normalization (raw labels) | 169 | 1.0 | 5 | 0 | 4% |
| − resistance refinement (keyword 'resistance') | 58 | 1.0 | 9 | 0 | 16% |
| resistance = context tier | 58 | 1.0 | 9 | 0 | 10% |
| + verifier (verified rows only) | 19 | 1.0 | 2 | 0 | 8% |
| − normalization − refinement | 169 | 1.0 | 5 | 0 | 16% |

## kras_g12c_report.xlsx

| Configuration | Triplets | Median papers/triplet | Triplets ≥3 papers | Contradiction-eligible | Papers with resistance |
|---|---|---|---|---|---|
| FULL megaMine | 41 | 1.0 | 6 | 0 | 5% |
| − cancer normalization (raw labels) | 79 | 1.0 | 2 | 0 | 5% |
| − resistance refinement (keyword 'resistance') | 41 | 1.0 | 6 | 1 | 40% |
| resistance = context tier | 41 | 1.0 | 6 | 0 | 15% |
| + verifier (verified rows only) | 8 | 1.0 | 0 | 0 | 9% |
| − normalization − refinement | 79 | 1.0 | 2 | 0 | 40% |

## scale_1000_report.xlsx

| Configuration | Triplets | Median papers/triplet | Triplets ≥3 papers | Contradiction-eligible | Papers with resistance |
|---|---|---|---|---|---|
| FULL megaMine | 279 | 1.0 | 38 | 1 | 17% |
| − cancer normalization (raw labels) | 805 | 1.0 | 18 | 0 | 17% |
| − resistance refinement (keyword 'resistance') | 279 | 1.0 | 38 | 23 | 46% |
| resistance = context tier | 279 | 1.0 | 38 | 7 | 31% |
| + verifier (verified rows only) | 95 | 1.0 | 17 | 0 | 13% |
| − normalization − refinement | 805 | 1.0 | 18 | 4 | 46% |

## scale_100_report.xlsx

| Configuration | Triplets | Median papers/triplet | Triplets ≥3 papers | Contradiction-eligible | Papers with resistance |
|---|---|---|---|---|---|
| FULL megaMine | 33 | 1.0 | 7 | 0 | 13% |
| − cancer normalization (raw labels) | 79 | 1.0 | 3 | 0 | 13% |
| − resistance refinement (keyword 'resistance') | 33 | 1.0 | 7 | 4 | 39% |
| resistance = context tier | 33 | 1.0 | 7 | 0 | 20% |
| + verifier (verified rows only) | 15 | 1.0 | 2 | 0 | 8% |
| − normalization − refinement | 79 | 1.0 | 3 | 1 | 39% |

## scale_500_report.xlsx

| Configuration | Triplets | Median papers/triplet | Triplets ≥3 papers | Contradiction-eligible | Papers with resistance |
|---|---|---|---|---|---|
| FULL megaMine | 139 | 1.0 | 20 | 0 | 16% |
| − cancer normalization (raw labels) | 387 | 1.0 | 9 | 0 | 16% |
| − resistance refinement (keyword 'resistance') | 139 | 1.0 | 20 | 13 | 45% |
| resistance = context tier | 139 | 1.0 | 20 | 4 | 31% |
| + verifier (verified rows only) | 56 | 1.0 | 10 | 0 | 16% |
| − normalization − refinement | 387 | 1.0 | 9 | 4 | 45% |

