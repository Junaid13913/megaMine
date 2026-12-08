# megaMine examples

## Literature search

    megaMine demo --search                                   # built-in example
    megaMine search "EGFR AND osimertinib" --years 2018-2025  # your own query

From Python: `literature_search_example.py`.

## Quickest patient example: the built-in demo

    megaMine setup     # once
    megaMine demo      # invented NSCLC patient: KRAS G12C, STK11 Q37*, TP53 R273H

The demo file ships with the package (`src/megaMine/data/demo_patient.maf`). It is invented data,
not a real patient.

## Your own MAF file

    megaMine patient path/to/patient.maf --cancer NSCLC

A MAF is a tab-separated file. megaMine needs these columns:

| Column | Example |
|---|---|
| `Hugo_Symbol` | KRAS |
| `HGVSp_Short` | p.G12C |
| `Variant_Classification` | Missense_Mutation |
| `t_alt_count`, `t_depth` (optional, for VAF) | 62, 200 |

## From Python

See `maf_analysis_example.py`, or:

```python
from megaMine.core.maf_pipeline import run_maf_pipeline
run_maf_pipeline("patient.maf", "NSCLC", "results/", email="you@uni.edu", api_key="", hgnc_cache="")
```
