"""Temporal, contradiction and graph modules run on a small table (offline)."""
import pandas as pd

from megaMine.modules.temporal import run_temporal_analysis
from megaMine.modules.contradiction import run_contradiction_detection


def _df():
    rows = []
    for y in range(2012, 2024):
        for k in range(3):
            res = y >= 2018 and k == 0
            rows.append(dict(pmid=f"{y}{k}", year=y, biomarker="EGFR", drug_primary="gefitinib",
                             cancer_type="nsclc", canonical_cancer_type="nsclc",
                             evidence_type="resistance" if res else "efficacy",
                             resistance_observed="yes" if res else "no"))
    return pd.DataFrame(rows)


def test_temporal_runs():
    prof, trend = run_temporal_analysis(_df())
    assert len(trend) == 1 and "temporal_trend" in trend.columns


def test_contradiction_runs():
    prof, trend = run_temporal_analysis(_df())
    c = run_contradiction_detection(_df(), profile_df=trend)
    assert len(c) == 1 and "contradiction_flag" in c.columns
