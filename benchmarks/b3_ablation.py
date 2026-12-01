"""
B3 — Ablation: what each megaMine component contributes.

Uses finished megaMine reports (no re-extraction), so it is cheap and exactly
reproducible. For each report it recomputes evidence statistics with one
component switched off at a time:

  A. Cancer normalization   raw `cancer_type`        vs `canonical_cancer_type`
  B. Resistance definition  resistance_observed (keyword anywhere)
                            vs resistance_context vs resistance_evidence (direct)
  C. Verifier               all rows                 vs llm_verified == yes
  D. Year-binned search     (optional) a binned and an unbinned report of the same query

Contradiction-eligible triplet (transparent rule, applied identically to every
configuration): ≥ --min-each efficacy papers AND ≥ --min-each resistance papers,
with the minority direction ≥ --minority of the triplet's directional papers.

Usage:
  python benchmarks/b3_ablation.py --reports tests/output/full_100_v6_report.xlsx [more ...] \
      [--binned X_report.xlsx --unbinned Y_report.xlsx] --out benchmark_results/b3_ablation
"""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import load_rows, write_summary


def col(df: pd.DataFrame, name: str, default="") -> pd.Series:
    return df[name] if name in df.columns else pd.Series(default, index=df.index)


def is_yes(s: pd.Series) -> pd.Series:
    return s.astype(str).str.strip().str.lower().eq("yes")


def usable(s: pd.Series) -> pd.Series:
    return ~s.astype(str).str.strip().str.lower().isin({"", "nan", "none", "unknown"})


def triplet_stats(df: pd.DataFrame, cancer_col: str, res_mask: pd.Series,
                  min_each: int, minority: float) -> dict:
    d = df[usable(col(df, cancer_col))].copy()
    if d.empty:
        return {"rows_usable": 0, "triplets": 0}
    d["_res"] = res_mask.loc[d.index]
    d["_eff"] = col(d, "evidence_type").astype(str).str.lower().eq("efficacy")  # as megaMine counts it: independent of the resistance flag
    g = d.groupby(["biomarker", "drug_primary", cancer_col])
    papers = g["pmid"].nunique()
    eff = d[d["_eff"]].groupby(["biomarker", "drug_primary", cancer_col])["pmid"].nunique().reindex(papers.index, fill_value=0)
    res = d[d["_res"]].groupby(["biomarker", "drug_primary", cancer_col])["pmid"].nunique().reindex(papers.index, fill_value=0)
    tot = (eff + res).replace(0, np.nan)
    minor = np.minimum(eff, res) / tot
    elig = (eff >= min_each) & (res >= min_each) & (minor >= minority)
    return {
        "rows_usable": int(len(d)),
        "triplets": int(len(papers)),
        "median_papers_per_triplet": float(papers.median()),
        "triplets_with_>=3_papers": int((papers >= 3).sum()),
        "pct_triplets_>=3_papers": float((papers >= 3).mean()),
        "contradiction_eligible": int(elig.sum()),
        "resistance_share_overall": float(d["_res"].groupby(d["pmid"]).any().mean()),
    }


def ablate(path: str, min_each: int, minority: float) -> pd.DataFrame:
    df = load_rows(Path(path))
    if df.empty:
        print(f"   ⚠️  no rows in {path}"); return pd.DataFrame()
    canon = "canonical_cancer_type" if "canonical_cancer_type" in df.columns else "cancer_type"
    res = {
        "observed (keyword)": is_yes(col(df, "resistance_observed")),
        "context": is_yes(col(df, "resistance_context")),
        "direct evidence": is_yes(col(df, "resistance_evidence")),
    }
    verified = is_yes(col(df, "llm_verified"))
    configs = [
        ("FULL megaMine", df, canon, res["direct evidence"]),
        ("− cancer normalization (raw labels)", df, "cancer_type", res["direct evidence"]),
        ("− resistance refinement (keyword 'resistance')", df, canon, res["observed (keyword)"]),
        ("resistance = context tier", df, canon, res["context"]),
        ("+ verifier (verified rows only)", df[verified], canon, res["direct evidence"][verified]),
        ("− normalization − refinement", df, "cancer_type", res["observed (keyword)"]),
    ]
    out = []
    for name, d, cc, rm in configs:
        s = triplet_stats(d, cc, rm, min_each, minority)
        out.append({"report": Path(path).name, "configuration": name, "rows": int(len(d)), **s})
    return pd.DataFrame(out)


def year_coverage(path: str) -> dict:
    df = load_rows(Path(path))
    if df.empty or "year" not in df.columns:
        return {}
    per = df.groupby("year")["pmid"].nunique()
    p = per / per.sum()
    ent = -(p * np.log(p)).sum() / math.log(len(p)) if len(p) > 1 else 0.0
    return {"report": Path(path).name, "years_covered": int(len(per)), "year_min": int(per.index.min()),
            "year_max": int(per.index.max()), "papers": int(per.sum()),
            "normalized_entropy (1=even)": round(float(ent), 3),
            "papers_per_year": "; ".join(f"{int(y)}:{n}" for y, n in per.items())}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reports", nargs="+", required=True)
    ap.add_argument("--binned"); ap.add_argument("--unbinned")
    ap.add_argument("--min-each", type=int, default=3)
    ap.add_argument("--minority", type=float, default=0.3)
    ap.add_argument("--out", default="benchmark_results/b3_ablation")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    tab = pd.concat([ablate(p, a.min_each, a.minority) for p in a.reports], ignore_index=True)
    cov = pd.DataFrame([c for c in (year_coverage(a.binned), year_coverage(a.unbinned)) if c]) \
        if a.binned and a.unbinned else pd.DataFrame()
    with pd.ExcelWriter(out / "b3_ablation_results.xlsx") as xw:
        tab.to_excel(xw, sheet_name="ablation", index=False)
        if not cov.empty:
            cov.assign(search=["year-binned", "unbinned"]).to_excel(xw, sheet_name="year_binning", index=False)

    lines = [f"Contradiction-eligible = ≥{a.min_each} efficacy and ≥{a.min_each} resistance papers, "
             f"minority direction ≥{a.minority:.0%}. Same rule in every configuration.", ""]
    for rep, g in tab.groupby("report", sort=False):
        lines += [f"## {rep}", "", "| Configuration | Triplets | Median papers/triplet | Triplets ≥3 papers | "
                  "Contradiction-eligible | Papers with resistance |", "|---|---|---|---|---|---|"]
        for _, r in g.iterrows():
            lines.append(f"| {r['configuration']} | {r['triplets']} | {r.get('median_papers_per_triplet', float('nan')):.1f} | "
                         f"{r.get('triplets_with_>=3_papers', 0)} | {r.get('contradiction_eligible', 0)} | "
                         f"{100*r.get('resistance_share_overall', float('nan')):.0f}% |")
        lines.append("")
    if not cov.empty:
        lines += ["## Year-binned vs unbinned search", ""]
        for (_, r), lab in zip(cov.iterrows(), ["year-binned", "unbinned"]):
            lines.append(f"- **{lab}**: {r['years_covered']} years ({r['year_min']}–{r['year_max']}), "
                         f"evenness {r['normalized_entropy (1=even)']}; {r['papers_per_year']}")
    write_summary(str(out / "SUMMARY.md"), "B3 — Component ablation", lines)
    print(tab.to_string(index=False))


if __name__ == "__main__":
    main()
