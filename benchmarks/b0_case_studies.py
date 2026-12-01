"""
B0 — Case-study runs across clinical areas (+ runtime scaling).

Produces the megaMine reports that B3 (ablation) and B4 (gold-standard sampling)
use, and a generalisation table showing megaMine is not tuned to EGFR only.

Usage: python benchmarks/b0_case_studies.py --out benchmark_results/b0_cases [--per-year 20] [--scaling]
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import load_rows, run_megamine, write_summary

CASES = [
    # id, query, years, expected canonical cancer
    ("egfr_nsclc",   "EGFR AND (erlotinib OR gefitinib OR osimertinib) AND NSCLC", "2015-2024", "Non-Small Cell Lung Cancer"),
    ("kras_g12c",    "KRAS AND (sotorasib OR adagrasib) AND cancer",               "2019-2024", ""),
    ("braf_mel",     "BRAF AND (vemurafenib OR dabrafenib) AND melanoma",          "2015-2024", "Melanoma"),
    ("her2_breast",  "(HER2 OR ERBB2) AND (trastuzumab OR tucatinib OR neratinib) AND breast cancer", "2015-2024", "Breast Cancer"),
    ("alk_nsclc",    "ALK AND (crizotinib OR alectinib OR lorlatinib) AND lung cancer", "2015-2024", "Non-Small Cell Lung Cancer"),
    ("bcr_abl_cml",  "(BCR-ABL OR ABL1) AND (imatinib OR dasatinib OR ponatinib) AND leukemia", "2015-2024", ""),
    ("brca_parp",    "(BRCA1 OR BRCA2) AND (olaparib OR niraparib OR talazoparib)", "2015-2024", ""),
]


def describe(eid: str, q: str, years: str, rows: pd.DataFrame, minutes: float) -> dict:
    if rows.empty:
        return {"case": eid, "query": q, "years": years, "rows": 0, "minutes": round(minutes, 1)}
    ver = rows.get("llm_verified", pd.Series("", index=rows.index)).astype(str).str.lower().eq("yes")
    canon = rows.get("canonical_cancer_type", rows.get("cancer_type"))
    res = rows.get("resistance_evidence", pd.Series("", index=rows.index)).astype(str).str.lower().eq("yes")
    return {
        "case": eid, "query": q, "years": years, "rows": len(rows), "papers": rows["pmid"].nunique(),
        "genes": rows["biomarker"].nunique(), "drugs": rows["drug_primary"].nunique(),
        "verified_rows": int(ver.sum()), "verified_pct": round(100 * ver.mean(), 1),
        "cancer_types": int(canon.dropna().astype(str).str.strip().replace("", pd.NA).dropna().nunique()),
        "cancer_rejected_pct": round(100 * canon.isna().mean(), 1),
        "direct_resistance_rows": int(res.sum()),
        "top_triplet": rows.groupby(["biomarker", "drug_primary"])["pmid"].nunique().idxmax(),
        "minutes": round(minutes, 1),
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="benchmark_results/b0_cases")
    ap.add_argument("--per-year", type=int, default=20)
    ap.add_argument("--cases", nargs="*")
    ap.add_argument("--scaling", action="store_true", help="also time EGFR runs at 100/500/1000 records")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    table = []
    for eid, q, years, _ in [c for c in CASES if not a.cases or c[0] in a.cases]:
        y0, y1 = map(int, years.split("-"))
        print(f"\n⛏️  {eid}: {q} [{years}]")
        t0 = time.time()
        rep = run_megamine(q, years, str(out / eid), max_records=a.per_year * (y1 - y0 + 1),
                           extra=["--output-graph", "--link-trials"])
        table.append(describe(eid, q, years, load_rows(rep), (time.time() - t0) / 60))
    tab = pd.DataFrame(table)

    scale = pd.DataFrame()
    if a.scaling:
        srows = []
        for n in (100, 500, 1000):
            t0 = time.time()
            rep = run_megamine("EGFR AND erlotinib AND NSCLC", "2010-2024", str(out / f"scale_{n}"),
                               max_records=n, reuse=False)
            r = load_rows(rep)
            srows.append({"max_records": n, "papers": r["pmid"].nunique() if len(r) else 0, "rows": len(r),
                          "minutes": round((time.time() - t0) / 60, 1)})
        scale = pd.DataFrame(srows)

    with pd.ExcelWriter(out / "b0_case_studies.xlsx") as xw:
        tab.to_excel(xw, sheet_name="cases", index=False)
        if not scale.empty:
            scale.to_excel(xw, sheet_name="scaling", index=False)
    lines = ["| Case | Papers | Rows | Genes | Drugs | Verified | Cancer types | Direct resistance rows | Minutes |",
             "|---|---|---|---|---|---|---|---|---|"]
    for r in tab.fillna("").itertuples():
        lines.append(f"| {r.case} | {getattr(r, 'papers', '')} | {r.rows} | {getattr(r, 'genes', '')} | "
                     f"{getattr(r, 'drugs', '')} | {getattr(r, 'verified_pct', '')}% | {getattr(r, 'cancer_types', '')} | "
                     f"{getattr(r, 'direct_resistance_rows', '')} | {r.minutes} |")
    if not scale.empty:
        lines += ["", "## Runtime scaling", ""] + [f"- {r.max_records} records → {r.papers} papers, "
                                                   f"{r.rows} rows, {r.minutes} min" for r in scale.itertuples()]
    write_summary(str(out / "SUMMARY.md"), "B0 — Case studies across clinical areas", lines)
    print(f"\nReports for B3/B4: {out}/*_report.xlsx")


if __name__ == "__main__":
    main()
