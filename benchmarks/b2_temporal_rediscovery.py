"""
B2 — Temporal rediscovery of documented resistance mechanisms (retrospective).

Question: if megaMine had been run year by year in the past, would its refined
resistance signal have surfaced each known acquired-resistance mechanism, and
when, relative to the first landmark report?

For every event we search "<gene> AND <drugs> AND resistance" (WITHOUT the
mechanism name, so the search itself does not give the answer away) over a
window around the documented year, then count, per publication year, papers
whose megaMine rows report the mechanism as DIRECT resistance evidence.

  detection year = first year with >= --min-papers such papers
  lag            = detection year - documented year (negative = before the landmark)
  early hits     = mechanism-resistance papers dated >= 3 years before the landmark
                   (should be ~0; a specificity check against spurious signal)

The documented years below come from landmark papers; check them against the
cited references before publishing, and edit EVENTS if your field dates differ.

Usage: python benchmarks/b2_temporal_rediscovery.py --out benchmark_results/b2_temporal \
           [--per-year 30] [--events T790M C797S]
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import load_rows, run_megamine, write_summary

EVENTS = [
    # id, gene query, drug query, mechanism regex, documented year, landmark reference
    ("T790M",  "EGFR", "(erlotinib OR gefitinib)", r"\bT790M\b", 2005,
     "Kobayashi et al., NEJM 2005; Pao et al., PLoS Med 2005"),
    ("C797S",  "EGFR", "(osimertinib OR AZD9291)", r"\bC797S\b", 2015,
     "Thress et al., Nat Med 2015"),
    ("T315I",  "(ABL1 OR BCR-ABL)", "imatinib", r"\bT315I\b", 2001,
     "Gorre et al., Science 2001"),
    ("G1202R", "ALK", "(crizotinib OR ceritinib OR alectinib)", r"\bG1202R\b", 2012,
     "Katayama et al., Sci Transl Med 2012"),
    ("METamp", "(EGFR OR MET)", "(gefitinib OR erlotinib)", r"\bMET\b.{0,40}amplif|amplif.{0,40}\bMET\b", 2007,
     "Engelman et al., Science 2007"),
    ("ESR1mut", "ESR1", "(aromatase inhibitor OR letrozole OR anastrozole OR exemestane)",
     r"\bY537[SNC]\b|\bD538G\b|\bESR1\b.{0,30}mutat", 2013,
     "Toy et al.; Robinson et al., Nat Genet 2013"),
    ("NRASQ61", "BRAF", "(vemurafenib OR dabrafenib)", r"\bNRAS\b.{0,30}Q61|\bQ61[KRL]\b", 2010,
     "Nazarian et al., Nature 2010"),
    ("KRAS_Y96D", "KRAS", "(sotorasib OR adagrasib OR AMG 510 OR MRTX849)", r"\bY96[DCS]\b", 2021,
     "Awad et al., NEJM 2021; Tanaka et al., Cancer Discov 2021"),
]


def mechanism_hits(rows: pd.DataFrame, pattern: str) -> pd.DataFrame:
    if rows.empty:
        return rows
    rx = re.compile(pattern, re.I)
    c = lambda k: rows[k].fillna("").astype(str) if k in rows.columns else pd.Series("", index=rows.index)
    text = c("alteration") + " | " + c("summary_sentence") + " | " + c("conclusion")
    mech = text.map(lambda t: bool(rx.search(t)))
    if "resistance_evidence" in rows.columns:
        res = rows["resistance_evidence"].astype(str).str.lower().eq("yes")
    else:
        res = c("evidence_type").str.contains("resist", case=False)
    return rows.assign(mech=mech, mech_resist=mech & res)


def yearly(rows: pd.DataFrame, y0: int, y1: int) -> pd.DataFrame:
    yrs = pd.DataFrame({"year": range(y0, y1 + 1)})
    if rows.empty:
        return yrs.assign(papers=0, mech_papers=0, mech_resist_papers=0)
    g = rows.groupby("year")
    t = pd.DataFrame({
        "papers": g["pmid"].nunique(),
        "mech_papers": rows[rows["mech"]].groupby("year")["pmid"].nunique(),
        "mech_resist_papers": rows[rows["mech_resist"]].groupby("year")["pmid"].nunique(),
    }).reset_index()
    return yrs.merge(t, on="year", how="left").fillna(0).astype(int)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="benchmark_results/b2_temporal")
    ap.add_argument("--per-year", type=int, default=30, help="max papers per year (year-binned search)")
    ap.add_argument("--before", type=int, default=4, help="years before the documented year")
    ap.add_argument("--after", type=int, default=6, help="years after the documented year")
    ap.add_argument("--min-papers", type=int, default=2)
    ap.add_argument("--events", nargs="*", help="subset of event ids to run")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    events = [e for e in EVENTS if not a.events or e[0] in a.events]
    summary, series = [], []
    for eid, gene, drug, pat, doc_year, ref in events:
        y0, y1 = doc_year - a.before, min(doc_year + a.after, 2025)
        q = f"{gene} AND {drug} AND resistance"
        print(f"\n⏳ {eid}: {q}  [{y0}–{y1}]  documented {doc_year}")
        rep = run_megamine(q, f"{y0}-{y1}", str(out / eid), max_records=a.per_year * (y1 - y0 + 1),
                           full_pipeline=True, year_binned=True)
        rows = mechanism_hits(load_rows(rep), pat)
        ys = yearly(rows, y0, y1).assign(event=eid, documented_year=doc_year)
        series.append(ys)
        hit = ys[ys["mech_resist_papers"] >= a.min_papers]
        det = int(hit["year"].min()) if len(hit) else None
        early = int(ys.loc[ys["year"] <= doc_year - 3, "mech_resist_papers"].sum())
        summary.append({
            "event": eid, "query": q, "documented_year": doc_year, "reference": ref,
            "detected_year": det, "lag_years": (det - doc_year) if det else None,
            "papers_total": int(ys["papers"].sum()),
            "mechanism_papers": int(ys["mech_papers"].sum()),
            "mechanism_resistance_papers": int(ys["mech_resist_papers"].sum()),
            "early_hits_(<=doc-3)": early,
        })
        print(f"   detected {det} (lag {summary[-1]['lag_years']}), early hits {early}")

    sm, sr = pd.DataFrame(summary), pd.concat(series, ignore_index=True)
    with pd.ExcelWriter(out / "b2_temporal_results.xlsx") as xw:
        sm.to_excel(xw, sheet_name="summary", index=False)
        sr.to_excel(xw, sheet_name="yearly_series", index=False)

    try:
        import matplotlib; matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        n = len(events); cols = min(4, n); rws = -(-n // cols)
        fig, axes = plt.subplots(rws, cols, figsize=(3.6 * cols, 2.8 * rws), squeeze=False)
        for ax, (eid, *_rest) in zip(axes.flat, events):
            s = sr[sr["event"] == eid]; dy = s["documented_year"].iloc[0]
            ax.bar(s["year"], s["mech_resist_papers"], color="#c0392b", label="mechanism = direct resistance")
            ax.plot(s["year"], s["papers"], color="#7f8c8d", lw=1, label="all papers")
            ax.axvline(dy, ls="--", color="#2c3e50", lw=1)
            ax.set_title(f"{eid} (landmark {dy})", fontsize=9); ax.tick_params(labelsize=7)
        for ax in list(axes.flat)[n:]:
            ax.axis("off")
        axes.flat[0].legend(fontsize=6, frameon=False)
        fig.tight_layout(); fig.savefig(out / "b2_temporal_rediscovery.png", dpi=200)
        print(f"   🖼  {out / 'b2_temporal_rediscovery.png'}")
    except Exception as e:
        print(f"   (plot skipped: {e})")

    det = sm.dropna(subset=["detected_year"])
    lines = [f"{len(sm)} documented resistance mechanisms; detection = first year with ≥{a.min_papers} papers "
             "reporting the mechanism as direct resistance evidence. Search queries never name the mechanism.", "",
             f"- Detected: **{len(det)}/{len(sm)}** events",
             f"- Median lag vs landmark: **{det['lag_years'].median():+.0f} years**" if len(det) else "- Median lag: n/a",
             f"- Early hits (≥3 years before landmark), all events: **{int(sm['early_hits_(<=doc-3)'].sum())}**", "",
             "| Event | Landmark | Detected | Lag | Mechanism-resistance papers |", "|---|---|---|---|---|"]
    for _, r in sm.iterrows():
        lines.append(f"| {r['event']} | {r['documented_year']} | {r['detected_year'] or '—'} | "
                     f"{'' if pd.isna(r['lag_years']) else f'{int(r.lag_years):+d}'} | {r['mechanism_resistance_papers']} |")
    lines += ["", "Caveat: PubMed indexing of older years is sparser, and a search capped per year samples "
              "the literature; report the cap used."]
    write_summary(str(out / "SUMMARY.md"), "B2 — Temporal rediscovery of known resistance mechanisms", lines)


if __name__ == "__main__":
    main()
