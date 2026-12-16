"""
B4 post-processing: standardise cancer labels in the big-run evidence base and draw the corpus overview figure.

Why: megaMine's per-row cancer label is sometimes a sentence fragment (e.g. "Overexpression In Breast Carcinoma").
At corpus scale these inflate the count of 'unique cancers'. This analysis-level step (megaMine's extraction is
unchanged) maps every label to
  cancer_group  — one of ~25 standard groups (lung, breast, colorectal, leukemia, ...), or 'unspecified'
  cancer_clean  — the canonical label if it is a real type (≥ --min-rows rows, no fragment words),
                  otherwise '<Group> (unspecified subtype)' or 'Cancer, unspecified'.

Outputs (in --out):
  b4_evidence_clean.csv.gz       evidence rows + cancer_group, cancer_clean, year
  b4_cancer_mapping.xlsx         raw label → clean label → group, with row counts (for the supplement)
  b4_nontherapeutic_flagged.xlsx rows removed because the 'drug' is a non-therapeutic compound (e.g. serine)
  b4_corpus_stats_clean.json     numbers for the paper
  FigS_corpus_overview.pdf/.svg/.png + source data

Usage: python benchmarks/b4_postprocess.py --run benchmark_results/b4_big_run --out figures
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import norm_cancer, run_file
from make_figures import C_CM, C_MM, C_NEUTRAL, C_RES, C_TEXT, C_TEXT2, FULL_W, MM, panel, plt, save

GROUPS = [   # (group label, keywords) — first match wins
    ("Lung", ["lung", "nsclc", "sclc", "pulmonary"]),
    ("Breast", ["breast"]),
    ("Colorectal", ["colorectal", "colon", "rectal", "crc"]),
    ("Melanoma", ["melanoma"]),
    ("Leukemia", ["leukemia", "leukaemia", " aml ", " cml ", " cll ", " all "]),
    ("Lymphoma", ["lymphoma"]),
    ("Myeloma", ["myeloma"]),
    ("Myeloid neoplasm / MDS", ["myeloid neoplasm", "myelodysplastic", "myeloproliferative", " mds "]),
    ("Prostate", ["prostate"]),
    ("Ovarian", ["ovarian", "ovary"]),
    ("Endometrial / uterine", ["endometri", "uterine"]),
    ("Cervical", ["cervical", "cervix"]),
    ("Gastric / oesophageal", ["gastric", "stomach", "gastroesophageal", "esophag", "oesophag"]),
    ("Pancreatic", ["pancrea"]),
    ("Biliary / cholangio", ["cholangio", "biliary", "bile duct", "gallbladder"]),
    ("Liver", ["hepatocellular", "liver", "hepatoblastoma"]),
    ("Thyroid", ["thyroid"]),
    ("Glioma / brain", ["glioma", "glioblastoma", "astrocytoma", "brain", "medulloblastoma"]),
    ("GIST", ["gastrointestinal stromal", "gist"]),
    ("Renal", ["renal", "kidney"]),
    ("Urothelial / bladder", ["urothelial", "bladder"]),
    ("Head and neck", ["head and neck", "oral", "nasopharyn", "laryn", "pharyn", "tongue"]),
    ("Sarcoma", ["sarcoma", "ewing"]),
    ("Neuroblastoma", ["neuroblastoma"]),
    ("Mesothelioma", ["mesothelioma"]),
    ("Skin (non-melanoma)", ["basal cell", "cutaneous squamous", "merkel"]),
]
FRAGMENT = re.compile(r";|\b(in|on|using|by|for|into|if|but|not|may|they|causes?|mediated|dependent|positive|"
                      r"negative|overexpression|several|measures|reduce|revised|national|transition|relapsed|"
                      r"sensitive|anti|human|mouse|derived|induced|associated)\b", re.I)


# Compounds in the ChEMBL dictionary that are not cancer therapies (e.g. "serine" from "serine/threonine kinase").
# Flagged, kept in the file, excluded from statistics, figures and downstream analyses; counts are reported.
NON_THERAPEUTIC = {
    "alanine", "arginine", "asparagine", "aspartic acid", "aspartate", "cysteine", "glutamine", "glutamic acid",
    "glutamate", "glycine", "histidine", "isoleucine", "leucine", "lysine", "methionine", "phenylalanine",
    "proline", "serine", "threonine", "tryptophan", "tyrosine", "valine",
    "glucose", "oxygen", "water", "sodium", "potassium", "calcium", "magnesium", "chloride", "sodium chloride",
}


def group_of(label: str) -> str:
    t = " " + norm_cancer(label) + " "
    for g, kws in GROUPS:
        if any(k in t for k in kws):
            return g
    return "Unspecified"


def year_map(run: Path) -> dict:
    p = run / "pmids.csv"
    if p.exists():
        d = pd.read_csv(p, dtype={"pmid": str})
        return dict(zip(d.pmid, d.year))
    return {}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", default="benchmark_results/b4_big_run")
    ap.add_argument("--out", default="figures")
    ap.add_argument("--min-rows", type=int, default=10, help="rows needed to keep a fine-grained cancer type")
    a = ap.parse_args()
    run, out = Path(a.run), Path(a.out); out.mkdir(parents=True, exist_ok=True)

    ev = pd.read_csv(run_file(run, "b4_evidence_all.csv.gz"), low_memory=False)
    ev["pmid"] = ev["pmid"].astype(str).str.replace(r"\.0$", "", regex=True)
    ev["drug_nontherapeutic"] = ev["drug_primary"].astype(str).str.strip().str.lower().isin(NON_THERAPEUTIC)
    flagged = ev.loc[ev.drug_nontherapeutic, "drug_primary"].str.lower().value_counts()
    n_flag = int(ev.drug_nontherapeutic.sum())
    ev_all = ev
    ev = ev[~ev.drug_nontherapeutic].copy()
    ccol = "canonical_cancer_type" if "canonical_cancer_type" in ev.columns else "cancer_type"
    raw = ev[ccol].fillna("").astype(str).str.strip()

    # ── cancer standardisation ──
    counts = raw[raw != ""].value_counts()
    keep = {lab for lab, n in counts.items() if n >= a.min_rows and not FRAGMENT.search(lab)}
    mapping = []
    for lab, n in counts.items():
        g = group_of(lab)
        if lab in keep:
            clean = lab
        elif g != "Unspecified":
            clean = f"{g} (unspecified subtype)"
        else:
            clean = "Cancer, unspecified"
        mapping.append({"raw_label": lab, "rows": int(n), "kept_as_type": lab in keep,
                        "fragment": bool(FRAGMENT.search(lab)), "cancer_clean": clean, "cancer_group": g})
    mp = pd.DataFrame(mapping)
    m_clean = dict(zip(mp.raw_label, mp.cancer_clean)); m_group = dict(zip(mp.raw_label, mp.cancer_group))
    ev["cancer_clean"] = raw.map(m_clean).fillna("")
    ev["cancer_group"] = raw.map(m_group).fillna("")
    ym = year_map(run)
    ycol = next((c for c in ["year", "pub_year", "publication_year"] if c in ev.columns), None)
    ev["year"] = ev["pmid"].map(ym)
    if ycol:
        ev["year"] = ev["year"].fillna(pd.to_numeric(ev[ycol], errors="coerce"))
    ev.to_csv(run / "b4_evidence_clean.csv.gz", index=False)
    flagged.rename_axis("drug").reset_index(name="rows").to_excel(run / "b4_nontherapeutic_flagged.xlsx", index=False)
    mp.to_excel(run / "b4_cancer_mapping.xlsx", index=False)

    is_res = ev.get("resistance_evidence", pd.Series("", index=ev.index)).astype(str).str.lower().eq("yes")
    ver = ev.get("llm_verified", pd.Series("", index=ev.index)).astype(str).str.lower().eq("yes")
    has_c = ev.cancer_clean.ne("")
    real_types = sorted(keep)
    stats = {
        "corpus_papers": len(ym) or None,
        "rows_before_filter": int(len(ev_all)),
        "nontherapeutic_rows_removed": n_flag,
        "nontherapeutic_rows_pct": round(100 * n_flag / max(len(ev_all), 1), 2),
        "nontherapeutic_compounds": ", ".join(f"{k} ({v})" for k, v in flagged.items()),
        "papers_with_evidence": int(ev.pmid.nunique()),
        "evidence_rows": int(len(ev)), "verified_rows": int(ver.sum()), "resistance_rows": int(is_res.sum()),
        "unique_genes": int(ev.biomarker.nunique()), "unique_drugs": int(ev.drug_primary.nunique()),
        "unique_gene_drug_pairs": int(ev[["biomarker", "drug_primary"]].drop_duplicates().shape[0]),
        "rows_with_cancer": int(has_c.sum()), "rows_with_cancer_pct": round(100 * has_c.mean(), 1),
        "raw_cancer_labels": int(len(counts)),
        "standard_cancer_types": len(real_types),
        "cancer_groups": int(ev.loc[has_c & ev.cancer_group.ne("Unspecified"), "cancer_group"].nunique()),
        "rows_relabelled_pct": round(100 * (has_c & ~raw.isin(keep)).sum() / max(has_c.sum(), 1), 1),
        "fragment_labels": int(mp.fragment.sum()),
        "fragment_rows_pct": round(100 * mp.loc[mp.fragment, "rows"].sum() / max(has_c.sum(), 1), 2),
    }
    json.dump(stats, open(run / "b4_corpus_stats_clean.json", "w"), indent=2)
    print("📊 " + json.dumps(stats, indent=1))

    # ── corpus overview figure ──
    rows = []
    fig = plt.figure(figsize=(FULL_W, 120 * MM))
    gs = fig.add_gridspec(2, 3, hspace=0.75, wspace=0.62)

    # a — corpus growth: papers scanned vs papers with evidence
    ax = fig.add_subplot(gs[0, 0])
    if ym:
        corp = pd.Series(ym).value_counts().sort_index()
        withev = ev.drop_duplicates("pmid").year.value_counts().sort_index()
        yrs = corp.index.astype(int)
        ax.plot(yrs, corp.values / 1000, "-o", color=C_NEUTRAL, ms=2.4, lw=1.3, label="papers scanned")
        ax.plot(yrs, withev.reindex(corp.index).fillna(0).values / 1000, "-o", color=C_MM, ms=2.4, lw=1.5,
                label="papers with evidence")
        rows += [{"panel": "a", "year": int(y), "scanned": int(c), "with_evidence": int(withev.get(y, 0))}
                 for y, c in corp.items()]
        ax.set_ylabel("Papers (thousands)"); ax.legend(loc="upper left", fontsize=5.6)
        ax.set_xticks([2005, 2010, 2015, 2020, 2025])
    panel(ax, "a", "Literature growth")

    # b — evidence rows per year: efficacy vs resistance
    ax = fig.add_subplot(gs[0, 1])
    e2 = ev.dropna(subset=["year"]).assign(year=lambda d: d.year.astype(int), res=is_res)
    by = e2.groupby("year").agg(total=("res", "size"), resistance=("res", "sum"))
    ax.plot(by.index, (by.total - by.resistance) / 1000, "-o", color=C_MM, ms=2.4, lw=1.5, label="efficacy / other")
    ax.plot(by.index, by.resistance / 1000, "-o", color=C_RES, ms=2.4, lw=1.5, label="resistance")
    ax.set_ylabel("Evidence rows (thousands)"); ax.legend(loc="upper left", fontsize=5.6)
    ax.set_xticks([2005, 2010, 2015, 2020, 2025])
    rows += [{"panel": "b", "year": int(y), "rows": int(r.total), "resistance_rows": int(r.resistance)} for y, r in by.iterrows()]
    panel(ax, "b", "Evidence extracted per year")

    # c — resistance share over time (with binomial 95% CI band)
    ax = fig.add_subplot(gs[0, 2])
    p = by.resistance / by.total
    se = np.sqrt(p * (1 - p) / by.total)
    ax.fill_between(by.index, 100 * (p - 1.96 * se), 100 * (p + 1.96 * se), color=C_RES, alpha=0.18, lw=0)
    ax.plot(by.index, 100 * p, "-o", color=C_RES, ms=2.4, lw=1.5)
    ax.set_ylabel("Resistance share of rows (%)"); ax.set_xticks([2005, 2010, 2015, 2020, 2025])
    ax.set_ylim(0, max(5, float(100 * (p + 2 * se).max()) * 1.15))
    panel(ax, "c", "Resistance evidence over time")

    def lollipop(ax, s, color, letter, title, xlabel):
        s = s.iloc[::-1]
        y = np.arange(len(s))
        ax.hlines(y, 0, s.values, color=color, lw=1.1, alpha=0.8)
        ax.scatter(s.values, y, s=16, color=color, zorder=3, edgecolor="white", linewidth=0.6)
        ax.set_yticks(y, s.index, fontsize=5.4); ax.grid(axis="y", visible=False)
        ax.set_xlabel(xlabel); ax.set_xlim(0, s.max() * 1.12)
        panel(ax, letter, title)
        return [{"panel": letter, "label": k, "value": int(v)} for k, v in s.items()]

    gpap = ev.drop_duplicates(["pmid", "biomarker"]).biomarker.value_counts().head(15)
    rows += lollipop(fig.add_subplot(gs[1, 0]), gpap, C_MM, "d", "Top genes", "Papers")
    dpap = ev.drop_duplicates(["pmid", "drug_primary"]).drug_primary.value_counts().head(15)
    rows += lollipop(fig.add_subplot(gs[1, 1]), dpap, C_RES, "e", "Top drugs", "Papers")
    cg = ev[has_c & ev.cancer_group.ne("Unspecified")].drop_duplicates(["pmid", "cancer_group"]).cancer_group \
        .value_counts().head(15)
    rows += lollipop(fig.add_subplot(gs[1, 2]), cg, C_CM, "f", "Cancer groups", "Papers")

    save(fig, out, "FigS_corpus_overview")
    pd.DataFrame(rows).to_excel(out / "FigS_corpus_overview_source_data.xlsx", index=False)
    print(f"   💾 {run / 'b4_evidence_clean.csv.gz'}  |  {run / 'b4_cancer_mapping.xlsx'}")


if __name__ == "__main__":
    main()
