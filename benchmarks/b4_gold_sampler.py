"""
B4 — Build gold standard v2: a blinded, stratified sentence sample for double annotation.

Why a new gold standard: the existing one has 72 sentences, all positive, and many
labels come from the whole abstract rather than the sentence. It can measure recall
only, and only loosely. This sampler fixes that.

Unit of annotation: (sentence, gene, drug). Every candidate sentence mentions both a
gene and a drug, so megaMine has to *decide* whether they are therapeutically related.

Strata (sampled separately, then reweighted at scoring time so estimates reflect the
whole candidate population):
  S1  megaMine extracted this gene–drug pair from this sentence
  S2  gene and drug co-occur in the sentence, megaMine did NOT extract it
      (this is where missed relations, i.e. false negatives, are found)

Inputs : megaMine reports from SEVERAL clinical areas (run them first, see README)
Outputs: gold_v2_ANNOTATE.xlsx   — two identical blinded sheets: Annotator_A, Annotator_B
         gold_v2_KEY.xlsx        — strata, megaMine predictions, dev/test split (do not
                                   show annotators)
Usage  : python benchmarks/b4_gold_sampler.py --reports r1_report.xlsx r2_report.xlsx ... \
             --n 400 --out benchmark_results/b4_gold
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (GENE_ALIASES, RNG_SEED, fetch_abstracts, load_rows, mentions, norm_drug, norm_gene,
                    split_drugs, split_sentences)

ANNOTATION_COLUMNS = {
    "relation":       ["yes", "no"],
    "relation_scope": ["stated_in_sentence", "needs_abstract_context"],
    "evidence_type":  ["efficacy", "resistance", "toxicity", "biomarker_only", "background", "other"],
    "negated":        ["yes", "no"],
    "speculative":    ["yes", "no"],
}


def sent_key(s: str) -> str:
    return re.sub(r"[^a-z0-9]", "", str(s).lower())[:120]


def gene_terms(g: str) -> list:
    return [g] + [a for a, sym in GENE_ALIASES.items() if sym == g and len(a) > 2]


def build_candidates(rows: pd.DataFrame, abstracts: dict) -> pd.DataFrame:
    genes = sorted({norm_gene(g) for g in rows["biomarker"].dropna() if str(g).strip()})
    dcol = "drug_all" if "drug_all" in rows.columns else "drug_primary"
    drugs = sorted({d for v in rows[dcol].dropna() for d in split_drugs(v)} |
                   {norm_drug(d) for d in rows["drug_primary"].dropna()})
    drugs = [d for d in drugs if len(d) > 3]

    extracted = {}
    for _, r in rows.iterrows():
        pm = str(int(r["pmid"])) if pd.notna(r.get("pmid")) else ""
        g = norm_gene(r.get("biomarker"))
        for d in set(split_drugs(r.get(dcol))) | {norm_drug(r.get("drug_primary"))}:
            k = (pm, g, d, sent_key(r.get("summary_sentence", "")))
            prev = extracted.get(k)
            if prev is None or str(r.get("llm_verified", "")).lower() == "yes":
                extracted[k] = r
    by_pair = {(k[0], k[1], k[2]) for k in extracted}

    cands = []
    for pm, text in abstracts.items():
        for i, s in enumerate(split_sentences(text)):
            gs = [g for g in genes if any(mentions(t, s) for t in gene_terms(g))]
            if not gs:
                continue
            ds = [d for d in drugs if mentions(d, s)]
            for g in gs:
                for d in ds:
                    r = extracted.get((pm, g, d, sent_key(s)))
                    cands.append({
                        "pmid": pm, "sentence_index": i, "sentence": s, "gene": g, "drug": d,
                        "stratum": "S1_extracted" if r is not None else "S2_cooccur_not_extracted",
                        "mm_pair_in_paper": (pm, g, d) in by_pair,
                        "mm_evidence_type": "" if r is None else r.get("evidence_type", ""),
                        "mm_resistance_evidence": "" if r is None else r.get("resistance_evidence", ""),
                        "mm_llm_verified": "" if r is None else r.get("llm_verified", ""),
                        "mm_llm_confidence": np.nan if r is None else r.get("llm_confidence", np.nan),
                        "mm_cancer": "" if r is None else r.get("canonical_cancer_type", r.get("cancer_type", "")),
                    })
    return pd.DataFrame(cands).drop_duplicates(["pmid", "sentence_index", "gene", "drug"])


def stratified_sample(c: pd.DataFrame, n: int, s1_frac: float, dev_frac: float) -> pd.DataFrame:
    rng = np.random.default_rng(RNG_SEED)
    want = {"S1_extracted": int(round(n * s1_frac)), "S2_cooccur_not_extracted": n - int(round(n * s1_frac))}
    parts = []
    for st, k in want.items():
        pool = c[c["stratum"] == st]
        # at most 3 items per paper so a few long abstracts cannot dominate
        pool = pool.iloc[rng.permutation(len(pool))]
        pool = pool[pool.groupby("pmid").cumcount() < 3]
        k = min(k, len(pool))
        take = pool.iloc[rng.choice(len(pool), k, replace=False)].copy()
        take["stratum_population"] = int((c["stratum"] == st).sum())
        take["stratum_sampled"] = k
        parts.append(take)
    s = pd.concat(parts).sample(frac=1, random_state=RNG_SEED).reset_index(drop=True)
    s["item_id"] = [f"G{i+1:04d}" for i in range(len(s))]
    s["weight"] = s["stratum_population"] / s["stratum_sampled"]
    # split by PMID so no paper appears in both dev and test
    pm = np.array(s["pmid"].unique(), dtype=object); rng.shuffle(pm)
    dev = set(pm[: int(round(len(pm) * dev_frac))])
    s["split"] = np.where(s["pmid"].isin(dev), "dev", "test")
    return s


def write_annotation_book(sample: pd.DataFrame, path: Path) -> None:
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.worksheet.datavalidation import DataValidation
    wb = Workbook(); wb.remove(wb.active)
    base = ["item_id", "pmid", "gene", "drug", "sentence"]
    head = base + list(ANNOTATION_COLUMNS) + ["cancer", "notes"]
    for name in ("Annotator_A", "Annotator_B"):
        ws = wb.create_sheet(name)
        ws.append(head)
        for _, r in sample.iterrows():
            ws.append([r[c] for c in base] + [""] * (len(head) - len(base)))
        for c in ws[1]:
            c.font = Font(bold=True, color="FFFFFF"); c.fill = PatternFill("solid", fgColor="17324D")
        widths = {"A": 9, "B": 11, "C": 10, "D": 16, "E": 90}
        for colL, w in widths.items():
            ws.column_dimensions[colL].width = w
        for i in range(len(base) + 1, len(head) + 1):
            ws.column_dimensions[ws.cell(1, i).column_letter].width = 16
        for row in ws.iter_rows(min_row=2, min_col=5, max_col=5):
            for c in row:
                c.alignment = Alignment(wrap_text=True, vertical="top")
        for j, (field, opts) in enumerate(ANNOTATION_COLUMNS.items()):
            colL = ws.cell(1, len(base) + 1 + j).column_letter
            dv = DataValidation(type="list", formula1='"' + ",".join(opts) + '"', allow_blank=True)
            ws.add_data_validation(dv); dv.add(f"{colL}2:{colL}{len(sample) + 1}")
        ws.freeze_panes = "F2"
    wb.save(path)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reports", nargs="+", required=True)
    ap.add_argument("--n", type=int, default=400)
    ap.add_argument("--s1-frac", type=float, default=0.5, help="share of items from megaMine-extracted stratum")
    ap.add_argument("--dev-frac", type=float, default=0.3)
    ap.add_argument("--max-pmids", type=int, default=800)
    ap.add_argument("--out", default="benchmark_results/b4_gold")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    rows = pd.concat([load_rows(Path(p)).assign(source_report=Path(p).name) for p in a.reports], ignore_index=True)
    rows = rows[rows["pmid"].notna()]
    pm = sorted({str(int(x)) for x in rows["pmid"]})[: a.max_pmids]
    print(f"📥 {len(rows):,} megaMine rows from {len(a.reports)} reports; fetching {len(pm)} abstracts…")
    abstracts = fetch_abstracts(pm)
    cands = build_candidates(rows, abstracts)
    print(f"   candidate (sentence, gene, drug) items: {len(cands):,}  ->  "
          + ", ".join(f"{k}: {v:,}" for k, v in cands['stratum'].value_counts().items()))
    sample = stratified_sample(cands, a.n, a.s1_frac, a.dev_frac)

    key_cols = ["item_id", "split", "stratum", "weight", "stratum_population", "stratum_sampled", "pmid",
                "sentence_index", "gene", "drug", "mm_pair_in_paper", "mm_evidence_type",
                "mm_resistance_evidence", "mm_llm_verified", "mm_llm_confidence", "mm_cancer", "sentence"]
    sample[key_cols].to_excel(out / "gold_v2_KEY.xlsx", index=False)
    cands.to_excel(out / "gold_v2_all_candidates.xlsx", index=False)
    write_annotation_book(sample, out / "gold_v2_ANNOTATE.xlsx")
    print(f"✅ {len(sample)} items  (dev {int((sample.split=='dev').sum())}, test {int((sample.split=='test').sum())}; "
          f"{sample.pmid.nunique()} papers)")
    print(f"   Give annotators ONLY {out/'gold_v2_ANNOTATE.xlsx'} and ANNOTATION_GUIDELINE.md")


if __name__ == "__main__":
    main()
