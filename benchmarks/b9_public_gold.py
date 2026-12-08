"""
B9 — Public gold standard: the CIViCmine annotated corpus (Lever et al., Genome Med 2019).

Why: an independent, expert-made test set (3 annotators per sentence, majority vote, MIT licence)
that megaMine was never developed on. CIViCmine's own classifier trained only on the training half,
so the TEST half is fair for both tools.

Unit of evaluation: (sentence, gene, drug) — every gene × drug entity pair the annotators marked in a
test sentence. Gold = the pair is linked by a 'Predictive' relation (gene–drug–cancer).

Systems (same items):
  megaMine           — the pair is extracted from this sentence (run on the sentence's PMID)
  megaMine verified  — as above and llm_verified == yes
  CIViCmine          — its released predictions (civicmine_sentences.tsv.gz) contain this sentence+pair
  Co-occurrence      — every annotated gene+drug pair is called a relation (recall ceiling)

Fairness notes (state them in the paper):
  * The schema is CIViCmine's own: a 'Predictive' relation needs a cancer in the same sentence, and
    'drug' includes classes such as "TKI". We therefore also report (i) sentences with a cancer
    mention and (ii) named drugs only. CIViCmine has a home-ground advantage on this schema.
  * megaMine reads abstracts by default; sentences taken from full text are reported separately.
  * Precision/recall are reported unweighted and weighted with the corpus' own .weight files
    (CIViCmine's reweighting to approximate randomly selected literature).

Usage:
  python benchmarks/b9_public_gold.py --corpus ../civicmine/data/test_unpacked/testing \
      --civicmine validation/civicmine_sentences.tsv.gz --out benchmark_results/b9_public_gold
  (add --rows <megamine_rows.xlsx> to reuse an existing megaMine run)
"""
from __future__ import annotations

import argparse
import json
import re
import shlex
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (fetch_abstracts, load_rows, norm_drug, norm_gene, pmid_query, run_megamine,
                    split_drugs, write_summary)
from b5_score_gold import weighted_prf

CLASS_WORDS = re.compile(r"\b(inhibitors?|tkis?|therap(y|ies)|chemotherap\w*|agents?|antibod\w*|blockade|"
                         r"targeted|drugs?|treatment|compounds?|analogs?|antagonists?|blockers?)\b", re.I)


def key(s) -> str:
    return re.sub(r"[^a-z0-9]", "", str(s).lower())


def same_sentence(gold_key: str, other: str) -> bool:
    o = key(other)
    if not o or not gold_key:
        return False
    a, b = gold_key[:80], o[:80]
    return a in o or b in gold_key


# ───────────── corpus ─────────────
def load_corpus(folder: Path, split: str = "test") -> list:
    items = []
    for js in sorted(folder.glob("*.json")):
        base = js.with_suffix("")
        d = json.load(open(js))
        ents = d.get("entities", {})
        rels = []
        a2 = Path(str(base) + ".a2")
        if a2.exists():
            for line in open(a2):
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 2:
                    continue
                f = parts[1].split()
                rels.append((f[0], dict(x.split(":", 1) for x in f[1:] if ":" in x)))
        w = Path(str(base) + ".weight")
        pm = str(d.get("pmid") or "").strip()
        items.append({"sid": base.name, "pmid": pm if pm.isdigit() else "", "text": d.get("text", ""),
                      "entities": ents, "relations": rels,
                      "weight": float(open(w).read().strip()) if w.exists() else 1.0, "split": split})
    return items


def id_maps(civicmine_tsv):
    """HGNC id -> symbol and drug id -> name, taken from CIViCmine's own release (no network needed)."""
    gmap, dmap = {}, {}
    if not civicmine_tsv:
        return gmap, dmap
    head = pd.read_csv(civicmine_tsv, sep="\t", nrows=0).columns
    cols = [c for c in ["gene_hgnc_id", "gene_normalized", "drug_id", "drug_normalized"] if c in head]
    t = pd.read_csv(civicmine_tsv, sep="\t", usecols=cols, dtype=str).drop_duplicates()
    if {"gene_hgnc_id", "gene_normalized"} <= set(cols):
        for i, s in t[["gene_hgnc_id", "gene_normalized"]].dropna().drop_duplicates().itertuples(index=False):
            for one_i, one_s in zip(str(i).split(";"), str(s).split(";")):
                gmap[one_i.strip().replace("HGNC:", "")] = norm_gene(one_s)
    if {"drug_id", "drug_normalized"} <= set(cols):
        for i, s in t[["drug_id", "drug_normalized"]].dropna().drop_duplicates().itertuples(index=False):
            for one_i, one_s in zip(str(i).split(";"), str(s).split(";")):
                dmap[one_i.strip()] = norm_drug(one_s)
    return gmap, dmap


def gene_names(ent: dict, gmap: dict) -> set:
    txt = ent.get("entitytxt", "")
    out = {norm_gene(txt)}
    out |= {norm_gene(x) for x in re.findall(r"\(([^()]{1,15})\)", txt)}
    for i in str(ent.get("entityids", "")).split(";"):
        i = i.strip().replace("HGNC:", "")
        if i in gmap:
            out.add(gmap[i])
    return {x for x in out if x}


def drug_names(ent: dict, dmap: dict) -> set:
    out = {norm_drug(ent.get("entitytxt", ""))}
    for i in str(ent.get("entityids", "")).split(";"):
        if i.strip() in dmap:
            out.add(dmap[i.strip()])
    return {x for x in out if x}


def drug_match(pred: set, gold: set) -> bool:
    for p in pred:
        for g in gold:
            if p == g or (len(p) > 4 and len(g) > 4 and (re.search(rf"\b{re.escape(p)}\b", g) or
                                                          re.search(rf"\b{re.escape(g)}\b", p))):
                return True
    return False


def gene_match(pred: str, gold: set, gold_txt: str) -> bool:
    p = norm_gene(pred)
    return bool(p) and (p in gold or re.search(rf"(?<![A-Za-z0-9]){re.escape(p)}(?![A-Za-z0-9])", gold_txt) is not None)


def build_items(corpus: list, gmap: dict, dmap: dict) -> pd.DataFrame:
    rows = []
    for s in corpus:
        ents = s["entities"]
        genes = {k: v for k, v in ents.items() if v.get("entitytype") == "gene"}
        drugs = {k: v for k, v in ents.items() if v.get("entitytype") == "drug"}
        has_cancer = any(v.get("entitytype") == "cancer" for v in ents.values())
        pred_pairs = {(r["gene"], r["drug"]) for t, r in s["relations"]
                      if t == "Predictive" and "gene" in r and "drug" in r}
        for gk, g in genes.items():
            for dk, d in drugs.items():
                rows.append({"sid": s["split"] + ":" + s["sid"], "split": s["split"], "pmid": s["pmid"], "weight": s["weight"], "sentence": s["text"],
                             "gene_text": g.get("entitytxt", ""), "drug_text": d.get("entitytxt", ""),
                             "gene_names": gene_names(g, gmap), "drug_names": drug_names(d, dmap),
                             "has_cancer": has_cancer,
                             "named_drug": not CLASS_WORDS.search(d.get("entitytxt", "")),
                             "gold": (gk, dk) in pred_pairs})
    df = pd.DataFrame(rows)
    # one item per (sentence, gene name, drug name): the same pair mentioned twice counts once
    df["gk"] = df.gene_names.map(lambda x: min(x)); df["dk"] = df.drug_names.map(lambda x: min(x))
    return df.groupby(["sid", "gk", "dk"], as_index=False).agg(
        {**{c: "first" for c in df.columns if c not in ("sid", "gk", "dk", "gold", "gene_names", "drug_names")},
         "gold": "max", "gene_names": lambda x: set().union(*x), "drug_names": lambda x: set().union(*x)})


# ───────────── predictions ─────────────
def megamine_pred(items: pd.DataFrame, rows: pd.DataFrame, verified: bool, sentence_level: bool = True,
                  score: bool = False) -> np.ndarray:
    """Boolean prediction per item, or (score=True) the highest verifier confidence among matching rows
    (-1 where megaMine extracted nothing) — used for precision–recall curves."""
    if rows.empty:
        return np.full(len(items), -1.0) if score else np.zeros(len(items), bool)
    r = rows.copy()
    r["pmid"] = r["pmid"].map(lambda x: str(int(x)) if pd.notna(x) else "")
    if verified:
        r = r[r.get("llm_verified", pd.Series("", index=r.index)).astype(str).str.lower().eq("yes")]
    dcol = "drug_all" if "drug_all" in r.columns else "drug_primary"
    r["mm_drugs"] = [set(split_drugs(a)) | {norm_drug(b)} for a, b in zip(r[dcol], r["drug_primary"])]
    by_pm = {pm: g for pm, g in r.groupby("pmid")}
    out = []
    for it in items.itertuples():
        g = by_pm.get(it.pmid)
        hit, best = False, -1.0
        if g is not None:
            gk = key(it.sentence)
            for row in g.itertuples():
                if not gene_match(row.biomarker, it.gene_names, it.gene_text):
                    continue
                if not drug_match(row.mm_drugs, it.drug_names):
                    continue
                if sentence_level and not same_sentence(gk, getattr(row, "summary_sentence", "")):
                    continue
                hit = True
                c = pd.to_numeric(getattr(row, "llm_confidence", np.nan), errors="coerce")
                best = max(best, float(c) if c == c else 0.0)
                if not score:
                    break
        out.append(best if score else hit)
    return np.array(out, float if score else bool)


def civicmine_pred(items: pd.DataFrame, path: str, score: bool = False) -> np.ndarray:
    head = pd.read_csv(path, sep="\t", nrows=0).columns
    scol = "sentence" if "sentence" in head else None
    pcol = next((c for c in ["predictionprob", "prediction_prob", "probability", "prob", "score"] if c in head), None)
    if score and not pcol:
        return None
    cols = ["pmid", "evidencetype", "gene_normalized", "drug_normalized"] + ([scol] if scol else []) + \
           ([pcol] if pcol else [])
    cm = pd.read_csv(path, sep="\t", usecols=cols, dtype=str, low_memory=False)
    cm = cm[cm.pmid.isin(set(items.pmid)) & cm.evidencetype.fillna("").str.lower().eq("predictive")]
    by_pm = {pm: g for pm, g in cm.groupby("pmid")}
    out = []
    for it in items.itertuples():
        g = by_pm.get(it.pmid)
        hit, best = False, -1.0
        if g is not None:
            gk = key(it.sentence)
            for row in g.itertuples():
                if scol and not same_sentence(gk, getattr(row, scol)):
                    continue
                if gene_match(row.gene_normalized, it.gene_names, it.gene_text) and \
                        drug_match(set(split_drugs(row.drug_normalized)), it.drug_names):
                    hit = True
                    if score:
                        c = pd.to_numeric(getattr(row, pcol), errors="coerce")
                        best = max(best, float(c) if c == c else 0.0)
                    else:
                        break
        out.append(best if score else hit)
    if not scol and not score:
        print("   ⚠️  CIViCmine file has no 'sentence' column: matched at paper level")
    return np.array(out, float if score else bool)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--corpus", required=True, help="folder with the CIViCmine TEST files (*.json, *.a2, *.weight)")
    ap.add_argument("--train-corpus", help="optional: CIViCmine TRAINING folder. megaMine never saw it, so it is "
                    "scored for megaMine only (CIViCmine trained on it)")
    ap.add_argument("--civicmine", help="civicmine_sentences.tsv.gz (id maps + CIViCmine baseline)")
    ap.add_argument("--rows", help="reuse an existing megaMine rows/report workbook instead of running megaMine")
    ap.add_argument("--chunk", type=int, default=100)
    ap.add_argument("--megamine-args", default="")
    ap.add_argument("--no-abstract-check", action="store_true", help="skip fetching abstracts (offline testing)")
    ap.add_argument("--out", default="benchmark_results/b9_public_gold")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    corpus = load_corpus(Path(a.corpus), "test")
    if a.train_corpus:
        corpus += load_corpus(Path(a.train_corpus), "train")
    gmap, dmap = id_maps(a.civicmine)
    items = build_items(corpus, gmap, dmap)
    pms = sorted({s["pmid"] for s in corpus if s["pmid"]})
    for sp, t in items.groupby("split"):
        print(f"📚 {sp}: {sum(s['split'] == sp for s in corpus)} sentences; {len(t)} gene–drug items, "
              f"{int(t.gold.sum())} gold Predictive relations")
    n_nopm = sum(1 for s in corpus if not s["pmid"])
    if n_nopm:
        print(f"   ({n_nopm} sentences have no PMID and cannot be run through megaMine; they count as misses)")

    # where does each sentence come from? (megaMine reads abstracts by default)
    if a.no_abstract_check:
        items["in_abstract"] = True
    else:
        abst = fetch_abstracts(pms)
        akey = {pm: key(t) for pm, t in abst.items()}
        items["in_abstract"] = [key(s)[:80] in akey.get(pm, "") for pm, s in zip(items.pmid, items.sentence)]
    print(f"   {items.drop_duplicates('sid').in_abstract.mean():.0%} of sentences are in the PubMed title/abstract")

    if a.rows:
        rows = load_rows(Path(a.rows))
    else:
        print("⛏️  Running megaMine on the test PMIDs…")
        frames = []
        for i in range(0, len(pms), a.chunk):
            rep = run_megamine(pmid_query(pms[i:i + a.chunk]), "1950-2030", str(out / f"run_{i // a.chunk:03d}"),
                               max_records=a.chunk, full_pipeline=True, year_binned=False,
                               extra=shlex.split(a.megamine_args))
            frames.append(load_rows(rep))
        frames = [f for f in frames if not f.empty]
        rows = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
        rows.to_excel(out / "megamine_rows.xlsx", index=False)

    items["pred_megamine"] = megamine_pred(items, rows, verified=False)
    items["pred_megamine_verified"] = megamine_pred(items, rows, verified=True)
    items["pred_megamine_paper"] = megamine_pred(items, rows, verified=False, sentence_level=False)
    items["score_megamine"] = megamine_pred(items, rows, verified=False, score=True)   # for PR curves
    systems = {"pred_megamine": "megaMine", "pred_megamine_verified": "megaMine (verified)"}
    if a.civicmine:
        items["pred_civicmine"] = civicmine_pred(items, a.civicmine)
        sc = civicmine_pred(items, a.civicmine, score=True)
        if sc is not None:
            items["score_civicmine"] = sc
        systems["pred_civicmine"] = "CIViCmine (released predictions)"
    items["pred_cooccur"] = True
    systems["pred_cooccur"] = "Co-occurrence (every annotated pair)"

    te = (items.split == "test").values
    subsets = {"test: all items": te,
               "test: sentence in abstract": te & items.in_abstract.values,
               "test: abstract + cancer in sentence": te & (items.in_abstract & items.has_cancer).values,
               "test: abstract + cancer + named drug": te & (items.in_abstract & items.has_cancer & items.named_drug).values}
    if a.train_corpus:   # bigger sample, megaMine only (CIViCmine was trained on the training half)
        subsets["test+train: all items (megaMine only)"] = items.index == items.index
        subsets["test+train: sentence in abstract (megaMine only)"] = items.in_abstract.values
    res = []
    for sub, m in subsets.items():
        t = items[m]
        if t.empty or not t.gold.any():
            continue
        for col, lab in systems.items():
            if "megaMine only" in sub and col == "pred_civicmine":
                continue
            for wname, w in [("unweighted", np.ones(len(t))), ("weighted", t.weight.values)]:
                r = weighted_prf(t.gold.values, t[col].values, w)
                res.append({"subset": sub, "weighting": wname, "system": lab, **r})
    res = pd.DataFrame(res)

    with pd.ExcelWriter(out / "b9_public_gold_results.xlsx") as xw:
        res.to_excel(xw, sheet_name="metrics", index=False)
        items.assign(gene_names=items.gene_names.map(lambda s: "; ".join(sorted(s))),
                     drug_names=items.drug_names.map(lambda s: "; ".join(sorted(s)))) \
             .to_excel(xw, sheet_name="items", index=False)

    f = lambda v, ci: f"{100*v:.1f}% ({100*ci[0]:.1f}–{100*ci[1]:.1f})" if v == v else "n/a"
    lines = [f"CIViCmine corpus: {len(corpus)} sentences, {len(pms)} papers, {len(items)} gene–drug items, "
             f"{int(items.gold.sum())} gold Predictive relations. Unit = (sentence, gene, drug). Bootstrap 95% CIs.",
             f"megaMine also finds the pair somewhere in the same paper for "
             f"{items.loc[items.gold, 'pred_megamine_paper'].mean():.0%} of gold relations (paper level, not scored).", ""]
    for sub in res.subset.unique():
        lines += [f"## {sub} (unweighted)", "", "| System | Precision | Recall | F1 | TP/FP/FN |", "|---|---|---|---|---|"]
        for r in res[(res.subset == sub) & (res.weighting == "unweighted")].itertuples():
            lines.append(f"| {r.system} | {f(r.precision, r.precision_ci)} | {f(r.recall, r.recall_ci)} | "
                         f"{f(r.f1, r.f1_ci)} | {r.TP}/{r.FP}/{r.FN} |")
        lines.append("")
    write_summary(str(out / "SUMMARY.md"), "B9 — Public gold standard (CIViCmine test corpus)", lines)
    show = res[res.weighting == "unweighted"][["subset", "system", "precision", "recall", "f1", "TP", "FP", "FN"]]
    print(show.round(3).to_string(index=False))
    print(f"   📝 {out/'SUMMARY.md'}")


if __name__ == "__main__":
    main()
