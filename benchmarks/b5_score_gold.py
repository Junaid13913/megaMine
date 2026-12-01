"""
B5 — Score megaMine and baselines on the double-annotated gold standard v2.

Protocol (state this in the paper):
  1. Inter-annotator agreement (Cohen's kappa) per field, on all items.
  2. Gold label = adjudicated label if an `Adjudicated` sheet exists, otherwise
     items where A and B agree (disagreements are reported and excluded).
  3. Any tuning (verifier threshold) uses the DEV split only.
  4. Final numbers are reported on the TEST split only, stratum-weighted so they
     estimate performance on the whole candidate population, with bootstrap 95% CIs.

Systems compared on the same items:
  - megaMine extraction            (pair extracted from the sentence)
  - megaMine extraction + verifier (extracted AND llm_verified == yes, default threshold)
  - megaMine verifier, tuned       (confidence ≥ threshold chosen on dev; needs --rescore-verifier)
  - Co-occurrence baseline         (every gene+drug sentence = relation)

Usage: python benchmarks/b5_score_gold.py --annotations gold_v2_ANNOTATE.xlsx --key gold_v2_KEY.xlsx \
           --out benchmark_results/b5_gold [--rescore-verifier]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RNG_SEED, cohen_kappa, prf_from_counts, write_summary

FIELDS = ["relation", "relation_scope", "evidence_type", "negated", "speculative"]


def norm(s: pd.Series) -> pd.Series:
    return s.astype(str).str.strip().str.lower().replace({"nan": "", "none": ""})


def weighted_prf(gold, pred, w, n_boot=2000, seed=RNG_SEED) -> dict:
    g, p, w = np.asarray(gold, bool), np.asarray(pred, bool), np.asarray(w, float)

    def calc(idx):
        gi, pi, wi = g[idx], p[idx], w[idx]
        return prf_from_counts(wi[gi & pi].sum(), wi[~gi & pi].sum(), wi[gi & ~pi].sum())

    allidx = np.arange(g.size)
    point = calc(allidx)
    rng = np.random.default_rng(seed)
    boots = [calc(rng.integers(0, g.size, g.size)) for _ in range(n_boot)]
    res = {"n_items": int(g.size), "TP": int((g & p).sum()), "FP": int((~g & p).sum()),
           "FN": int((g & ~p).sum()), "TN": int((~g & ~p).sum())}
    for k, v in point.items():
        b = np.array([x[k] for x in boots if x[k] == x[k]])
        res[k] = v
        res[f"{k}_ci"] = (float(np.quantile(b, .025)), float(np.quantile(b, .975))) if b.size else (np.nan, np.nan)
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--annotations", required=True)
    ap.add_argument("--key", required=True)
    ap.add_argument("--rescore-verifier", action="store_true",
                    help="re-run megaMine's offline verifier on every item (needs megaMine installed)")
    ap.add_argument("--out", default="benchmark_results/b5_gold")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    book = pd.ExcelFile(a.annotations)
    A = pd.read_excel(book, "Annotator_A").set_index("item_id")
    B = pd.read_excel(book, "Annotator_B").set_index("item_id")
    key = pd.read_excel(a.key).set_index("item_id")
    done = norm(A["relation"]).ne("") & norm(B["relation"]).ne("")
    print(f"📋 {int(done.sum())}/{len(A)} items annotated by both annotators")

    # 1. agreement
    agree = []
    for f in FIELDS:
        a_, b_ = norm(A.loc[done, f]), norm(B.loc[done, f])
        agree.append({"field": f, "n": int((a_.ne("") & b_.ne("")).sum()),
                      "raw_agreement": float((a_ == b_)[a_.ne("") & b_.ne("")].mean()),
                      "cohen_kappa": cohen_kappa(a_, b_)})
    agree = pd.DataFrame(agree)

    # 2. gold labels
    if "Adjudicated" in book.sheet_names:
        adj = pd.read_excel(book, "Adjudicated").set_index("item_id")
        gold = norm(adj["relation"]).reindex(key.index)
        source = "adjudicated"
    else:
        ga, gb = norm(A["relation"]), norm(B["relation"])
        gold = ga.where(ga == gb, "")
        source = "A=B agreement (disagreements excluded)"
    df = key.join(gold.rename("gold_relation"))
    df = df[df["gold_relation"].isin(["yes", "no"])].copy()
    df["gold"] = df["gold_relation"].eq("yes")
    print(f"   gold labels: {len(df)} items ({source}); prevalence {df['gold'].mean():.0%}")

    # 3. system predictions
    df["pred_extract"] = df["stratum"].eq("S1_extracted")
    df["pred_extract_verified"] = df["pred_extract"] & norm(df["mm_llm_verified"]).eq("yes")
    df["pred_cooccur"] = True
    systems = ["pred_extract", "pred_extract_verified", "pred_cooccur"]
    threshold = None
    if a.rescore_verifier:
        from megaMine.modules.llm_verify import run_llm_verification
        # pass megaMine's own evidence type, as the real pipeline does (blank for pairs it never extracted)
        v = run_llm_verification(pd.DataFrame({"pmid": df["pmid"], "biomarker": df["gene"],
                                               "drug_primary": df["drug"], "summary_sentence": df["sentence"],
                                               "evidence_type": df["mm_evidence_type"].fillna("").astype(str)}),
                                 model="offline", api_key=None, confidence_threshold=0.0)
        df["verifier_conf"] = pd.to_numeric(v["llm_confidence"].values, errors="coerce")
        dev = df[df["split"] == "dev"]
        grid = np.round(np.arange(0.2, 0.81, 0.05), 2)
        f1s = [weighted_prf(dev["gold"], dev["verifier_conf"] >= t, dev["weight"], n_boot=1)["f1"] for t in grid]
        threshold = float(grid[int(np.nanargmax(f1s))])
        df["pred_verifier_tuned"] = df["verifier_conf"] >= threshold
        systems.append("pred_verifier_tuned")
        pd.DataFrame({"threshold": grid, "dev_f1": f1s}).to_excel(out / "dev_threshold_sweep.xlsx", index=False)
        print(f"   verifier threshold chosen on dev: {threshold}")

    labels = {"pred_extract": "megaMine extraction", "pred_extract_verified": "megaMine extraction + verifier",
              "pred_cooccur": "Co-occurrence baseline",
              "pred_verifier_tuned": f"megaMine verifier (threshold {threshold} tuned on dev)"}
    test = df[df["split"] == "test"]
    res = []
    for s in systems:
        r = weighted_prf(test["gold"], test[s], test["weight"])
        res.append({"system": labels[s], **r})
    res = pd.DataFrame(res)

    # evidence-type accuracy on true relations megaMine extracted (test split)
    both = test[test["gold"] & test["pred_extract"]].join(norm(A["evidence_type"]).rename("ev_a")) \
                                                     .join(norm(B["evidence_type"]).rename("ev_b"))
    both = both[both["ev_a"].ne("") & both["ev_a"].eq(both["ev_b"])]
    mm_ev = np.where(norm(both["mm_resistance_evidence"]).eq("yes"), "resistance", norm(both["mm_evidence_type"]))
    ev_acc = float((mm_ev == both["ev_a"].values).mean()) if len(both) else np.nan

    # by relation scope: how much of the recall gap is relations that need abstract context?
    scope = norm(A["relation_scope"]).rename("scope")
    sc = test.join(scope)
    scope_tab = sc[sc["gold"]].groupby("scope")["pred_extract"].agg(["size", "mean"]).rename(
        columns={"size": "true_relations", "mean": "megaMine_recall_unweighted"}).reset_index()

    with pd.ExcelWriter(out / "b5_gold_results.xlsx") as xw:
        res.to_excel(xw, sheet_name="test_metrics", index=False)
        agree.to_excel(xw, sheet_name="agreement", index=False)
        scope_tab.to_excel(xw, sheet_name="recall_by_scope", index=False)
        df.to_excel(xw, sheet_name="items_scored", index=True)

    f = lambda v, ci: f"{100*v:.1f}% ({100*ci[0]:.1f}–{100*ci[1]:.1f})" if v == v else "n/a"
    lines = [f"Gold: {len(df)} items ({source}); test split {len(test)} items from {test['pmid'].nunique()} papers. "
             "Stratum-weighted estimates, bootstrap 95% CIs.", "",
             "## Inter-annotator agreement", "", "| Field | n | Agreement | Cohen's κ |", "|---|---|---|---|"]
    lines += [f"| {r.field} | {r.n} | {100*r.raw_agreement:.1f}% | {r.cohen_kappa:.2f} |" for r in agree.itertuples()]
    lines += ["", "## Relation extraction (test split)", "",
              "| System | Precision | Recall | F1 | TP/FP/FN |", "|---|---|---|---|---|"]
    for r in res.itertuples():
        lines.append(f"| {r.system} | {f(r.precision, r.precision_ci)} | {f(r.recall, r.recall_ci)} | "
                     f"{f(r.f1, r.f1_ci)} | {r.TP}/{r.FP}/{r.FN} |")
    lines += ["", f"- Evidence-type accuracy on correctly extracted relations: "
                  f"{'n/a' if ev_acc != ev_acc else f'{100*ev_acc:.1f}%'} (n={len(both)})",
              "- Recall by relation scope (true relations, test split):"]
    lines += [f"  - {r.scope or 'unlabelled'}: {r.megaMine_recall_unweighted:.0%} of {r.true_relations}" for r in scope_tab.itertuples()]
    write_summary(str(out / "SUMMARY.md"), "B5 — Gold standard v2 evaluation", lines)
    print(res[["system", "precision", "recall", "f1", "TP", "FP", "FN"]].to_string(index=False))


if __name__ == "__main__":
    main()
