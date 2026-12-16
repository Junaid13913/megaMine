"""
B6 knowledge base — Patient-level benchmark on the B4 evidence base (same literature for both arms).

Same 150 CPTAC patients, same dev/test split, same CIViC truth and metrics as B6 (b6_patient_level.py), but
instead of small live PubMed searches both arms use the SAME corpus: the 121,852 abstracts of the B4 big run.
The only difference between the arms is counting versus reading.

Arms (pre-defined; all reported):
  megaMine strict    — B4 evidence rows for the patient's mutated genes, verified, same cancer group;
                       megaMine's own build_patient_drug_ranking (efficacy − resistance), net > 0
  megaMine relaxed   — same, all extracted rows (no verifier filter)
  megaMine relaxed+  — relaxed same-cancer drugs first, then drugs supported in other cancers
  Mention count      — IDAP literature module (Ryu et al. 2026) on the same abstracts: abstracts that mention the
                       gene, the patient's cancer group and therapy/inhibitor; drugs ranked by number of such abstracts
  Hybrid             — mention-count ranking minus drugs megaMine (relaxed+) flags 'Resistance dominant'
Evidence specificity follows megaMine's MAF tiers: a row naming the patient's exact protein change counts as the
'exact alteration' tier (weight 1.00), otherwise 'gene level' (0.45).

Usage:
  python benchmarks/b6_knowledge_base.py --run benchmark_results/b4_big_run --civic civic_evidence.tsv \
      --cohort breast:$C/brca_cptac_2020/data_mutations.txt ... --out benchmark_results/b6_kb
  (first run downloads the corpus abstracts once, cached and resumable)
"""
from __future__ import annotations

import argparse
import gzip
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RNG_SEED, cancer_group, fetch_abstracts, norm_drug, run_file
from b6_patient_level import (boot_rate, eval_list, load_civic, load_cohort, load_drug_vocab, mcnemar_exact,
                              patient_truth, short_aa)

GROUP_WORDS = {   # cancer words for the mention-count arm (same groups as common.cancer_group)
    "lung": ["lung", "nsclc", "sclc"], "breast": ["breast"], "colorectal": ["colorectal", "colon", "rectal", "crc"],
    "glioma": ["glioma", "glioblastoma", "astrocytoma"], "pancreatic": ["pancrea"], "melanoma": ["melanoma"],
    "ovarian": ["ovarian", "ovary"], "prostate": ["prostate"], "gastric": ["gastric", "stomach"],
    "renal": ["renal", "kidney"], "liver": ["hepatocellular", "liver"], "head_neck": ["head and neck"],
}
THERAPY = re.compile(r"\b(therap\w*|inhibitor\w*)\b", re.I)
ARMS = ["megaMine strict", "megaMine relaxed", "megaMine relaxed+", "Mention count", "Hybrid"]


# ───────────── corpus abstracts (download once, cached in parts) ─────────────
def corpus_abstracts(run: Path, cache: Path, part: int = 5000) -> dict:
    pm = pd.read_csv(run / "pmids.csv", dtype={"pmid": str}).pmid.tolist()
    out = {}
    for k in range(0, len(pm), part):
        f = cache / f"abstracts_{k // part:03d}.json.gz"
        if not f.exists():
            print(f"   downloading abstracts {k + 1:,}–{min(k + part, len(pm)):,} of {len(pm):,}")
            d = fetch_abstracts(pm[k:k + part])
            with gzip.open(f, "wt") as fh:
                json.dump(d, fh)
        with gzip.open(f, "rt") as fh:
            out.update(json.load(fh))
    print(f"📚 {len(out):,} abstracts available (of {len(pm):,} corpus PMIDs)")
    return out


def ngram_set(text: str, n: int = 4) -> set:
    toks = re.findall(r"[a-z0-9][a-z0-9\-]*", text.lower())
    s = set(toks)
    for k in range(2, n + 1):
        s.update(" ".join(toks[i:i + k]) for i in range(len(toks) - k + 1))
    return s


def mention_index(abstracts: dict, genes: set, vocab: set, cache: Path) -> pd.DataFrame:
    """Per abstract: mentioned genes (of interest), cancer groups, therapy flag, drugs (dictionary n-grams)."""
    f = cache / "mention_index.pkl"
    if f.exists():
        return pd.read_pickle(f)
    rows = []
    for i, (pmid, text) in enumerate(abstracts.items(), 1):
        up = set(re.findall(r"[A-Z0-9][A-Z0-9\-]{1,14}", text))
        g = up & genes
        if not g or not THERAPY.search(text):
            continue
        low = text.lower()
        grps = [k for k, ws in GROUP_WORDS.items() if any(w in low for w in ws)]
        if not grps:
            continue
        drugs = {norm_drug(d) for d in ngram_set(text) & vocab}
        if drugs:
            rows.append({"pmid": pmid, "genes": g, "groups": set(grps), "drugs": drugs})
        if i % 20000 == 0:
            print(f"   indexed {i:,} abstracts")
    d = pd.DataFrame(rows)
    d.to_pickle(f)
    return d


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", default="benchmark_results/b4_big_run")
    ap.add_argument("--civic", required=True)
    ap.add_argument("--cohort", action="append", required=True)
    ap.add_argument("--n-per-cancer", type=int, default=30)
    ap.add_argument("--drug-list")
    ap.add_argument("--out", default="benchmark_results/b6_kb")
    a = ap.parse_args()
    run, out = Path(a.run), Path(a.out); out.mkdir(parents=True, exist_ok=True)
    cache = out / "cache"; cache.mkdir(exist_ok=True)
    rng = np.random.default_rng(RNG_SEED)
    from megaMine.core import maf_pipeline as mp

    # identical patients and split to B6
    civ = load_civic(a.civic)
    patients = []
    for spec in a.cohort:
        grp, path = spec.split(":", 1)
        for s, maf in load_cohort(path, a.n_per_cancer, rng).items():
            m = mp.extract_mutations(maf)
            patients.append((grp, s, m if len(m) else pd.DataFrame(columns=["gene", "variant"])))
    split = {}
    for grp_ in dict.fromkeys(p[0] for p in patients):
        ss = sorted(s_ for g_, s_, _ in patients if g_ == grp_)
        perm = np.random.default_rng(RNG_SEED + 7).permutation(len(ss))
        for k_, idx in enumerate(perm):
            split[ss[idx]] = "dev" if k_ < len(ss) // 2 else "test"
    print(f"👥 {len(patients)} patients (same as B6)")

    # evidence base (cleaned B4 output)
    ev = pd.read_csv(run_file(run, "b4_evidence_clean.csv.gz"), low_memory=False)
    ev["biomarker"] = ev["biomarker"].astype(str).str.upper().str.strip()
    ev["grp"] = ev.get("cancer_clean", ev.get("canonical_cancer_type", "")).fillna("").astype(str).map(cancer_group)
    ev["_txt"] = (ev.get("alteration", pd.Series("", index=ev.index)).fillna("").astype(str) + " " +
                  ev.get("summary_sentence", pd.Series("", index=ev.index)).fillna("").astype(str))
    by_gene = {g: d for g, d in ev.groupby("biomarker")}
    print(f"🧬 evidence base: {len(ev):,} rows, {ev.biomarker.nunique():,} genes")

    # mention-count index on the same corpus
    genes_all = {str(g).upper() for _, _, m in patients for g in (m["gene"] if len(m) else [])}
    vocab = set(load_drug_vocab(a.drug_list))
    idx = mention_index(corpus_abstracts(run, cache), genes_all, vocab, cache)
    print(f"🔎 mention index: {len(idx):,} abstracts mention a patient gene + cancer + therapy + drug")

    def ranking(rows_):
        if rows_ is None or not len(rows_):
            return [], set()
        pr = mp.build_patient_drug_ranking(rows_, {})
        if not len(pr):
            return [], set()
        return (list(pr.loc[pr["evidence_priority_score"] > 0, "drug"]),
                set(map(norm_drug, pr.loc[pr["direction"].eq("Resistance dominant"), "drug"])))

    res_rows = []
    for grp, s, m in patients:
        parts = []
        for r in m.itertuples():
            gene, var = str(r.gene).upper(), str(r.variant)
            d = by_gene.get(gene)
            if d is None or not len(d):
                continue
            d = d.copy()
            aa = short_aa(var)
            exact = d["_txt"].str.contains(re.escape(aa), regex=True) if aa and len(aa) > 2 else False
            d["specificity_weight"] = np.where(exact, 1.00, 0.45)
            d["evidence_tier"] = np.where(exact, "exact_alteration", "gene_level")
            d["query_gene"] = gene; d["patient_variant"] = var
            d["vaf_confidence"] = float(getattr(r, "vaf_conf", 0.7))
            parts.append(d)
        lists = {x: ([], set()) for x in ARMS}
        if parts:
            e = pd.concat(parts, ignore_index=True)
            e = e.sort_values("specificity_weight", ascending=False).drop_duplicates(
                ["pmid", "drug_primary", "query_gene", "patient_variant"])
            e = mp.deduplicate_evidence(e)
            e = pd.concat([mp.score_evidence(g, {}) for _, g in e.groupby(["query_gene", "patient_variant"])],
                          ignore_index=True)
            same = e["grp"].eq(grp)
            verified = e.get("llm_verified", pd.Series("", index=e.index)).fillna("").astype(str).eq("yes")
            lists["megaMine strict"] = ranking(e[verified & same])
            lists["megaMine relaxed"] = ranking(e[same])
            o_rank, o_flag = ranking(e[~same])
            r_rank, r_flag = lists["megaMine relaxed"]
            lists["megaMine relaxed+"] = (r_rank + [x for x in o_rank if x not in set(r_rank)],
                                          r_flag | (o_flag - set(map(norm_drug, r_rank))))
        pg = set(str(g).upper() for g in (m["gene"] if len(m) else []))
        tot = {}
        if len(idx) and pg:
            hit = idx[idx.genes.map(lambda x: bool(x & pg)) & idx.groups.map(lambda x: grp in x)]
            for ds in hit.drugs:
                for dd in ds:
                    tot[dd] = tot.get(dd, 0) + 1
        jitter = {d_: rng.random() for d_ in tot}
        mc = sorted(tot, key=lambda d_: (-tot[d_], jitter[d_]))
        lists["Mention count"] = (mc, None)
        fl = lists["megaMine relaxed+"][1]
        lists["Hybrid"] = ([d_ for d_ in mc if norm_drug(d_) not in fl], fl)
        truth = patient_truth(civ, m, grp)
        for lvl, (sens, resd) in truth.items():
            for arm in ARMS:
                lst, flag = lists[arm]
                res_rows.append({"group": grp, "sample": s, "split": split[s], "truth_level": lvl, "arm": arm,
                                 "n_sens": len(sens), "n_res": len(resd), **eval_list(lst, sens, resd),
                                 "resist_warned": (bool(flag & resd) if flag is not None else np.nan) if resd else np.nan,
                                 "top10_drugs": "; ".join(lst[:10]),
                                 "resistant_in_top10": "; ".join(x for x in map(norm_drug, lst[:10]) if x in resd)})
    res = pd.DataFrame(res_rows)

    summ = []
    for lvl in ["gene", "gene_AB", "variant", "variant_AB"]:
        t0 = res[res.truth_level == lvl]
        for part, t in [("dev", t0[t0.split == "dev"]), ("test", t0[t0.split == "test"]), ("all", t0)]:
            el, er = t[t.n_sens > 0], t[t.n_res > 0]
            for arm in ARMS:
                e_, r_ = el[el.arm == arm], er[er.arm == arm]
                d = {"truth_level": lvl, "patients": part, "arm": arm, "eligible_patients": len(e_),
                     "empty_lists": int((t[t.arm == arm].list_len == 0).sum()),
                     "median_list_len": float(t[t.arm == arm].list_len.median()) if len(t) else np.nan}
                for k in ["any", "top10", "top5", "top1"]:
                    x = e_[k].values.astype(bool); d[k] = x.mean() if len(x) else np.nan; d[k + "_ci"] = boot_rate(x, rng)
                d["median_first_hit_rank"] = float(e_["first_hit_rank"].median()) if len(e_) else np.nan
                d["resistance_eligible"] = len(r_)
                for k in ["resist_in_top10", "resist_in_top5"]:
                    x = r_[k].values.astype(bool); d[k] = x.mean() if len(x) else np.nan; d[k + "_ci"] = boot_rate(x, rng)
                w = r_["resist_warned"].dropna().values.astype(bool)
                d["resist_warned"] = w.mean() if len(w) else np.nan
                summ.append(d)
            for arm in [x for x in ARMS if x != "Mention count"]:
                for k, base in [("top10", el), ("top1", el), ("resist_in_top10", er)]:
                    A = base[base.arm == arm].sort_values("sample")[k].values.astype(bool)
                    B = base[base.arm == "Mention count"].sort_values("sample")[k].values.astype(bool)
                    summ.append({"truth_level": lvl, "patients": part, "arm": f"McNemar {arm} vs Mention count ({k})",
                                 "eligible_patients": len(A),
                                 "p": mcnemar_exact(A, B) if len(A) == len(B) and len(A) else np.nan})
    summ = pd.DataFrame(summ)
    dev = summ[(summ.truth_level == "gene") & (summ.patients == "dev") & summ.arm.str.startswith("megaMine")]
    dev = dev.assign(utility=dev.top10.fillna(0) - dev.resist_in_top10.fillna(0))
    primary = dev.sort_values("utility", ascending=False).arm.iloc[0] if len(dev) else "megaMine strict"
    print(f"🎯 primary megaMine arm chosen on dev patients (top10 − resistant-in-top10): {primary}")
    with pd.ExcelWriter(out / "b6_kb_results.xlsx") as xw:
        summ.to_excel(xw, sheet_name="summary", index=False)
        res.to_excel(xw, sheet_name="per_patient", index=False)
    pc = lambda v: "n/a" if v != v else f"{100 * v:.0f}%"
    lines = [f"{len(patients)} CPTAC patients; evidence base = B4 big run ({len(ev):,} rows); mention counts on the "
             f"same corpus ({len(idx):,} qualifying abstracts). Primary megaMine arm (chosen on dev): **{primary}**.", ""]
    for lvl in ["gene", "gene_AB"]:
        for part in ["test", "all"]:
            t = summ[(summ.truth_level == lvl) & (summ.patients == part) & summ.arm.isin(ARMS)]
            lines += [f"## {part} patients, truth at {lvl} level", "",
                      "| Arm | Patients | Empty lists | Top 10 | Top 5 | Rank 1 | Resistant drug in top 10 | Warned |",
                      "|---|---|---|---|---|---|---|---|"]
            lines += [f"| {r.arm} | {r.eligible_patients} | {r.empty_lists} | {pc(r.top10)} | {pc(r.top5)} | {pc(r.top1)} | "
                      f"{pc(r.resist_in_top10)} (n={r.resistance_eligible}) | {pc(r.resist_warned)} |" for r in t.itertuples()]
            p_ = summ[(summ.truth_level == lvl) & (summ.patients == part) & summ.arm.str.startswith("McNemar")]
            lines += [""] + [f"- {r.arm}: p = {r.p:.3g}" for r in p_.itertuples()] + [""]
    from common import write_summary
    write_summary(str(out / "SUMMARY.md"), "B6 knowledge base — Patient level on the B4 evidence base", lines)
    show = summ[summ.truth_level.isin(["gene", "gene_AB"]) & summ.patients.isin(["dev", "test"]) & summ.arm.isin(ARMS)][
        ["truth_level", "patients", "arm", "eligible_patients", "empty_lists", "top10", "top5", "top1",
         "resist_in_top10", "resist_warned"]]
    print(show.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
