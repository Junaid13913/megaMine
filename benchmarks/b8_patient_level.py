"""
B8 — Patient-level benchmark: direction-aware megaMine ranking vs a mention-count ranking.

Question: given a patient's tumour mutations (MAF) and cancer type, does the ranked drug list
  (a) contain the therapies CIViC supports for that patient (as in Ryu et al., Bioinformatics 2026), and
  (b) avoid drugs CIViC says the patient's mutation makes INEFFECTIVE (resistance safety)?

Cohorts: public CPTAC mutation files (cBioPortal 'data_mutations.txt', MAF format), one per cancer.

Arms (same patients, same genes, same literature years, equal abstract budget):
  megaMine        — recommendations = drugs with net efficacy > 0 in megaMine's own MAF-mode logic (three-tier queries, extraction, offline verifier,
                    score_evidence, build_patient_drug_ranking = efficacy − resistance), imported from
                    megaMine.core.maf_pipeline. No OncoKB (no curated database in either arm).
                    Drugs megaMine marks 'Resistance dominant' are scored separately as WARNINGS.
  Mention count   — the literature module described by Ryu et al. 2026 (IDAP), Methods 2.2:
                    PubMed query "<cancer> AND <gene> AND (therapy OR inhibitor)", drug names matched
                    against a drug dictionary, ranked by number of abstracts mentioning each drug.
                    This re-implements one module of IDAP from its paper; it is NOT the full IDAP.

Truth (independent of both arms): CIViC accepted Predictive evidence (all levels, and separately levels A/B only:
validated or clinical evidence, i.e. what a clinician would act on) whose gene is mutated in the
patient and whose disease matches the cohort (gene + disease level, as in Ryu et al.). Profiles a
point mutation cannot satisfy (wild type, expression, amplification, fusion, methylation) are excluded.
A secondary, stricter variant-level truth requires the exact protein change or a generic
'Mutation' profile.

Usage:
  python benchmarks/b8_patient_level.py --civic validation/nightly-ClinicalEvidenceSummaries.tsv \
      --cohort breast:cptac/brca_cptac_2020/data_mutations.txt \
      --cohort colorectal:cptac/coad_cptac_2019/data_mutations.txt ... \
      --n-per-cancer 30 --out benchmark_results/b8_patient
  Add --dry-run first to see how many PubMed queries it will make.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RNG_SEED, cancer_group, fetch_abstracts, norm_drug, norm_gene, split_drugs, write_summary

COHORT_TERMS = {"breast": "breast cancer", "colorectal": "colorectal cancer", "glioma": "glioblastoma",
                "lung": "non-small cell lung cancer", "pancreatic": "pancreatic cancer",
                "ovarian": "ovarian cancer", "melanoma": "melanoma", "renal": "renal cell carcinoma",
                "head_neck": "head and neck squamous cell carcinoma", "liver": "hepatocellular carcinoma"}
INCOMPATIBLE = re.compile(r"wild ?type|expression|amplification|fusion|methylation|copy number|loss of heterozyg|"
                          r"underexpression|overexpression|::", re.I)
GENERIC = re.compile(r"\b(mutation|mutations|oncogenic mutation|loss-of-function|loss of function|"
                     r"gain-of-function|missense|truncating|frameshift)\b", re.I)
AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G",
       "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S",
       "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Ter": "*"}


def qhash(q: str) -> str:
    return hashlib.md5(q.encode()).hexdigest()[:16]


def short_aa(v: str) -> str:
    v = str(v or "").replace("p.", "").strip()
    for k, s in AA3.items():
        v = v.replace(k, s)
    return v


# ───────────── cohorts ─────────────
def load_cohort(path: str, n: int, rng) -> dict:
    maf = pd.read_csv(path, sep="\t", comment="#", low_memory=False, dtype={"HGVSp_Short": str})
    if "t_depth" not in maf.columns and {"t_alt_count", "t_ref_count"} <= set(maf.columns):
        maf["t_depth"] = pd.to_numeric(maf["t_alt_count"], errors="coerce") + \
                         pd.to_numeric(maf["t_ref_count"], errors="coerce")
    for c in ("t_depth", "t_alt_count"):
        if c in maf.columns:
            maf[c] = pd.to_numeric(maf[c], errors="coerce")
    samples = sorted(maf["Tumor_Sample_Barcode"].dropna().unique())
    pick = sorted(rng.choice(samples, min(n, len(samples)), replace=False))
    return {s: maf[maf["Tumor_Sample_Barcode"] == s] for s in pick}


# ───────────── CIViC truth ─────────────
def load_civic(path: str) -> pd.DataFrame:
    civ = pd.read_csv(path, sep="\t", dtype=str, low_memory=False)
    col = lambda *ns: next(n for n in ns if n in civ.columns)
    civ = civ[civ[col("evidence_type")].str.lower().eq("predictive")]
    if "evidence_status" in civ.columns:
        civ = civ[civ["evidence_status"].str.lower().eq("accepted")]
    prof, ther, dis, sig = col("molecular_profile", "variant"), col("therapies", "drugs"), col("disease"), \
        col("significance", "clinical_significance")
    lev = next((n for n in ("evidence_level", "level") if n in civ.columns), None)
    recs = []
    for r in civ.itertuples(index=False):
        p = str(getattr(r, prof) or "")
        if " AND " in p or " OR " in p or INCOMPATIBLE.search(p):
            continue
        parts = p.split(" ", 1)
        g = norm_gene(parts[0]); rest = parts[1] if len(parts) > 1 else ""
        s = str(getattr(r, sig) or "").lower()
        direction = "resistance" if "resist" in s else "sensitivity" if ("sensitiv" in s or "response" in s) else ""
        for d in split_drugs(getattr(r, ther)):
            recs.append({"gene": g, "variant_text": rest, "drug": d, "direction": direction,
                         "level": str(getattr(r, lev) if lev else "").strip().upper()[:1],
                         "group": cancer_group(getattr(r, dis)), "generic": bool(GENERIC.search(rest)) or rest == ""})
    return pd.DataFrame(recs)


def patient_truth(civ: pd.DataFrame, muts: pd.DataFrame, group: str) -> dict:
    genes = set(muts["gene"]) if len(muts) else set()
    t = civ[civ.gene.isin(genes) & civ.group.eq(group)]
    aas = {(g, short_aa(v)) for g, v in zip(muts.get("gene", []), muts.get("variant", []))}
    var_ok = t.apply(lambda r: r.generic or any(g == r.gene and a and a in r.variant_text for g, a in aas), axis=1) \
        if len(t) else pd.Series(dtype=bool)
    out = {}
    tv = t[var_ok] if len(t) else t
    ab = lambda x: x[x.level.isin(["A", "B"])] if len(x) else x
    for lvl, tt in [("gene", t), ("variant", tv), ("gene_AB", ab(t)), ("variant_AB", ab(tv))]:
        sens = set(tt.loc[tt.direction.eq("sensitivity"), "drug"])
        res = set(tt.loc[tt.direction.eq("resistance"), "drug"]) - sens   # resistance-only drugs
        out[lvl] = (sens, res)
    return out


# ───────────── literature (cached) ─────────────
def esearch(query: str, years: str, retmax: int) -> list:
    import requests
    y0, y1 = years.split("-")
    params = {"db": "pubmed", "term": query, "retmax": retmax, "retmode": "json", "sort": "relevance",
              "datetype": "pdat", "mindate": y0, "maxdate": y1,
              "email": os.environ.get("NCBI_EMAIL", "noreply@example.com")}
    if os.environ.get("NCBI_API_KEY"):
        params["api_key"] = os.environ["NCBI_API_KEY"]
    for attempt in range(4):
        try:
            r = requests.get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi", params=params, timeout=60)
            r.raise_for_status()
            return r.json()["esearchresult"].get("idlist", [])
        except Exception as e:
            print(f"      esearch retry {attempt + 1}: {e}")
            time.sleep(2 + 3 * attempt)
    return []


def run_megamine_query(q: dict, cache: Path, years: str, retmax: int) -> pd.DataFrame:
    """One megaMine extractor run per unique query (the same call maf_pipeline.run_tiered_queries makes)."""
    out_p = cache / f"mm_{qhash(q['query'])}"
    x = Path(str(out_p) + ".xlsx")
    if not x.exists() and not Path(str(out_p) + ".empty").exists():
        for mod in [m for m in sys.modules if m.startswith("megaMine.core.extractor")]:
            del sys.modules[mod]
        from megaMine.core.extractor import main as run
        argv = sys.argv
        sys.argv = ["extractor", "--q", q["query"], "--years", years, "--max-records", str(retmax),
                    "--out", str(out_p), "--email", os.environ.get("NCBI_EMAIL", "noreply@example.com"),
                    "--ncbi-api-key", os.environ.get("NCBI_API_KEY", ""),
                    "--hgnc-cache", os.environ.get("MEGAMINE_HGNC_CACHE", ""),
                    "--require-gene-and-drug", "--require-known-drug"]
        try:
            run()
        except SystemExit:
            pass
        except Exception as e:
            print(f"      query failed [{q['label']}]: {e}")
        finally:
            sys.argv = argv
        if not x.exists():
            Path(str(out_p) + ".empty").touch()
        time.sleep(0.4)
    if not x.exists():
        return pd.DataFrame()
    try:
        return pd.read_excel(x, sheet_name="Rows")
    except Exception:
        return pd.DataFrame()


def load_drug_vocab(path: str | None) -> list:
    names = set()
    if path:
        names |= {l.strip().lower() for l in open(path) if l.strip()}
    else:
        try:
            from megaMine.utils import drug_whitelist as dw
            for v in vars(dw).values():
                if isinstance(v, (set, frozenset, list, tuple, dict)) and len(v) > 50:
                    names |= {str(x).lower().strip() for x in v if isinstance(x, str)}
        except Exception as e:
            raise SystemExit(f"No drug dictionary: pass --drug-list ({e})")
    return sorted(n for n in names if len(n) > 3 and not n.isdigit())


def mention_counts(abstracts: list, vocab: list) -> dict:
    cnt = {}
    pats = {}
    for text in abstracts:
        t = str(text).lower()
        for d in vocab:
            if d in t:
                p = pats.get(d) or pats.setdefault(d, re.compile(rf"(?<![a-z0-9]){re.escape(d)}(?![a-z0-9])"))
                if p.search(t):
                    cnt[norm_drug(d)] = cnt.get(norm_drug(d), 0) + 1
    return cnt


# ───────────── ranking metrics ─────────────
def eval_list(ranked: list, sens: set, res: set) -> dict:
    r = [norm_drug(x) for x in ranked]
    hit = [i + 1 for i, d in enumerate(r) if d in sens]
    bad10 = any(d in res for d in r[:10]); bad5 = any(d in res for d in r[:5])
    return {"first_hit_rank": hit[0] if hit else np.nan, "any": bool(hit), "top1": bool(hit and hit[0] <= 1),
            "top5": bool(hit and hit[0] <= 5), "top10": bool(hit and hit[0] <= 10),
            "resist_in_top5": bad5, "resist_in_top10": bad10, "list_len": len(r)}


def mcnemar_exact(a: np.ndarray, b: np.ndarray) -> float:
    from math import comb
    n01 = int((a & ~b).sum()); n10 = int((~a & b).sum()); n = n01 + n10
    if n == 0:
        return 1.0
    k = min(n01, n10)
    return min(1.0, 2 * sum(comb(n, i) for i in range(k + 1)) / 2 ** n)


def boot_rate(x: np.ndarray, rng, n=2000) -> tuple:
    if len(x) == 0:
        return (np.nan, np.nan)
    b = [x[rng.integers(0, len(x), len(x))].mean() for _ in range(n)]
    return (float(np.quantile(b, .025)), float(np.quantile(b, .975)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--civic", required=True)
    ap.add_argument("--cohort", action="append", required=True, help="group:path/to/data_mutations.txt (repeat)")
    ap.add_argument("--n-per-cancer", type=int, default=30)
    ap.add_argument("--records-per-tier", type=int, default=30,
                    help="abstracts per megaMine query tier; the mention-count arm gets 3x this per gene")
    ap.add_argument("--years", default="2000-2025")
    ap.add_argument("--drug-list", help="drug dictionary for the mention-count arm (default: megaMine's whitelist)")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--out", default="benchmark_results/b8_patient")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    cache = out / "cache"; cache.mkdir(exist_ok=True)
    rng = np.random.default_rng(RNG_SEED)

    from megaMine.core import maf_pipeline as mp
    from megaMine.utils.normalizers import normalize_cancer_column, add_resistance_context, reconcile_evidence_type
    from megaMine.modules.llm_verify import run_llm_verification

    civ = load_civic(a.civic)
    patients = []   # (group, sample, mutations)
    for spec in a.cohort:
        grp, path = spec.split(":", 1)
        for s, maf in load_cohort(path, a.n_per_cancer, rng).items():
            m = mp.extract_mutations(maf)
            patients.append((grp, s, m if len(m) else pd.DataFrame(columns=["gene", "variant"])))
    print(f"👥 {len(patients)} patients: " + ", ".join(f"{g} {sum(p[0] == g for p in patients)}"
                                                      for g in dict.fromkeys(p[0] for p in patients)))

    # unique queries for both arms
    mm_q, mc_q = {}, {}
    for grp, s, m in patients:
        term = COHORT_TERMS.get(grp, grp)
        for r in m.itertuples():
            for q in mp.build_tiered_queries(r.gene, str(r.variant), str(getattr(r, "alteration_class", "unknown")), term):
                mm_q.setdefault(q["query"], q)
            mc_q.setdefault((grp, r.gene), f'"{term}" AND {r.gene} AND (therapy OR inhibitor)')
    print(f"🔎 unique PubMed queries: megaMine {len(mm_q)} (≤{a.records_per_tier} abstracts each), "
          f"mention-count {len(mc_q)} (≤{3 * a.records_per_tier} each)")
    if a.dry_run:
        est = len(mm_q) * 12 + len(mc_q) * 4
        print(f"   rough runtime: {est / 3600:.1f} h (cached queries are skipped on reruns)")
        return

    # ── megaMine arm: run + process each unique query once ──
    processed = {}
    for i, (qs, q) in enumerate(mm_q.items(), 1):
        if i % 25 == 0 or i == 1:
            print(f"   megaMine query {i}/{len(mm_q)}")
        pk = cache / f"proc_{qhash(qs)}.pkl"
        if pk.exists():
            processed[qs] = pd.read_pickle(pk); continue
        df = run_megamine_query(q, cache, a.years, a.records_per_tier)
        if len(df):
            df["evidence_tier"] = q["tier"]; df["specificity_weight"] = q["weight"]
            df["evidence_tier_label"] = q["label"]
            df = normalize_cancer_column(df); df = add_resistance_context(df); df = reconcile_evidence_type(df)
            df = run_llm_verification(df, model="offline", confidence_threshold=0.60)
        df.to_pickle(pk); processed[qs] = df

    # ── mention-count arm ──
    vocab = load_drug_vocab(a.drug_list)
    print(f"💊 mention-count drug dictionary: {len(vocab):,} names")
    counts = {}
    for key_, q in mc_q.items():
        ck = cache / f"mc_{qhash(q)}.json"
        if ck.exists():
            counts[key_] = json.load(open(ck)); continue
        pm = esearch(q, a.years, 3 * a.records_per_tier)
        ab = list(fetch_abstracts(pm).values()) if pm else []
        counts[key_] = mention_counts(ab, vocab)
        json.dump(counts[key_], open(ck, "w"))
        time.sleep(0.35)

    # ── arms (all PRE-DEFINED before any result of them was seen; every arm is reported) ──
    #  megaMine strict   : MAF-mode default — verified rows, same cancer, net efficacy > 0
    #  megaMine relaxed  : same, without the verifier filter (all extracted, gene-consistent rows)
    #  megaMine relaxed+ : relaxed same-cancer drugs first, then relaxed other-cancer drugs (no numeric weights)
    #  Mention count     : literature module of Ryu et al. 2026 re-implemented
    #  Hybrid            : mention-count ranking with every drug megaMine (relaxed+) flags 'Resistance dominant' removed
    ARMS = ["megaMine strict", "megaMine relaxed", "megaMine relaxed+", "Mention count", "Hybrid"]

    def ranking(rows_: pd.DataFrame) -> tuple:
        if rows_ is None or not len(rows_):
            return [], set()
        pr = mp.build_patient_drug_ranking(rows_, {})
        if not len(pr):
            return [], set()
        return (list(pr.loc[pr["evidence_priority_score"] > 0, "drug"]),
                set(map(norm_drug, pr.loc[pr["direction"].eq("Resistance dominant"), "drug"])))

    # dev/test split by patient, stratified by cancer: choose the primary megaMine arm on dev, report on test
    split = {}
    for grp_ in dict.fromkeys(p[0] for p in patients):
        ss = sorted(s_ for g_, s_, _ in patients if g_ == grp_)
        perm = np.random.default_rng(RNG_SEED + 7).permutation(len(ss))
        for k_, idx in enumerate(perm):
            split[ss[idx]] = "dev" if k_ < len(ss) // 2 else "test"

    rows = []
    for grp, s, m in patients:
        term = COHORT_TERMS.get(grp, grp)
        parts = []
        for r in m.itertuples():
            gene, var = r.gene, str(r.variant)
            for q in mp.build_tiered_queries(gene, var, str(getattr(r, "alteration_class", "unknown")), term):
                d = processed.get(q["query"], pd.DataFrame())
                if len(d):
                    d = d.copy(); d["query_gene"] = gene; d["patient_variant"] = var
                    d["vaf_confidence"] = float(getattr(r, "vaf_conf", 0.7)); parts.append(d)
        lists = {a_: ([], set()) for a_ in ARMS}
        if parts:
            ev = pd.concat(parts, ignore_index=True)
            if {"pmid", "drug_primary"} <= set(ev.columns):   # as in run_tiered_queries
                ev = ev.sort_values("specificity_weight", ascending=False).drop_duplicates(
                    ["pmid", "drug_primary", "query_gene", "patient_variant"])
            ev = mp.deduplicate_evidence(ev)
            ev = pd.concat([mp.score_evidence(g, {}) for _, g in ev.groupby(["query_gene", "patient_variant"])],
                           ignore_index=True)
            txt = lambda c: [("" if (v is None or (isinstance(v, float) and v != v)) else str(v)).upper().strip()
                             for v in (ev[c] if c in ev.columns else [""] * len(ev))]
            qg, bm, sent = txt("query_gene"), txt("biomarker"), txt("summary_sentence")
            gate = np.array([bool(g) and (b == g or re.search(rf"\b{re.escape(g)}\b", t) is not None)
                             for g, b, t in zip(qg, bm, sent)])
            ev = ev[gate].copy()
            same = ev.get("canonical_cancer_type", pd.Series("", index=ev.index)).fillna("").astype(str) \
                     .map(cancer_group).eq(grp)
            verified = ev.get("llm_verified", pd.Series("", index=ev.index)).fillna("").astype(str).eq("yes")
            lists["megaMine strict"] = ranking(ev[verified & same])
            lists["megaMine relaxed"] = ranking(ev[same])
            other_rank, other_flag = ranking(ev[~same])
            rel_rank, rel_flag = lists["megaMine relaxed"]
            lists["megaMine relaxed+"] = (rel_rank + [d for d in other_rank if d not in set(rel_rank)],
                                          rel_flag | (other_flag - set(map(norm_drug, rel_rank))))
        tot = {}
        for g in set(m["gene"]) if len(m) else set():
            for d, c in counts.get((grp, g), {}).items():
                tot[d] = tot.get(d, 0) + c
        jitter = {d: rng.random() for d in tot}    # random tie-breaking
        mc_rank = sorted(tot, key=lambda d: (-tot[d], jitter[d]))
        lists["Mention count"] = (mc_rank, None)
        flags_plus = lists["megaMine relaxed+"][1]
        lists["Hybrid"] = ([d for d in mc_rank if norm_drug(d) not in flags_plus], flags_plus)
        truth = patient_truth(civ, m, grp)
        for lvl, (sens, res_) in truth.items():
            for arm in ARMS:
                lst, flag = lists[arm]
                rows.append({"group": grp, "sample": s, "split": split[s], "truth_level": lvl, "arm": arm,
                             "n_mut_genes": len(set(m["gene"])) if len(m) else 0,
                             "n_sens": len(sens), "n_res": len(res_), **eval_list(lst, sens, res_),
                             "resist_warned": (bool(flag & res_) if flag is not None else np.nan) if res_ else np.nan,
                             "top10_drugs": "; ".join(lst[:10]),
                             "civic_sensitive": "; ".join(sorted(sens)), "civic_resistant": "; ".join(sorted(res_)),
                             "resistant_in_top10": "; ".join(d for d in map(norm_drug, lst[:10]) if d in res_),
                             "mutated_genes": "; ".join(sorted(set(m["gene"]))) if len(m) else "",
                             "warnings": "; ".join(sorted(flag)) if flag else ""})
    res = pd.DataFrame(rows)

    # ── summary ──
    def summarise(t: pd.DataFrame, lvl: str, part: str) -> list:
        out_, el, er = [], t[t.n_sens > 0], t[t.n_res > 0]
        for arm in ARMS:
            e, r = el[el.arm == arm], er[er.arm == arm]
            d = {"truth_level": lvl, "patients": part, "arm": arm, "eligible_patients": len(e),
                 "empty_lists": int((t[t.arm == arm].list_len == 0).sum()),
                 "median_list_len": float(t[t.arm == arm].list_len.median()) if len(t) else np.nan}
            for k in ["any", "top10", "top5", "top1"]:
                x = e[k].values.astype(bool); d[k] = x.mean() if len(x) else np.nan; d[k + "_ci"] = boot_rate(x, rng)
            d["median_first_hit_rank"] = float(e["first_hit_rank"].median()) if len(e) else np.nan
            d["resistance_eligible"] = len(r)
            for k in ["resist_in_top10", "resist_in_top5"]:
                x = r[k].values.astype(bool); d[k] = x.mean() if len(x) else np.nan; d[k + "_ci"] = boot_rate(x, rng)
            w = r["resist_warned"].dropna().values.astype(bool)
            d["resist_warned"] = w.mean() if len(w) else np.nan
            out_.append(d)
        for arm in [x for x in ARMS if x != "Mention count"]:
            for k, base in [("top10", el), ("resist_in_top10", er)]:
                A = base[base.arm == arm].sort_values("sample")[k].values.astype(bool)
                B = base[base.arm == "Mention count"].sort_values("sample")[k].values.astype(bool)
                out_.append({"truth_level": lvl, "patients": part, "arm": f"McNemar {arm} vs Mention count ({k})",
                             "eligible_patients": len(A), "p": mcnemar_exact(A, B) if len(A) == len(B) and len(A) else np.nan})
        return out_

    summ = []
    for lvl in ["gene", "variant", "gene_AB", "variant_AB"]:
        t = res[res.truth_level == lvl]
        for part, tt in [("dev", t[t.split == "dev"]), ("test", t[t.split == "test"]), ("all", t)]:
            summ += summarise(tt, lvl, part)
    summ = pd.DataFrame(summ)

    # primary megaMine arm = best on DEV (gene level) by top-10 hit rate minus resistant-in-top-10 rate
    dev = summ[(summ.truth_level == "gene") & (summ.patients == "dev") & summ.arm.str.startswith("megaMine")]
    dev = dev.assign(utility=dev.top10.fillna(0) - dev.resist_in_top10.fillna(0))
    primary = dev.sort_values("utility", ascending=False).arm.iloc[0] if len(dev) else "megaMine strict"
    print(f"🎯 primary megaMine arm chosen on dev patients (top10 − resistant-in-top10): {primary}")

    with pd.ExcelWriter(out / "b8_patient_results.xlsx") as xw:
        summ.to_excel(xw, sheet_name="summary", index=False)
        res.to_excel(xw, sheet_name="per_patient", index=False)

    pc = lambda v: "n/a" if v != v else f"{100 * v:.0f}%"
    lines = [f"{len(patients)} CPTAC patients ({(pd.Series(split).eq('test')).sum()} test / "
             f"{(pd.Series(split).eq('dev')).sum()} dev); literature {a.years}; megaMine ≤{a.records_per_tier} "
             f"abstracts per tier, mention count ≤{3 * a.records_per_tier} per gene. Truth: CIViC accepted Predictive evidence.",
             "Mention count re-implements the literature module of Ryu et al. 2026 (IDAP) from its Methods; it is not the full IDAP.",
             f"All arms were defined before their results were seen. Primary megaMine arm chosen on dev patients: **{primary}**.", ""]
    for lvl in ["gene", "gene_AB", "variant", "variant_AB"]:
        for part in ["test", "all"]:
            t = summ[(summ.truth_level == lvl) & (summ.patients == part) & summ.arm.isin(ARMS)]
            lines += [f"## {part} patients, truth at {lvl} level", "",
                      "| Arm | Patients | Empty lists | Top 10 | Top 5 | Rank 1 | Any | Resistant drug in top 10 | Resistance warned |",
                      "|---|---|---|---|---|---|---|---|---|"]
            for r in t.itertuples():
                lines.append(f"| {r.arm} | {r.eligible_patients} | {r.empty_lists} | {pc(r.top10)} | {pc(r.top5)} | "
                             f"{pc(r.top1)} | {pc(r.any)} | {pc(r.resist_in_top10)} (n={r.resistance_eligible}) | {pc(r.resist_warned)} |")
            p_ = summ[(summ.truth_level == lvl) & (summ.patients == part) & summ.arm.str.startswith("McNemar")]
            lines += [""] + [f"- {r.arm}: p = {r.p:.3g}" for r in p_.itertuples()] + [""]
    write_summary(str(out / "SUMMARY.md"), "B8 — Patient-level benchmark (CPTAC × CIViC)", lines)
    show = summ[summ.truth_level.isin(["gene", "gene_AB"]) & summ.patients.isin(["dev", "test"]) & summ.arm.isin(ARMS)][
        ["truth_level", "patients", "arm", "eligible_patients", "empty_lists", "top10", "top5", "top1", "any", "resist_in_top10", "resist_warned"]]
    print(show.round(3).to_string(index=False))
    print(f"   full tables: {out/'SUMMARY.md'}")

if __name__ == "__main__":
    main()
