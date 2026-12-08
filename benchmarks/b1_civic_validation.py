"""
B1 — External validation against CIViC (expert-curated clinical evidence).

Question: for papers that CIViC curators used as predictive (therapeutic) evidence,
does megaMine recover the curated gene–drug relation, the cancer context, and
the direction (sensitivity vs resistance)?

Ground truth is independent of megaMine: CIViC curators, not us, chose these
papers and annotated them.

Input : CIViC nightly evidence table
        https://civicdb.org/downloads/nightly/nightly-ClinicalEvidenceSummaries.tsv
Usage : python benchmarks/b1_civic_validation.py --civic nightly-ClinicalEvidenceSummaries.tsv \
            --n 300 --out benchmark_results/b1_civic [--pubtator]

Metrics are computed per PMID and bootstrapped over PMIDs (95% CI).
CIViC is not exhaustive: a megaMine relation that CIViC lacks is not necessarily
wrong, so the "CIViC-supported fraction" is a LOWER BOUND on precision.
"""
from __future__ import annotations

import argparse
import shlex
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (GENE_ALIASES, RNG_SEED, bootstrap_ci, cancer_group, fetch_abstracts, fmt_ci, load_rows,
                    mentions, norm_drug, norm_gene, pmid_query, run_megamine, split_drugs, write_summary)


def pick(df: pd.DataFrame, *names: str) -> str:
    for n in names:
        if n in df.columns:
            return n
    raise SystemExit(f"CIViC file is missing a column like {names}. Columns: {list(df.columns)}")


def genes_from_profile(profile: str) -> set:
    """'EGFR L858R' -> {EGFR}; 'EML4::ALK Fusion' -> {EML4, ALK}; 'BRAF V600E AND MEK1 ...' -> {BRAF, MEK1}"""
    genes = set()
    for part in re.split(r"\s+(?:AND|OR)\s+|\s*,\s*", str(profile or "")):
        first = part.strip().split(" ")[0] if part.strip() else ""
        for g in re.split(r"::|-(?=[A-Z])", first):
            g = g.strip()
            if re.fullmatch(r"[A-Z][A-Z0-9]{1,9}", g) and g not in {"NOT", "AND", "OR"}:
                genes.add(norm_gene(g))
    return genes


def direction_of(sig: str) -> str:
    s = str(sig or "").lower()
    if "resist" in s:
        return "resistance"
    if "sensitiv" in s or "response" in s:
        return "sensitivity"
    return ""


def load_truth(path: str) -> pd.DataFrame:
    civ = pd.read_csv(path, sep="\t", dtype=str, low_memory=False)
    c_type = pick(civ, "evidence_type")
    c_src = pick(civ, "source_type", "citation_type")
    c_pmid = pick(civ, "citation_id", "pubmed_id")
    c_ther = pick(civ, "therapies", "drugs")
    c_prof = pick(civ, "molecular_profile", "gene", "variant")
    c_dis = pick(civ, "disease")
    c_sig = pick(civ, "significance", "clinical_significance")
    civ = civ[civ[c_type].str.lower().eq("predictive")]
    civ = civ[civ[c_src].str.lower().str.contains("pubmed", na=False)]
    if "evidence_status" in civ.columns:
        civ = civ[civ["evidence_status"].str.lower().eq("accepted")]
    civ = civ[civ[c_ther].fillna("").str.strip() != ""]
    civ = civ[civ[c_pmid].str.fullmatch(r"\d+", na=False)]

    recs = []
    for pmid, g in civ.groupby(c_pmid):
        genes, drugs, pairs, trips, dirs = set(), set(), set(), set(), {}
        for _, r in g.iterrows():
            gs = genes_from_profile(r[c_prof])
            ds = set(split_drugs(r[c_ther]))
            cg = cancer_group(r[c_dis])
            d = direction_of(r[c_sig])
            genes |= gs; drugs |= ds
            for x in gs:
                for y in ds:
                    pairs.add((x, y)); trips.add((x, y, cg))
                    if d:
                        dirs.setdefault((x, y), set()).add(d)
        if genes and drugs:
            recs.append({"pmid": str(pmid), "genes": genes, "drugs": drugs, "pairs": pairs,
                         "triplets": trips, "directions": dirs,
                         "cancer_group": cancer_group(g[c_dis].iloc[0]),
                         "n_civic_items": len(g)})
    return pd.DataFrame(recs)


def sample_truth(truth: pd.DataFrame, n: int) -> pd.DataFrame:
    """Stratified by cancer group so one disease area cannot dominate."""
    rng = np.random.default_rng(RNG_SEED)
    groups = truth.groupby("cancer_group")
    per = max(1, n // max(1, groups.ngroups))
    picked = []
    for _, g in groups:
        k = min(len(g), per)
        picked.append(g.iloc[rng.choice(len(g), k, replace=False)])
    out = pd.concat(picked)
    rest = truth.drop(out.index)
    if len(out) < n and len(rest):
        k = min(len(rest), n - len(out))
        out = pd.concat([out, rest.iloc[rng.choice(len(rest), k, replace=False)]])
    return out.head(n).reset_index(drop=True)


def predictions(rows: pd.DataFrame, verified_only: bool) -> dict:
    if rows.empty:
        return {}
    r = rows.copy()
    if verified_only and "llm_verified" in r.columns:
        r = r[r["llm_verified"].astype(str).str.lower().eq("yes")]
    ccol = "canonical_cancer_type" if "canonical_cancer_type" in r.columns else "cancer_type"
    dcol = "drug_all" if "drug_all" in r.columns else "drug_primary"
    res = "resistance_evidence" if "resistance_evidence" in r.columns else None
    out = {}
    for _, x in r.iterrows():
        pm = str(int(x["pmid"])) if pd.notna(x.get("pmid")) else None
        if not pm:
            continue
        o = out.setdefault(pm, {"genes": set(), "drugs": set(), "pairs": set(), "triplets": set(), "resist": {}})
        g = norm_gene(x.get("biomarker"))
        ds = set(split_drugs(x.get(dcol))) | set(split_drugs(x.get("drug_primary")))
        cg = cancer_group(x.get(ccol))
        rd = str(x.get("resistance_direction", "")).lower()
        if rd:  # megaMine's own per-row direction label
            vote = 1 if rd in ("resistance", "possible_resistance") else (-1 if rd in ("sensitivity", "post_resistance_efficacy") else 0)
        elif res:
            vote = 1 if str(x.get(res, "")).lower() == "yes" else -1
        else:
            vote = 1 if "resist" in str(x.get("evidence_type", "")).lower() else -1
        o["genes"].add(g); o["drugs"] |= ds
        for d in ds:
            o["pairs"].add((g, d)); o["triplets"].add((g, d, cg))
            o.setdefault("votes", {})[(g, d)] = o.get("votes", {}).get((g, d), 0) + vote
    for o in out.values():  # majority vote across the paper's rows; ties count as sensitivity
        o["resist"] = {k: v > 0 for k, v in o.get("votes", {}).items()}
    return out


def score(truth: pd.DataFrame, pred: dict, label: str) -> pd.DataFrame:
    rows = []
    for _, t in truth.iterrows():
        p = pred.get(t["pmid"], {"genes": set(), "drugs": set(), "pairs": set(), "triplets": set(), "resist": {}})
        found_pairs = t["pairs"] & p["pairs"]
        trip_hit = {(g, d) for (g, d, c) in t["triplets"] if (g, d, c) in p["triplets"]}
        has_dir = not p.get("no_direction", False)
        dir_items = [(pr, ds) for pr, ds in t["directions"].items()
                     if has_dir and pr in found_pairs and len(ds) == 1]
        dir_ok = [("resistance" in ds) == p["resist"].get(pr, False) for pr, ds in dir_items]
        rows.append({
            "system": label, "pmid": t["pmid"], "cancer_group": t["cancer_group"],
            "retrieved": t["pmid"] in pred,
            "gene_found": bool(t["genes"] & p["genes"]),
            "drug_found": bool(t["drugs"] & p["drugs"]),
            "pair_any": bool(found_pairs),
            "pair_recall": len(found_pairs) / len(t["pairs"]),
            "triplet_any": bool(trip_hit),
            "direction_n": len(dir_ok),
            "direction_correct": sum(dir_ok),
            "pred_pairs": np.nan if p.get("names_only") else len(p["pairs"]),
            "pred_pairs_in_civic": np.nan if p.get("names_only") else len(p["pairs"] & t["pairs"]),
            "truth_pairs": "; ".join(sorted(f"{a}+{b}" for a, b in t["pairs"])),
            "found_pairs": "; ".join(sorted(f"{a}+{b}" for a, b in found_pairs)),
        })
    return pd.DataFrame(rows)


def cooccurrence_pred(truth: pd.DataFrame, abstracts: dict) -> dict:
    """Baseline: a curated gene and drug 'found' if both are mentioned anywhere in title+abstract."""
    out = {}
    for _, t in truth.iterrows():
        text = abstracts.get(t["pmid"], "")
        if not text:
            continue
        gs = {g for g in t["genes"]
              if mentions(g, text) or any(mentions(al, text) for al, sym in GENE_ALIASES.items() if sym == g)}
        ds = {d for d in t["drugs"] if mentions(d, text)}
        out[t["pmid"]] = {"genes": gs, "drugs": ds, "pairs": {(g, d) for g in gs for d in ds},
                          "triplets": set(), "resist": {}, "no_direction": True, "names_only": True}
    return out


def pubtator_pred(truth: pd.DataFrame) -> dict:
    """Baseline: PubTator3 gene–chemical relations (best-effort parser of the public BioC-JSON API)."""
    import requests, time
    out = {}
    pm = list(truth["pmid"])
    for i in range(0, len(pm), 100):
        url = "https://www.ncbi.nlm.nih.gov/research/pubtator3-api/publications/export/biocjson"
        try:
            r = requests.get(url, params={"pmids": ",".join(pm[i:i + 100]), "full": "false"}, timeout=90)
            docs = r.json().get("PubTator3", []) if r.status_code == 200 else []
        except Exception as e:
            print(f"   ⚠️  PubTator3 request failed: {e}"); docs = []
        for d in docs:
            pid = str(d.get("pmid") or d.get("id"))
            names = {}
            for p in d.get("passages", []):
                for a in p.get("annotations", []):
                    inf = a.get("infons", {}) or {}
                    ident = inf.get("accession") or inf.get("identifier") or ""
                    typ = (inf.get("type") or "").lower()
                    names.setdefault(ident, (typ, set()))[1].add(a.get("text", ""))
            o = {"genes": set(), "drugs": set(), "pairs": set(), "triplets": set(), "resist": {},
                 "no_direction": True}
            for rel in d.get("relations", []) or []:
                inf = rel.get("infons", {}) or {}
                ends = []
                for role in ("role1", "role2"):
                    ro = inf.get(role) or {}
                    ident = ro.get("accession") or ro.get("identifier") or ""
                    typ = (ro.get("type") or names.get(ident, ("", set()))[0] or "").lower()
                    txt = {ro.get("name", "")} | names.get(ident, ("", set()))[1]
                    ends.append((typ, {t for t in txt if t}))
                genes = {norm_gene(t) for typ, ts in ends if "gene" in typ for t in ts}
                drugs = {norm_drug(t) for typ, ts in ends if "chemical" in typ for t in ts}
                o["genes"] |= genes; o["drugs"] |= drugs
                o["pairs"] |= {(g, dd) for g in genes for dd in drugs}
            out[pid] = o
        time.sleep(0.5)
    return out


def civicmine_pred(truth: pd.DataFrame, path: str, abstract_only: bool = False) -> dict:
    """Baseline: CIViCmine (Lever et al., Genome Med 2019) predictive gene–drug–cancer sentences.
    CIViCmine has no sensitivity/resistance label, so direction is not scored for it."""
    cols = ["pmid", "section", "evidencetype", "cancer_normalized", "gene_normalized", "drug_normalized"]
    cm = pd.read_csv(path, sep="\t", usecols=cols, dtype=str, low_memory=False)
    cm = cm[cm.pmid.isin(set(truth["pmid"]))]
    if abstract_only:
        cm = cm[cm.section.fillna("").str.lower().isin({"abstract", "title"})]
    cm = cm[cm.evidencetype.fillna("").str.lower().eq("predictive") & cm.drug_normalized.fillna("").str.strip().ne("")]
    out = {}
    for r in cm.itertuples():
        o = out.setdefault(str(r.pmid), {"genes": set(), "drugs": set(), "pairs": set(), "triplets": set(),
                                        "resist": {}, "no_direction": True})
        g = norm_gene(r.gene_normalized); ds = set(split_drugs(r.drug_normalized)); cg = cancer_group(r.cancer_normalized)
        o["genes"].add(g); o["drugs"] |= ds
        for d in ds:
            o["pairs"].add((g, d)); o["triplets"].add((g, d, cg))
    return out


def summarize(df: pd.DataFrame) -> pd.DataFrame:
    out = []
    for system, g in df.groupby("system", sort=False):
        names_only = g["pred_pairs"].isna().all()
        no_cancer = names_only or g["system"].iloc[0].startswith("PubTator")
        for m in ["retrieved", "gene_found", "drug_found", "pair_any", "pair_recall"] + ([] if no_cancer else ["triplet_any"]):
            v, lo, hi = bootstrap_ci(g[m].astype(float))
            out.append({"system": system, "metric": m, "value": v, "ci_low": lo, "ci_high": hi, "n_pmids": len(g)})
        dn, dc = g["direction_n"].sum(), g["direction_correct"].sum()
        per = g[g["direction_n"] > 0]
        if not per.empty:   # baselines without a direction label skip this metric only
            v, lo, hi = bootstrap_ci((per["direction_correct"] / per["direction_n"]).astype(float))
            out.append({"system": system, "metric": "direction_accuracy", "value": v, "ci_low": lo, "ci_high": hi,
                        "n_pmids": len(per), "note": f"{dc}/{dn} pairs"})
        if g["pred_pairs"].isna().all():
            continue
        pp, pc = g["pred_pairs"].sum(), g["pred_pairs_in_civic"].sum()
        out.append({"system": system, "metric": "civic_supported_fraction (precision lower bound)",
                    "value": pc / pp if pp else np.nan, "n_pmids": len(g), "note": f"{int(pc)}/{int(pp)} predicted pairs"})
    return pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--civic", required=True)
    ap.add_argument("--n", type=int, default=300, help="number of CIViC PMIDs to evaluate")
    ap.add_argument("--chunk", type=int, default=50, help="PMIDs per megaMine run")
    ap.add_argument("--out", default="benchmark_results/b1_civic")
    ap.add_argument("--pubtator", action="store_true", help="also score PubTator3 relations as a baseline")
    ap.add_argument("--civicmine", help="CIViCmine civicmine_sentences.tsv(.gz) — adds it as a baseline")
    ap.add_argument("--megamine-args", default="",
                    help='extra options passed to megaMine, e.g. "--use-pmc-fulltext" (quote them)')
    ap.add_argument("--exclude", nargs="*", default=[],
                    help="PMIDs to exclude (development papers), or xlsx/txt files listing them in a 'pmid' column/one per line")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

    print("📥 Loading CIViC predictive evidence…")
    truth_all = load_truth(a.civic)
    excl = set()
    for e in a.exclude:
        if e.endswith(".xlsx"):
            excl |= set(pd.read_excel(e, dtype=str)["pmid"].astype(str))
        elif e.endswith(".txt"):
            excl |= {l.strip() for l in open(e) if l.strip()}
        else:
            excl.add(str(e))
    if excl:
        before = len(truth_all)
        truth_all = truth_all[~truth_all["pmid"].isin(excl)].reset_index(drop=True)
        print(f"   excluded {before - len(truth_all)} development PMIDs")
    truth = sample_truth(truth_all, a.n)
    print(f"   {len(truth_all):,} PMIDs with curated gene+drug evidence; evaluating {len(truth)} "
          f"across {truth['cancer_group'].nunique()} cancer groups")
    truth.assign(**{k: truth[k].map(lambda s: "; ".join(sorted(map(str, s)))) for k in ["genes", "drugs"]}) \
         .drop(columns=["pairs", "triplets", "directions"]).to_excel(out / "sampled_pmids.xlsx", index=False)

    print("⛏️  Running megaMine on the sampled PMIDs…")
    frames = []
    pm = list(truth["pmid"])
    for i in range(0, len(pm), a.chunk):
        rep = run_megamine(pmid_query(pm[i:i + a.chunk]), "1950-2030", str(out / f"run_{i // a.chunk:03d}"),
                           max_records=a.chunk, full_pipeline=True, year_binned=False,
                           extra=shlex.split(a.megamine_args))
        frames.append(load_rows(rep))
    rows = pd.concat([f for f in frames if not f.empty], ignore_index=True) if any(not f.empty for f in frames) else pd.DataFrame()
    rows.to_excel(out / "megamine_rows.xlsx", index=False)

    print("📏 Scoring…")
    scored = [score(truth, predictions(rows, False), "megaMine (all rows)"),
              score(truth, predictions(rows, True), "megaMine (verified rows)")]
    print("   Baseline: abstract co-occurrence…")
    scored.append(score(truth, cooccurrence_pred(truth, fetch_abstracts(pm)), "Co-occurrence baseline"))
    if a.pubtator:
        print("   Baseline: PubTator3 relations…")
        scored.append(score(truth, pubtator_pred(truth), "PubTator3 relations"))
    if a.civicmine:
        print("   Baseline: CIViCmine (all sentences, and abstract/title sentences only)…")
        secs = pd.read_csv(a.civicmine, sep="\t", usecols=["section"], dtype=str).section.str.lower().value_counts()
        print("   CIViCmine sections:", secs.head(6).to_dict())
        scored.append(score(truth, civicmine_pred(truth, a.civicmine), "CIViCmine"))
        if secs.index.isin(["abstract", "title"]).any():
            scored.append(score(truth, civicmine_pred(truth, a.civicmine, abstract_only=True), "CIViCmine (abstract only)"))
    per_pmid = pd.concat(scored, ignore_index=True)
    metrics = summarize(per_pmid)

    with pd.ExcelWriter(out / "b1_civic_results.xlsx") as xw:
        metrics.to_excel(xw, sheet_name="metrics", index=False)
        per_pmid.to_excel(xw, sheet_name="per_pmid", index=False)
        by_cancer = per_pmid.groupby(["system", "cancer_group"])[["pair_any", "triplet_any"]].mean().reset_index()
        by_cancer.to_excel(xw, sheet_name="by_cancer_group", index=False)

    lines = [f"CIViC predictive evidence, {len(truth)} PMIDs sampled (seed {RNG_SEED}), "
             f"{truth['cancer_group'].nunique()} cancer groups. PMID-level bootstrap 95% CIs.", ""]
    for system, g in metrics.groupby("system", sort=False):
        lines.append(f"## {system}")
        for _, m in g.iterrows():
            val = fmt_ci(m["value"], m.get("ci_low", np.nan), m.get("ci_high", np.nan)) \
                if pd.notna(m.get("ci_low")) else (f"{100*m['value']:.1f}%" if pd.notna(m["value"]) else "n/a")
            lines.append(f"- **{m['metric']}**: {val}" + (f" — {m['note']}" if isinstance(m.get("note"), str) else ""))
        lines.append("")
    lines += ["Notes:",
              "- Co-occurrence only checks whether the curated names appear in the abstract; it is a recall "
              "ceiling, not a competing extractor (it would also 'find' every unrelated gene–drug pair).",
              "- CIViC-supported fraction is a lower bound on precision because CIViC is not exhaustive.",
              "- CIViCmine was built to assist CIViC curation and reads full texts; its scores on CIViC-cited papers "
              "may be favoured. It has no sensitivity/resistance label, so direction is not scored for it."]
    write_summary(str(out / "SUMMARY.md"), "B1 — CIViC external validation", lines)
    print(metrics.to_string(index=False))


if __name__ == "__main__":
    main()
