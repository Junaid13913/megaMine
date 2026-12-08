"""
B6 — Big run: mine the precision-oncology literature with megaMine (v2.3), sharded and resumable.

Steps
  1. Collect PMIDs for the corpus query, year by year. PubMed ESearch returns at most 9,999 IDs per
     search, so any date range above that is split in half until each piece fits. The final PMID list
     is saved (pmids.txt) so every rerun uses exactly the same shards.
  2. Optional cap (--max-papers): a fixed random sample, proportional to each year's size (seeded).
  3. Run megaMine on shards of --shard-size papers. A shard counts as done only if its report exists
     and has rows; empty or failed shards (e.g. internet outage) are deleted and retried on the next
     run. After 3 failures in a row the script waits 10 minutes before continuing.
  4. Merge all shard reports into one evidence base (csv.gz, plus parquet if available) and write
     corpus statistics for the paper (papers, rows, genes, drugs, cancers, throughput).

Usage
  python benchmarks/b6_big_run.py --count-only                 # how many papers? (about 1 minute)
  caffeinate -i python benchmarks/b6_big_run.py --out benchmark_results/b6_big_run [--max-papers 300000]
  python benchmarks/b6_big_run.py --out benchmark_results/b6_big_run --merge-only
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from datetime import date, timedelta
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RNG_SEED, load_rows, pmid_query, run_megamine

DEFAULT_QUERY = (
    '(neoplasms[mh] OR cancer[tiab] OR tumor[tiab] OR tumour[tiab] OR carcinoma[tiab] OR leukemia[tiab] '
    'OR lymphoma[tiab] OR melanoma[tiab]) '
    'AND (mutation[tiab] OR mutations[tiab] OR mutant[tiab] OR fusion[tiab] OR amplification[tiab] '
    'OR rearrangement[tiab] OR "gene alteration"[tiab] OR variant[tiab] OR variants[tiab]) '
    'AND (inhibitor[tiab] OR inhibitors[tiab] OR "targeted therapy"[tiab] OR resistance[tiab] '
    'OR sensitivity[tiab] OR "drug therapy"[sh] OR antineoplastic agents[mh]) '
    'AND hasabstract AND english[la]'
)
ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"


def esearch(term: str, d0, d1, retmax: int = 0, retstart: int = 0) -> dict:
    import requests
    params = {"db": "pubmed", "term": term, "retmode": "json", "retmax": retmax, "retstart": retstart,
              "email": os.environ.get("NCBI_EMAIL", "noreply@example.com")}
    if d0 is not None:
        params.update({"datetype": "pdat", "mindate": d0.strftime("%Y/%m/%d"), "maxdate": d1.strftime("%Y/%m/%d")})
    if os.environ.get("NCBI_API_KEY"):
        params["api_key"] = os.environ["NCBI_API_KEY"]
    for attempt in range(6):
        try:
            r = requests.post(ESEARCH, data=params, timeout=120)
            r.raise_for_status()
            return r.json()["esearchresult"]
        except Exception as e:
            wait = 5 * (attempt + 1)
            print(f"      ESearch retry {attempt + 1} in {wait}s ({e})")
            time.sleep(wait)
    raise SystemExit("ESearch keeps failing — check the internet connection and rerun (progress is kept).")


def pmids_in_range(term: str, d0: date, d1: date) -> list:
    n = int(esearch(term, d0, d1)["count"])
    time.sleep(0.12)
    if n == 0:
        return []
    if n <= 9999 or d0 == d1:
        ids = []
        for start in range(0, min(n, 9999), 9999):
            ids += esearch(term, d0, d1, retmax=9999, retstart=start)["idlist"]
            time.sleep(0.12)
        if n > 9999:
            print(f"      ⚠️ {d0}: {n} papers on one day; kept the first 9,999")
        return ids
    mid = d0 + (d1 - d0) // 2
    ids = pmids_in_range(term, d0, mid) + pmids_in_range(term, mid + timedelta(days=1), d1)
    f = lambda x: x.strftime("%Y/%m/%d")
    left = (f"({term}) AND ({f(d0)}:{f(d1)}[pdat]) NOT ({f(d0)}:{f(mid)}[pdat]) "
            f"NOT ({f(mid + timedelta(days=1))}:{f(d1)}[pdat])")
    n_left = int(esearch(left, None, None)["count"]); time.sleep(0.12)
    if n_left:
        ids += esearch(left, None, None, retmax=min(n_left, 9999))["idlist"]; time.sleep(0.12)
    return ids


def collect(term: str, y0: int, y1: int, out: Path) -> pd.DataFrame:
    f = out / "pmids.csv"
    if f.exists():
        d = pd.read_csv(f, dtype={"pmid": str})
        print(f"📂 reusing PMID list: {len(d):,} papers ({f})")
        return d
    rows = []
    for y in range(y0, y1 + 1):
        ids = list(dict.fromkeys(pmids_in_range(term, date(y, 1, 1), date(y, 12, 31))))
        expected = int(esearch(term, date(y, 1, 1), date(y, 12, 31))["count"])
        rows += [{"pmid": str(p), "year": y} for p in ids]
        flag = "" if len(ids) == expected else f"   (PubMed count {expected:,})"
        print(f"   {y}: {len(ids):,} papers{flag}")
    d = pd.DataFrame(rows).drop_duplicates("pmid").sort_values(["year", "pmid"]).reset_index(drop=True)
    d.to_csv(f, index=False)
    return d


def cap(d: pd.DataFrame, max_papers: int | None) -> pd.DataFrame:
    if not max_papers or len(d) <= max_papers:
        return d
    rng = np.random.default_rng(RNG_SEED)
    parts = []
    for y, g in d.groupby("year"):
        k = int(round(len(g) * max_papers / len(d)))
        parts.append(g.iloc[np.sort(rng.choice(len(g), min(k, len(g)), replace=False))])
    print(f"✂️  capped to a fixed random sample of {sum(len(p) for p in parts):,} papers (proportional by year)")
    return pd.concat(parts).reset_index(drop=True)


def shard_ok(report: Path) -> bool:
    if not report.exists():
        return False
    try:
        return len(load_rows(report)) > 0
    except Exception:
        return False


def merge(out: Path, d: pd.DataFrame, shard_size: int, t_total: float | None = None) -> None:
    shards = sorted((out / "shards").glob("shard_*_report.xlsx"))
    frames = []
    for i, p in enumerate(shards, 1):
        c = Path(str(p).replace("_report.xlsx", "_rows.csv.gz"))
        if not c.exists():
            load_rows(p).to_csv(c, index=False)
        r = pd.read_csv(c, low_memory=False)
        if len(r):
            r["b6_shard"] = p.name.split("_report")[0]
            frames.append(r)
        if i % 100 == 0:
            print(f"   merged {i}/{len(shards)} shards")
    if not frames:
        print("Nothing to merge yet."); return
    ev = pd.concat(frames, ignore_index=True)
    ev.to_csv(out / "b6_evidence_all.csv.gz", index=False)
    try:
        ev.to_parquet(out / "b6_evidence_all.parquet", index=False)
    except Exception:
        pass
    col = lambda *ns: next((n for n in ns if n in ev.columns), None)
    gcol, dcol, ccol = col("biomarker"), col("drug_primary"), col("canonical_cancer_type", "cancer_type")
    ver = ev[ev.get("llm_verified", pd.Series("", index=ev.index)).astype(str).str.lower().eq("yes")]
    n_target = len(d)
    n_done = len(shards) * shard_size
    stats = {
        "corpus_papers": int(n_target),
        "shards_done": len(shards), "shards_total": int(-(-n_target // shard_size)),
        "papers_with_evidence": int(ev["pmid"].nunique()),
        "evidence_rows": int(len(ev)), "verified_rows": int(len(ver)),
        "unique_genes": int(ev[gcol].nunique()) if gcol else None,
        "unique_drugs": int(ev[dcol].nunique()) if dcol else None,
        "unique_cancers": int(ev[ccol].nunique()) if ccol else None,
        "unique_gene_drug_pairs": int(ev[[gcol, dcol]].drop_duplicates().shape[0]) if gcol and dcol else None,
        "resistance_rows": int(ev.get("resistance_evidence", pd.Series(dtype=str)).astype(str).str.lower().eq("yes").sum()),
        "years": f"{int(d.year.min())}–{int(d.year.max())}",
    }
    if t_total:
        stats["wall_clock_hours_this_session"] = round(t_total / 3600, 2)
    json.dump(stats, open(out / "b6_corpus_stats.json", "w"), indent=2)
    lines = ["# B6 — Big run (megaMine v2.3)", ""] + [f"- **{k.replace('_', ' ')}**: {v:,}" if isinstance(v, int)
                                                    else f"- **{k.replace('_', ' ')}**: {v}" for k, v in stats.items()]
    (out / "SUMMARY.md").write_text("\n".join(lines) + "\n")
    print("📊 " + json.dumps(stats, indent=1))
    print(f"   💾 {out / 'b6_evidence_all.csv.gz'}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--query", default=DEFAULT_QUERY)
    ap.add_argument("--years", default="2005-2025")
    ap.add_argument("--max-papers", type=int, default=None, help="optional fixed random sample size")
    ap.add_argument("--shard-size", type=int, default=100)
    ap.add_argument("--keep-html", action="store_true", help="keep each shard's HTML report (about 5 MB each)")
    ap.add_argument("--megamine-args", default="",
                    help='extra megaMine flags, e.g. --megamine-args="--output-graph --link-trials"')
    ap.add_argument("--count-only", action="store_true")
    ap.add_argument("--merge-only", action="store_true")
    ap.add_argument("--out", default="benchmark_results/b6_big_run")
    a = ap.parse_args()
    out = Path(a.out); (out / "shards").mkdir(parents=True, exist_ok=True)
    y0, y1 = map(int, a.years.split("-"))

    if a.count_only:
        tot = 0
        for y in range(y0, y1 + 1):
            n = int(esearch(a.query, date(y, 1, 1), date(y, 12, 31))["count"]); tot += n
            print(f"   {y}: {n:,}"); time.sleep(0.12)
        print(f"📚 total {tot:,} papers  →  at ~6,500 papers/hour ≈ {tot / 6500:.0f} hours")
        return

    (out / "query.txt").write_text(a.query + "\n")
    d = cap(collect(a.query, y0, y1, out), a.max_papers)
    shards = [d.pmid.iloc[i:i + a.shard_size].tolist() for i in range(0, len(d), a.shard_size)]
    if a.merge_only:
        merge(out, d, a.shard_size); return

    print(f"🚀 {len(d):,} papers in {len(shards):,} shards of {a.shard_size}")
    t0, done_now, fails = time.time(), 0, 0
    for i, ids in enumerate(shards, 1):
        prefix = out / "shards" / f"shard_{i:05d}"
        report = Path(f"{prefix}_report.xlsx")
        if shard_ok(report):
            continue
        if report.exists():
            report.unlink()                    # empty/failed earlier: retry
        t1 = time.time()
        import shlex
        extra = shlex.split(a.megamine_args)
        rep = run_megamine(pmid_query(ids), "1900-2030", str(prefix), max_records=len(ids),
                           full_pipeline=True, year_binned=False, reuse=False, extra=extra)
        if (rep is None or not shard_ok(Path(rep))) and "--link-trials" in extra:
            # safety net: a ClinicalTrials.gov problem must never stop the run — retry without trials
            print(f"   ↻ shard {i}: retrying without --link-trials")
            if Path(f"{prefix}_report.xlsx").exists():
                Path(f"{prefix}_report.xlsx").unlink()
            rep = run_megamine(pmid_query(ids), "1900-2030", str(prefix), max_records=len(ids),
                               full_pipeline=True, year_binned=False, reuse=False,
                               extra=[x for x in extra if x != "--link-trials"])
            if rep is not None and shard_ok(Path(rep)):
                with open(out / "shards_without_trials.txt", "a") as fh:
                    fh.write(f"shard_{i:05d}\n")
        if not a.keep_html:
            for h in out.glob(f"shards/shard_{i:05d}*HTML*"):
                h.unlink(missing_ok=True)
        if rep is None or not shard_ok(Path(rep)):
            fails += 1
            if Path(f"{prefix}_report.xlsx").exists():
                Path(f"{prefix}_report.xlsx").unlink()
            print(f"   ⚠️ shard {i} failed or empty ({fails} in a row) — will be retried on the next run")
            if fails >= 3:
                print("   ⏸  3 failures in a row (internet?) — waiting 10 minutes"); time.sleep(600); fails = 0
            continue
        fails = 0; done_now += 1
        load_rows(report).to_csv(f"{prefix}_rows.csv.gz", index=False)   # fast merge later
        el = time.time() - t0
        left = sum(1 for j in range(i + 1, len(shards) + 1)
                   if not Path(f"{out}/shards/shard_{j:05d}_report.xlsx").exists())
        eta = el / done_now * left / 3600
        print(f"   [{i}/{len(shards)}] {time.time() - t1:.0f}s | this session {done_now} shards in {el / 3600:.1f} h | "
              f"≈ {eta:.1f} h left")
        if done_now % 250 == 0:
            merge(out, d, a.shard_size, time.time() - t0)   # checkpoint merge
    merge(out, d, a.shard_size, time.time() - t0)
    missing = [i for i in range(1, len(shards) + 1) if not shard_ok(Path(f"{out}/shards/shard_{i:05d}_report.xlsx"))]
    print(f"🏁 finished this pass. Shards still missing: {len(missing)}"
          + (" — rerun the same command to retry them." if missing else " — all done."))


if __name__ == "__main__":
    main()
