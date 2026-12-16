"""
Shared helpers for the megaMine benchmark suite.

Design rule: benchmarks call megaMine through its command-line entry points
(`megaMine`, `megaMine-extract`) and read the Excel it writes. They never
import megaMine internals, so they keep working when internal code changes.
"""
from __future__ import annotations

import os
import re
import json
import time
import shutil
import subprocess
from pathlib import Path
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

RNG_SEED = 20261201


def run_file(run, name: str) -> Path:
    """File in a corpus-run folder; falls back to the earlier name (b6_*) used before renumbering."""
    p = Path(run) / name
    old = Path(run) / name.replace("b4_", "b6_", 1)
    return p if p.exists() or not old.exists() else old
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


# ─────────────────────────────────────────────────────────────
# Running megaMine
# ─────────────────────────────────────────────────────────────
def _cli(name: str) -> str:
    path = shutil.which(name)
    if not path:
        raise SystemExit(f"'{name}' not found on PATH. Run `pip install -e .` in the megaMine repo first.")
    return path


def run_megamine(query: str, years: str, out_prefix: str, max_records: int,
                 full_pipeline: bool = True, year_binned: bool = True,
                 extra: Sequence[str] = (), email: Optional[str] = None,
                 log_path: Optional[str] = None, reuse: bool = True) -> Optional[Path]:
    """Run megaMine and return the path of the workbook holding the Rows sheet.

    full_pipeline=True  -> `megaMine` (normalization, resistance refinement, verifier)
    full_pipeline=False -> `megaMine-extract` (raw extraction only)
    reuse=True skips the run when the output already exists (makes reruns cheap).
    """
    out_prefix = str(out_prefix)
    report = Path(f"{out_prefix}_report.xlsx") if full_pipeline else Path(f"{out_prefix}.xlsx")
    if reuse and report.exists():
        print(f"   ↺ reusing {report}")
        return report

    cmd = [_cli("megaMine" if full_pipeline else "megaMine-extract"),
           "--q", query, "--years", years, "--max-records", str(max_records),
           "--out", out_prefix, "--email", email or os.environ.get("NCBI_EMAIL", "noreply@example.com")]
    key = os.environ.get("NCBI_API_KEY")
    if key:
        cmd += ["--ncbi-api-key", key]
    hgnc = os.environ.get("MEGAMINE_HGNC_CACHE")
    if hgnc:
        cmd += ["--hgnc-cache", hgnc]
    if year_binned:
        cmd += ["--year-binned"]
    if full_pipeline:
        cmd += ["--llm-verify", "--llm-model", "offline"]
    cmd += list(extra)

    Path(out_prefix).parent.mkdir(parents=True, exist_ok=True)
    log_path = log_path or f"{out_prefix}.log"
    t0 = time.time()
    with open(log_path, "w") as log:
        proc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
    dt = time.time() - t0
    if proc.returncode != 0 or not report.exists():
        print(f"   ⚠️  megaMine run failed or produced no output (see {log_path})")
        return None
    print(f"   ✅ {report.name} in {dt/60:.1f} min")
    return report


def load_rows(path: Optional[Path]) -> pd.DataFrame:
    if path is None or not Path(path).exists():
        return pd.DataFrame()
    if str(path).endswith((".csv", ".csv.gz")):          # e.g. the B4 big-run evidence base
        return pd.read_csv(path, low_memory=False)
    try:
        return pd.read_excel(path, sheet_name="Rows")
    except ValueError:
        return pd.read_excel(path)


def pmid_query(pmids: Iterable) -> str:
    return " OR ".join(f"{int(p)}[pmid]" for p in pmids)


# ─────────────────────────────────────────────────────────────
# Name normalization (deliberately simple and documented)
# ─────────────────────────────────────────────────────────────
GENE_ALIASES = {
    # common clinical aliases -> HGNC symbol
    "HER2": "ERBB2", "NEU": "ERBB2", "HER3": "ERBB3", "HER4": "ERBB4", "HER1": "EGFR", "ERBB1": "EGFR",
    "PI3K": "PIK3CA", "P110A": "PIK3CA", "BCR-ABL": "ABL1", "BCR-ABL1": "ABL1", "BCR::ABL1": "ABL1",
    "ER": "ESR1", "ERALPHA": "ESR1", "PR": "PGR", "AR": "AR", "PD-L1": "CD274", "PDL1": "CD274",
    "PD-1": "PDCD1", "PD1": "PDCD1", "CTLA4": "CTLA4", "CTLA-4": "CTLA4", "C-MET": "MET", "CMET": "MET",
    "C-KIT": "KIT", "CKIT": "KIT", "FLT-3": "FLT3", "P53": "TP53", "MSH": "MSH2",
}


def norm_gene(s) -> str:
    s = str(s or "").strip().upper()
    s = re.sub(r"\s+", "", s)
    return GENE_ALIASES.get(s, s)


def norm_drug(s) -> str:
    s = str(s or "").strip().lower()
    s = re.sub(r"\(.*?\)", "", s)
    s = re.sub(r"\s+(hydrochloride|mesylate|tosylate|maleate|dimaleate|citrate|sodium)\b", "", s)
    return re.sub(r"\s+", " ", s).strip()


def split_drugs(s) -> List[str]:
    parts = re.split(r"\s*(?:,|\+|/|;|\band\b|\bplus\b)\s*", str(s or ""), flags=re.I)
    return [norm_drug(p) for p in parts if norm_drug(p) and norm_drug(p) not in {"nan", "none"}]


def norm_cancer(s) -> str:
    s = str(s or "").strip().lower()
    s = s.replace("tumour", "tumor")
    s = re.sub(r"[^a-z0-9 ]+", " ", s)
    return re.sub(r"\s+", " ", s).strip()


CANCER_GROUPS = [
    # (group, keywords) — first match wins; used only to compare cancers coarsely
    ("lung", ["lung", "nsclc", "sclc", "pulmonary"]),
    ("breast", ["breast"]),
    ("colorectal", ["colorectal", "colon", "rectal", "crc"]),
    ("melanoma", ["melanoma"]),
    ("leukemia", ["leukemia", "leukaemia", " aml ", " cml ", " cll "]),
    ("lymphoma", ["lymphoma"]),
    ("myeloma", ["myeloma"]),
    ("prostate", ["prostate"]),
    ("ovarian", ["ovarian", "ovary"]),
    ("gastric", ["gastric", "stomach", "gastroesophageal"]),
    ("pancreatic", ["pancrea"]),
    ("thyroid", ["thyroid"]),
    ("glioma", ["glioma", "glioblastoma", "astrocytoma"]),
    ("gist", ["gastrointestinal stromal", "gist"]),
    ("renal", ["renal", "kidney"]),
    ("urothelial", ["urothelial", "bladder"]),
    ("liver", ["hepatocellular", "liver"]),
    ("head_neck", ["head and neck", "oral", "nasopharyn", "laryn"]),
]


def cancer_group(s) -> str:
    t = " " + norm_cancer(s) + " "
    for grp, kws in CANCER_GROUPS:
        if any(k in t for k in kws):
            return grp
    return "other" if t.strip() else ""


# ─────────────────────────────────────────────────────────────
# Statistics
# ─────────────────────────────────────────────────────────────
def bootstrap_ci(values: Sequence[float], stat: Callable = np.mean, n_boot: int = 2000,
                 alpha: float = 0.05, seed: int = RNG_SEED) -> Tuple[float, float, float]:
    """Percentile bootstrap CI over independent units (e.g. one value per PMID)."""
    v = np.asarray(list(values), dtype=float)
    if v.size == 0:
        return (float("nan"),) * 3
    rng = np.random.default_rng(seed)
    boots = np.array([stat(v[rng.integers(0, v.size, v.size)]) for _ in range(n_boot)])
    return float(stat(v)), float(np.quantile(boots, alpha / 2)), float(np.quantile(boots, 1 - alpha / 2))


def prf_from_counts(tp: int, fp: int, fn: int) -> Dict[str, float]:
    p = tp / (tp + fp) if tp + fp else float("nan")
    r = tp / (tp + fn) if tp + fn else float("nan")
    f = 2 * p * r / (p + r) if (tp + fp) and (tp + fn) and (p + r) else float("nan")
    return {"precision": p, "recall": r, "f1": f}


def bootstrap_prf(gold: Sequence[bool], pred: Sequence[bool], n_boot: int = 2000,
                  seed: int = RNG_SEED) -> pd.DataFrame:
    """Precision/recall/F1 with percentile bootstrap CIs (resampling items)."""
    g = np.asarray(gold, dtype=bool); p = np.asarray(pred, dtype=bool)
    rng = np.random.default_rng(seed)

    def stats(gi, pi):
        tp = int((gi & pi).sum()); fp = int((~gi & pi).sum()); fn = int((gi & ~pi).sum())
        return prf_from_counts(tp, fp, fn)

    point = stats(g, p)
    boots = {k: [] for k in point}
    for _ in range(n_boot):
        idx = rng.integers(0, g.size, g.size)
        s = stats(g[idx], p[idx])
        for k in s:
            boots[k].append(s[k])
    rows = []
    for k, v in point.items():
        b = np.array([x for x in boots[k] if not np.isnan(x)])
        lo, hi = (np.quantile(b, 0.025), np.quantile(b, 0.975)) if b.size else (np.nan, np.nan)
        rows.append({"metric": k, "value": v, "ci_low": lo, "ci_high": hi})
    tp = int((g & p).sum()); fp = int((~g & p).sum()); fn = int((g & ~p).sum()); tn = int((~g & ~p).sum())
    rows.append({"metric": "n_items", "value": int(g.size)})
    rows.append({"metric": "TP/FP/FN/TN", "value": f"{tp}/{fp}/{fn}/{tn}"})
    return pd.DataFrame(rows)


def weighted_prf(gold, pred, w, n_boot=2000, seed=RNG_SEED) -> dict:
    """Weighted precision/recall/F1 with bootstrap 95% CIs (used by B7)."""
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


def cohen_kappa(a: Sequence, b: Sequence) -> float:
    a = pd.Series(list(a), dtype=object).fillna("").astype(str).str.strip().str.lower()
    b = pd.Series(list(b), dtype=object).fillna("").astype(str).str.strip().str.lower()
    keep = (a != "") & (b != "") & (a != "nan") & (b != "nan")
    a, b = a[keep], b[keep]
    if len(a) == 0:
        return float("nan")
    cats = sorted(set(a) | set(b))
    po = float((a.values == b.values).mean())
    pe = sum((a == c).mean() * (b == c).mean() for c in cats)
    return (po - pe) / (1 - pe) if pe < 1 else 1.0


def fmt_ci(v, lo, hi, pct=True) -> str:
    if v != v:  # NaN
        return "n/a"
    if pct:
        return f"{100*v:.1f}% (95% CI {100*lo:.1f}–{100*hi:.1f})"
    return f"{v:.3f} (95% CI {lo:.3f}–{hi:.3f})"


# ─────────────────────────────────────────────────────────────
# PubMed abstracts (for sentence sampling)
# ─────────────────────────────────────────────────────────────
def fetch_abstracts(pmids: Sequence, email: Optional[str] = None, chunk: int = 150) -> Dict[str, str]:
    import requests
    from xml.etree import ElementTree as ET
    out: Dict[str, str] = {}
    key = os.environ.get("NCBI_API_KEY")
    for i in range(0, len(pmids), chunk):
        ids = ",".join(str(int(p)) for p in pmids[i:i + chunk])
        prm = {"db": "pubmed", "id": ids, "retmode": "xml", "tool": "megamine-benchmark",
               "email": email or os.environ.get("NCBI_EMAIL", "noreply@example.com")}
        if key:
            prm["api_key"] = key
        r = None
        for attempt in range(5):
            try:  # network hiccups ("Response ended prematurely") are retried, not fatal
                r = requests.get(f"{EUTILS}/efetch.fcgi", params=prm, timeout=60)
                if r.status_code == 200:
                    break
            except requests.exceptions.RequestException as e:
                print(f"   ↻ EFetch retry {attempt + 1}/5 ({type(e).__name__})")
                r = None
            time.sleep(2 * (attempt + 1))
        if r is None or r.status_code != 200:
            print(f"   ⚠️  EFetch failed for chunk starting {i}; those abstracts are skipped")
            continue
        root = ET.fromstring(r.content)
        for art in root.findall(".//PubmedArticle"):
            pmid = art.findtext(".//MedlineCitation/PMID")
            title = art.findtext(".//ArticleTitle") or ""
            parts = ["".join(t.itertext()) for t in art.findall(".//Abstract/AbstractText")]
            out[str(pmid)] = (title + " " + " ".join(parts)).strip()
        time.sleep(0.12 if key else 0.4)
    return out


_SENT_SPLIT = re.compile(r"(?<=[.!?])\s+(?=[A-Z(\[])")


def split_sentences(text: str) -> List[str]:
    return [s.strip() for s in _SENT_SPLIT.split(text or "") if len(s.strip()) > 20]


def mentions(term: str, text: str) -> bool:
    if not term:
        return False
    return re.search(rf"(?<![A-Za-z0-9]){re.escape(term)}(?![A-Za-z0-9])", text or "", re.I) is not None


def write_summary(path: str, title: str, lines: List[str]) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text("# " + title + "\n\n" + "\n".join(lines) + "\n")
    print(f"   📝 {path}")
