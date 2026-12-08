"""
megaMine easy commands.

    megaMine setup                      save your email and NCBI key once
    megaMine doctor                     check that everything works
    megaMine demo                       run a short example patient
    megaMine demo --search              run a short example literature search
    megaMine patient my.maf --cancer NSCLC
    megaMine search "EGFR AND osimertinib" --years 2015-2025

The original commands still work exactly as before:
    megaMine --q ... --years ... --out ...      (full literature pipeline)
    megaMine-extract ...                         (extractor only)
    megaMine-maf --maf ... --cancer ... --out ... (patient pipeline)

Settings are stored outside the code, in ~/.config/megamine/config.json (readable only by you).
Environment variables NCBI_EMAIL, NCBI_API_KEY, ONCOKB_TOKEN and MEGAMINE_HGNC_CACHE override it.
"""
from __future__ import annotations

import argparse
import getpass
import json
import os
import platform
import re
import socket
import stat
import sys
import time
from importlib import resources
from pathlib import Path

COMMANDS = {"setup", "doctor", "demo", "patient", "search", "help", "version"}

CONFIG_DIR = Path(os.environ.get("MEGAMINE_CONFIG_DIR", Path.home() / ".config" / "megamine"))
CONFIG_FILE = CONFIG_DIR / "config.json"
CACHE_DIR = Path(os.environ.get("MEGAMINE_CACHE_DIR", Path.home() / ".cache" / "megamine"))

CANCERS = ["NSCLC", "breast cancer", "colorectal cancer", "acute myeloid leukemia", "cholangiocarcinoma",
           "gastrointestinal stromal tumor", "thyroid cancer", "urothelial carcinoma", "lymphoma", "glioma"]


# ───────────────────────────── small helpers ─────────────────────────────
def say(msg: str = "") -> None:
    print(msg, flush=True)


def fail(msg: str, hint: str = "") -> "None":
    """Stop with a plain-language message (no traceback)."""
    say(f"\n❌ {msg}")
    if hint:
        say(f"   👉 {hint}")
    sys.exit(1)


def load_config() -> dict:
    cfg = {}
    if CONFIG_FILE.exists():
        try:
            cfg = json.loads(CONFIG_FILE.read_text())
        except Exception:
            say(f"⚠️  Could not read {CONFIG_FILE}; run `megaMine setup` again.")
    env = {"email": "NCBI_EMAIL", "ncbi_api_key": "NCBI_API_KEY", "oncokb_token": "ONCOKB_TOKEN",
           "hgnc_cache": "MEGAMINE_HGNC_CACHE"}
    for k, e in env.items():
        if os.environ.get(e):
            cfg[k] = os.environ[e]
    cfg.setdefault("hgnc_cache", str(CACHE_DIR / "hgnc_cache.json"))
    return cfg


def save_config(cfg: dict) -> None:
    CONFIG_DIR.mkdir(parents=True, exist_ok=True)
    CONFIG_FILE.write_text(json.dumps(cfg, indent=2))
    try:
        CONFIG_FILE.chmod(stat.S_IRUSR | stat.S_IWUSR)        # 600: only you can read your key
    except Exception:
        pass


def fill_from_config(argv: list, mapping: dict) -> list:
    """Add --flag value from the saved settings for every flag the user did not give.
    mapping: {"--email": "email", ...}. Flags already on the command line always win."""
    cfg = load_config()
    out = list(argv)
    given = {a.split("=", 1)[0] for a in argv if a.startswith("--")}
    for flag, key in mapping.items():
        if flag not in given and cfg.get(key):
            if key == "hgnc_cache":
                Path(cfg[key]).parent.mkdir(parents=True, exist_ok=True)
            out += [flag, str(cfg[key])]
    return out


def _mask(s: str) -> str:
    return (s[:4] + "…" + s[-3:]) if s and len(s) > 8 else ("set" if s else "not set")


def _internet(host="eutils.ncbi.nlm.nih.gov", port=443, timeout=5) -> bool:
    try:
        socket.create_connection((host, port), timeout=timeout).close()
        return True
    except OSError:
        return False


def _check_ncbi_key(email: str, key: str) -> str:
    """'ok', 'bad', or 'offline'."""
    import urllib.request
    import urllib.parse
    q = urllib.parse.urlencode({"db": "pubmed", "term": "EGFR", "retmax": 1, "retmode": "json",
                                "email": email or "", "api_key": key or "", "tool": "megaMine"})
    try:
        with urllib.request.urlopen(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?{q}", timeout=15) as r:
            js = json.loads(r.read().decode())
        return "bad" if "error" in js else "ok"
    except urllib.error.HTTPError as e:
        return "bad" if e.code in (400, 401, 403) else "offline"
    except Exception:
        return "offline"


def _friendly_run(fn, *args, **kw):
    """Run a pipeline function and turn common failures into plain messages."""
    try:
        return fn(*args, **kw)
    except KeyboardInterrupt:
        fail("Stopped by you (Ctrl+C).", "Run the same command again to start over.")
    except FileNotFoundError as e:
        fail(f"File not found: {e.filename or e}", "Check the path; drag the file into Terminal to paste its full path.")
    except PermissionError as e:
        fail(f"No permission to write: {e.filename or e}", "Choose another output folder with --out.")
    except Exception as e:                                   # network and HTTP problems
        txt = f"{type(e).__name__}: {e}"
        if re.search(r"429|Too Many Requests", txt):
            fail("NCBI is limiting requests (too many per second).",
                 "Add a free NCBI API key with `megaMine setup` (10 requests/s instead of 3), or wait a minute.")
        if re.search(r"ConnectionError|Max retries|NameResolution|timed out|URLError|getaddrinfo|Network is unreachable", txt):
            fail("Cannot reach PubMed/NCBI (no internet connection?).",
                 "Check your internet or VPN, then run the command again. `megaMine doctor` tests the connection.")
        raise


# ───────────────────────────── commands ─────────────────────────────
def cmd_setup(a) -> None:
    cfg = load_config()
    say("🧬 megaMine setup — answers are saved in " + str(CONFIG_FILE) + " (only you can read it).\n")
    say("1) Email — NCBI asks every PubMed user for a contact email.")
    email = input(f"   Email [{cfg.get('email', '')}]: ").strip() or cfg.get("email", "")
    while not re.fullmatch(r"[^@\s]+@[^@\s]+\.[^@\s]+", email or ""):
        email = input("   Please enter a valid email: ").strip()
    say("\n2) NCBI API key — optional but recommended (faster, fewer errors).")
    say("   Get one free: https://account.ncbi.nlm.nih.gov/settings/  →  'API Key Management'.")
    key = getpass.getpass(f"   NCBI API key (hidden; Enter to {'keep current' if cfg.get('ncbi_api_key') else 'skip'}): ").strip() \
        or cfg.get("ncbi_api_key", "")
    say("\n3) OncoKB token — optional (adds curated OncoKB levels to patient reports).")
    say("   Free for academic use: https://www.oncokb.org/account/register")
    tok = getpass.getpass(f"   OncoKB token (hidden; Enter to {'keep current' if cfg.get('oncokb_token') else 'skip'}): ").strip() \
        or cfg.get("oncokb_token", "")
    cfg.update({"email": email, "ncbi_api_key": key, "oncokb_token": tok,
                "hgnc_cache": cfg.get("hgnc_cache", str(CACHE_DIR / "hgnc_cache.json"))})
    save_config(cfg)
    say("\n✅ Saved.")
    if key:
        st = _check_ncbi_key(email, key)
        say({"ok": "✅ NCBI key works.", "bad": "❌ NCBI rejected this key — check it and run `megaMine setup` again.",
             "offline": "⚠️  Could not test the key (no internet?). It is saved; `megaMine doctor` can test it later."}[st])
    say("\nNext: `megaMine demo` runs a short example patient.")


def cmd_doctor(a) -> None:
    import megaMine
    cfg = load_config()
    ok = True
    say(f"🩺 megaMine {megaMine.__version__} · Python {platform.python_version()} · {platform.system()}")
    if sys.version_info < (3, 10):
        ok = False; say("❌ Python 3.10 or newer is needed.")
    missing = []
    for mod in ("pandas", "numpy", "requests", "openpyxl", "lxml", "bs4", "networkx", "tqdm"):
        try:
            __import__(mod)
        except Exception:
            missing.append(mod)
    if missing:
        ok = False; say(f"❌ Missing packages: {', '.join(missing)}  →  pip install -e .")
    else:
        say("✅ Python packages installed")
    say(f"{'✅' if cfg.get('email') else '❌'} Email: {cfg.get('email') or 'not set → run megaMine setup'}")
    say(f"{'✅' if cfg.get('ncbi_api_key') else '⚠️ '} NCBI API key: {_mask(cfg.get('ncbi_api_key', ''))}"
        + ("" if cfg.get("ncbi_api_key") else "  (optional, but runs are slower without it)"))
    say(f"ℹ️  OncoKB token: {_mask(cfg.get('oncokb_token', ''))}  (optional)")
    if not cfg.get("email"):
        ok = False
    if _internet():
        st = _check_ncbi_key(cfg.get("email", ""), cfg.get("ncbi_api_key", ""))
        say({"ok": "✅ PubMed reachable" + (" and key accepted" if cfg.get("ncbi_api_key") else ""),
             "bad": "❌ PubMed rejected the API key → run megaMine setup",
             "offline": "⚠️  PubMed did not answer (try again later)"}[st])
        ok &= st == "ok"
    else:
        ok = False; say("❌ No connection to PubMed (internet or VPN?)")
    hc = Path(cfg["hgnc_cache"])
    say(f"{'✅' if hc.exists() else 'ℹ️ '} Gene list cache: {hc if hc.exists() else 'will be downloaded on the first run (~5 MB)'}")
    say("\n" + ("🎉 All good — try `megaMine demo`." if ok else "Fix the ❌ items above, then run `megaMine doctor` again."))
    if not ok:
        sys.exit(1)


def _demo_maf() -> Path:
    try:
        return Path(resources.files("megaMine") / "data" / "demo_patient.maf")
    except Exception:
        return Path(__file__).parent / "data" / "demo_patient.maf"


def _run_patient(maf: Path, cancer: str, out: Path, max_records: int, years: str | None, vaf_min: float,
                 open_report: bool, year_binned: bool = True) -> None:
    cfg = load_config()
    if not cfg.get("email"):
        fail("Your email is not set yet.", "Run `megaMine setup` once (takes 1 minute).")
    if not maf.exists():
        fail(f"MAF file not found: {maf}", "Drag the file into Terminal to paste its full path.")
    import pandas as pd
    try:
        head = pd.read_csv(maf, sep="\t", comment="#", nrows=5, low_memory=False)
    except Exception as e:
        fail(f"Could not read {maf.name} as a tab-separated MAF file ({e}).")
    need = {"Hugo_Symbol", "Variant_Classification", "HGVSp_Short"}
    if not need <= set(head.columns):
        fail(f"{maf.name} is missing column(s): {', '.join(sorted(need - set(head.columns)))}",
             "A MAF needs Hugo_Symbol, Variant_Classification and HGVSp_Short (t_alt_count/t_depth for VAF).")
    if cancer.lower() not in {c.lower() for c in CANCERS}:
        say(f"ℹ️  '{cancer}' is not in megaMine's cancer alias list ({', '.join(CANCERS)}); "
            "same-cancer matching will use the exact name only.")
    if cfg.get("oncokb_token"):
        os.environ.setdefault("ONCOKB_TOKEN", cfg["oncokb_token"])
    Path(cfg["hgnc_cache"]).parent.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    from megaMine.core.maf_pipeline import run_maf_pipeline
    t0 = time.time()
    _friendly_run(run_maf_pipeline, maf_path=str(maf), cancer=cancer, out_dir=str(out), email=cfg["email"],
                  api_key=cfg.get("ncbi_api_key", ""), hgnc_cache=cfg["hgnc_cache"], vaf_min=vaf_min,
                  max_records=max_records, years=years, open_report=open_report, year_binned=year_binned)
    reports = [p for p in out.glob("*_megaMine_report.html") if p.stat().st_mtime >= t0 - 1]
    if not reports:
        hint = ("megaMine could not reach PubMed/HGNC (no internet connection?). Check your internet or VPN "
                "and run `megaMine doctor`." if not _internet() else
                "No literature evidence was found for this patient's cancer-relevant variants with these settings. "
                "Try a wider --years range or a larger --max-records.")
        fail("No report was made.", hint)
    say(f"\n⏱  Done in {(time.time() - t0) / 60:.1f} min. Results are in: {out.resolve()}")
    say(f"   📄 Report: {sorted(reports, key=lambda p: p.stat().st_mtime)[-1].resolve()}")


def cmd_demo_search(a) -> None:
    """Short literature search: a small, well-known topic so it finishes in a few minutes."""
    cfg = load_config()
    if not cfg.get("email"):
        fail("Your email is not set yet.", "Run `megaMine setup` once (takes 1 minute).")
    q, years = "EGFR AND osimertinib AND lung cancer", f"2018-{time.localtime().tm_year}"
    out = Path(a.out) / "egfr_osimertinib"
    out.parent.mkdir(parents=True, exist_ok=True)
    say(f"🔎 megaMine search demo: \"{q}\", {years}, {a.max_records} papers spread over the years,")
    say("   with the knowledge graph and ClinicalTrials.gov linkage. Takes a few minutes.\n")
    argv = ["megaMine", "--q", q, "--years", years, "--out", str(out), "--max-records", str(a.max_records),
            "--year-binned", "--output-graph", "--link-trials"]
    argv = fill_from_config(argv, {"--email": "email", "--ncbi-api-key": "ncbi_api_key", "--hgnc-cache": "hgnc_cache"})
    from megaMine.core import main_pipeline
    sys.argv = argv
    t0 = time.time()
    _friendly_run(main_pipeline.legacy_main)
    made = sorted(p.name for p in out.parent.glob(out.name + "*") if p.stat().st_mtime >= t0 - 1)
    if not made:
        fail("No results were written.", "Check your internet connection and run `megaMine doctor`.")
    say(f"\n⏱  Done in {(time.time() - t0) / 60:.1f} min. Files in {out.parent.resolve()}:")
    for n in made:
        say(f"   {n}")


def cmd_demo(a) -> None:
    if a.max_records is None:
        a.max_records = 100 if getattr(a, "search", False) else 120
    if getattr(a, "search", False):
        return cmd_demo_search(a)
    say("🧪 megaMine demo — an invented lung-cancer example (KRAS G12C, STK11, TP53; no real patient data).")
    say(f"   Uses a smaller search ({a.max_records} papers per variant, 2015 to now) so it finishes in a few minutes.\n")
    _run_patient(_demo_maf(), "NSCLC", Path(a.out), max_records=a.max_records,
                 years=f"2015-{time.localtime().tm_year}", vaf_min=0.0, open_report=not a.no_open)


def cmd_patient(a) -> None:
    maf = Path(a.maf).expanduser()
    out = Path(a.out) if a.out else Path("megamine_results") / maf.stem
    _run_patient(maf, a.cancer, out, a.max_records, a.years, a.vaf_min, not a.no_open, not a.newest_only)


def cmd_search(a) -> None:
    cfg = load_config()
    if not cfg.get("email"):
        fail("Your email is not set yet.", "Run `megaMine setup` once (takes 1 minute).")
    out = a.out or ("megamine_results/" + re.sub(r"[^A-Za-z0-9]+", "_", a.query).strip("_")[:50])
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    argv = ["megaMine", "--q", a.query, "--years", a.years, "--out", out, "--max-records", str(a.max_records)]
    if a.all_modules:
        argv += ["--output-graph", "--link-trials"]
    argv = fill_from_config(argv, {"--email": "email", "--ncbi-api-key": "ncbi_api_key", "--hgnc-cache": "hgnc_cache"})
    from megaMine.core import main_pipeline
    sys.argv = argv
    _friendly_run(main_pipeline.legacy_main)


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="megaMine", description="megaMine — literature evidence for precision oncology.",
                                 epilog="Original style still works: megaMine --q QUERY --years 2015-2025 --out PREFIX")
    sub = ap.add_subparsers(dest="cmd")
    sub.add_parser("setup", help="save your email and NCBI key (once)")
    sub.add_parser("doctor", help="check that everything works")
    sub.add_parser("version", help="show the version")
    d = sub.add_parser("demo", help="run a short example: a patient (default) or a literature search (--search)")
    d.add_argument("--search", action="store_true", help="literature-search demo instead of the patient demo")
    d.add_argument("--out", default="megamine_demo")
    d.add_argument("--max-records", type=int, default=None, help=argparse.SUPPRESS)
    d.add_argument("--no-open", action="store_true", help="do not open the report")
    p = sub.add_parser("patient", help="evidence report for one patient's MAF file")
    p.add_argument("maf", help="the patient's MAF file (tab-separated)")
    p.add_argument("--cancer", required=True, help=f"cancer type, e.g. NSCLC (known: {', '.join(CANCERS)})")
    p.add_argument("--out", help="output folder (default: megamine_results/<file name>)")
    p.add_argument("--max-records", type=int, default=300, help="papers per variant (default 300, spread over the years)")
    p.add_argument("--newest-only", action="store_true", help="use only the newest papers (faster, less balanced)")
    p.add_argument("--years", default=None, help="e.g. 2015-2025 (default: 2005 to this year)")
    p.add_argument("--vaf-min", type=float, default=0.0, help="ignore variants below this allele fraction")
    p.add_argument("--no-open", action="store_true", help="do not open the report")
    s = sub.add_parser("search", help="mine PubMed for a query (full pipeline: Excel + HTML)")
    s.add_argument("query", help='PubMed query in quotes, e.g. "EGFR AND osimertinib"')
    s.add_argument("--years", default=f"2015-{time.localtime().tm_year}")
    s.add_argument("--max-records", type=int, default=500)
    s.add_argument("--out", help="output prefix (default: megamine_results/<query>)")
    s.add_argument("--all-modules", action="store_true", help="also knowledge graph and ClinicalTrials.gov linkage")
    return ap


def main(argv: list | None = None) -> None:
    argv = list(sys.argv[1:] if argv is None else argv)
    ap = build_parser()
    if not argv or argv[0] in ("help", "-h", "--help"):
        ap.print_help(); return
    a = ap.parse_args(argv)
    if a.cmd == "version":
        import megaMine
        say(f"megaMine {megaMine.__version__}"); return
    {"setup": cmd_setup, "doctor": cmd_doctor, "demo": cmd_demo, "patient": cmd_patient,
     "search": cmd_search}[a.cmd](a)


if __name__ == "__main__":
    main()
