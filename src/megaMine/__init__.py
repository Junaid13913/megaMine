"""
megaMine v2.4 (extraction identical to v2.3-benchmark)
Hybrid literature mining framework for precision oncology.

Modules:
    core/extractor.py     — main extraction engine
    modules/temporal.py   — temporal evidence tracking
    modules/contradiction.py — contradiction detection
    modules/graph.py      — knowledge graph export
    modules/trials.py     — ClinicalTrials linkage
    modules/llm_verify.py — LLM verification layer
    validation/gold_standard.py — gold standard dataset
    validation/evaluation.py    — metrics computation
    validation/benchmarks.py    — system comparison
"""

__version__ = "2.4.3"
__author__  = "Muhammad Junaid"


# --- v2.3: reproducible output --------------------------------------------------------------
# Python randomises the order of sets between runs (hash seed). megaMine builds some choices
# from sets (e.g. which gene row survives when a sentence names several genes), so without a
# fixed seed two runs on the same papers could differ in a few rows. When megaMine is started
# from its terminal commands we restart once with a fixed seed, so the same input always gives
# the same output.
def _megamine_fix_hash_seed():
    import os, sys
    if os.environ.get("PYTHONHASHSEED") == "0":
        return
    if os.path.basename(sys.argv[0] or "") not in {"megaMine", "megaMine-extract", "megaMine-maf"}:
        return
    os.environ["PYTHONHASHSEED"] = "0"
    os.execv(sys.executable, [sys.executable] + sys.argv)


_megamine_fix_hash_seed()
