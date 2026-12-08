"""Run the patient (MAF) pipeline from Python on the bundled demo file.

Easier from the terminal:  megaMine demo
"""
from importlib import resources

from megaMine.cli import load_config
from megaMine.core.maf_pipeline import run_maf_pipeline

cfg = load_config()                       # email / API key saved by `megaMine setup`
demo = resources.files("megaMine") / "data" / "demo_patient.maf"

run_maf_pipeline(
    maf_path=str(demo),
    cancer="NSCLC",
    out_dir="results/maf_example",
    email=cfg.get("email", "your@institution.edu"),
    api_key=cfg.get("ncbi_api_key", ""),
    hgnc_cache=cfg.get("hgnc_cache", ""),
    max_records=30,                       # small and quick; the default is 150
    top_drugs=3,
    open_report=False,
)
print("Done. Open results/maf_example/demo_patient_megaMine_report.html")
