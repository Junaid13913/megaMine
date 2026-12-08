"""Run a literature search from Python.

Easier from the terminal:
    megaMine search "EGFR AND osimertinib" --years 2018-2025
or the built-in example:
    megaMine demo --search
"""
from megaMine.cli import load_config
from megaMine.core.main_pipeline import run_pipeline

cfg = load_config()                       # email / API key saved by `megaMine setup`

outputs = run_pipeline(
    query="EGFR AND osimertinib AND lung cancer",
    years="2018-2025",
    max_records=100,                      # small and quick
    out_prefix="results/egfr_osimertinib",
    email=cfg.get("email", "your@institution.edu"),
    ncbi_api_key=cfg.get("ncbi_api_key"),
    hgnc_cache=cfg.get("hgnc_cache"),
    year_binned=True,                     # spread the papers over the years
    output_graph=True,                    # knowledge graph (GraphML + CSV)
    link_trials=True,                     # ClinicalTrials.gov linkage
)

# Each evidence row: gene, drug, cancer, efficacy/resistance, PMID and the sentence.
import pandas as pd
rows = pd.read_excel(outputs["report"], sheet_name="Rows")
print(rows[["biomarker", "drug_primary", "canonical_cancer_type", "evidence_type", "pmid"]].head(10))
print("All output files:", outputs)
