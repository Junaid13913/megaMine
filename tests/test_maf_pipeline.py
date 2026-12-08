"""Patient pipeline end to end with PubMed replaced by a fixed table (offline)."""
import sys
from importlib import resources

import pandas as pd

from megaMine.core import maf_pipeline as mp


def _rows(gene, variant):
    base = dict(year=2022, evidence_tier="exact_alteration", specificity_weight=1.0, query_gene=gene,
                patient_variant=variant, study_type="RCT", resistance_observed="no", resistance_evidence="no")
    rows = [
        dict(pmid=1, biomarker=gene, drug_primary="sotorasib", evidence_type="efficacy", final_evidence_type="efficacy",
             cancer_type="nsclc", canonical_cancer_type="nsclc",
             summary_sentence=f"{gene} G12C NSCLC patients treated with sotorasib showed durable response."),
        # other gene, KRAS only in the conclusion → must be rejected (v2.4 gate)
        dict(pmid=2, biomarker="KRT17", drug_primary="osimertinib", evidence_type="efficacy",
             final_evidence_type="efficacy", cancer_type="nsclc", canonical_cancer_type="nsclc",
             summary_sentence="KRT17 knockdown increased sensitivity to osimertinib.",
             conclusion=f"These cells also carried {gene} mutations."),
        # not a therapy → must be rejected
        dict(pmid=3, biomarker=gene, drug_primary="triphosphate", evidence_type="efficacy",
             final_evidence_type="efficacy", cancer_type="nsclc", canonical_cancer_type="nsclc",
             summary_sentence=f"{gene} G12C binds guanosine triphosphate and showed response in NSCLC models."),
    ]
    return pd.DataFrame([{**base, **r} for r in rows])


def test_pipeline_filters_and_reports(tmp_path, monkeypatch):
    calls = []

    def fake(gene, variant, altclass, cancer, eff, email, key, hgnc, tmp, n, years, year_binned=False):
        calls.append(year_binned)
        return _rows(gene, variant) if gene == "KRAS" else pd.DataFrame()

    monkeypatch.setattr(mp, "run_tiered_queries", fake)
    monkeypatch.setattr(mp, "query_clinvar", lambda *a, **k: {"pathogenicity": "Unknown", "clinvar_id": ""})
    import megaMine.modules.trials as tr
    monkeypatch.setattr(tr, "fetch_trials_for_drug_cancer", lambda *a, **k: [])
    demo = resources.files("megaMine") / "data" / "demo_patient.maf"
    mp.run_maf_pipeline(str(demo), "NSCLC", str(tmp_path), "a@b.org", "", "", open_report=False)

    assert calls and all(calls)                                  # spread over years by default
    x = pd.read_excel(tmp_path / "demo_patient_megaMine_evidence.xlsx", sheet_name=None)
    ver = x["Verified_Evidence"]
    assert set(ver.drug_primary) == {"sotorasib"}
    allv = x["All_Evidence"].set_index("drug_primary")
    assert "not a cancer therapy" in allv.loc["triphosphate", "llm_reason"]
    assert "absent" in allv.loc["osimertinib", "llm_reason"]
    html = (tmp_path / "demo_patient_megaMine_report.html").read_text()
    assert "Direct evidence" in html and "osimertinib" not in html.split("Per-Variant Evidence")[1].split("ClinicalTrials")[0]
