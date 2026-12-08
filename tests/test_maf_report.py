"""Patient HTML report: regressions found in the Dec 2026 review (offline)."""
import pandas as pd

from megaMine.core import maf_pipeline as mp


def _summary():
    return pd.DataFrame([dict(gene="KRAS", variant="p.G12C", VAF=0.065, vaf_clonality="Subclonal",
                              alteration_class="missense", gene_role="oncogene", total_papers=7,
                              relation_verified_rows=1, same_cancer_verified_rows=1, cross_cancer_verified_rows=0,
                              oncokb_match_label="No OncoKB token", oncokb_oncogenicity="Unknown",
                              oncokb_mutation_effect="Unknown", clinvar_pathogenicity="Unknown",
                              oncokb_allele_exist=False, oncokb_variant_exist=False, oncokb_gene_exist=False)])


def _ranked():
    return pd.DataFrame([dict(query_gene="KRAS", patient_variant="p.G12C", drug_primary="sotorasib",
                              final_evidence_type="efficacy", evidence_tier="exact_alteration", specificity_weight=1.0,
                              evidence_priority_score=4.7, pmid=40027319, is_resistance=False,
                              patient_cancer_match=True, evidence_class="Cross-cancer evidence",  # stale value
                              summary_sentence="KRAS G12C ... sotorasib", study_design="observational")])


def _report(tmp_path, **kw):
    out = tmp_path / "r.html"
    mp.build_html_report(_summary(), _ranked(), _ranked(), pd.DataFrame(), mp.check_comutation_hypotheses({"KRAS"}),
                         "demo", "NSCLC", {("KRAS", "p.G12C"): {"label": "No token"}}, out, **kw)
    return out.read_text()


def test_trials_shown_with_current_column_names(tmp_path):
    trials = pd.DataFrame([dict(drug="sotorasib", cancer_type="NSCLC", top_biomarker_in_query="KRAS", n_trials=37,
                                n_active_trials=12, n_terminated_withdrawn=10, highest_trial_phase="PHASE4",
                                top_trial_nct="NCT05311709")])
    html = _report(tmp_path, trials_df=trials)
    assert "NCT05311709" in html and "Phase 4" in html
    assert "No trials with confirmed phase" not in html


def test_evidence_class_follows_cancer_match(tmp_path):
    html = _report(tmp_path)
    assert "Direct evidence" in html
    assert "<span class='evidence-label evidence-cross'>Cross-cancer evidence</span>" not in html


def test_oncokb_without_token_is_not_called_no_match(tmp_path):
    html = _report(tmp_path)
    assert "not queried" in html and "No OncoKB match" not in html


def test_version_and_wording(tmp_path):
    import megaMine
    html = _report(tmp_path)
    assert f"megaMine v{megaMine.__version__}" in html and "v2.0" not in html
    assert "Department of Biomedical Sciences, Department" not in html
    assert "offline LLM" not in html
    assert "NF1-mutant" not in html


def test_temporal_and_contradiction_section(tmp_path):
    trend = pd.DataFrame([dict(biomarker="KRAS", drug_primary="sotorasib", canonical_cancer_type="nsclc",
                               temporal_trend="insufficient_data")])
    contra = pd.DataFrame([dict(biomarker="KRAS", drug_primary="adagrasib", canonical_cancer_type="nsclc",
                                contradiction_flag="watch")])
    html = _report(tmp_path, trend_df=trend, contra_df=contra)
    assert "Evidence Over Time and Agreement" in html and "watch" in html


def test_classify_evidence_table():
    assert mp.classify_evidence("exact_alteration", True, False) == "Direct evidence"
    assert mp.classify_evidence("exact_alteration", False, False) == "Cross-cancer evidence"
    assert mp.classify_evidence("gene_level", True, True) == "Resistance evidence"


def test_unverified_mentions_and_resistance_flag(tmp_path):
    comb = pd.DataFrame([
        dict(query_gene="KRAS", patient_variant="p.G12C", biomarker="KRAS", drug_primary="adagrasib", pmid=11,
             llm_verified="no", year=2023),
        dict(query_gene="KRAS", patient_variant="p.G12C", biomarker="KRAS", drug_primary="glutamine", pmid=12,
             llm_verified="no", year=2023),
        dict(query_gene="KRAS", patient_variant="p.G12C", biomarker="EGFR", drug_primary="gefitinib", pmid=13,
             llm_verified="no", year=2023),
    ])
    ranked = _ranked().assign(resistance_observed="yes")
    out = tmp_path / "r.html"
    mp.build_html_report(_summary(), comb, ranked, pd.DataFrame(), [], "demo", "NSCLC",
                         {("KRAS", "p.G12C"): {"label": "No token"}}, out)
    html = out.read_text()
    assert "Also named with this gene" in html and "adagrasib" in html
    assert "glutamine" not in html and "gefitinib" not in html
    assert "sentence also mentions" in html
