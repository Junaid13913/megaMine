"""Frozen v2.3 extraction rules: guard against accidental edits (offline)."""
from megaMine.core import extractor as ex


def test_resistance_pattern():
    for s in ("acquired resistance to osimertinib", "refractory disease", "progressed on gefitinib"):
        assert ex.RESIST_PAT.search(s)
    assert not ex.RESIST_PAT.search("patients responded to osimertinib")


def test_efficacy_verbs():
    assert ex.EFFICACY_VERBS.search("tumours were sensitive to erlotinib")


def test_gene_registry_normalises():
    reg = ex.GeneRegistry(["EGFR", "ERBB2", "KRAS"])
    assert reg.normalize("egfr") == "EGFR"
    assert reg.is_valid("KRAS")
    assert reg.normalize("NOTAGENE") == ""
