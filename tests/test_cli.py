"""Easy commands: settings, flag filling, input checks (all offline)."""
import json
import stat

import pandas as pd
import pytest

import megaMine.cli as cli


def test_save_and_load_config_is_private():
    cli.save_config({"email": "a@b.org", "ncbi_api_key": "KEY123456789"})
    assert cli.load_config()["email"] == "a@b.org"
    assert stat.S_IMODE(cli.CONFIG_FILE.stat().st_mode) == 0o600


def test_environment_overrides_file(monkeypatch):
    cli.save_config({"email": "file@b.org"})
    monkeypatch.setenv("NCBI_EMAIL", "env@b.org")
    assert cli.load_config()["email"] == "env@b.org"


def test_fill_from_config_never_overrides_given_flags():
    cli.save_config({"email": "a@b.org", "ncbi_api_key": "K"})
    argv = cli.fill_from_config(["x", "--email", "mine@b.org"], {"--email": "email", "--ncbi-api-key": "ncbi_api_key"})
    assert argv.count("--email") == 1 and "mine@b.org" in argv
    assert argv[argv.index("--ncbi-api-key") + 1] == "K"


def test_fill_from_config_without_settings_changes_nothing():
    assert cli.fill_from_config(["x", "--q", "EGFR"], {"--email": "email"}) == ["x", "--q", "EGFR"]


def test_patient_needs_email(tmp_path):
    with pytest.raises(SystemExit):
        cli.main(["patient", str(tmp_path / "x.maf"), "--cancer", "NSCLC"])


def test_patient_rejects_bad_maf(tmp_path, capsys):
    cli.save_config({"email": "a@b.org"})
    bad = tmp_path / "bad.maf"
    bad.write_text("a\tb\n1\t2\n")
    with pytest.raises(SystemExit):
        cli.main(["patient", str(bad), "--cancer", "NSCLC"])
    assert "missing column" in capsys.readouterr().out


def test_demo_maf_is_bundled_and_parses():
    from megaMine.core import maf_pipeline as mp
    maf = mp.pd.read_csv(cli._demo_maf(), sep="\t")
    muts = mp.extract_mutations(maf)
    assert set(muts.gene) == {"KRAS", "STK11", "TP53"}          # TTN is not cancer-relevant
    assert (muts.VAF > 0).all()


def test_version_command(capsys):
    cli.main(["version"])
    assert "megaMine" in capsys.readouterr().out
