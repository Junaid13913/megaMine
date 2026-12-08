import os
import pytest


@pytest.fixture(autouse=True)
def isolated_config(tmp_path, monkeypatch):
    """Never touch the real ~/.config/megamine during tests."""
    monkeypatch.setenv("MEGAMINE_CONFIG_DIR", str(tmp_path / "cfg"))
    monkeypatch.setenv("MEGAMINE_CACHE_DIR", str(tmp_path / "cache"))
    for v in ("NCBI_EMAIL", "NCBI_API_KEY", "ONCOKB_TOKEN", "MEGAMINE_HGNC_CACHE"):
        monkeypatch.delenv(v, raising=False)
    import importlib, megaMine.cli as cli
    importlib.reload(cli)
    yield
