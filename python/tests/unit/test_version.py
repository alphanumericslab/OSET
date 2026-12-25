"""The version of the package is the same in oset.__version__, python/pyproject.toml, CITATION.cff and the
MATLAB setup_oset message."""

import re
from pathlib import Path

import oset

ROOT = Path(__file__).resolve().parents[3]


def test_version_is_consistent():
    pyproject = re.search(r'^version = "([^"]+)"', (ROOT / "python" / "pyproject.toml").read_text(), re.MULTILINE).group(1)
    assert oset.__version__ == pyproject
    cff = ROOT / "CITATION.cff"
    if cff.exists():
        assert re.search(r"^version: \"?([^\"\n]+)\"?$", cff.read_text(), re.MULTILINE).group(1) == pyproject
    setup = (ROOT / "matlab" / "setup_oset.m").read_text(encoding="latin-1")
    assert f"OSET_VERSION = '{pyproject}'" in setup
