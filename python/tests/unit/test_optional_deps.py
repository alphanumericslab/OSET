"""The OSET entry points of the third-party tools kept in third_party/ with their own terms (optional extras
wavedet and bdf) raise a ModuleNotFoundError with the install command when the package is missing; the generic
helper oset._optional.require_optional does the same for any optional module. These tests make the packages
unimportable (sys.modules[name] = None), so they run with and without the extras installed.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import re
import sys

import numpy as np
import pytest

from oset._optional import require_optional


def test_require_optional_message_and_name(monkeypatch):
    monkeypatch.setitem(sys.modules, "oset_no_such_module", None)
    with pytest.raises(ModuleNotFoundError, match=r'my_feature needs oset_no_such_module.*pip install "\./python\[x\]", run from the repository root') as err:
        require_optional("oset_no_such_module", "x", "my_feature")
    assert err.value.name == "oset_no_such_module"


def test_require_optional_returns_module():
    assert require_optional("numpy", "none", "test") is np


def test_ecg_delineate_wavedet_without_wavedet(monkeypatch):
    from oset.ecg.delineation import ecg_delineate_wavedet

    monkeypatch.setitem(sys.modules, "oset_wavedet", None)  # as if the extra were not installed
    with pytest.raises(ModuleNotFoundError, match=r'ecg_delineate_wavedet needs wavedet.*pip install \./third_party/wavedet/python') as err:
        ecg_delineate_wavedet(np.zeros((1, 1000)), 500, [500])
    assert err.value.name == "oset_wavedet"
    # the message points to third_party/README.md for the terms and names no licence (maintainer, 2026-12-23)
    assert "third_party/README.md" in str(err.value)
    assert not re.search(r"licen[cs]e|GPL|BSD", str(err.value), re.IGNORECASE)


def test_ecg_delineate_12lead_wavedet_source_without_wavedet(monkeypatch):
    """The 12-lead delineation with wavedet marks stops with the same error (no silent fallback)."""
    from oset.ecg.delineation import ecg_delineate_12lead

    monkeypatch.setitem(sys.modules, "oset_wavedet", None)
    fs, n = 500, 5000
    t = np.arange(n) / fs
    x = np.zeros((12, n))
    r = np.arange(250, n - 250, 400)
    for k in r:
        x += 1000 * np.exp(-0.5 * ((t - k / fs) / 0.01) ** 2)
    with pytest.raises(ModuleNotFoundError, match=r"pip install \./third_party/wavedet/python"):
        ecg_delineate_12lead(x, fs, r, fiducial_source="wavedet")


def test_eeg_read_bdf_without_reader(monkeypatch, tmp_path):
    from oset.io import eeg_read_bdf

    monkeypatch.setitem(sys.modules, "oset_eeg_read_bdf", None)
    with pytest.raises(ModuleNotFoundError, match=r'eeg_read_bdf reads BioSemi BDF.*pip install \./third_party/eeg-read-bdf/python') as err:
        eeg_read_bdf(str(tmp_path / "x.bdf"), "all", "n")
    assert err.value.name == "oset_eeg_read_bdf"
