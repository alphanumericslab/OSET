"""Sample records (datasets/sample-data) and predesigned filters (datasets/predesigned): unified format (the inventory: python/tests/test_codebase.py)."""

import re
from pathlib import Path

import numpy as np
import pytest
import scipy.io as sio

ROOT = Path(__file__).resolve().parents[3]
DIR = ROOT / "datasets" / "sample-data"
RECORDS = sorted(DIR.glob("*.mat")) if DIR.exists() else []
FILTERS = sorted((ROOT / "datasets" / "predesigned").glob("*.mat"))
# <modality>_<NNNN>: the modality prefixes of the README; the leading digit is the collection
# (0: datasets/sample-data, 1: datasets/tokarev-fetal-ecg-dataset)
NAME = r"(ecg|fetal_ecg|eeg|eeg_ecg|ehg|scg|speech|noise)_0\d{3}"
TOKAREV = sorted((ROOT / "datasets" / "tokarev-fetal-ecg-dataset" / "records").glob("*.mat"))
TOKAREV_NAME = r"fetal_ecg_(1\d{3})(_processed)?"
needs_data = pytest.mark.skipif(not RECORDS, reason="datasets/ not available")


@needs_data
def test_folder_holds_only_records_and_inventory():
    others = sorted(p.name for p in DIR.iterdir()
                    if p.suffix != ".mat" and p.name not in ("README.md", ".DS_Store"))
    assert others == []


@needs_data
@pytest.mark.parametrize("path", RECORDS, ids=[p.stem for p in RECORDS])
def test_record_format(path):
    assert re.fullmatch(NAME, path.stem), "file names are <modality>_0NNN"
    assert path.read_bytes()[:4] != b"MATL", "MATLAB v4 format (v5+ files start with a text header)"
    with path.open("rb") as f:
        assert sio.matlab.matfile_version(f)[0] == 0
    d = {k: v for k, v in sio.loadmat(path).items() if not k.startswith("__")}
    assert {"data", "fs", "description"} <= set(d)
    assert all(len(k) <= 19 for k in d), "MATLAB v4 variable names have at most 19 characters"
    data, fs, desc = d["data"], d["fs"], d["description"]
    assert data.ndim == 2 and data.dtype.kind in "if"
    assert fs.size == 1 and desc.dtype.kind == "U" and len(str(desc.ravel()[0])) > 20
    if np.isnan(fs.ravel()[0]):
        # no time axis (model parameters, filters of undocumented designs): the description says why
        assert "fs is NaN" in str(desc.ravel()[0])
    else:
        assert float(fs.ravel()[0]) > 0
        assert data.shape[1] >= data.shape[0], "channels x samples"
    if data.dtype.kind == "i":
        assert {"adc_gain", "adc_zero"} <= set(d), "integer records give their ADC gain and zero"
    if "channel_names" in d:
        assert len(str(d["channel_names"].ravel()[0]).split(",")) == data.shape[0]
    if "units" in d:  # one unit for all the channels, or one per channel
        assert len(str(d["units"].ravel()[0]).split(",")) in (1, data.shape[0])


@needs_data
@pytest.mark.skipif(not TOKAREV, reason="Tokarev dataset not available")
def test_record_names_are_globally_unique():
    # collection 1 (Tokarev): fetal_ecg_1NNN and its _processed version; no name is in both collections
    assert all(re.fullmatch(TOKAREV_NAME, p.stem) for p in TOKAREV)
    assert not {p.stem for p in RECORDS} & {p.stem for p in TOKAREV}


@pytest.mark.skipif(not FILTERS, reason="datasets/ not available")
@pytest.mark.parametrize("path", FILTERS, ids=[p.stem for p in FILTERS])
def test_predesigned_filter_format(path):
    assert re.fullmatch(r"[a-z][a-z0-9_]*", path.stem), "file names are snake_case"
    with path.open("rb") as f:
        assert sio.matlab.matfile_version(f)[0] == 0, "MATLAB v4 format"
    d = {k: v for k, v in sio.loadmat(path).items() if not k.startswith("__")}
    assert set(d) == {"data", "fs", "description"}
    assert d["data"].ndim == 2 and d["data"].shape[0] == 1 and d["data"].dtype.kind == "f"
    assert d["fs"].size == 1 and len(str(d["description"].ravel()[0])) > 20
