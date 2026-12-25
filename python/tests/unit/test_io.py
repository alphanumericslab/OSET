"""Binary and MAT v4 readers/writers, the WFDB reading delegated to WFDB-x, and WFDB-x as an optional dependency."""

import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
import scipy.io as sio

from oset.io import load_mat_v4, read_binary_signal, write_binary_signal

pytestmark = pytest.mark.unit
WFDB = Path(__file__).resolve().parents[3] / "tests" / "reference" / "inputs" / "wfdb"
SRC = Path(__file__).resolve().parents[2] / "src"


def test_binary_round_trip(tmp_path):
    x = np.random.default_rng(0).standard_normal((3, 17))
    status, count = write_binary_signal(x, 250.0, tmp_path / "x.bin")
    assert status == 0 and count == 3 + x.size
    y, fs, st = read_binary_signal(tmp_path / "x.bin")
    np.testing.assert_array_equal(y, x)
    assert fs == 250.0 and st == 0
    assert read_binary_signal(tmp_path / "missing.bin")[2] == -2
    (tmp_path / "bad.bin").write_bytes((tmp_path / "x.bin").read_bytes()[:-8])
    assert read_binary_signal(tmp_path / "bad.bin")[2] == -1
    (tmp_path / "short.bin").write_bytes(bytes(10))  # shorter than the header
    y, _, st = read_binary_signal(tmp_path / "short.bin")
    assert y is None and st == -1


def test_load_mat_v4_matches_scipy(tmp_path):
    a = np.arange(12.0).reshape(3, 4) / 7
    sio.savemat(tmp_path / "a.mat", {"amat": a}, format="4")
    data, name, T = load_mat_v4(tmp_path / "a.mat")
    np.testing.assert_array_equal(data, a)
    assert name == "amat" and T == 0


# WFDB records are read with WFDB-x (package wfdb-x, import wfdbx), which replaced OSET's own readers wfdb_desc and
# read_samp (archived in matlab/tools/deprecated/obsolete/wfdb-readers-oset/; open issues 127 and 129). The tests
# check that it reads the test records as the archived read_samp did, and the header cases the archived parser got
# wrong. They are skipped if wfdb-x is not installed.
WFDB_RECORDS = ["rec16", "rec16_nobaseline", "rec212", "rec24", "rec32", "rec8", "rec80"]


@pytest.mark.parametrize("name", WFDB_RECORDS)
def test_wfdbx_reads_test_records_as_archived_read_samp(name):
    wfdbx = pytest.importorskip("wfdbx")
    ref = sio.loadmat(WFDB / "read_samp_outputs" / f"{name}.mat")  # MATLAB outputs of the archived read_samp
    rec = wfdbx.read_record(str(WFDB / name), physical=True, checksum_warning=False)
    np.testing.assert_array_equal(rec.signals.T, ref["out_data"])  # channels x samples, NaN at the same places
    assert rec.fs == ref["out_fs"].item()


def test_wfdbx_header_fields():
    wfdbx = pytest.importorskip("wfdbx")
    hdr = wfdbx.read_header(str(WFDB / "rec16"))
    assert (hdr.fs, hdr.nsamples, hdr.nsig) == (250, 60, 2)
    s = hdr.siginfo[1]
    assert (s.fname, s.fmt, s.desc, s.gain, s.baseline, s.units) == ("rec16.dat", 16, "ch2", 100.5, -3, "uV")
    assert hdr.base_time == "[10:20:30 01/02/2003]"
    rec = wfdbx.read_record(str(WFDB / "rec24"), physical=True, checksum_warning=False)
    assert np.isnan(rec.signals[1, 1]) and rec.signals[2, 1] == -2**22 / 1000  # -2**23: invalid; -2**22: valid
    with pytest.raises(OSError):
        wfdbx.read_header(str(WFDB / "no_such_record"))


def _record(tmp_path, name, header, samples):
    np.asarray(samples, dtype="<i2").T.ravel().tofile(tmp_path / "r.dat")  # channels x samples, interleaved
    (tmp_path / f"{name}.hea").write_text(header)
    return str(tmp_path / name)


def test_wfdbx_gain_field_grammar(tmp_path):
    """Open issue 127: the gain field is gain[(baseline)][/units]; the archived parser took the first two numbers
    anywhere in it (100/m2 gave baseline 2) and split exponents (1e3)."""
    wfdbx = pytest.importorskip("wfdbx")
    x = np.array([[100, 300, -200], [-5, 40, 7], [10, 20, 30]])
    rec = _record(tmp_path, "g", "g 3 250 3\n"
                  "r.dat 16 100/m2 16 0 100 0 0 sig A\n"
                  "r.dat 16 1e3(10)/uV 16 0 -5 0 0 sig B\n"
                  "r.dat 16 2.5e2 16 0 10 0 0 sig C\n", x)
    s = wfdbx.read_header(rec).siginfo
    assert [(k.gain, k.baseline, k.units, k.desc) for k in s] == [
        (100, 0, "m2", "sig A"), (1000, 10, "uV", "sig B"), (250, 0, None, "sig C")]
    r = wfdbx.read_record(rec, physical=True, checksum_warning=False)
    np.testing.assert_allclose(r.signals.T, (x - np.array([[0], [10], [0]])) / np.array([[100], [1000], [250]]),
                               rtol=1e-15)
    rec = _record(tmp_path, "h", "h 1 250 3\nr.dat 16 200(0)/mV 16 0 100 0 0 lead II\n", x[:1])
    np.testing.assert_array_equal(wfdbx.read_record(rec, physical=True, checksum_warning=False).signals.T,
                                  x[:1] / 200)


def test_wfdbx_omitted_fields(tmp_path):
    """Open issue 129: WFDB allows omitting the trailing fields of a signal line and the number of samples; the
    archived parser read the fields by position and read_samp failed without the number of samples."""
    wfdbx = pytest.importorskip("wfdbx")
    x = np.array([[100, 300, -200], [-5, 40, 7]])
    rec = _record(tmp_path, "s", "s 2 250 3\nr.dat 16 200(5)/mV\nr.dat 16\n", x)
    s = wfdbx.read_header(rec).siginfo
    assert [(k.gain, k.baseline, k.units, k.adczero) for k in s] == [(200, 5, "mV", 0), (0, 0, None, 0)]
    assert s[1].desc == f"record {rec}, signal 1"  # WFDB's default description
    np.testing.assert_array_equal(wfdbx.read_record(rec, checksum_warning=False).signals.T, x)  # ADC units
    with pytest.raises(ValueError, match="uncalibrated"):  # gain 0: no physical units (WFDB-x assumes no gain)
        wfdbx.read_record(rec, physical=True, checksum_warning=False)
    rec = _record(tmp_path, "n", "n 2 250\nr.dat 16 200/mV 16 0 100 0 0 A\nr.dat 16 200/mV 16 0 -5 0 0 B\n", x)
    assert wfdbx.read_header(rec).nsamples == 0  # not given
    np.testing.assert_array_equal(wfdbx.read_record(rec, physical=True).signals.T, x / 200)  # to the end of file
    # cases the archived readers had fixed: a multi-word description, a counter frequency, format 212 with an odd
    # number of samples (the last one in two bytes)
    v = np.array([100, -5, 77])
    u = v % 4096
    b = [u[0] & 255, (u[0] >> 8) | ((u[1] >> 8) << 4), u[1] & 255, u[2] & 255, u[2] >> 8]
    (tmp_path / "odd212.dat").write_bytes(bytes(int(k) for k in b))
    (tmp_path / "odd212.hea").write_text("odd212 1 360.5/1000(3) 3\nodd212.dat 212 1(0)/mV 12 0 100 0 0 lead II long name\n")
    r = wfdbx.read_record(str(tmp_path / "odd212"), physical=True, checksum_warning=False)
    np.testing.assert_array_equal(r.signals.T, v[None, :])
    assert r.fs == 360.5 and r.names == ["lead II long name"]


# WFDB-x is an optional dependency (extra "wfdb-x": pip install wfdb-x): OSET imports without it, and the WFDB
# readers raise an ImportError with the install command instead of failing later or falling back to another reader.
def test_require_wfdbx_without_wfdbx(monkeypatch):
    from oset._optional import require_wfdbx

    monkeypatch.setitem(sys.modules, "wfdbx", None)  # WFDB-x made unimportable
    with pytest.raises(ModuleNotFoundError, match=r'my_feature .*pip install wfdb-x') as err:
        require_wfdbx("my_feature")
    assert err.value.name == "wfdbx"


def test_wfdb_readers_without_wfdbx(monkeypatch, tmp_path, capsys):
    from oset.ecg.features import extract_ecg_features, load_and_preprocess_ecg

    monkeypatch.setitem(sys.modules, "wfdbx", None)
    with pytest.raises(ImportError, match=r"load_and_preprocess_ecg .*pip install wfdb-x"):
        load_and_preprocess_ecg(str(WFDB / "rec16.hea"), ["I"])
    # the batch run stops at the first record instead of reporting every record as failed (a .mat file with a
    # WFDB header of the same name is a WFDB record)
    (tmp_path / "in").mkdir()
    for k in range(3):
        (tmp_path / "in" / f"r{k}.mat").write_bytes(b"")
        (tmp_path / "in" / f"r{k}.hea").write_bytes(b"")
    with pytest.raises(ImportError, match=r"pip install wfdb-x"):
        extract_ecg_features(str(tmp_path / "in"), str(tmp_path / "out"))
    assert "Error processing file" not in capsys.readouterr().out


def test_oset_mat_record_without_wfdbx(monkeypatch):
    """An OSET MAT-file record (no WFDB header next to it) is read without WFDB-x."""
    from oset.ecg.features import load_and_preprocess_ecg

    monkeypatch.setitem(sys.modules, "wfdbx", None)
    leads = ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6"]
    record = Path(__file__).resolve().parents[3] / "datasets" / "sample-data" / "ecg_0006.mat"
    data, fs, name = load_and_preprocess_ecg(str(record), leads)
    assert data.shape == (12, 5000) and fs == 500.0 and name == "ecg_0006"
    assert sys.modules["wfdbx"] is None


# OSET MAT-file records with good and bad calibration (the same cases as matlab/tests/unit/test_io.m): two channels
# I and II in mV, ADC counts [[100, 300], [200, -400]] (int16) or physical values in mV (float), fs 500 Hz
_COUNTS = np.array([[100, 300], [200, -400]], dtype=np.int16)
_VALID_RECORDS = [   # (data, metadata, expected uV, expected fs)
    (_COUNTS, {"adc_gain": 200}, _COUNTS / 200 * 1000, 500.0),
    (_COUNTS, {"adc_gain": [200, 200], "adc_zero": [100, 100]}, (_COUNTS - 100) / 200 * 1000, 500.0),
    (_COUNTS / 1000, {}, _COUNTS.astype(float), 500.0),
    (_COUNTS / 1000, {"fs": 360.5}, _COUNTS.astype(float), 360.5),
    (_COUNTS[:1], {"adc_gain": 200, "adc_zero": 100, "channel_names": "I"}, np.array([[0.0, 1000.0]]), 500.0),
]
_BAD_RECORDS = [     # (data, metadata, words of the error)
    (_COUNTS, {}, "integer samples (ADC counts) need adc_gain"),
    (_COUNTS, {"adc_gain": 0}, "adc_gain must be real, finite and nonzero"),
    (_COUNTS, {"adc_gain": [200, 0]}, "adc_gain must be real, finite and nonzero"),
    (_COUNTS, {"adc_gain": np.inf}, "adc_gain must be real, finite and nonzero"),
    (_COUNTS, {"adc_gain": np.nan}, "adc_gain must be real, finite and nonzero"),
    (_COUNTS, {"adc_gain": [200, 200, 200]}, "adc_gain must be real, finite and nonzero, one value or one per channel"),
    (_COUNTS, {"adc_gain": 200, "adc_zero": [0, 0, 0]}, "adc_zero must be real, finite, one value or one per channel"),
    (_COUNTS, {"adc_gain": 200, "adc_zero": np.nan}, "adc_zero must be real, finite"),
    (_COUNTS / 1000, {"adc_zero": 0}, "adc_zero is given without adc_gain"),
    (_COUNTS / 1000, {"fs": 0}, "fs must be a finite positive scalar"),
    (_COUNTS / 1000, {"fs": -500}, "fs must be a finite positive scalar"),
    (_COUNTS / 1000, {"fs": np.nan}, "fs must be a finite positive scalar"),
    (_COUNTS / 1000, {"fs": [500, 500]}, "fs must be a finite positive scalar"),
]


def _oset_record(tmp_path, data, meta):
    from scipy.io import savemat

    rec = {"data": data, "fs": 500.0, "channel_names": "I,II", "units": "mV"}
    rec.update({k: np.asarray(v, dtype=float) if k != "channel_names" else v for k, v in meta.items()})
    path = tmp_path / "rec.mat"
    savemat(path, rec)
    return str(path)


@pytest.mark.parametrize("data, meta, expected, fs", _VALID_RECORDS)
def test_oset_mat_record_calibration(tmp_path, data, meta, expected, fs):
    from oset.ecg.features import load_and_preprocess_ecg

    leads = ["I", "II"][:data.shape[0]]
    x, f, _ = load_and_preprocess_ecg(_oset_record(tmp_path, data, meta), leads)
    np.testing.assert_allclose(x, expected, rtol=0, atol=1e-9)
    assert f == fs


@pytest.mark.parametrize("data, meta, words", _BAD_RECORDS)
def test_oset_mat_record_bad_calibration(tmp_path, data, meta, words):
    from oset.ecg.features import load_and_preprocess_ecg

    with pytest.raises(ValueError, match=re.escape(words)):
        load_and_preprocess_ecg(_oset_record(tmp_path, data, meta), ["I", "II"])


def test_extract_ecg_features_reports_other_import_errors(monkeypatch, tmp_path, capsys):
    """Only the missing WFDB-x (ImportError named wfdbx) stops the batch run, as MATLAB's OSET:missingDependency;
    another ImportError is reported per record and the run continues."""
    import importlib

    mod = importlib.import_module("oset.ecg.features.extract_ecg_features")  # the module (the package exports the function)

    def broken_loader(path, leads):
        raise ImportError("some other module failed", name="not_wfdbx")

    monkeypatch.setattr(mod, "load_and_preprocess_ecg", broken_loader)
    (tmp_path / "in").mkdir()
    for k in range(3):
        (tmp_path / "in" / f"r{k}.mat").write_bytes(b"")
    mod.extract_ecg_features(str(tmp_path / "in"), str(tmp_path / "out"))
    out = capsys.readouterr().out
    assert out.count("Error processing file") == 3 and "some other module failed" in out


def test_oset_imports_without_wfdbx():
    """Every oset module imports with WFDB-x unimportable, and none imports it (a fresh interpreter)."""
    code = ("import sys, importlib, pkgutil\n"
            "sys.modules['wfdbx'] = None\n"
            "import oset\n"
            "failed = []\n"
            "for m in pkgutil.walk_packages(oset.__path__, 'oset.'):\n"
            "    try:\n"
            "        importlib.import_module(m.name)\n"
            "    except Exception as e:\n"
            "        failed.append(f'{m.name}: {e!r}')\n"
            "assert not failed, failed\n"
            "assert sys.modules['wfdbx'] is None\n")
    env = {**os.environ, "PYTHONPATH": os.pathsep.join(filter(None, [str(SRC), os.environ.get("PYTHONPATH")]))}
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, env=env, check=False)
    assert out.returncode == 0, out.stderr
