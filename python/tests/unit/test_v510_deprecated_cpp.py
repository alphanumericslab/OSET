"""Regression tests of the v5.1.0 fixes of the deprecated names and of the C++ counterparts: deprecations.csv has
four fields in every row and cites no unshipped record, every MATLAB wrapper has a row and an existing replacement,
the three names of OSET v4 that version 5.0.0 had dropped are wrappers again, the documentation names the one
deprecated Python name (heart_rate_fragmentation0), trimmed_filter sorts NaN samples last (the values of
cpp/trimmed-mean-filter/trimmed_filter_test.cpp), and the C++ test script passes where a compiler is available.
Mirrored by matlab/tests/unit/test_v510_deprecated_cpp.m (which also runs the legacy calls of the wrappers).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import csv
import os
import re
import shutil
import subprocess
import warnings
from pathlib import Path

import numpy as np
import pytest

from oset.generic.filters.trimmed_filter import trimmed_filter

ROOT = Path(__file__).resolve().parents[3]            # the repository root (python/, matlab/, cpp/, ...)
CSV = ROOT / "deprecations.csv"
DEPRECATED = ROOT / "matlab" / "tools" / "deprecated"
UNSHIPPED = re.compile(r"matlab_issues|open issues \d")  # citations of the migration records (not shipped)
CPP_TIMEOUT = 600                                     # s: build and run of cpp/run_tests.sh

pytestmark = pytest.mark.skipif(not CSV.exists(), reason="needs the repository (deprecations.csv, matlab/, cpp/)")


def _rows():
    with CSV.open(encoding="utf-8", newline="") as fh:
        return list(csv.reader(fh))


def _table():
    with CSV.open(encoding="utf-8", newline="") as fh:
        return {r["old_name"]: r for r in csv.DictReader(fh)}


def _matlab_functions():
    return {p.stem for p in (ROOT / "matlab" / "tools").rglob("*.m") if "deprecated" not in p.parts}


# 11-08: two rows had an unquoted comma in their notes (5 fields: the note was cut and the decision misplaced)

def test_deprecations_csv_has_four_fields():
    rows = _rows()
    assert rows[0] == ["old_name", "new_name", "notes", "decision"]
    assert len(rows) > 200
    bad = [(i, len(r)) for i, r in enumerate(rows, 1) if len(r) != 4]
    assert not bad, f"deprecations.csv rows without exactly 4 fields (line, fields): {bad}"
    names = [r[0] for r in rows[1:]]
    assert len(names) == len(set(names)), "deprecations.csv lists a name twice"


def test_wfdb_rows_keep_their_whole_note_and_decision():
    table = _table()
    for name in ("read_samp", "wfdb_desc"):
        assert table[name]["notes"].startswith("replaced by WFDB-x") and "installed separately)" in table[name]["notes"]
        assert table[name]["decision"].startswith("deprecated without an OSET replacement")
        assert table[name]["new_name"] == ""


# 11-13: the shipped wrappers and table do not cite the migration records

def test_no_citation_of_unshipped_records():
    assert not UNSHIPPED.search(CSV.read_text(encoding="utf-8")), "deprecations.csv cites an unshipped record"
    bad = [p.name for p in sorted(DEPRECATED.glob("*.m")) if UNSHIPPED.search(p.read_text(encoding="latin-1"))]
    assert not bad, f"wrappers citing an unshipped record: {bad}"


# 11-11 (static): every wrapper has a row; every replacement exists and is named by the wrapper

def test_every_wrapper_has_a_row_and_an_existing_replacement():
    table, functions = _table(), _matlab_functions()
    wrappers = sorted(DEPRECATED.glob("*.m"))
    assert len(wrappers) > 200
    for p in wrappers:
        assert p.stem in table, f"{p.name}: no row in deprecations.csv"
        new = table[p.stem]["new_name"]
        text = p.read_text(encoding="latin-1")
        assert "deprecated" in text.lower(), f"{p.name}: does not say it is deprecated"
        if not new:
            continue
        assert new in functions, f"{p.stem}: its replacement {new} is not a function of matlab/tools"
        assert re.search(rf"(?<![A-Za-z0-9_]){re.escape(new)}(?![A-Za-z0-9_])", text), f"{p.name}: does not name {new}"
        m = re.search(rf"^%\s*{re.escape(p.stem)} - Deprecated: use (\w+) instead", text, re.MULTILINE)
        if m:
            assert m.group(1) == new, f"{p.name}: the help names {m.group(1)}, deprecations.csv {new}"


# 11-09: easi_source_separation, sca_notch_filter and sca_nsca_component_analysis (OSET v4) were renamed without a
# wrapper in 5.0.0

@pytest.mark.parametrize("old, new", [("easi_source_separation", "easi"), ("sca_notch_filter", "notch_filter_sca"),
                                      ("sca_nsca_component_analysis", "sca_nsca")])
def test_v4_names_dropped_by_5_0_0_are_wrappers(old, new):
    assert _table()[old]["new_name"] == new
    text = (DEPRECATED / f"{old}.m").read_text(encoding="latin-1")
    assert f"% {old} - Deprecated: use {new} instead." in text
    assert f"[varargout{{1:nargout}}] = {new}(varargin{{:}});" in text
    assert new in _matlab_functions()


# 11-12: the help of ECGBeatFitter gave a call form (ECG, Phase, ExpParamName) that the wrapper does not accept

def test_ecg_beat_fitter_help_gives_the_accepted_call():
    text = (DEPRECATED / "ECGBeatFitter.m").read_text(encoding="latin-1")
    assert text.splitlines()[1] == "% ECGBeatFitter - Deprecated: use ecg_beat_fitter_gmm_gui instead."
    assert "ECGBeatFitter(ECGmean, ECGsd, meanphase" in text
    assert not re.search(r"ECGBeatFitter\(ECG,\s*Phase", text)


# 11-10: the Python package has one deprecated name; the documentation said it had none

def test_the_one_deprecated_python_name_is_documented_and_works():
    import oset.ecg
    import oset.ecg.features

    assert oset.ecg.heart_rate_fragmentation0 is oset.ecg.features.heart_rate_fragmentation0
    assert _table()["heart_rate_fragmentation0"]["new_name"] == "hrf"
    rr = 800 + 30 * np.sin(np.arange(60) / 3.0) + 5 * (-1.0) ** np.arange(60)   # ms
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        out = oset.ecg.heart_rate_fragmentation0(rr)
    assert any(issubclass(w.category, DeprecationWarning) and "hrf" in str(w.message) for w in caught)
    assert len(out) == 4
    for doc in ("python/src/oset/README.md", "python/README.md", "devtools/folder_readmes.py",
                "devtools/sync_deprecations.py", "docs/user-manual/chapters/conventions.tex"):
        text = (ROOT / doc).read_text(encoding="utf-8").replace("\\_", "_")
        assert "heart_rate_fragmentation0" in text, f"{doc} does not name the deprecated Python name"
        assert "Python has no deprecated names" not in text and "has no\n  deprecated names" not in text, doc


# 11-03: NaN samples sort last in MATLAB, Python and (since 5.1.0) C++; the values of trimmed_filter_test.cpp

NAN_X = [-2.4, 1.3, 5.8, -6.1, 2.9, np.nan, 4.5, -0.4, -6.5, 6, -3.5, 2.4]
NAN_CASES = [
    ("median", 7, 0, None, [-2.4, -2.4, 1.3, 2.9, 2.9, 2.9, 2.9, 2.9, 2.4, 2.4, 2.4, 2.4]),
    ("median", 4, 0, None,
     [-2.4, -0.5499999999999999, -0.5499999999999999, 2.1, 4.35, 3.7, 3.7, 2.05, 2.05, -1.95, -0.55, 2.4]),
    ("trmean", 7, 1, None,
     [-1.6599999999999997, -0.5999999999999999, 1.0399999999999998, 2.42, 2.8200000000000003, 1.3399999999999999,
      1.3800000000000001, 1.9, 1.8, 1.08, 0.6599999999999999, 1.22]),
    ("max", 7, 0, None, [5.8, 5.8, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, 6.0, 6.0, 6.0]),
    ("max", 3, 0, None, [1.3, 5.8, 5.8, 5.8, np.nan, np.nan, np.nan, 4.5, 6.0, 6.0, 6.0, 2.4]),
    ("min", 7, 0, None, [-6.1, -6.1, -6.1, -6.1, -6.1, -6.5, -6.5, -6.5, -6.5, -6.5, -6.5, -6.5]),
    ("wmedian", 5, 1, [1, 2, 3, 4, 5],
     [-6.8, -6.8, 10.7, 34.5, 42.5, 25.9, 25.9, 36.7, 9.8, 1.4000000000000004, 9.799999999999999, 21.6]),
]


@pytest.mark.parametrize("mode, wlen, alpha, weights, expected", NAN_CASES,
                         ids=[f"{c[0]}-{c[1]}-{c[2]}" for c in NAN_CASES])
def test_trimmed_filter_sorts_nan_last(mode, wlen, alpha, weights, expected):
    y = trimmed_filter(NAN_X, mode, wlen, alpha, weights)
    np.testing.assert_array_equal(np.isnan(y), np.isnan(expected))
    np.testing.assert_allclose(y, expected, rtol=0, atol=1e-12, equal_nan=True)


def test_cpp_test_and_python_test_use_the_same_nan_cases():
    """The C++ regression test of 11-03 holds the values above (it cannot call Python)."""
    text = (ROOT / "cpp" / "trimmed-mean-filter" / "trimmed_filter_test.cpp").read_text(encoding="utf-8")
    assert "{-2.4, 1.3, 5.8, -6.1, 2.9, NAN, 4.5, -0.4, -6.5, 6, -3.5, 2.4}" in text
    for mode, wlen, alpha, _, expected in NAN_CASES:
        assert f'{{"{mode}", {wlen}, {alpha}, ' in text
        for v in expected:
            if not np.isnan(v):
                assert repr(float(v)) in text, f"{mode} {wlen}: {v!r} is not in trimmed_filter_test.cpp"


# The C++ suite (cpp/run_tests.sh: ring buffer, resampler, trimmed filter and its command-line tool). No automated
# job runs it, so it is run here where bash and a C++ compiler are available (11-01 to 11-07, 11-14, X-09).

def test_cpp_suite_passes():
    compiler = os.environ.get("CXX", "c++")
    if os.name == "nt" or shutil.which("bash") is None or shutil.which(compiler) is None:
        pytest.skip("needs bash and a C++17 compiler ($CXX or c++)")
    run = subprocess.run(["bash", str(ROOT / "cpp" / "run_tests.sh")], capture_output=True, text=True,
                         timeout=CPP_TIMEOUT, check=False)
    assert run.returncode == 0, f"cpp/run_tests.sh failed:\n{run.stdout[-3000:]}\n{run.stderr[-3000:]}"
    assert "All C++ tests passed." in run.stdout
