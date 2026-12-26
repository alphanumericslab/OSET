"""ecg-diagnosis's use of oset, checked against this package: the pinned compatibility contract.

ecg-diagnosis (the diagnostic program built on OSET's delineation and measurement functions) lists every use it makes
of oset in a manifest generated statically from its code: the function or attribute, its module, the call sites, the
positional-argument counts and keyword names passed, and the outputs read (tuple arity, dictionary keys, attributes).
A copy is in ../data/ecg_diagnosis_compat_manifest.csv (origin and commit: ../data/README.md). Every row is checked
here, so an OSET change that would break ecg-diagnosis fails OSET's own tests:

1. the name exists at its module path. The manifest gives the paths ecg-diagnosis imports today, from its staged
   copy of the functions it contributed (oset.contrib.*); their paths in OSET are in
   ../data/ecg_diagnosis_step5_paths.csv, which ecg-diagnosis applies when it switches to the installed OSET (its
   migration step 5). A name found neither at its path nor in that table was moved or renamed without notice, and
   the test fails;
2. the signature accepts each positional count and the keyword names passed (inspect.Signature.bind_partial with
   placeholders), and binds completely with the largest positional count and all the keywords (no new required
   parameter);
3. the outputs read are present, on a real call: the stored call of the function's reference case
   (tests/reference/python_data, inputs from datasets/sample-data) or a short call on sample record ecg_0006 (CHEAP).
   Every row is checked by a call; a row without one would be checked against its documented Returns section only,
   and must be listed in SIGNATURE_ONLY with the reason.

The manifest marks what static analysis cannot see as `dynamic` in its note (a result returned to another function,
stored in a container, read with a computed key); those reads are not checked here, as they are not listed. A changed
default is not visible to a signature check: the one known (vcg_construction's method) has its own test.

Optional packages (v5.1.0). A manifest name that is read from an optional package (ecg_delineate_wavedet.DEFAULTS, from
oset-wavedet) is checked in both installations: with the package, the real object is required; without it, reading the
name must raise the ModuleNotFoundError that gives the install command (test_the_name_exists passes on that error; the
signature and output checks of that row are skipped). Formerly the missing optional package was reported as "the name
is gone" and two tests failed in a base installation.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import ast
import csv
import importlib
import importlib.util
import inspect
import re
import warnings
from pathlib import Path

import numpy as np
import pytest
import stored_reference

DATA = Path(__file__).resolve().parents[1] / "data"
MANIFEST = DATA / "ecg_diagnosis_compat_manifest.csv"
STEP5_PATHS = DATA / "ecg_diagnosis_step5_paths.csv"
FS_ECG_0006 = 500.0          # Hz: sampling frequency of sample record ecg_0006
HR_LEADS = 2                # leads of ecg_0006 used by the short calls
WINDOW = 51                 # samples: odd window of the baseline filter call
LP_FC = 0.01                # unitless: low-pass cutoff of the filter call, as a fraction of fs
RWA_SHAPE = (10, 50)        # trials x samples of the robust weighted average call
NSCA_SAMPLES = 2000         # samples of the first window of the nonstationary component analysis call
SIGNATURE_ONLY = {}         # (module, name) -> reason: rows no call checks (none today)
# (module, name) -> the parameter names of the positional call ecg-diagnosis makes today, for the functions whose
# arguments were reordered or made keyword-only in OSET (their step-5 note says how the call changes): the signature
# check binds those arguments by name, so each name must still exist and the call must still bind completely.
STEP5_BY_NAME = {
    ("oset.contrib.ecg.morphology.epsilon_wave_detect", "epsilon_wave_detect"):
        ("x", "fs", "qrs_offset", "st_end", "params"),
    ("oset.contrib.ecg.morphology.st_segment_shape", "st_segment_shape"):
        ("x", "fs", "j_index", "st_end", "t_peak", "level", "params"),
    ("oset.contrib.ecg.morphology.t_wave_morphology", "t_wave_morphology"):
        ("x", "fs", "t_start", "t_peak", "t_offset", "level", "params", "u_peak"),
}

ROWS = list(csv.DictReader(MANIFEST.open(encoding="utf-8")))
STEP5 = {(r["module"], r["function"]): r for r in csv.DictReader(STEP5_PATHS.open(encoding="utf-8"))}
IDS = [f"{r['module']}.{r['function']}" for r in ROWS]
# one read of an output: a key or index [k], a dict get .get(k), a method .m(), an attribute .a, a membership in(k)
TOKEN = re.compile(r"\[(?P<key>[^\]]*)\]|\.get\((?P<get>[^)]*)\)|\.(?P<meth>\w+)\(\)|\.(?P<attr>\w+)|"
                   r"in\((?P<inkey>[^)]*)\)|tuple\((?P<tup>>?=?\d+)\)")


def _ecg_0006():
    return stored_reference.record_field("ecg_0006", "data")


def _r_peaks():
    from oset.ecg.peak_detection.peak_det_likelihood import peak_det_likelihood

    return np.asarray(peak_det_likelihood(_ecg_0006()[:HR_LEADS], FS_ECG_0006)[2], dtype=int)


def _impulses():
    imp = np.zeros(_ecg_0006().shape[1])
    imp[_r_peaks()] = 1.0
    return imp


# short calls of the functions that have no stored reference case, as ecg-diagnosis makes them
CHEAP = {
    ("oset._compat", "mround"): lambda f: f(np.array([0.5, 1.5, -2.5])),
    ("oset.generic.filters.baseline_sliding_window", "baseline_sliding_window"):
        lambda f: f(_ecg_0006()[:HR_LEADS], WINDOW, "md"),
    ("oset.generic.filters.lp_filter_zero_phase", "lp_filter_zero_phase"): lambda f: f(_ecg_0006()[:HR_LEADS], LP_FC),
    ("oset.ecg.peak_detection.peak_det_likelihood", "peak_det_likelihood"):
        lambda f: f(_ecg_0006()[:HR_LEADS], FS_ECG_0006),
    ("oset.ecg.peak_detection.peak_det_likelihood_long_recs", "peak_det_likelihood_long_recs"):
        lambda f: f(_ecg_0006()[:HR_LEADS], FS_ECG_0006),
    # the first and last R peaks are left out: LSIM needs a whole beat around each
    ("oset.ecg.delineation.ecg_delineate_lsim", "ecg_delineate_lsim"):
        lambda f: f(_ecg_0006()[1], FS_ECG_0006, _r_peaks()[1:-1]),
    ("oset.bss.periodic.periodic_component_analysis", "periodic_component_analysis"):
        lambda f: f(_ecg_0006()[:3], _impulses()),
    ("oset.bss.nonstationary.nonstationary_component_analysis", "nonstationary_component_analysis"):
        lambda f: f(_ecg_0006()[:3], np.arange(NSCA_SAMPLES), np.arange(_ecg_0006().shape[1])),
    ("oset.generic.events.robust_weighted_average", "robust_weighted_average"):
        lambda f: f(np.random.default_rng(0).standard_normal(RWA_SHAPE)),
    ("oset.ecg.features.vcg_at", "vcg_at"): lambda f: f(np.arange(3.0 * 10).reshape(3, 10), 2.5),
}


def _target(row):
    """(module, name) of the row in this package: its own path, or its entry in the step-5 paths."""
    hit = STEP5.get((row["module"], row["function"]))
    return (hit["oset_module"], hit["oset_function"]) if hit else (row["module"], row["function"])


# optional packages of OSET (import name -> the install command its error message must give): a manifest name that
# is read from one of them (ecg_delineate_wavedet.DEFAULTS) cannot be resolved in an installation without it
OPTIONAL = {"oset_wavedet": "pip install ./third_party/wavedet/python"}


def _lookup(row):
    """(object, None), or (None, the error) when the name needs an optional package that is not installed.

    In an installation without the optional package the name is still there (its module imports, and reading it
    raises the ModuleNotFoundError of oset._optional, which must give the install command: asserted here); with the
    package installed the real object is required. Any other ImportError or AttributeError means the name is gone.
    """
    module, name = _target(row)
    try:
        return getattr(importlib.import_module(module), name), None
    except (ImportError, AttributeError) as e:
        package = getattr(e, "name", None)
        if isinstance(e, ModuleNotFoundError) and package in OPTIONAL and importlib.util.find_spec(package) is None:
            assert OPTIONAL[package] in str(e), f"{module}.{name}: the error does not give the install command: {e}"
            return None, e
        where = "its step-5 path" if (row["module"], row["function"]) in STEP5 else "the path ecg-diagnosis imports"
        pytest.fail(f"{module}.{name} ({where}) is gone: {e}. ecg-diagnosis calls it at {row['call_sites']}; a "
                    f"rename or move needs a row in {STEP5_PATHS.name} and a notice to ecg-diagnosis")


def _resolve(row):
    """The object of the row; the test is skipped when it needs an optional package that is not installed."""
    obj, missing = _lookup(row)
    if missing is not None:
        pytest.skip(f"{'.'.join(_target(row))} needs the optional package {missing.name}, which is not installed")
    return obj


def _counts(row):
    """The positional counts passed ('>=n' with *args counts as n)."""
    return [int(c.lstrip(">=")) for c in row["args_positional"].split("|") if c]


@pytest.mark.parametrize("row", ROWS, ids=IDS)
def test_the_name_exists(row):
    """The name is at its path; a name read from an optional package that is not installed must raise the error
    that gives the install command (checked by _lookup), not look like a removed API."""
    _lookup(row)


def test_a_name_of_a_missing_optional_package_is_not_reported_as_gone(monkeypatch):
    """Without oset-wavedet (simulated), ecg_delineate_wavedet.DEFAULTS is looked up as 'needs the optional package'
    with the install command in the error, and a name that does not exist still fails."""
    import sys

    row = next(r for r in ROWS if _target(r) == ("oset.ecg.delineation.ecg_delineate_wavedet", "DEFAULTS"))
    monkeypatch.setitem(sys.modules, "oset_wavedet", None)  # import oset_wavedet now raises ImportError
    obj, missing = _lookup(row)
    assert obj is None and isinstance(missing, ModuleNotFoundError) and missing.name == "oset_wavedet"
    assert OPTIONAL["oset_wavedet"] in str(missing)
    with pytest.raises(pytest.skip.Exception):
        _resolve(row)
    gone = dict(row, module="oset.ecg.delineation.ecg_delineate_wavedet", function="NO_SUCH_NAME")
    with pytest.raises(pytest.fail.Exception, match="is gone"):
        _lookup(gone)


def test_every_step5_path_is_a_manifest_row():
    """The table holds no stale entry: every one is a use ecg-diagnosis makes."""
    used = {(r["module"], r["function"]) for r in ROWS}
    assert set(STEP5) <= used, sorted(set(STEP5) - used)


@pytest.mark.parametrize("row", [r for r in ROWS if r["args_positional"]],
                         ids=[i for i, r in zip(IDS, ROWS) if r["args_positional"]])
def test_the_signature_accepts_the_call(row):
    sig = inspect.signature(_resolve(row))
    kwargs = {k: object() for k in row["kwargs"].split()}
    names = STEP5_BY_NAME.get((row["module"], row["function"]))

    def call(n):
        # n positional arguments, or (reordered signature) the first n names of the call as keywords
        if names is None:
            return [object()] * n, kwargs
        assert n <= len(names), f"{_target(row)}: {n} positional arguments; STEP5_BY_NAME lists {len(names)}"
        return [], {**{k: object() for k in names[:n]}, **kwargs}

    for n in _counts(row):
        args, kw = call(n)
        try:
            sig.bind_partial(*args, **kw)
        except TypeError as e:
            pytest.fail(f"{_target(row)}: {n} positional and keywords {sorted(kwargs)} rejected: {e}")
    if "**kwargs" not in row["note"] and "*args" not in row["note"]:
        args, kw = call(max(_counts(row)))
        try:
            sig.bind(*args, **kw)
        except TypeError as e:
            pytest.fail(f"{_target(row)}: a parameter ecg-diagnosis does not pass is now required: {e}")


def _stored_call(name):
    """(args, kwargs) of the smallest stored reference case of `name` that holds its call, or None."""
    for path in sorted((stored_reference.REF_DATA / name).glob("*.mat"), key=lambda p: p.stat().st_size):
        call = stored_reference.load_call(path)
        if call is not None:
            return call
    return None


def _output(row):
    """(the value ecg-diagnosis reads, how it was obtained), or (None, None) without a call."""
    obj = _resolve(row)
    if not callable(obj):
        return obj, "attribute"
    module, name = _target(row)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if (module, name) in CHEAP:
            return CHEAP[(module, name)](obj), "short call"
        call = _stored_call(name)
        if call is not None:
            return obj(*call[0], **call[1]), "stored call"
    return None, None


def _check(out, read):
    """Follow one read of the manifest on `out`; fails when a key, attribute or arity is missing. A read stops (is
    not checked further) at a computed key [?], an optional .get or membership test, and a None value."""
    pos, cur = 0, out
    for m in TOKEN.finditer(read):
        assert m.start() == pos, f"unparsed read {read!r}"
        pos = m.end()
        if cur is None:
            return
        if m["tup"] is not None:
            n = int(m["tup"].lstrip(">="))
            assert isinstance(cur, tuple), f"{read}: a tuple expected, got {type(cur).__name__}"
            assert len(cur) >= n if m["tup"].startswith(">=") else len(cur) == n, f"{read}: {len(cur)} outputs"
        elif m["key"] is not None:
            if m["key"] == "?":
                return
            key = ast.literal_eval(m["key"])
            if isinstance(cur, dict):
                assert key in cur, f"{read}: key {key!r} missing (keys: {sorted(map(str, cur))})"
            else:
                assert isinstance(key, int) and -len(cur) <= key < len(cur), f"{read}: index {key!r} of {cur!r:.80}"
            cur = cur[key]
        elif m["get"] is not None or m["inkey"] is not None:
            assert hasattr(cur, "get") or hasattr(cur, "__contains__"), f"{read}: no mapping"
            key = m["get"] if m["get"] is not None else m["inkey"]
            if key == "?" or not isinstance(cur, dict):
                return
            cur = cur.get(ast.literal_eval(key))
        else:
            attr = m["meth"] or m["attr"]
            assert hasattr(cur, attr), f"{read}: no attribute {attr!r} on {type(cur).__name__}"
            cur = getattr(cur, attr)
    assert pos == len(read), f"unparsed read {read!r}"


@pytest.mark.parametrize("row", ROWS, ids=IDS)
def test_the_outputs_read_are_returned(row):
    reads = [t for t in row["outputs_read"].split() if t not in ("value", "none")]
    key = (row["module"], row["function"])
    out, how = _output(row)
    if how is None:
        assert key in SIGNATURE_ONLY, f"{_target(row)}: no call checks it; add a short call to CHEAP"
        doc = inspect.getdoc(_resolve(row)) or ""
        assert "Returns" in doc, f"{_target(row)}: no documented Returns section"
        for t in reads:
            for k in re.findall(r"\['(\w+)'\]", t):
                assert k in doc, f"{_target(row)}: the key {k!r} read by ecg-diagnosis is not documented"
        return
    assert key not in SIGNATURE_ONLY, f"{key} is checked by a call: remove it from SIGNATURE_ONLY"
    for t in reads:
        _check(out, t)


def test_vcg_construction_needs_its_method_where_vcg_from_12lead_had_a_default():
    """vcg_from_12lead (ecg-diagnosis's staged copy) used the Kors matrix by default and a custom `matrix` whatever
    the method; vcg_construction defaults to the "lead_vectors" method and reads `matrix` with method="matrix" only.
    Both defaults are intentional: ecg-diagnosis passes the method explicitly at step 5
    (ecg_diagnosis_step5_paths.csv). The two behaviors are asserted positively, each with its method set
    explicitly (2026-12-24; this test was an xfail while the defaults differed): the Kors method equals the Kors
    matrix given with method="matrix"; the default is the "lead_vectors" method, which ignores a matrix given
    without method="matrix" and equals the inverse Dower matrix on the 12 leads to its 3-decimal rounding (item 68,
    2026-12-22), and which is not the Kors reconstruction."""
    from oset.ecg.modeling.vcg_construction import INDEPENDENT_LEADS, MATRICES, vcg_construction

    leads = ("I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6")
    ecg = _ecg_0006()
    kors = vcg_construction(ecg, leads, method="kors")
    custom = vcg_construction(ecg, leads, method="matrix", matrix=MATRICES["kors"], matrix_leads=INDEPENDENT_LEADS)
    np.testing.assert_allclose(custom, kors)
    # the default method is "lead_vectors"
    default = vcg_construction(ecg, leads)
    lead_vectors = vcg_construction(ecg, leads, method="lead_vectors")
    np.testing.assert_array_equal(default, lead_vectors)
    # the calls of ecg-diagnosis as written today (measure/vcg.py, no method): the matrix is not used
    as_called = vcg_construction(ecg, leads, matrix=MATRICES["kors"], matrix_leads=INDEPENDENT_LEADS)
    np.testing.assert_array_equal(as_called, lead_vectors)
    # "lead_vectors" equals the inverse Dower matrix up to its 3-decimal rounding: each coefficient within 5e-4, so
    # each output sample within 5e-4 times the sum of the absolute independent-lead samples
    inverse_dower = vcg_construction(ecg, leads, method="inverse_dower")
    indep = np.asarray(ecg)[[leads.index(name) for name in INDEPENDENT_LEADS]]
    bound = 5e-4 * np.sum(np.abs(indep), axis=0)
    assert np.all(np.abs(lead_vectors - inverse_dower) <= bound + 1e-9 * np.max(np.abs(indep)))
    # and it is not the Kors reconstruction (the default of vcg_from_12lead)
    assert not np.allclose(lead_vectors, kors)
