"""The functions from the ecg-diagnosis project (2026) against their stored reference cases.

Every case of ecg_reference_cases.py (deterministic inputs: sample records, signals derived from them and synthetic
signals) is run and its output compared with tests/reference/python_data/<function>/<case>.mat, written by
tests/reference/make_python_reference.py (where the args and outputs come from: python_data/PROVENANCE.md). Every
stored call is also repeated from the file alone (its args and kwargs), which proves that the stored inputs are
complete, as the MATLAB harness needs.
Integers, booleans, strings and the structure of the outputs must match exactly. Floating-point values of the cases
match within RTOL (relative) and ATOL (absolute, in the unit of the output), because the chain that builds the inputs
rounds differently between NumPy/SciPy versions. The stored calls start from the same inputs, so their outputs
match within CALL_RTOL of the largest |expected| of each array; they are bitwise equal in the reference environment
(tests/reference/python_data/PROVENANCE.md).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import inspect
import json
import warnings

import ecg_reference_cases
import pytest
import stored_reference

RTOL = 1e-9     # unitless: relative tolerance of floating-point outputs
ATOL = 1e-6     # output unit (uV, ms, Hz, deg, ...): absolute tolerance of floating-point outputs
# cases whose outputs come from an iterative solver (scipy.optimize.least_squares): (rtol, atol)
SOLVER_TOLERANCE = {("half_gaussian_bounds", "ecg_0006_II_t_nls_to_minimum"): (1e-6, 1e-6)}
# Stored calls: |actual - expected| <= CALL_RTOL * max|expected| + CALL_ATOL per array. The largest difference
# measured between NumPy 2.2.6 / SciPy 1.15.3 and NumPy 2.5.5 / SciPy 1.18.1 is 3.3e-13 of max|expected| (the IIR
# filters of ecg_prefilter_diagnostic); CALL_RTOL leaves a factor 30 for versions not measured.
CALL_RTOL = 1e-11   # unitless, of the largest |expected| of the array
CALL_ATOL = 1e-12   # output unit: for arrays whose expected values are all 0

CASES = ecg_reference_cases.cases()


@pytest.mark.parametrize("func,case,thunk", CASES, ids=[f"{f}/{c}" for f, c, _ in CASES])
def test_stored_reference(func, case, thunk):
    expected = stored_reference.load(stored_reference.REF_DATA / func / f"{case}.mat")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        actual = thunk()
    rtol, atol = SOLVER_TOLERANCE.get((func, case), (RTOL, ATOL))
    stored_reference.compare(actual, expected, rtol=rtol, atol=atol, where=f"{func}/{case}")


def test_every_case_has_a_reference():
    stored = {(p.parent.name, p.stem) for p in stored_reference.REF_DATA.glob("*/*.mat")}
    listed = {(f, c) for f, c, _ in CASES}
    assert stored == listed


def test_every_function_has_cases():
    assert {f for f, _, _ in CASES} == set(ecg_reference_cases.MODULES)


def test_round_trip(tmp_path):
    import numpy as np

    out = ({"a": np.arange(3), 50.0: [1.5, None, "x", True], "b": np.zeros((2, 0))}, np.float64("nan"), 7,
           np.array([[True, False]]), [])
    stored_reference.save(tmp_path / "x.mat", out)
    stored_reference.compare(out, stored_reference.load(tmp_path / "x.mat"))


@pytest.mark.parametrize("func,case,thunk", CASES, ids=[f"{f}/{c}" for f, c, _ in CASES])
def test_stored_call_reproduces_the_output(func, case, thunk):
    path = stored_reference.REF_DATA / func / f"{case}.mat"
    call = stored_reference.load_call(path)
    expected = stored_reference.load(path)
    if call is None:
        assert expected is None, f"{func}/{case}: an output without its call"
        return
    args, kwargs = call
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        actual = ecg_reference_cases.RESOLVE(func)(*args, **kwargs)
    if (func, case) in SOLVER_TOLERANCE:
        rtol, atol = SOLVER_TOLERANCE[(func, case)]
        stored_reference.compare(actual, expected, rtol=rtol, atol=atol, where=f"{func}/{case} (stored call)")
    else:
        stored_reference.compare(actual, expected, rtol=CALL_RTOL, atol=CALL_ATOL, where=f"{func}/{case} (stored call)",
                                 scaled=True)


QRS_WAVE_CASES = sorted((stored_reference.REF_DATA / "qrs_wave_segments").glob("*.mat"))


@pytest.mark.parametrize("path", QRS_WAVE_CASES, ids=[p.stem for p in QRS_WAVE_CASES])
def test_stored_output_belongs_to_the_stored_input(path):
    """The level of qrs_wave_segments is a copy of the input at the QRS onset (level_half_ms 0), so it matches the
    stored input exactly, stored and recomputed, in any environment."""
    import numpy as np

    args, kwargs = stored_reference.load_call(path)
    assert kwargs.get("params") is None and len(args) == 4, f"{path.stem}: a case with other options"
    x, onset = np.asarray(args[0]), args[2]    # the onset is stored as an integer sample index
    assert stored_reference.load(path)["level"] == x[onset]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert ecg_reference_cases.RESOLVE("qrs_wave_segments")(*args, **kwargs)["level"] == x[onset]


def test_record_references_resolve():
    """At least one stored input is a record reference, and it resolves to the unmodified record slice."""
    import scipy.io as sio

    path = stored_reference.REF_DATA / "ecg_prefilter_diagnostic" / "ecg_0006.mat"
    node = json.loads(str(sio.loadmat(path)["args"][0]))["$list"][0]
    assert node == {"record": "ecg_0006", "field": "data", "slice": [[0, 12], [0, 5000]], "kind": "float"}
    args, _ = stored_reference.load_call(path)
    stored_reference.compare(args[0], ecg_reference_cases.record("ecg_0006")["raw"])


def test_index_map_covers_every_function():
    assert set(ecg_reference_cases.INDEX_ARGS) == set(ecg_reference_cases.MODULES)
    assert set(ecg_reference_cases.INDEX_OUTPUTS) == set(ecg_reference_cases.MODULES)


@pytest.mark.parametrize("func", sorted(ecg_reference_cases.MODULES))
def test_index_args_match_the_signature(func):
    """Every listed argument is a parameter, listed both by position and by name with the same sub-path."""
    params = list(inspect.signature(ecg_reference_cases.RESOLVE(func)).parameters)
    stored_reference.check_index_args(func, params, ecg_reference_cases.INDEX_ARGS[func])


@pytest.mark.parametrize("func", sorted(ecg_reference_cases.MODULES))
def test_index_outputs_exist(func):
    """Every listed output path reaches a numeric (or None) node in at least one stored case."""
    outputs = [stored_reference.load(p) for p in sorted((stored_reference.REF_DATA / func).glob("*.mat"))]
    stored_reference.check_index_outputs(func, outputs, ecg_reference_cases.INDEX_OUTPUTS[func])


def test_index_map_file_is_current():
    path = stored_reference.REF_DATA / "index_map.json"
    assert json.loads(path.read_text(encoding="utf-8")) == json.loads(json.dumps(ecg_reference_cases.index_map()))
