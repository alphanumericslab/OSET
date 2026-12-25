"""The ECG measurement functions from ecg-diagnosis (step 3a) against their stored reference cases.

Every case of ecg_measure_reference_cases.py is run and its output compared with
tests/reference/python_data_measure/<function>/<case>.mat. Each file holds the OSET call and its output, bitwise
equal to f(stored args) in the reference environment, and checked against the original ecg_diagnosis.measure
helpers (python_data_measure/PROVENANCE.md). Floating-point values match within RTOL of the largest |expected| of
each array. Before Python 3.12 the built-in sum() of floats is not compensated (Neumaier summation since 3.12), so a
few means differ in the last bits between interpreters. Every stored call is also repeated from the file alone
(its args and kwargs), which proves that the stored inputs are complete, as the MATLAB harness needs; and the index
map is checked against the signatures and the stored outputs. The MATLAB ports will be tested against the same
files.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import inspect
import json

import ecg_measure_reference_cases as cases_module
import numpy as np
import pytest
import stored_reference

# |actual - expected| <= RTOL * max|expected| + ATOL per array. The largest difference measured between Python 3.10
# (NumPy 2.2.6) and Python 3.15 (NumPy 2.5.5) is 1.7e-16 of max|expected| (sum() of ecg_reference_level).
RTOL = 1e-11    # unitless, of the largest |expected| of the array; as test_stored_references.CALL_RTOL
ATOL = 1e-12    # output unit (uV, ms, deg, ...): for arrays whose expected values are all 0
CASES = cases_module.cases()


def _compare(actual, expected, where):
    stored_reference.compare(actual, expected, rtol=RTOL, atol=ATOL, where=where, scaled=True)


@pytest.mark.parametrize("func,case,thunk", CASES, ids=[f"{f}/{c}" for f, c, _ in CASES])
def test_measure_reference(func, case, thunk):
    expected = stored_reference.load(cases_module.REF_DATA / func / f"{case}.mat")
    _compare(thunk(), expected, f"{func}/{case}")


@pytest.mark.parametrize("func,case,thunk", CASES, ids=[f"{f}/{c}" for f, c, _ in CASES])
def test_stored_call_reproduces_the_output(func, case, thunk):
    path = cases_module.REF_DATA / func / f"{case}.mat"
    call = stored_reference.load_call(path)
    assert call is not None, f"{func}/{case}: no stored call"
    args, kwargs = call
    _compare(cases_module.RESOLVE(func)(*args, **kwargs), stored_reference.load(path), f"{func}/{case} (stored call)")


def test_record_references_resolve():
    """The ecg_0006 rows are stored as record references and resolve to the record's rows."""
    import scipy.io as sio

    path = cases_module.REF_DATA / "ecg_wave_area" / "ecg_0006_II_absolute_qrs_zero.mat"
    kwargs = dict(json.loads(str(sio.loadmat(path)["kwargs"][0]))["$dict"])
    assert kwargs["ecg"] == {"record": "ecg_0006", "field": "data", "slice": [1, [0, 5000]], "kind": "float"}
    _, kw = stored_reference.load_call(path)
    stored_reference.compare(kw["ecg"], cases_module.beats()["ecg_0006_II"][0])


def test_index_map_covers_every_function():
    assert set(cases_module.INDEX_ARGS) == set(cases_module.MODULES)
    assert set(cases_module.INDEX_OUTPUTS) == set(cases_module.MODULES)


@pytest.mark.parametrize("func", sorted(cases_module.MODULES))
def test_index_args_match_the_signature(func):
    params = list(inspect.signature(cases_module.RESOLVE(func)).parameters)
    stored_reference.check_index_args(func, params, cases_module.INDEX_ARGS[func])


@pytest.mark.parametrize("func", sorted(cases_module.MODULES))
def test_index_outputs_exist(func):
    outputs = [stored_reference.load(p) for p in sorted((cases_module.REF_DATA / func).glob("*.mat"))]
    stored_reference.check_index_outputs(func, outputs, cases_module.INDEX_OUTPUTS[func])


def test_index_map_file_is_current():
    path = cases_module.REF_DATA / "index_map.json"
    assert json.loads(path.read_text(encoding="utf-8")) == json.loads(json.dumps(cases_module.index_map()))


def test_every_case_has_a_reference():
    stored = {(p.parent.name, p.stem) for p in cases_module.REF_DATA.glob("*/*.mat")}
    assert stored == {(f, c) for f, c, _ in CASES}


def test_every_function_has_cases():
    assert {f for f, _, _ in CASES} == set(cases_module.MODULES)


def test_errors():
    from oset.ecg.features import (
        ecg_axis_angle,
        ecg_frontal_axis,
        ecg_qrs_wave_labels,
        ecg_reference_level,
        ecg_wave_amplitude,
        ecg_wave_area,
        ecg_wave_peaks,
        ecg_wave_point,
        ecg_wave_slope,
        ecg_wave_timing,
        qt_correction,
    )
    from oset.ecg.rhythm import (
        ecg_rate,
        p_qrs_pairing,
        rhythm_regularity,
        rhythm_repeat_period,
        rhythm_runs,
        rr_interval_series,
    )
    x = np.zeros(10)
    for call in (lambda: qt_correction(400, 800, "x"), lambda: ecg_reference_level(x, 500.0, 1, kind="x"),
                 lambda: ecg_wave_amplitude(x, 500.0, 1, kind="x"),
                 lambda: ecg_wave_amplitude(x, 500.0, 1, rr_fraction=0.1),
                 lambda: ecg_wave_area(x, 500.0, 1, 2, mode="x"), lambda: ecg_wave_slope(x, 500.0, 1, 2, kind="angle"),
                 lambda: ecg_wave_slope(None, 500.0, 1, 2), lambda: ecg_wave_timing(500.0, 1, kind="x"),
                 lambda: ecg_wave_timing(500.0, 1), lambda: ecg_wave_point(500.0, 1, kind="fraction"),
                 lambda: ecg_wave_point(500.0, 1, 2, kind="extreme_index"),
                 lambda: ecg_frontal_axis(1, 1, lead_a="V1"),
                 lambda: ecg_frontal_axis(1, 1, lead_a="aVF", lead_b="aVF"),
                 lambda: ecg_axis_angle(1, kind="x"), lambda: ecg_axis_angle(1, kind="difference"),
                 lambda: ecg_qrs_wave_labels(x, 500.0, 1, 5, qs_as="x"),
                 lambda: ecg_wave_peaks(x, 500.0, 1, 5, sign=0), lambda: rr_interval_series([1, 2], 500.0, kind="x"),
                 lambda: rr_interval_series([1, 2], None), lambda: ecg_rate([1, 2], None, kind="count"),
                 lambda: rr_interval_series([1, 2, 3], 500.0, kind="rr_ratio", window=0),
                 lambda: p_qrs_pairing([1], [3], None, 0, 10), lambda: rhythm_regularity([1, 2], None, None),
                 lambda: rhythm_repeat_period([1.0], 1.0, 0), lambda: rhythm_runs([True], kind="x"),
                 lambda: rhythm_runs([True], kind="repeating", period=1), lambda: rhythm_runs([True], kind="followed_by")):
        with pytest.raises(ValueError):
            call()
    with pytest.raises(ValueError, match="fs"):
        rr_interval_series([1, 2], None)
    with pytest.raises(ValueError, match="mm_per_mv"):
        ecg_wave_slope(x, 500.0, 1, 2, kind="angle")
    with pytest.raises(TypeError):
        ecg_wave_area(x, 500.0, "abc", 5)


def test_zero_span_rate_is_nan():
    from oset.ecg.rhythm import ecg_rate
    assert np.isnan(ecg_rate([5.0, 5.0], 500.0, kind="count"))


def test_shapes_and_orientation():
    from oset.ecg.features import ecg_wave_amplitude, ecg_wave_point, ecg_wave_timing, qt_correction
    from oset.ecg.rhythm import ecg_rate
    assert qt_correction([[400.0], [380.0]], [800.0, 1200.0]).shape == (2, 2)
    assert ecg_wave_timing(500.0, np.zeros((2, 3)), np.ones((2, 3))).shape == (2, 3)
    assert ecg_wave_point(500.0, np.zeros((3, 1)), kind="shift", ms=10.0).shape == (3, 1)
    assert ecg_rate(np.full((2, 2), 800.0)).shape == (2, 2)
    beat = np.sin(np.linspace(0, 3, 50))
    for x in (beat, beat[None, :], beat[:, None]):       # a row, a column or a vector: one lead
        assert ecg_wave_amplitude(x, 500.0, 10, 40, kind="extreme") == ecg_wave_amplitude(beat, 500.0, 10, 40,
                                                                                           kind="extreme")
