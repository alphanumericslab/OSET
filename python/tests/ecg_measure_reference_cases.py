"""Reference cases of the ECG measurement functions from the ecg-diagnosis project (2026, step 3a): the harness.

The functions (oset.ecg.features: qt_correction, ecg_wave_amplitude, ecg_wave_area, ecg_wave_slope,
ecg_reference_level, ecg_frontal_axis, ecg_axis_angle, ecg_wave_point, ecg_qrs_wave_labels, ecg_wave_peaks,
ecg_wave_timing; oset.ecg.rhythm: rr_interval_series, ecg_rate, p_qrs_pairing, rhythm_regularity,
rhythm_repeat_period, rhythm_runs) are the numeric core of ecg_diagnosis/measure/. Each case is a deterministic call
by keyword arguments: the inputs are synthetic beats (sums of Gaussian pulses at 500 Hz, in uV, with an RSR'
complex, a notched R wave and a biphasic T wave; stored in tests/reference/python_data_measure/synthetic_beats.mat),
record ecg_0006 of datasets/sample-data (a PTB-XL 12-lead ECG at 500 Hz, in uV) with fixed points, and fixed beat
lists.

API (the same as ecg_reference_cases, whose run_case it shares):
    MODULES            function name -> the oset module that defines it.
    RESOLVE(name)      the function itself; replaced to run the cases on another implementation.
    fn(name)           RESOLVE(name), wrapped (ecg_reference_cases.recording) so that run_case records its call.
    cases()            [(function, case name, thunk)]: every case; a thunk takes no argument and calls
                       fn(function)(**kwargs).
    case_kwargs()      [(function, case name, kwargs)]: the same cases as keyword arguments, with the bookkeeping
                       keys "ref_name" and "points" of the named reference levels (read by the generator of the
                       outputs, which rebuilds those levels with the original helpers).
    INDEX_ARGS, INDEX_OUTPUTS, index_map()
                       which inputs and outputs are 0-based indexes (grammar and kinds: ecg_reference_cases),
                       exported to tests/reference/python_data_measure/index_map.json.
The expected outputs were computed by the original ecg_diagnosis.measure helpers (their Meas values; the generator
make_measure_reference.py is kept outside OSET, since OSET code never imports ecg_diagnosis) and stored in
tests/reference/python_data_measure/<function>/<case>.mat (format: stored_reference.py);
make_measure_calls.py (OSET development tools) then adds to every file the call of its OSET case (args, kwargs; ecg_0006 rows
as record references) and writes the index map. python/tests/unit/test_ecg_measure_references.py compares the OSET
functions with the stored outputs and repeats every stored call from the file alone. Indexes are 0-based here.

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import functools
import importlib
import math
from pathlib import Path

import numpy as np
import scipy.io as sio

SAMPLES = Path(__file__).resolve().parents[2] / "datasets" / "sample-data"
REF_DATA = Path(__file__).resolve().parents[2] / "tests" / "reference" / "python_data_measure"
INPUTS = REF_DATA / "synthetic_beats.mat"  # the stored synthetic beats (write_inputs)
FS = 500.0  # Hz: sampling frequency of the synthetic beats and of ecg_0006
N_BEAT = 800  # samples: length of a synthetic beat (1.6 s at 500 Hz)

MODULES = {
    "qt_correction": "oset.ecg.features", "ecg_wave_amplitude": "oset.ecg.features",
    "ecg_wave_area": "oset.ecg.features", "ecg_wave_slope": "oset.ecg.features", "ecg_reference_level": "oset.ecg.features",
    "ecg_frontal_axis": "oset.ecg.features", "ecg_axis_angle": "oset.ecg.features",
    "ecg_wave_point": "oset.ecg.features", "ecg_rate": "oset.ecg.rhythm", "p_qrs_pairing": "oset.ecg.rhythm",
    "rhythm_regularity": "oset.ecg.rhythm", "rhythm_repeat_period": "oset.ecg.rhythm",
    "ecg_qrs_wave_labels": "oset.ecg.features", "ecg_wave_peaks": "oset.ecg.features",
    "ecg_wave_timing": "oset.ecg.features", "rr_interval_series": "oset.ecg.rhythm", "rhythm_runs": "oset.ecg.rhythm",
}


# Which inputs and outputs are 0-based indexes (the grammar, kinds and conditions are those of
# ecg_reference_cases). A reference level `ref` given as the line (v0, t0, slope) of ecg_reference_level holds the
# sample index t0 at position 1 (a constant or None has no such position). Conditions: ecg_rate's `x` holds event
# times (sample indexes) only with kind "count", and ecg_wave_slope's `start` and `end` are a rise and a run (ms)
# when `ecg` is None. The beat counts and periods of the rhythm functions are counts, not indexes.
def _ix(args=(), kwargs=(), conditions=None, **kinds):
    import ecg_reference_cases

    return ecg_reference_cases._ix(args, kwargs, conditions, **kinds)


INDEX_ARGS = {
    "qt_correction": _ix(),
    "ecg_wave_amplitude": _ix([2, 3, "5/1"], ["start", "end", "ref/1"]),
    "ecg_wave_area": _ix([2, 3, "5/1"], ["start", "end", "ref/1"]),
    "ecg_wave_slope": _ix([2, 3], ["start", "end"],
                          conditions={loc: {"param": "ecg", "not": None, "default": None}
                                      for loc in ("2", "3", "start", "end")}),
    "ecg_reference_level": _ix([2, 3], ["start", "end"]),
    "ecg_frontal_axis": _ix(),
    "ecg_axis_angle": _ix(),
    "ecg_wave_point": _ix([1, 2, "9/1"], ["start", "end", "ref/1"]),
    "ecg_rate": _ix([0], ["x"], conditions={loc: {"param": "kind", "equals": "count", "default": "interval"}
                                            for loc in ("0", "x")}),
    "p_qrs_pairing": _ix([0, 1], ["p_times", "qrs_times"]),
    "rhythm_regularity": _ix([0, 1], ["r_peaks", "atrial_peaks"]),
    "rhythm_repeat_period": _ix(),
    "ecg_qrs_wave_labels": _ix([2, 3, "5/1"], ["onset", "offset", "ref/1"]),
    "ecg_wave_peaks": _ix([2, 3, "5/1"], ["start", "end", "ref/1"]),
    "ecg_wave_timing": _ix([1, 2, 4], ["start", "end", "origin"]),
    "rr_interval_series": _ix([0, 3], ["x", "y"]),
    "rhythm_runs": _ix([4, "7/0"], ["index", "runs/0"], **{"4": "position", "index": "position",
                                                          "7__0": "position", "runs__0": "position"}),
}

INDEX_OUTPUTS = {
    "qt_correction": {},
    "ecg_wave_amplitude": {},
    "ecg_wave_area": {},
    "ecg_wave_slope": {},
    "ecg_reference_level": {"1": "sample"},       # t0 of a line (kind "line")
    "ecg_frontal_axis": {},
    "ecg_axis_angle": {},
    "ecg_wave_point": {"": "sample"},
    "ecg_rate": {},
    "p_qrs_pairing": {"p_per_rr_beat": "position", "p_of_beat": "position", "pr_beat": "position",
                      "unpaired_p": "position", "beats_without_p": "position"},
    "rhythm_regularity": {},
    "rhythm_repeat_period": {},
    "ecg_qrs_wave_labels": {"onset": "sample", "peak": "sample", "offset": "sample"},
    "ecg_wave_peaks": {"1": "sample"},
    "ecg_wave_timing": {},
    "rr_interval_series": {"1": "position"},
    "rhythm_runs": {"0": "position"},
}


def index_map():
    """The index map as written to index_map.json: {"args": INDEX_ARGS, "outputs": INDEX_OUTPUTS}."""
    return {"args": INDEX_ARGS, "outputs": INDEX_OUTPUTS}


def _resolve_oset(name):
    return getattr(importlib.import_module(MODULES[name]), name)


RESOLVE = _resolve_oset     # replaced to run the cases on another implementation


def fn(name):
    """Function `name` of the implementation in use, wrapped so that ecg_reference_cases.run_case records its call."""
    import ecg_reference_cases

    return ecg_reference_cases.recording(name, RESOLVE(name))


def _gauss(n, pulses):
    """Sum of Gaussian pulses (centre sample, width in samples, amplitude uV) on n samples, plus 0.0."""
    k = np.arange(n, dtype=float)
    x = np.zeros(n)
    for c, w, a in pulses:
        x += a * np.exp(-0.5 * ((k - c) / w) ** 2)
    return x


def synthetic_beats():
    """The synthetic beats, computed: name -> (samples in uV, points). Run once by write_inputs(); the cases read
    the stored samples (INPUTS), so that they do not depend on the exp() of the NumPy version."""
    out = {}
    # a normal beat: P, Q, R, S, an elevated ST, an upright T
    x = _gauss(N_BEAT, [(150, 12, 140.0), (243, 4, -110.0), (255, 5, 1300.0), (268, 5, -380.0), (300, 30, 90.0),
                        (390, 32, 320.0)]) + 20.0
    out["normal"] = (x, {"pon": 115.0, "poff": 186.5, "qrson": 232.0, "r": 255.0, "qrsoff": 279.25, "ton": 330.0,
                         "t": 390.0, "toff": 470.0})
    # RSR' with a notched R and a biphasic (+/-) T on a sloping baseline
    x = _gauss(N_BEAT, [(150, 10, 110.0), (250, 4, 700.0), (258, 2.5, -90.0), (264, 3, 650.0), (276, 4, -420.0),
                        (290, 4, 380.0), (385, 25, 260.0), (440, 22, -200.0)]) + np.linspace(-30.0, 45.0, N_BEAT)
    out["rsr"] = (x, {"pon": 118.0, "poff": 180.0, "qrson": 240.0, "r": 250.0, "qrsoff": 300.5, "ton": 340.0,
                      "t": 385.0, "toff": 495.0})
    # a QS complex with an inverted T
    x = _gauss(N_BEAT, [(150, 12, -80.0), (255, 7, -900.0), (290, 20, -60.0), (390, 30, -250.0)])
    out["qs"] = (x, {"pon": 115.0, "poff": 185.0, "qrson": 236.0, "r": 255.0, "qrsoff": 276.0, "ton": 320.0,
                     "t": 390.0, "toff": 470.0})
    return out


def write_inputs():
    """Store the synthetic beats in INPUTS (variables named after the beats, samples in uV)."""
    sio.savemat(INPUTS, {k: v[0] for k, v in synthetic_beats().items()}, do_compression=True, oned_as="row")


@functools.cache
def beats():
    """name -> (lead samples in uV, points: dict of 0-based sample indexes, fractional where chosen)."""
    stored = sio.loadmat(INPUTS)
    out = {k: (stored[k].ravel().astype(float), p) for k, (_, p) in synthetic_beats().items()}
    rec = sio.loadmat(SAMPLES / "ecg_0006.mat")["data"].astype(float)  # 1000 per mV: uV
    pts = {"pon": 940.0, "poff": 990.0, "qrson": 1015.0, "r": 1039.0, "qrsoff": 1070.5, "ton": 1120.0, "t": 1160.3,
           "toff": 1225.0}
    out["ecg_0006_II"] = (rec[1], pts)
    out["ecg_0006_V1"] = (rec[6], pts)
    return out


# fixed beat lists (0-based samples at 500 Hz): R peaks of ecg_0006 lead II, and a synthetic record with premature
# beats every second beat for a stretch (bigeminy), a pause and P waves (one blocked)
ECG_0006_R = [113.0, 575.0, 1039.0, 1502.0, 1967.0, 2439.0, 2915.0, 3397.0, 3867.0, 4325.0, 4805.0]
SYN_R = [100.0, 500.0, 900.0, 1180.0, 1700.0, 1980.0, 2500.0, 2780.0, 3300.0, 3700.0, 4400.0, 4800.0]
SYN_P = [20.0, 420.0, 820.0, 1100.0, 1300.0, 1620.0, 1900.0, 2420.0, 2700.0, 3220.0, 3620.0, 4320.0, 4720.0]
SYN_PON = [10.0, 410.0, float("nan"), 1090.0, 1610.0, 1890.0, 2410.0, 2690.0, 3210.0, 3610.0, 4310.0, 4710.0]
SYN_QRSON = [90.0, 491.0, 891.0, 1171.0, 1690.0, 1971.0, 2490.0, 2771.0, 3290.0, 3690.0, 4391.0, 4790.0]
PREMATURE = [False, False, False, True, False, True, False, True, False, False, False, False]
PR_LENGTHENING = [150.0, 160.0, 175.0, 190.0, 210.0, 150.0, 150.0, 160.0, 170.0]


def _beat_cases(kw_list):
    """(case suffix, kwargs) per beat for every kwargs maker in kw_list: maker(points) -> (suffix, kwargs)."""
    out = []
    for name, (x, p) in beats().items():
        for make in kw_list:
            suffix, kw = make(p)
            out.append((f"{name}_{suffix}", {"ecg": x, "fs": FS, **kw}))
    return out


def _level_line(x, p, a="pon", b="qrson"):
    from oset.ecg.features import ecg_reference_level
    return ecg_reference_level(x, FS, p[a], p[b], kind="line")


def cases():
    """[(function, case name, thunk)]: every case; the thunk calls the function with the case's keyword arguments
    (without the bookkeeping keys)."""
    return [(f, c, functools.partial(_run, f, kw)) for f, c, kw in case_kwargs()]


def _run(func, kw):
    return fn(func)(**{k: v for k, v in kw.items() if k not in ("ref_name", "points")})


def case_kwargs():
    """[(function, case name, kwargs)], with the bookkeeping keys of the named reference levels."""
    out = []
    nan = float("nan")
    # ---------------------------------------------------------------- qt_correction
    for m in ("bazett", "fridericia", "framingham", "hodges"):
        for q, r in ((400.0, 800.0), (372.5, 1003.0), (450.0, 612.0), (400.0, 0.0), (nan, 800.0)):
            out.append(("qt_correction", f"{m}_{q:g}_{r:g}", {"qt_ms": q, "rr_ms": r, "method": m}))
        out.append(("qt_correction", f"{m}_vector", {"qt_ms": [400.0, 380.0, 420.0], "rr_ms": [800.0, 1200.0, 650.0],
                                                      "method": m}))
    # ---------------------------------------------------------------- ecg_reference_level
    out += [("ecg_reference_level", c, kw) for c, kw in _beat_cases([
        lambda p: ("point_qrson", {"start": p["qrson"]}),
        lambda p: ("point_qrsoff_plus60", {"start": p["qrsoff"], "kind": "point", "offset_ms": 60.0}),
        lambda p: ("mean_pr", {"start": p["poff"], "end": p["qrson"], "kind": "mean"}),
        lambda p: ("median_pr", {"start": p["poff"], "end": p["qrson"], "kind": "median"}),
        lambda p: ("median_tp", {"start": p["toff"], "end": p["toff"] + 81.0, "kind": "median"}),
        lambda p: ("line_pon_qrson", {"start": p["pon"], "end": p["qrson"], "kind": "line"}),
        lambda p: ("mean_reversed", {"start": p["qrson"], "end": p["poff"], "kind": "mean"}),
        lambda p: ("point_outside", {"start": 1e6}),
    ])]
    # ---------------------------------------------------------------- ecg_wave_amplitude
    def amp_makers():
        return [
            lambda p: ("value_r", {"start": p["r"], "ref": None}),
            lambda p: ("value_j80_ref_qrson", {"start": p["qrsoff"], "offset_ms": 80.0, "ref": "qrson"}),
            lambda p: ("value_j_rr16", {"start": p["qrsoff"], "rr_fraction": 1.0 / 16.0, "rr_ms": 860.0, "ref": "pr"}),
            lambda p: ("fraction_st_mid", {"start": p["qrsoff"], "end": p["ton"], "kind": "fraction", "ref": "line"}),
            lambda p: ("difference_st", {"start": p["qrsoff"], "end": p["ton"], "kind": "difference"}),
            lambda p: ("extreme_abs_qrs", {"start": p["qrson"], "end": p["qrsoff"], "kind": "extreme", "ref": "qrson"}),
            lambda p: ("extreme_max_t", {"start": p["ton"], "end": p["toff"], "kind": "extreme", "extreme": "max",
                                         "ref": "line"}),
            lambda p: ("extreme_min_qrs", {"start": p["qrson"], "end": p["qrsoff"], "kind": "extreme",
                                           "extreme": "min"}),
            lambda p: ("extreme_index_t", {"start": p["ton"], "end": p["toff"], "kind": "extreme_index",
                                           "ref": "qrson"}),
            lambda p: ("peak_to_peak_qrs", {"start": p["qrson"], "end": p["qrsoff"], "kind": "peak_to_peak"}),
            lambda p: ("mean_st", {"start": p["qrsoff"], "end": p["ton"], "kind": "mean", "ref": "pr"}),
            lambda p: ("mean_point", {"start": p["qrsoff"], "end": p["qrsoff"], "kind": "mean", "ref": "pr"}),
            lambda p: ("chord_st_mid", {"start": p["qrsoff"], "end": p["toff"], "kind": "chord_deviation",
                                        "fraction": 0.375}),
            lambda p: ("value_missing", {"start": nan}),
            lambda p: ("extreme_reversed", {"start": p["qrsoff"], "end": p["qrson"], "kind": "extreme"}),
        ]
    for c, kw in _beat_cases(amp_makers()):
        out.append(("ecg_wave_amplitude", c, kw))
    # ---------------------------------------------------------------- ecg_wave_area
    for c, kw in _beat_cases([
        lambda p, m=m, r=r: (f"{m}_qrs_{r or 'zero'}", {"start": p["qrson"], "end": p["qrsoff"], "mode": m, "ref": r})
        for m in ("signed", "absolute", "positive", "negative") for r in (None, "qrson")
    ] + [
        lambda p: ("signed_t_line", {"start": p["ton"], "end": p["toff"], "ref": "line"}),
        lambda p: ("signed_fractional", {"start": p["qrson"] + 0.3, "end": p["qrsoff"] + 0.6, "ref": "pr"}),
        lambda p: ("nan_bound", {"start": nan, "end": p["qrsoff"]}),
        lambda p: ("nan_ref", {"start": p["qrson"], "end": p["qrsoff"], "ref": nan}),
        lambda p: ("absent_wave", {"start": nan, "end": nan, "absent": True}),
        lambda p: ("absent_wave_value", {"start": nan, "end": nan, "absent": True, "absent_value": -1.5}),
        lambda p: ("outside", {"start": p["qrson"], "end": 1e6}),
    ]):
        out.append(("ecg_wave_area", c, kw))
    # ---------------------------------------------------------------- ecg_wave_slope
    for c, kw in _beat_cases([
        lambda p: ("slope_st", {"start": p["qrsoff"], "end": p["ton"]}),
        lambda p: ("slope_upstroke", {"start": p["qrson"], "end": p["r"]}),
        lambda p: ("angle_st", {"start": p["qrsoff"], "end": p["ton"], "kind": "angle", "mm_per_mv": 10.0,
                                "mm_per_s": 25.0, "amplitude_per_mv": 1000.0}),
        lambda p: ("angle_backwards", {"start": p["ton"], "end": p["qrsoff"], "kind": "angle", "mm_per_mv": 10.0,
                                       "mm_per_s": 50.0, "amplitude_per_mv": 1000.0}),
        lambda p: ("slope_coincide", {"start": p["r"], "end": p["r"]}),
    ]):
        out.append(("ecg_wave_slope", c, kw))
    for rise, run in ((150.0, 40.0), (-320.0, 80.0), (100.0, -60.0), (100.0, 0.0)):
        out.append(("ecg_wave_slope", f"paper_{rise:g}_{run:g}",
                    {"ecg": None, "fs": FS, "start": rise, "end": run, "kind": "angle", "mm_per_mv": 10.0,
                     "mm_per_s": 25.0, "amplitude_per_mv": 1000.0}))
    # ---------------------------------------------------------------- ecg_wave_timing
    for kind, kw in (("duration", {"start": 232.0, "end": 279.25}), ("duration", {"start": 279.25, "end": 232.0}),
                     ("time_of", {"start": 255.0, "origin": 115.0}), ("time_of", {"start": 1039.0}),
                     ("shift", {"start": 279.25, "ms": 80.0}),
                     ("shift", {"start": 279.25, "ms": 20.0, "rr_fraction": 1.0 / 16.0, "rr_ms": 860.0}),
                     ("fraction_point", {"start": 279.25, "end": 470.0, "fraction": 0.25}),
                     ("duration", {"start": nan, "end": 300.0})):
        for fs in (FS, 257.3):
            case = f"{kind}_{'_'.join(f'{v:g}' for v in kw.values())}_{fs:g}"
            out.append(("ecg_wave_timing", case, {"fs": fs, "kind": kind, **kw}))
    # ---------------------------------------------------------------- axes
    amps = ((800.0, 300.0), (-200.0, 900.0), (500.0, -700.0), (0.0, 0.0), (5.0, -3.0), (-400.0, -10.0))
    for la, lb in (("I", "aVF"), ("I", "II"), ("II", "III"), ("aVL", "aVR"), ("III", "aVL")):
        for a, b in amps:
            out.append(("ecg_frontal_axis_from_amplitudes", f"{la}_{lb}_{a:g}_{b:g}",
                        {"a": a, "b": b, "lead_a": la, "lead_b": lb}))
    for a, b in amps:
        out.append(("ecg_frontal_axis_from_amplitudes", f"plain_m90_{a:g}_{b:g}",
                    {"a": a, "b": b, "augmented_gain": 1.0, "low": -90.0, "include_low": True, "zero_tol": 6.0}))
    for ang in (-180.0, 180.0, 540.0, -90.0, 269.99, 270.0, 0.0):
        for low, inc in ((-180.0, False), (-90.0, True), (0.0, True)):
            out.append(("ecg_axis_angle", f"normalize_{ang:g}_{low:g}_{inc}",
                        {"a": ang, "kind": "normalize", "low": low, "include_low": inc}))
    for a, b in ((350.0, 10.0), (-170.0, 170.0), (30.0, 250.0), (90.0, -90.0)):
        out.append(("ecg_axis_angle", f"separation_{a:g}_{b:g}", {"a": a, "b": b, "kind": "separation"}))
        out.append(("ecg_axis_angle", f"difference_{a:g}_{b:g}", {"a": a, "b": b, "kind": "difference"}))
    for name, est, dev in (("near_zero", [350.0, 10.0, 5.0], None), ("with_nan", [60.0, nan, 80.0], None),
                           ("cancel", [0.0, 180.0], None), ("disagree", [0.0, 100.0], 30.0),
                           ("agree", [40.0, 55.0, 47.0], 30.0), ("all_nan", [nan], None)):
        out.append(("ecg_axis_angle", f"circular_mean_{name}",
                    {"a": est, "kind": "circular_mean", "max_deviation_deg": dev}))
    # ---------------------------------------------------------------- ecg_qrs_wave_labels
    for c, kw in _beat_cases([
        lambda p: ("qrs_zero", {"onset": p["qrson"], "offset": p["qrsoff"]}),
        lambda p: ("qrs_ref_qrson", {"onset": p["qrson"], "offset": p["qrsoff"], "ref": "qrson"}),
        lambda p: ("qrs_min_amp", {"onset": p["qrson"], "offset": p["qrsoff"], "ref": "qrson", "min_amp": 50.0,
                                   "min_dur_ms": 6.0, "min_area": 100.0}),
        lambda p: ("qrs_nojoin", {"onset": p["qrson"], "offset": p["qrsoff"], "ref": "qrson", "min_amp": 50.0,
                                  "join": False, "qs_as": "Q"}),
        lambda p: ("qrs_terminal", {"onset": p["qrson"], "offset": p["qrsoff"], "ref": "pr", "terminal_return": 80.0,
                                    "zero_tol": 2.0}),
        lambda p: ("t_wave", {"onset": p["ton"], "offset": p["toff"], "kind": "wave", "name": "T", "ref": "line",
                              "min_amp": 20.0}),
        lambda p: ("p_wave", {"onset": p["pon"], "offset": p["poff"], "kind": "wave", "name": "P", "ref": "pon"}),
        lambda p: ("nan_bound", {"onset": nan, "offset": p["qrsoff"]}),
        lambda p: ("absent_qrs", {"onset": nan, "offset": nan, "absent": True}),
        lambda p: ("absent_t", {"onset": nan, "offset": nan, "kind": "wave", "name": "T", "absent": True}),
        lambda p: ("outside", {"onset": p["qrson"], "offset": 1e6}),
    ]):
        out.append(("ecg_qrs_wave_labels", c, kw))
    # ---------------------------------------------------------------- ecg_wave_peaks
    for c, kw in _beat_cases([
        lambda p: ("qrs_up", {"start": p["qrson"], "end": p["qrsoff"], "ref": "qrson"}),
        lambda p: ("qrs_up_dip", {"start": p["qrson"], "end": p["qrsoff"], "ref": "qrson", "min_dip": 100.0}),
        lambda p: ("qrs_down", {"start": p["qrson"], "end": p["qrsoff"], "sign": -1, "ref": "qrson"}),
        lambda p: ("t_up", {"start": p["ton"], "end": p["toff"], "ref": "line", "min_dip": 5.0}),
        lambda p: ("nan_bound", {"start": nan, "end": p["qrsoff"]}),
        lambda p: ("absent_wave", {"start": nan, "end": nan, "absent": True}),
    ]):
        out.append(("ecg_wave_peaks", c, kw))
    # ---------------------------------------------------------------- rr_interval_series
    out += [
        ("rr_interval_series", "rr_ecg_0006", {"x": ECG_0006_R, "fs": FS}),
        ("rr_interval_series", "rr_syn_keep", {"x": SYN_R, "fs": FS, "keep": [not b for b in PREMATURE]}),
        ("rr_interval_series", "events_pp", {"x": SYN_P, "fs": FS, "kind": "events"}),
        ("rr_interval_series", "beat_pr", {"x": SYN_PON, "fs": FS, "kind": "beat", "y": SYN_QRSON}),
        ("rr_interval_series", "beat_pr_keep", {"x": SYN_PON, "fs": FS, "kind": "beat", "y": SYN_QRSON,
                                                "keep": [i % 3 != 1 for i in range(len(SYN_PON))]}),
        ("rr_interval_series", "rate_scalar", {"x": 812.0, "fs": FS, "kind": "rate"}),
        ("rr_interval_series", "rate_vector", {"x": [600.0, 1000.0, 0.0, nan], "fs": FS, "kind": "rate"}),
        ("rr_interval_series", "rate_from_count_ecg_0006", {"x": ECG_0006_R, "fs": FS, "kind": "rate_from_count"}),
        ("rr_interval_series", "rate_from_count_one", {"x": [100.0], "fs": FS, "kind": "rate_from_count"}),
        ("rr_interval_series", "p_per_rr", {"x": SYN_P, "fs": None, "kind": "p_per_rr", "y": SYN_R}),
        ("rr_interval_series", "p_to_qrs", {"x": SYN_P, "fs": FS, "kind": "p_to_qrs", "y": SYN_QRSON,
                                            "min_pr_ms": 120.0, "max_pr_ms": 220.0}),
        ("rr_interval_series", "p_to_qrs_narrow", {"x": SYN_P, "fs": FS, "kind": "p_to_qrs", "y": SYN_R,
                                                   "min_pr_ms": 155.0, "max_pr_ms": 165.0}),
        ("rr_interval_series", "rate_regularity_syn", {"x": SYN_R, "fs": FS, "kind": "rate_regularity", "y": SYN_P}),
        ("rr_interval_series", "rate_regularity_ecg_0006", {"x": ECG_0006_R, "fs": FS, "kind": "rate_regularity",
                                                           "y": None}),
        ("rr_interval_series", "rate_regularity_two_p", {"x": SYN_R[:4], "fs": FS, "kind": "rate_regularity",
                                                         "y": SYN_P[:2]}),
    ]
    for which in ("preceding", "following"):
        for ref in ("previous", "mean_before", "median_before", "mean_all", "median_all"):
            for window in (None, 3):
                if window and not ref.endswith("_before"):
                    continue
                out.append(("rr_interval_series", f"rr_ratio_{which}_{ref}_{window}",
                            {"x": SYN_R, "fs": FS, "kind": "rr_ratio", "which": which, "reference": ref,
                             "window": window, "keep": [not b for b in PREMATURE]}))
    # ---------------------------------------------------------------- rhythm_runs
    flags = PREMATURE
    flags2 = [False, True, True, False, True, True, True, False, False, True]
    out += [
        ("rhythm_runs", "runs", {"x": flags2}),
        ("rhythm_runs", "count", {"x": flags2, "kind": "count"}),
        ("rhythm_runs", "count_runs_2_2", {"x": flags2, "kind": "count_runs", "min_len": 2, "max_len": 2}),
        ("rhythm_runs", "count_runs_2_none", {"x": flags2, "kind": "count_runs", "min_len": 2}),
        ("rhythm_runs", "longest_run", {"x": flags2, "kind": "longest_run"}),
        ("rhythm_runs", "longest_run_none", {"x": [False, False], "kind": "longest_run"}),
        ("rhythm_runs", "repeating_bigeminy", {"x": flags, "kind": "repeating", "period": 2}),
        ("rhythm_runs", "repeating_cycles", {"x": flags, "kind": "repeating_cycles", "period": 2}),
        ("rhythm_runs", "repeating_stretches_min2", {"x": flags, "kind": "repeating_stretches", "period": 2,
                                                     "min_cycles": 2}),
        ("rhythm_runs", "longest_repeating", {"x": flags, "kind": "longest_repeating", "period": 2}),
        ("rhythm_runs", "repeating_trigeminy", {"x": [False, False, True] * 4 + [False], "kind": "repeating",
                                                "period": 3}),
        ("rhythm_runs", "monotone_up", {"x": PR_LENGTHENING, "kind": "monotone"}),
        ("rhythm_runs", "monotone_up_tol", {"x": PR_LENGTHENING, "kind": "monotone", "tol": 12.0}),
        ("rhythm_runs", "monotone_down_gap", {"x": [200.0, 180.0, 170.0, 160.0, 150.0], "kind": "monotone",
                                              "increasing": False, "index": [1, 2, 3, 5, 6]}),
        ("rhythm_runs", "followed_by", {"x": [False] * 5 + [True] + [False] * 3 + [True], "kind": "followed_by",
                                        "runs": ([0, 7], [5, 2])}),
        ("rhythm_runs", "count_followed_by", {"x": [False] * 5 + [True] + [False] * 3 + [True],
                                              "kind": "count_followed_by", "runs": ([0, 7], [5, 2])}),
        ("rhythm_runs", "longest_followed_by", {"x": [False] * 5 + [True] + [False] * 3 + [True],
                                                "kind": "longest_followed_by", "runs": ([0, 7], [5, 2])}),
        ("rhythm_runs", "repeat_period_const", {"x": [800.0, 805.0, 798.0, 801.0], "kind": "repeat_period",
                                                "tol": 10.0, "max_period": 3, "min_cycles": 2}),
        ("rhythm_runs", "repeat_period_alt", {"x": [600.0, 1000.0, 605.0, 995.0, 598.0, 1002.0],
                                              "kind": "repeat_period", "tol": 10.0, "max_period": 3, "min_cycles": 2}),
        ("rhythm_runs", "repeat_period_none", {"x": [600.0, 700.0, 900.0, 650.0], "kind": "repeat_period",
                                               "tol": 10.0, "max_period": 2, "min_cycles": 2}),
        ("rhythm_runs", "repeat_period_default_cycles", {"x": [600.0, 1000.0, 605.0], "kind": "repeat_period",
                                                         "tol": 10.0, "max_period": 2}),
        ("rhythm_runs", "repeat_period_one_cycle", {"x": [600.0, 1000.0, 605.0], "kind": "repeat_period",
                                                    "tol": 10.0, "max_period": 2, "min_cycles": 1}),
        ("rhythm_runs", "repeating_default_cycles", {"x": [False, True, False, False, True], "kind": "repeating"}),
        ("rhythm_runs", "repeat_period_short", {"x": [600.0], "kind": "repeat_period", "tol": 10.0,
                                                "max_period": 2, "min_cycles": 2}),
        ("rhythm_runs", "mode", {"x": [2.0, 1.0, 1.0, 2.0, 3.0], "kind": "mode"}),
        ("rhythm_runs", "mode_empty", {"x": [], "kind": "mode"}),
        ("rhythm_runs", "distinct", {"x": [3, 1, 3, 2, 1], "kind": "distinct"}),
        ("rhythm_runs", "distinct_flagged", {"x": [3, 1, 3, 2, 1], "kind": "distinct",
                                             "flags": [True, False, True, False, True]}),
    ]
    out += [
        ("ecg_rate", "count_zero_span", {"x": [5.0, 5.0], "fs": FS, "kind": "count"}),
        ("ecg_wave_timing", "duration_2d", {"fs": FS, "start": [[232.0, 240.0], [236.0, nan]],
                                            "end": [[279.25, 300.5], [276.0, 280.0]]}),
        ("qt_correction", "bazett_2d", {"qt_ms": [[400.0], [380.0]], "rr_ms": [800.0, 1200.0, 650.0],
                                        "method": "bazett"}),
    ]
    out += [(f, f"{c}_small_below_150", {**kw, "small_below": 150.0}) for f, c, kw in out
            if f == "ecg_qrs_wave_labels" and c.endswith(("qrs_zero", "qrs_ref_qrson"))]
    v2 = [_api_v2(f, c, kw) for f, c, kw in out]
    return [(f, c, _resolve_refs(f, kw)) for f, c, kw in v2 if f is not None]


def _api_v2(f, c, kw):
    """The cases of the first API in the functions of the review (OSET review of step 3a, items 49, 54-56)."""
    kind = kw.get("kind")
    if f == "ecg_wave_amplitude" and kind == "extreme_index":
        return "ecg_wave_point", c, kw
    if f == "ecg_wave_timing" and kind in ("shift", "fraction_point"):
        return "ecg_wave_point", c, {**kw, "kind": "shift" if kind == "shift" else "fraction"}
    if f == "ecg_frontal_axis_from_amplitudes":
        kw = dict(kw)
        kw["lead_i"], kw["lead_avf"] = kw.pop("a"), kw.pop("b")
        return "ecg_frontal_axis", c, kw
    if f == "rr_interval_series" and kind in ("rate", "rate_from_count"):
        x = {"x": kw["x"], "kind": "interval" if kind == "rate" else "count"}
        return "ecg_rate", c, (x if kind == "rate" else {**x, "fs": kw["fs"]})
    if f == "rr_interval_series" and kind in ("p_per_rr", "p_to_qrs"):
        if kind == "p_per_rr":
            return None, c, kw          # covered by the p_to_qrs cases (one output dict)
        return "p_qrs_pairing", c, {"p_times": kw["x"], "qrs_times": kw["y"], "fs": kw["fs"],
                                    "min_pr_ms": kw["min_pr_ms"], "max_pr_ms": kw["max_pr_ms"]}
    if f == "rr_interval_series" and kind == "rate_regularity":
        return "rhythm_regularity", c, {"r_peaks": kw["x"], "atrial_peaks": kw["y"], "fs": kw["fs"]}
    if f == "rhythm_runs":
        if kind is None or kind == "runs":
            return f, c, {**kw, "kind": "flags"}
        if kind in ("repeating", "monotone", "followed_by"):
            return f, c, kw
        if kind == "repeat_period":
            return "rhythm_repeat_period", c, {k: v for k, v in (("values", kw["x"]), ("tol", kw["tol"]),
                                                                ("max_period", kw["max_period"]),
                                                                ("min_cycles", kw.get("min_cycles")))
                                                if v is not None}
        return None, c, kw              # scalar reducers: NumPy one-liners, no longer in the API
    return f, c, kw


def _resolve_refs(func, kw):
    """Named reference levels ("qrson", "pr", "pon", "line") of a beat case as OSET levels."""
    ref = kw.get("ref")
    if not isinstance(ref, str):
        return kw
    from oset.ecg.features import ecg_reference_level
    x = kw["ecg"]
    p = next(pt for (xx, pt) in beats().values() if xx is x)
    kw = dict(kw)
    kw["ref_name"] = ref
    if ref in ("qrson", "pon"):
        kw["ref"] = ecg_reference_level(x, FS, p[ref])
    elif ref == "pr":
        kw["ref"] = ecg_reference_level(x, FS, p["poff"], p["qrson"], kind="mean")
    else:
        kw["ref"] = _level_line(x, p)
    kw["points"] = p
    return kw


def call(func, kw):
    """Run the OSET function of a case given by its keyword arguments (the bookkeeping keys are dropped)."""
    return _run(func, kw)


def finite(x):
    return x is not None and not (isinstance(x, float) and math.isnan(x))
