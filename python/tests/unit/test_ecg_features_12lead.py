"""ecg_features_12lead (from ecg-diagnosis, 2026: the neutral measurement layer; migration step 4b).

The features of a synthetic average beat with waves of known size (piecewise linear between samples, so every
amplitude, crossing and duration is exact), the states of absent and not-delineated waves, the two readings of the
global intervals, the atrial rate with missed P waves, the beat features of given beat classes, QRS_notched and its
limit, the rhythm tolerances and pattern lengths as inputs, the serial features from earlier ECGs, the P points in
fibrillation, the detectors given, run or absent, the fused features on ecg_0006 with a small synthetic feature
calibration, and the shipped feature calibrations against their stored training values. The features of real
records are checked against the original ecg-diagnosis code in the step-4b evidence (on 60 PTB-XL records, every
value bit-identical on the same delineation except the two frontal axes, within 1e-13 degrees) and by the stored
reference cases (tests/reference/python_data/ecg_features_12lead).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import copy
import json
import math
import sys
import warnings
from importlib.resources import files

import numpy as np
import pytest
from _ecg_12lead_inputs import LEADS, inputs

from oset.ecg.features import ecg_features_12lead, qt_correction
from oset.ecg.features._features_12lead_detections import DETECTORS
from oset.ecg.features.ecg_features_12lead import FUSED_INTERVALS, _load_feature_calibration
from oset.generic.statistics import fusion_blue, fusion_blue_fit

FS = 500.0                      # Hz
N = 600                         # samples of the synthetic average beat
RR_SAMPLES = 500                # samples between the synthetic R peaks (1 s)
#: (sample, uV) knots of the synthetic beat: P 100 uV, Q -50, R 1000, S -300 uV, T 300 uV, zero baseline
KNOTS = ((0, 0.0), (130, 0.0), (150, 100.0), (170, 0.0), (235, 0.0), (240, -50.0), (244, 0.0), (250, 1000.0),
         (256, 0.0), (262, -300.0), (270, 0.0), (340, 0.0), (400, 300.0), (450, 0.0), (N - 1, 0.0))
POINTS = {"p_onset": 130, "p_peak": 150, "p_offset": 170, "qrs_onset": 235, "qrs_offset": 270, "t_onset": 340,
          "t_peak": 400, "t_offset": 450, "u_onset": None, "u_peak": None, "u_offset": None}
MS = 1000.0 / FS                # ms per sample
TOL = 1e-12                     # unitless: relative tolerance of exact values


def _beat():
    t, v = zip(*KNOTS)
    return np.interp(np.arange(N), t, v)


def _delineation(points=None, lead_points=None):
    x = _beat()
    pts = dict(POINTS if points is None else points)
    lead = [dict(pts) for _ in LEADS] if lead_points is None else lead_points
    return {"leads": LEADS, "avg_beat": np.tile(x, (len(LEADS), 1)),
            "r_peaks": np.arange(250, 250 + 10 * RR_SAMPLES, RR_SAMPLES),
            "named_points": {"global": pts, "leads": lead,
                             "beats": [{"p_onset": 130 + k * RR_SAMPLES} for k in range(10)]}}


def _features(**kw):
    d = kw.pop("delineation", None) or _delineation()
    return ecg_features_12lead(None, FS, LEADS, delineation=d, **kw)


def test_waves_of_a_known_beat():
    f = _features()
    # QRS: Q, R, S at the knots; durations between the zero crossings; magnitudes for the negative waves.
    assert (f["Q_amp_uV[V2]"], f["R_amp_uV[V2]"], f["S_amp_uV[V2]"]) == (50.0, 1000.0, 300.0)
    assert (f["Rp_amp_uV[V2]"], f["Sp_amp_uV[V2]"], f["QS_amp_uV[V2]"]) == (0.0, 0.0, 0.0)
    assert (f["Q_dur_ms[I]"], f["R_dur_ms[I]"], f["S_dur_ms[I]"]) == (9 * MS, 12 * MS, 14 * MS)
    assert f["R_peak_time_ms[I]"] == f["R1_peak_time_ms[I]"] == 15 * MS
    assert f["R_initial_peak_time_ms[I]"] == 0.0            # the QRS starts with Q
    assert (f["QRS_net_uV[I]"], f["QRS_pp_uV[I]"]) == (700.0, 1300.0)
    assert [f[f"{k}[I]"] for k in ("QS_complex", "qR_pattern", "rS_pattern", "rsR_pattern")] == [0.0] * 4
    # P wave, ST segment, T and U waves.
    assert (f["P_amp_uV[I]"], f["P_initial_pos_uV[I]"], f["P_lead_dur_ms[I]"]) == (100.0, 100.0, 40 * MS)
    assert (f["P_terminal_force_uVms"], f["P_terminal_neg_amp_uV"], f["P_terminal_neg_dur_ms"]) == (0.0, 0.0, 0.0)
    assert f["STJ_uV[I]"] == f["STJ_depression_uV[I]"] == f["STJ_iso_uV[I]"] == f["PTa_shift_uV[I]"] == 0.0
    assert (f["T_amp_uV[I]"], f["T_depth_uV[I]"], f["T_neg_depth_uV[I]"], f["U_amp_uV[I]"]) == (300.0, 0.0, 0.0, 0.0)
    # Global intervals, QTc and the frontal axes (I and aVF equal: atan2(2/sqrt(3), 1)).
    assert (f["PR_interval_ms"], f["P_dur_ms"], f["QRS_dur_ms"], f["QT_interval_ms"]) == (
        105 * MS, 40 * MS, 35 * MS, 215 * MS)
    assert f["QTc_bazett_ms"] == qt_correction(f["QT_interval_ms"], 1000.0, "bazett")
    assert f["QRS_axis_deg"] == pytest.approx(math.degrees(math.atan2(2.0 / math.sqrt(3.0), 1.0)), rel=TOL)
    assert f["P_axis_deg"] == pytest.approx(f["QRS_axis_deg"], rel=TOL)
    # Rhythm: 10 beats 1 s apart, the P onsets of the beats as atrial events.
    assert (f["ventricular_rate_bpm"], f["RR_mean_ms"], f["R_peaks_count"]) == (60.0, 1000.0, 10.0)
    assert (f["atrial_rate_bpm"], f["atrial_events_count"], f["atrial_per_RR_mode_count"]) == (60.0, 10.0, 1.0)
    assert f["RR_sd_ms"] == 0.0 and f["RR_variation_pct"] == 0.0


#: (sample, uV) knots of a beat with a biphasic P wave (P +80 uV, P' -60 uV on a P baseline of +20 uV), an RSR'S'
#: QRS, an ST segment rising from the J point and a biphasic T wave (T, then T' -100 uV)
KNOTS2 = ((0, 20.0), (130, 20.0), (145, 100.0), (160, 20.0), (175, -40.0), (190, 20.0), (235, 0.0), (245, 800.0),
          (252, 0.0), (256, -300.0), (260, 0.0), (264, 400.0), (268, 0.0), (272, -200.0), (276, 0.0), (336, 100.0),
          (400, 300.0), (450, 0.0), (470, -100.0), (490, 0.0), (N - 1, 0.0))
POINTS2 = {"p_onset": 130, "p_peak": 145, "p_offset": 190, "qrs_onset": 235, "qrs_offset": 276, "t_onset": 336,
           "t_peak": 400, "t_offset": 490, "u_onset": None, "u_peak": None, "u_offset": None}


def _delineation2(points=None):
    t, v = zip(*KNOTS2)
    d = _delineation(dict(POINTS2 if points is None else points))
    d["avg_beat"] = np.tile(np.interp(np.arange(N), t, v), (len(LEADS), 1))
    return d


def test_measurement_matrix_keys():
    # 2026-12: the measurements of the GE 12SL measurement matrix that the set lacked (12SL Physician Guide v24,
    # pp. 32-33 and 159-160), on a beat of known waves.
    x = np.interp(np.arange(N), *zip(*KNOTS2))
    f = _features(delineation=_delineation2())
    # ST at J + RR/16 and J + RR/8 (RR 1000 ms: 31.25 and 62.5 samples after J), against the QRS-onset level.
    assert f["ST_RR16_uV[V2]"] == pytest.approx(x[307] + 0.25 * (x[308] - x[307]), rel=TOL)
    assert f["ST_RR16_uV[V2]"] == pytest.approx(100.0 * 31.25 / 60.0, rel=TOL)
    assert f["ST_RR8_uV[V2]"] == pytest.approx(100.0 + 200.0 * 2.5 / 64.0, rel=TOL)
    # The lead's QRS duration, net area (R 13600, S -2400, R' 3200, S' -1600 uV ms) and S' duration.
    assert f["QRS_lead_dur_ms[I]"] == 41 * MS
    assert f["QRS_area_uVms[I]"] == pytest.approx(12800.0, rel=TOL)
    assert f["Sp_dur_ms[I]"] == pytest.approx(8 * MS, rel=TOL) and f["Rp_dur_ms[I]"] == pytest.approx(8 * MS, rel=TOL)
    # P onset 20 uV above the QRS-onset level; P and P' against the line from P onset to P end, signed.
    assert f["P_onset_amp_uV[I]"] == 20.0
    assert (f["P_signed_amp_uV[I]"], f["Pp_amp_uV[I]"]) == (80.0, -60.0)
    assert f["Pp_dur_ms[I]"] == pytest.approx(30 * MS, rel=TOL)
    assert f["P_area_uVms[I]"] == pytest.approx(0.5 * 30 * MS * 80.0, rel=TOL)
    assert f["Pp_area_uVms[I]"] == pytest.approx(-0.5 * 30 * MS * 60.0, rel=TOL)
    assert f["P_amp_uV[I]"] == 80.0                   # the largest upright component, unchanged
    # T (from T onset) and T' against the QRS-onset level; the T axis of the net T deflections of I and aVF.
    assert f["T_area_uVms[I]"] == pytest.approx((100.0 + 300.0) / 2 * 64 * MS + 300.0 / 2 * 50 * MS, rel=TOL)
    assert (f["Tp_amp_uV[I]"], f["Tp_dur_ms[I]"]) == (-100.0, pytest.approx(40 * MS, rel=TOL))
    assert f["T_amp_uV[I]"] == 300.0
    assert f["T_axis_deg"] == pytest.approx(math.degrees(math.atan2(2.0 / math.sqrt(3.0), 1.0)), rel=TOL)
    # A beat with one P and one T component: P', T' and S' are sizes of absent waves (0).
    g = _features()
    assert (g["Pp_amp_uV[I]"], g["Pp_dur_ms[I]"], g["Tp_amp_uV[I]"], g["Sp_dur_ms[I]"]) == (0.0, 0.0, 0.0, 0.0)
    assert g["T_axis_deg"] == pytest.approx(g["QRS_axis_deg"], rel=TOL)


def test_measurement_matrix_keys_missing_values():
    # Absent P wave (None): sizes 0, the level at an absent P onset NaN; P not delineated: NaN.
    pts = {**POINTS2, "p_onset": None, "p_peak": None, "p_offset": None}
    f = _features(delineation=_delineation2(pts))
    assert (f["P_signed_amp_uV[I]"], f["P_area_uVms[I]"], f["Pp_amp_uV[I]"], f["Pp_dur_ms[I]"]) == (0.0,) * 4
    assert math.isnan(f["P_onset_amp_uV[I]"])
    pts = {k: v for k, v in POINTS2.items() if not k.startswith("p_")}
    f = _features(delineation=_delineation2(pts))
    assert all(math.isnan(f[f"{k}[I]"]) for k in ("P_signed_amp_uV", "P_area_uVms", "Pp_amp_uV", "Pp_dur_ms",
                                                  "Pp_area_uVms", "P_onset_amp_uV"))
    # T onset not delineated: the T wave runs from the J point; T end not delineated: the T waves are NaN.
    pts = {k: v for k, v in POINTS2.items() if k != "t_onset"}
    f = _features(delineation=_delineation2(pts))
    assert f["T_area_uVms[I]"] == pytest.approx(100.0 / 2 * 60 * MS + 40600.0, rel=TOL) and f["Tp_amp_uV[I]"] == -100.0
    pts = {k: v for k, v in POINTS2.items() if k != "t_offset"}
    f = _features(delineation=_delineation2(pts))
    assert math.isnan(f["T_area_uVms[I]"]) and math.isnan(f["Tp_dur_ms[I]"]) and math.isnan(f["T_axis_deg"])
    # QRS not delineated: its duration, area, S' duration and the ST levels are NaN; no mean RR: no ST at J + RR/k.
    pts = {k: v for k, v in POINTS2.items() if k != "qrs_offset"}
    f = _features(delineation=_delineation2(pts))
    assert all(math.isnan(f[f"{k}[I]"]) for k in ("QRS_lead_dur_ms", "QRS_area_uVms", "Sp_dur_ms", "ST_RR16_uV",
                                                  "ST_RR8_uV"))
    d = _delineation2()
    d["r_peaks"] = d["r_peaks"][:1]
    f = _features(delineation=d)
    assert math.isnan(f["ST_RR16_uV[I]"]) and math.isnan(f["ST_RR8_uV[I]"]) and f["STJ_uV[I]"] == 0.0
    # J + RR/8 beyond the average beat: not measured.
    d = _delineation2()
    d["r_peaks"] = np.arange(250, 250 + 10 * 6 * RR_SAMPLES, 6 * RR_SAMPLES)    # RR 6 s: J + 750 ms > N
    f = _features(delineation=d)
    assert math.isnan(f["ST_RR8_uV[I]"]) and np.isfinite(f["ST_RR16_uV[I]"])


def test_vcg_of_identical_leads():
    # Every lead the same: the loop is a straight line through the origin along the Kors weights' column sums;
    # its time is that of the R peak, and a straight line has no rotation.
    f = _features()
    assert f["VCG_QRS_max_time_ms"] == 15 * MS
    assert f["VCG_QRS_horizontal_rotation_pct"] == 0.0 or math.isnan(f["VCG_QRS_horizontal_rotation_pct"])
    assert f["VCG_QRS_max_frontal_deg"] == pytest.approx(f["VCG_QRS_mean_frontal_deg"], abs=1e-9) or \
        abs(abs(f["VCG_QRS_max_frontal_deg"] - f["VCG_QRS_mean_frontal_deg"]) - 180.0) < 1e-9
    assert f["VCG_QRS_max_mag_uV"] > 0 and f["VCG_QRS_spatial_velocity_mean_ratio"] > 0


def test_absent_and_not_delineated_waves():
    # An absent P wave (None: looked for, not there): sizes 0, intervals NaN; not delineated (key left out): NaN.
    pts = {**POINTS, "p_onset": None, "p_peak": None, "p_offset": None}
    f = _features(delineation=_delineation(pts))
    assert f["P_amp_uV[I]"] == 0.0 and f["P_initial_pos_uV[I]"] == 0.0
    assert math.isnan(f["PR_interval_ms"]) and math.isnan(f["P_lead_dur_ms[I]"]) and math.isnan(f["P_axis_deg"])
    assert math.isnan(f["STJ_iso_uV[I]"])
    # The terminal P component of an absent P wave is a size: 0, not NaN (2026-12, tracker item 155).
    assert (f["P_terminal_force_uVms"], f["P_terminal_neg_amp_uV"], f["P_terminal_neg_dur_ms"]) == (0.0, 0.0, 0.0)
    pts = {k: v for k, v in POINTS.items() if not k.startswith("p_")}
    f = _features(delineation=_delineation(pts))
    assert math.isnan(f["P_amp_uV[I]"]) and math.isnan(f["PR_interval_ms"])
    # A P wave not delineated: its terminal component is not measured (NaN).
    assert all(math.isnan(f[k]) for k in ("P_terminal_force_uVms", "P_terminal_neg_amp_uV", "P_terminal_neg_dur_ms"))
    # A QRS not delineated in one lead: its waves are NaN; the lead extremes are not measured.
    lead = [dict(POINTS) for _ in LEADS]
    del lead[LEADS.index("V3")]["qrs_offset"]
    f = _features(delineation=_delineation(lead_points=lead), global_intervals="lead_extremes")
    assert math.isnan(f["R_amp_uV[V3]"]) and math.isnan(f["QS_complex[V3]"]) and f["R_amp_uV[V2]"] == 1000.0
    assert math.isnan(f["QRS_dur_ms"]) and not math.isnan(f["PR_interval_ms"])
    # An absent T wave (None for its three points, e.g. a flat T below t_min_uv): sizes 0, as the P and U waves
    # (v5.1.0, audit 02-02; they were NaN); the QT interval to the absent point is NaN.
    pts = {**POINTS, "t_onset": None, "t_peak": None, "t_offset": None}
    f = _features(delineation=_delineation(pts))
    assert (f["T_amp_uV[I]"], f["T_depth_uV[I]"], f["T_neg_depth_uV[I]"]) == (0.0, 0.0, 0.0)
    assert (f["T_area_uVms[I]"], f["Tp_amp_uV[I]"], f["U_amp_uV[I]"]) == (0.0, 0.0, 0.0)
    assert math.isnan(f["QT_interval_ms"]) and f["STJ_uV[I]"] == 0.0
    # A T wave not delineated (keys left out): not measured, NaN.
    pts = {k: v for k, v in POINTS.items() if not k.startswith("t_")}
    f = _features(delineation=_delineation(pts))
    assert all(math.isnan(f[k]) for k in ("T_amp_uV[I]", "T_depth_uV[I]", "T_neg_depth_uV[I]"))


def test_p_terminal_force_of_an_entirely_negative_p_wave():
    # Convention stated in the help (ecg-diagnosis review F4): the terminal component of a monophasic inverted P
    # wave in V1 is the whole wave, so the force is the P depth x the P duration (100 uV x 80 ms), not 0.
    knots = tuple((t, -v if 130 <= t <= 170 else v) for t, v in KNOTS)
    d = _delineation()
    t, v = zip(*knots)
    d["avg_beat"] = np.tile(np.interp(np.arange(N), t, v), (len(LEADS), 1))
    f = _features(delineation=d)
    assert (f["P_terminal_neg_amp_uV"], f["P_terminal_neg_dur_ms"]) == (100.0, 40 * MS)
    assert f["P_terminal_force_uVms"] == 100.0 * 40 * MS
    assert f["P_amp_uV[V1]"] == 0.0     # no upright component


def test_global_intervals_from_points_or_lead_extremes():
    lead = [dict(POINTS) for _ in LEADS]
    lead[LEADS.index("V1")]["qrs_onset"] = 230      # an earlier QRS onset in V1
    lead[LEADS.index("V5")]["t_offset"] = 460       # a later T end in V5
    d = _delineation(lead_points=lead)
    g = _features(delineation=d)
    e = _features(delineation=d, global_intervals="lead_extremes")
    assert g["QRS_dur_ms"] == 35 * MS and e["QRS_dur_ms"] == 40 * MS
    assert g["QT_interval_ms"] == 215 * MS and e["QT_interval_ms"] == 230 * MS
    assert e["PR_interval_ms"] == 100 * MS
    # A T end not delineated in a lead is left out of the QT (a flat T wave), not of the QRS duration.
    del lead[LEADS.index("V5")]["t_offset"]
    e = _features(delineation=_delineation(lead_points=lead), global_intervals="lead_extremes")
    assert e["QT_interval_ms"] == 220 * MS


def test_atrial_rate_counts_missed_p_waves():
    # P-P of 2000, 2000 and 4000 ms: the last spans two cycles, so 4 cycles in 8 s (30 bpm, not 22.5 bpm).
    f = _features(atrial_peaks=[0, 1000, 2000, 4000])
    assert f["atrial_rate_bpm"] == 30.0 and f["PP_mean_ms"] == 8000.0 / 3
    f = _features(atrial_peaks=[0, 1000, 2000, 4000], atrial_activity="fibrillation", atrial_cycle_ms=150.0)
    assert f["atrial_rate_bpm"] == 400.0


def test_input_checks():
    with pytest.raises(ValueError):
        _features(global_intervals="median")
    with pytest.raises(ValueError):
        _features(reference="nurses")
    with pytest.raises(ValueError):
        _features(fuse_features=True)               # no ECG to run the methods on
    with pytest.raises(ValueError):
        ecg_features_12lead(None, FS, LEADS)
    with pytest.raises(ValueError):
        ecg_features_12lead(None, 0.0, LEADS, delineation=_delineation())


#: the methods of the synthetic feature calibration (two delineators, run on ecg_0006)
SYNTHETIC_METHODS = {"ours": {"fiducial_source": "per_beat_median"}, "wavedet": {"fiducial_source": "wavedet"}}
SYNTHETIC_UNITS = 60            # training units of the synthetic calibration
SYNTHETIC_BIAS_MS = (2.0, -3.0)  # ms: the errors' means of the two methods
SYNTHETIC_SD_MS = (4.0, 6.0)    # ms: the errors' SDs of the two methods


def _synthetic_calibration():
    """A feature calibration fitted with fusion_blue_fit on seeded synthetic errors (ms) of two methods."""
    rng = np.random.default_rng(7)
    quantities = {}
    for q in FUSED_INTERVALS:
        e = rng.normal(SYNTHETIC_BIAS_MS, SYNTHETIC_SD_MS, size=(SYNTHETIC_UNITS, 2))
        quantities[q] = fusion_blue_fit(e, list(SYNTHETIC_METHODS), quantity=q, units="ms", reference="12sl")
    return {"schema_version": 1, "reference": "12sl", "methods": copy.deepcopy(SYNTHETIC_METHODS),
            "quantities": quantities}


@pytest.fixture(scope="module")
def ecg_0006():
    x, fs = inputs("ecg_0006")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return x, fs, ecg_features_12lead(x, fs, LEADS, fuse_features=True, feature_calibration=_synthetic_calibration(),
                                          return_info=True)


def test_default_features_read_the_fused_points(ecg_0006):
    _, fs, (_f, info) = ecg_0006
    g = info["delineation"]["global_points"]
    assert info["fusion"]["unfused"]["QRS_dur_ms"] == (g["QRSoff"] - g["QRSon"]) * 1000.0 / fs
    assert info["fusion"]["unfused"]["QT_interval_ms"] == (g["Toff"] - g["QRSon"]) * 1000.0 / fs


def test_fused_features(ecg_0006):
    x, fs, (f, info) = ecg_0006
    fu = info["fusion"]
    cal = _load_feature_calibration(_synthetic_calibration(), "12sl")
    assert fu["reference"] == "12sl" and fu["failed"] == {}
    for q in FUSED_INTERVALS:
        w = fu["weights"][q]
        assert sum(w.values()) == pytest.approx(1.0, abs=1e-9) and min(w.values()) >= 0.0
        # The fused interval is fusion_blue of the methods' intervals with the calibration of that interval.
        row = np.array([fu["values"][m][q] for m in SYNTHETIC_METHODS])
        assert f[q] == fusion_blue(row, cal["quantities"][q], gate=40.0)[0]
    # QTc follows the fused QT; the other features are those of the default delineation.
    assert f["QTc_bazett_ms"] == qt_correction(f["QT_interval_ms"], f["RR_mean_ms"], "bazett")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        plain = ecg_features_12lead(x, fs, LEADS)
    assert all(plain[k] == f[k] or (math.isnan(plain[k]) and math.isnan(f[k]))
               for k in plain if k not in FUSED_INTERVALS and not k.startswith("QTc"))


@pytest.mark.parametrize("ref", ["12sl", "cardiologists"])
def test_shipped_feature_calibration_is_refitted_from_its_training_values(ref):
    # The training values stored next to each shipped feature calibration (oset/data) reproduce it exactly through
    # fusion_blue_fit (benchmarks/ecg-fiducial-points/features_calibrate.py, --from-values).
    cal = _load_feature_calibration(None, ref)
    raw = json.loads(files("oset.data").joinpath(f"ecg_features_12lead_fusion_{ref}.json").read_text())
    tv = json.loads(files("oset.data").joinpath(f"ecg_features_12lead_fusion_{ref}_training_values.json")
                    .read_text())
    assert tv["reference"] == ref and tv["methods"] == raw["methods"] and tv["provenance"] == raw["provenance"]
    assert len(tv["records"]) == raw["n_units"] and not tv["failed"]
    assert not raw["provenance"]["oset_commit"].endswith("+dirty")
    names = list(raw["methods"])
    for q, c in raw["quantities"].items():
        keep = [i for i, r in enumerate(tv["ref"][q]) if r is not None]
        rows = [[np.nan if tv["values"][m][q][i] is None else tv["values"][m][q][i] - tv["ref"][q][i] for m in names]
                for i in keep]
        prov = {k: raw["provenance"][k] for k in ("dataset", "split", "oset_commit")}
        fit = fusion_blue_fit(np.asarray(rows, float), names, sd_floor=raw["sd_floor_ms"], quantity=q, units="ms",
                              reference=c["reference"], provenance=prov)
        assert fit == c
        assert cal["quantities"][q]["method_names"] == names
    # The methods are those of the point fusion of the same reference.
    point = json.loads(files("oset.data").joinpath(f"ecg_delineate_fusion_bayes_{ref}.json").read_text())
    assert raw["methods"] == point["references"][ref]["methods"]


def test_fused_method_decides_the_presence(monkeypatch):
    # The intervals of each method are stubbed: "ours" (per_beat_median) gives none, wavedet gives every one.
    d12 = sys.modules["oset.ecg.delineation.ecg_delineate_12lead"]   # the packages export the functions by these names
    f12 = sys.modules["oset.ecg.features.ecg_features_12lead"]
    given = {"per_beat_median": float("nan"), "wavedet": 100.0}
    monkeypatch.setattr(d12, "ecg_delineate_12lead", lambda ecg, fs, names, **kw: kw["fiducial_source"])
    monkeypatch.setattr(f12, "method_intervals", lambda out, fs: dict.fromkeys(FUSED_INTERVALS, given[out]))
    cal = _load_feature_calibration(_synthetic_calibration(), "12sl")
    # The default: an interval ours does not give is not fused.
    fused, _ = f12._fuse(None, 500.0, LEADS, cal, 40.0, "ours")
    assert all(math.isnan(v) for v in fused.values())
    # Another method, or None, decides instead: the intervals are fused from wavedet alone.
    for method in ("wavedet", None):
        fused, _ = f12._fuse(None, 500.0, LEADS, cal, 40.0, method)
        assert all(np.isfinite(v) for v in fused.values())


def test_features_without_wavedet(monkeypatch):
    # The default stays the missing-dependency error, naming the extra and the option; wavedet="exclude" leaves the
    # wavedet-based methods out of the delineation and of the feature fusion, the same with or without the extra.
    from oset.ecg.delineation.ecg_delineate_12lead import WavedetExcludedWarning
    x, fs = inputs("ecg_0006")

    def run():
        with pytest.warns(WavedetExcludedWarning) as rec:
            out = ecg_features_12lead(x, fs, LEADS, fuse_features=True, wavedet="exclude", return_info=True)
        assert sum("feature fusion" in str(w.message) for w in rec) == 1    # and one from the point fusion
        return out
    f_installed, info_installed = run()
    assert info_installed["fusion"]["excluded"] == ["wavedet"]
    monkeypatch.setitem(sys.modules, "oset_wavedet", None)       # as if oset[wavedet] were not installed
    with pytest.raises(ModuleNotFoundError, match=r'pip install \./third_party/wavedet/python.*wavedet="exclude"'):
        ecg_features_12lead(x, fs, LEADS)
    f, info = run()
    assert f.keys() == f_installed.keys()
    assert all(f[k] == f_installed[k] or (isinstance(f[k], float) and math.isnan(f[k]) and math.isnan(f_installed[k]))
               for k in f)
    fu = info["fusion"]
    assert fu["excluded"] == ["wavedet"] and fu["failed"] == {}
    assert info["delineation"]["info"]["fusion"]["excluded"] == ["wavedet"]
    for q in FUSED_INTERVALS:
        w = fu["weights"][q]
        assert np.isfinite(f[q]) and w["wavedet"] == 0.0
        assert sum(w.values()) == pytest.approx(1.0, abs=1e-9) and min(w.values()) >= 0.0
    with pytest.raises(ValueError, match="wavedet"):
        ecg_features_12lead(x, fs, LEADS, wavedet="no")


def test_feature_fusion_without_wavedet_names_the_option(monkeypatch):
    # A wavedet-based method of the feature calibration without the extra stops the fusion (it is not a failed
    # method), with the option in the message.
    f12 = sys.modules["oset.ecg.features.ecg_features_12lead"]
    monkeypatch.setitem(sys.modules, "oset_wavedet", None)
    x, fs = inputs("ecg_0006")
    cal = _load_feature_calibration(_synthetic_calibration(), "12sl")
    with pytest.raises(ModuleNotFoundError, match=r"method 'wavedet'.*wavedet=\"exclude\""):
        f12._fuse(x, fs, LEADS, cal, 40.0, "ours")


def test_custom_feature_calibration_is_checked():
    cal = _synthetic_calibration()
    assert _load_feature_calibration(json.loads(json.dumps(cal)), "12sl")["quantities"].keys() == FUSED_INTERVALS.keys()
    bad = copy.deepcopy(cal)
    del bad["quantities"]["QT_interval_ms"]
    with pytest.raises(ValueError):
        _load_feature_calibration(bad, "12sl")
    bad = copy.deepcopy(cal)
    del bad["methods"]["wavedet"]
    with pytest.raises(ValueError, match="without parameters"):
        _load_feature_calibration(bad, "12sl")
    bad = copy.deepcopy(cal)
    bad["methods"]["wavedet"]["unknown"] = 1
    with pytest.raises(ValueError, match="not supported"):
        ecg_features_12lead(*inputs("ecg_0006"), LEADS, fuse_features=True, feature_calibration=bad)


#: the classes of the ten synthetic beats: a ventricular couplet (beats 3, 4) and an atrial premature beat (beat 7)
CLASSES = ["dominant"] * 3 + ["ventricular_premature"] * 2 + ["dominant"] * 2 + ["atrial_premature"] + ["dominant"] * 2
N_BEATS = len(CLASSES)


def _beats_delineation(notch_uv=0.0):
    """The synthetic delineation with the beats' points (the couplet without P waves), the dominant beats, a 10-s
    filtered ECG (the record length), and an R wave notched by `notch_uv` (uV) at its peak."""
    d = _delineation()
    if notch_uv:
        x = _beat()
        x[248] = x[252] = x[250]                 # one peak becomes two, 4 samples apart ...
        x[250] -= notch_uv                       # ... with a dip of notch_uv between them
        d["avg_beat"] = np.tile(x, (len(LEADS), 1))
    beats = []
    for k in range(N_BEATS):
        b = {key: (None if v is None else v + k * RR_SAMPLES) for key, v in POINTS.items()}
        if CLASSES[k] == "ventricular_premature":
            b["p_onset"] = b["p_peak"] = b["p_offset"] = None
        beats.append(b)
    d["named_points"]["beats"] = beats
    d["dominant"] = np.array([c == "dominant" for c in CLASSES])
    d["ecg_filtered"] = np.zeros((len(LEADS), N_BEATS * RR_SAMPLES))
    return d


def test_beat_features_of_given_classes():
    f = _features(delineation=_beats_delineation(), detections={"beats": {"beat_class": CLASSES}})
    assert (f["VPC_count"], f["APC_count"], f["JPC_count"], f["VPC_per_10s_count"]) == (2.0, 1.0, 0.0, 2.0)
    assert (f["VPC_pairs_count"], f["VPC_longest_run_count"]) == (1.0, 2.0)
    assert (f["VPC_run_rate_bpm"], f["VPC_run_duration_s"]) == (60.0, 1.0)
    # The underlying rhythm: 7 beats that are not premature over 9 s (6 intervals of 1500 ms).
    assert f["non_premature_QRS_rate_bpm"] == 40.0
    # The first premature beat is the first VPC: no P wave, the QRS of the beat, not of the dominant cluster.
    assert (f["premature_beat"], f["premature_beat_P"], f["premature_beat_QRS_dur_ms"]) == (1.0, "none", 35 * MS)
    assert f["premature_beat_QRS_bizarre"] == 1.0 and f["escape_beat"] == 0.0
    # Patterns: the PR of the beats with a P wave is constant; the couplet has no P wave before its QRS.
    assert (f["PR_beats_median_ms"], f["PR_beats_range_ms"], f["PR_constant"]) == (105 * MS, 0.0, 1.0)
    assert f["P_before_each_QRS"] == 0.0 and f["ventricular_rhythm"] == "regular" and f["QRS_complexes_present"] == 1.0
    # The VPC's R peak lies after the T peak of the beat before it: no R on T, which a 10-s record cannot exclude.
    assert math.isnan(f["short_coupled_PVC_R_on_T"])
    # Without classes, the class features cannot be measured (the first premature or escape beat is NaN, not an
    # index: every feature of that beat is not measured).
    g = _features(delineation=_beats_delineation())
    assert math.isnan(g["VPC_count"]) and math.isnan(g["premature_beat"]) and g["PR_constant"] == 1.0
    for kind in ("premature", "escape"):
        assert math.isnan(g[f"{kind}_beat"]) and g[f"{kind}_beat_P"] is None
        assert math.isnan(g[f"{kind}_beat_QRS_dur_ms"])
    assert math.isnan(g["premature_beat_QRS_bizarre"])


def test_qrs_notched_needs_its_limit():
    plain, notched = _beats_delineation(), _beats_delineation(notch_uv=200.0)
    assert _features(delineation=plain)["QRS_notched"] == 0.0           # no wave changes direction
    assert math.isnan(_features(delineation=notched)["QRS_notched"])   # it does, and no limit is given
    assert _features(delineation=notched, qrs_notch_min_dip_uv=100.0)["QRS_notched"] == 1.0
    assert _features(delineation=notched, qrs_notch_min_dip_uv=300.0)["QRS_notched"] == 0.0


def test_rhythm_tolerances_are_inputs():
    # 2026: the R-R, P-P and PR tolerances, the longest pattern and the notch peaks are inputs;
    # their defaults (the former fixed values) give the same features as before.
    d = _beats_delineation()
    base = _features(delineation=d)
    same = _features(delineation=d, rr_regular_tol_ms=120.0, pp_regular_tol_ms=160.0, pr_constant_tol_ms=40.0,
                     pattern_max_period=4, qrs_notch_min_peaks=2)
    assert all(same[k] == base[k] or (isinstance(base[k], float) and math.isnan(base[k]) and math.isnan(same[k]))
               for k in base)
    # R peaks 1000 ms apart, one interval 1100 ms: regular within 120 ms, irregular within 50 ms.
    r = np.arange(250, 250 + 10 * RR_SAMPLES, RR_SAMPLES)
    r[6:] += 50                                  # 50 samples = 100 ms at 500 Hz
    d = _delineation()
    d["r_peaks"] = r
    assert _features(delineation=d)["ventricular_rhythm"] == "regular"
    assert _features(delineation=d, rr_regular_tol_ms=50.0)["ventricular_rhythm"] == "irregular"
    # Long-short alternation of the P-P intervals (800, 1200 ms): a pattern of period 2, irregular when the longest
    # pattern looked for is 1 beat.
    p = np.cumsum([100] + [400, 600] * 5)
    assert _features(atrial_peaks=p)["atrial_rhythm"] == "regularly_irregular"
    assert _features(atrial_peaks=p, pattern_max_period=1)["atrial_rhythm"] == "irregular"
    assert _features(atrial_peaks=p, pp_regular_tol_ms=400.0)["atrial_rhythm"] == "regular"
    # PR of 160 ms in one beat and 210 ms in the others: constant within 60 ms, not within the 40 ms default.
    d = _beats_delineation()
    d["named_points"]["beats"][2]["p_onset"] += 25    # 25 samples = 50 ms at 500 Hz
    assert _features(delineation=d)["PR_constant"] == 0.0
    assert _features(delineation=d, pr_constant_tol_ms=60.0)["PR_constant"] == 1.0
    # The notched R wave has two peaks: notched with two, not with three.
    notched = _beats_delineation(notch_uv=200.0)
    assert _features(delineation=notched, qrs_notch_min_dip_uv=100.0)["QRS_notched"] == 1.0
    assert _features(delineation=notched, qrs_notch_min_dip_uv=100.0, qrs_notch_min_peaks=3)["QRS_notched"] == 0.0
    for bad in ({"rr_regular_tol_ms": -1.0}, {"pp_regular_tol_ms": float("nan")}, {"pr_constant_tol_ms": None},
                {"pattern_max_period": 0}, {"pattern_max_period": 2.5}, {"qrs_notch_min_peaks": 1}):
        with pytest.raises(ValueError):
            _features(**bad)


def test_serial_features_from_earlier_ecgs():
    # STJ_uV and PTa_shift_uV are 0 in every lead of the synthetic beat, P_amp_uV 100 uV, P_lead_dur_ms 80 ms.
    old = {"STJ_uV[V2]": 60.0}
    for ld in LEADS:
        old.update({f"PTa_shift_uV[{ld}]": 10.0, f"P_amp_uV[{ld}]": 100.0, f"P_lead_dur_ms[{ld}]": 40 * MS})
    older = {**old, "STJ_uV[V2]": -40.0}       # every ECG needs the value for its range
    f = _features(priors=[older, old], jpoint_dynamic_change_uv=50.0, pta_transient_change_uv=20.0,
                  p_configuration_amp_change_uv=20.0, p_configuration_dur_change_ms=10.0)
    assert f["STJ_prior_uV[V2]"] == 60.0 and math.isnan(f["STJ_prior_uV[V3]"])
    assert f["Jpoint_dynamic[V2]"] == 1.0 and f["PTa_transient"] == 0.0 and f["P_configuration_change"] == 0.0
    # Three-valued "any": one lead's change decides it, though the other leads have no earlier value.
    f = _features(priors=[{"P_amp_uV[II]": 150.0}], p_configuration_amp_change_uv=20.0,
                  p_configuration_dur_change_ms=10.0, pta_transient_change_uv=20.0)
    assert f["P_configuration_change"] == 1.0 and math.isnan(f["PTa_transient"])
    assert _features(priors=[older, old], prior_pick="earliest")["STJ_prior_uV[V2]"] == -40.0
    # The range over the ECGs is 100 uV in V2; without a limit, or without earlier ECGs, the flags are not measured.
    assert _features(priors=[older, old], jpoint_dynamic_change_uv=150.0)["Jpoint_dynamic[V2]"] == 0.0
    assert math.isnan(_features(priors=[older, old])["Jpoint_dynamic[V2]"])
    f = _features(jpoint_dynamic_change_uv=50.0)
    assert math.isnan(f["Jpoint_dynamic[V2]"]) and math.isnan(f["STJ_prior_uV[V2]"]) and math.isnan(f["PTa_transient"])
    with pytest.raises(ValueError):
        _features(priors=[old], prior_pick="median")


def test_p_points_absent_in_fibrillation():
    kw = {"atrial_peaks": np.arange(100, 5000, 80), "atrial_activity": "fibrillation", "atrial_cycle_ms": 160.0}
    f = _features(**kw)
    assert f["P_amp_uV[I]"] == 0.0 and math.isnan(f["PR_interval_ms"]) and f["atrial_activity"] == "fibrillation"
    assert f["atrial_cycle_ms"] == 160.0 and math.isnan(f["P_QRS_ratio"]) and f["atrial_rhythm"] is None
    assert (f["P_terminal_force_uVms"], f["P_terminal_neg_amp_uV"], f["P_terminal_neg_dur_ms"]) == (0.0, 0.0, 0.0)
    f = _features(p_absent_in_af_flutter=False, **kw)
    assert f["P_amp_uV[I]"] == 100.0 and f["PR_interval_ms"] == 105 * MS


def test_detectors_run_given_or_not(ecg_0006):
    _, fs, (f, info) = ecg_0006
    assert sorted(info["detections"]) == sorted(DETECTORS)
    assert (f["rhythm"], f["P_waves"], f["J_wave_kind[V2]"]) == ("sinus", "normal", "none")
    assert (f["sinus_origin"], f["P_before_each_QRS"], f["VPC_count"]) == (1.0, 1.0, 0.0)
    d = info["delineation"]
    # The detectors given: the same features from the delineation alone.
    g = ecg_features_12lead(None, fs, LEADS, delineation=d, detections=info["detections"], run_detectors=False)
    assert all(g[k] == f[k] or (isinstance(f[k], float) and math.isnan(f[k]) and math.isnan(g[k]))
               for k in f if k not in FUSED_INTERVALS and not k.startswith("QTc"))
    # Not given and not run: the detector features are not measured; the others are unchanged.
    g = ecg_features_12lead(None, fs, LEADS, delineation=d, run_detectors=False)
    assert g["rhythm"] is None and g["J_wave_kind[V2]"] is None and math.isnan(g["VPC_count"])
    assert g["R_amp_uV[V2]"] == f["R_amp_uV[V2]"]
    with pytest.raises(ValueError, match="unknown keys"):
        ecg_features_12lead(None, fs, LEADS, delineation=d, detections={"holter": {}})


def test_reduced_delineation_runs_no_detector():
    # The synthetic delineation lacks the keys the detectors read: only given detections are used.
    f = _features()
    assert f["rhythm"] is None and math.isnan(f["sinus_origin"]) and math.isnan(f["VPC_count"])
    assert f["ventricular_rhythm"] == "regular" and f["P_before_each_QRS"] == 1.0
