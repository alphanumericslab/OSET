"""Regression tests of the v5.1.0 fixes in oset.ecg.morphology, oset.ecg.beats and the shared helpers of the 12-lead
detectors: a lead with a P or T wave too short to measure (ecg_morphology_p_12lead, ecg_morphology_st_t_12lead); a
samples x leads recording (raw_rows of beat_classify_12lead, sqi_ecg_12lead, pacing_analysis_12lead); best_beat with
equally close beats and infinite samples (avg_beat_multilead, avg_beat_trimmed_multilead); broad_S without an R wave
and the isoelectric delta polarity (ecg_morphology_qrs_12lead); levels on a threshold (the moving average and the
sign split of the morphology functions); the behavior of wave_synchrony_index; the 5.0.0 qRS convention of
rs_interval, kept as its rs_definition "any_r_then_s" (the default is tested in test_v510_rs_interval.py),
and the coved_min_elev_uV option of st_segment_shape (its default is decided in test_v510_ecg_decisions.py). Mirrored by
matlab/tests/unit/test_v510_ecg_morphology_beats.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.ecg._detections_12lead import morph, raw_rows
from oset.ecg.beats import avg_beat_multilead, avg_beat_trimmed_multilead, wave_synchrony_index
from oset.ecg.morphology import (
    ecg_morphology_p_12lead,
    ecg_morphology_qrs_12lead,
    ecg_morphology_st_t_12lead,
    p_wave_notches,
    qrs_wave_segments,
    rs_interval,
    st_segment_shape,
    t_wave_morphology,
)
from oset.ecg.morphology._morphology_common import WaveWindowError, smooth, split_signed

pytestmark = pytest.mark.unit

FS = 500.0  # Hz


def _g(n, amp, mu, sd):
    # Gaussian wave (amp uV) centered on the 0-based sample mu, sd samples wide
    return amp * np.exp(-0.5 * ((np.arange(n) - mu) / sd) ** 2)


def _delineation(leads, avg, points):
    # A delineation built by hand: average beats (leads x samples, uV) and the points of each lead (0-based)
    nl = len(leads)
    return {"leads": tuple(leads), "ecg_filtered": np.zeros((nl, 2000)), "r_peaks": np.array([500, 1000, 1500]),
            "dominant": np.array([True] * 3), "avg_beat": np.asarray(avg, dtype=float),
            "beat_labels": np.zeros(3, int), "beat_lags": np.zeros(3, int), "cluster_corr": np.ones(3), "info": {},
            "named_points": {"beats": [{}, {}, {}], "leads": list(points), "global": {}, "own": {}}}


GOOD = {"p_onset": 80, "p_offset": 120, "qrs_onset": 155, "qrs_offset": 185,
        "t_onset": 260, "t_peak": 300, "t_offset": 340}


def _pqrst():
    n = 400
    return _g(n, 100, 100, 8) + _g(n, 1000, 170, 5) + _g(n, 300, 300, 20)


# ---- ecg_morphology_p_12lead, ecg_morphology_st_t_12lead (06-01)

def test_short_p_wave_in_one_lead_leaves_the_other_leads_measured():
    b = _pqrst()
    leads = ("I", "II", "aVF")
    ref = ecg_morphology_p_12lead(_delineation(leads, [b, b, b], [GOOD, GOOD, GOOD]), FS)
    assert ref["p_notch"] == [False, False, False] and ref["P_notch"] == [False, False, False]
    short = dict(GOOD, p_onset=100, p_offset=103)  # a P wave of 3 samples (p_min_samples is 4)
    out = ecg_morphology_p_12lead(_delineation(leads, [b, b, b], [GOOD, short, GOOD]), FS)
    assert out["p_notch"] == [False, None, False] and out["P_notch"] == [False, None, False]
    assert out["P_notch_interval_ms"] == ref["P_notch_interval_ms"]
    assert out["P_terminal_axis_deg"] == ref["P_terminal_axis_deg"]
    assert out["P_low_amplitude"] == ref["P_low_amplitude"]


def test_short_t_wave_in_one_lead_leaves_the_other_leads_measured():
    b = _pqrst()
    leads = ("I", "II", "aVF")
    ref = ecg_morphology_st_t_12lead(_delineation(leads, [b, b, b], [GOOD, GOOD, GOOD]), FS)
    short = dict(GOOD, t_onset=298, t_offset=301)  # a T window of 3 samples (t_min_samples is 4)
    out = ecg_morphology_st_t_12lead(_delineation(leads, [b, b, b], [GOOD, short, GOOD]), FS)
    for name in ("flat_t", "T_biphasic", "t_notch", "T_notched", "T_upward_inflected", "tall_T", "T_prominent"):
        assert ref[name][1] is not None, name
        assert out[name][1] is None, name
        assert out[name][0] == ref[name][0] and out[name][2] == ref[name][2], name


def test_window_error_is_a_value_error_read_as_not_measured():
    b = _pqrst()
    for fn, args in ((p_wave_notches, (b, FS, 100, 103)), (t_wave_morphology, (b, FS, 298, 300, 301)),
                     (qrs_wave_segments, (b, FS, 170, 170))):
        with pytest.raises(WaveWindowError, match="inside the beat"):
            fn(*args)
        with pytest.raises(ValueError):
            fn(*args)
        assert morph(fn, *args) is None
    assert morph(p_wave_notches, b, FS, 80, 120) is not None
    x = b.copy()
    x[5] = np.nan
    assert morph(p_wave_notches, x, FS, 80, 120) is None  # a NaN beat, as before
    with pytest.raises(ValueError):  # any other error is still raised
        morph(st_segment_shape, b, FS, None)


# ---- raw_rows (06-02)

def test_raw_rows_accepts_samples_by_leads():
    k = np.arange(600.0)
    x = np.vstack([np.sin(k / (5 + i)) for i in range(12)])  # 12 x 600
    names = ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6"]
    assert np.array_equal(raw_rows(x.T, names), x)
    assert np.array_equal(raw_rows(x.T, names, names), x)
    assert np.array_equal(raw_rows(x, names, names), x)
    assert np.array_equal(raw_rows(x.T, ["II", "V1"], names), x[[1, 6]])
    sq = x[:, :12]  # 12 x 12: read as leads x samples
    assert np.array_equal(raw_rows(sq, names), sq)
    assert np.array_equal(raw_rows(sq, names, names), sq)
    assert np.array_equal(raw_rows(x[0], ["I"]), x[:1])            # a 1-D vector is one lead
    assert np.array_equal(raw_rows(x[0][:, None], ["I"]), x[:1])   # and so is a column
    with pytest.raises(ValueError):
        raw_rows(x[:5], names)


# ---- avg_beat_multilead (06-03, 06-06, 06-08), avg_beat_trimmed_multilead (06-06)

def _two_lead_record(n=300):
    k = np.arange(n)
    return np.vstack([np.sin(k / 7.0) + 0.3 * np.cos(1.3 * k), np.cos(k / 5.0) + 0.2 * np.sin(2.9 * k + 1)])


def test_best_beat_of_two_whole_beats_is_the_earliest():
    x = _two_lead_record()
    for pk in ([100, 200], [37, 93], [51, 107], [44, 144], [30, 218], [58, 180], [65, 154]):
        a, n = avg_beat_multilead(x, pk, 20, 20, method="best_beat")
        assert np.array_equal(a, x[:, pk[0] - 20:pk[0] + 21])
        assert np.array_equal(n, np.full(41, 2))
    # a copy of the first beat later in the record: equally close (deviation equal), the earliest is returned
    y = x.copy()
    y[:, 180:221] = y[:, 80:121]
    a, _ = avg_beat_multilead(y, [100, 150, 200], 20, 20, method="best_beat")
    assert np.array_equal(a, y[:, 80:121])
    # a beat that is clearly the closest is still chosen, wherever it is
    z = np.vstack([np.zeros(300), np.zeros(300)])
    z[:, 100] = 5.0
    z[:, 150] = 1.0
    z[:, 200] = 1.2
    z[:, 250] = -3.0
    a, _ = avg_beat_multilead(z, [100, 150, 200, 250], 10, 10, method="best_beat")
    assert a[0, 10] in (1.0, 1.2) and np.array_equal(a, z[:, 190:211] if a[0, 10] == 1.2 else z[:, 140:161])


def test_infinite_samples_are_left_out():
    x = np.zeros((1, 100))
    x[0, [10, 30, 50, 70]] = [-np.inf, 5, 7, 9]
    pk = [10, 30, 50, 70]
    a, n = avg_beat_trimmed_multilead(x, pk, 0, 0, trim=0.0)
    assert a.tolist() == [[7.0]] and n.tolist() == [3]
    x[0, 10] = np.inf
    a, n = avg_beat_trimmed_multilead(x, pk, 0, 0, trim=0.0)
    assert a.tolist() == [[7.0]] and n.tolist() == [3]
    for method in ("mean", "median"):
        for bad in (np.inf, -np.inf):
            x[0, 10] = bad
            a, n = avg_beat_multilead(x, pk, 0, 0, method=method)
            assert a.tolist() == [[7.0]] and n.tolist() == [3], (method, bad)


def test_robust_methods_use_the_beats_without_a_missing_sample():
    # 06-08: one NaN sample in one lead leaves that beat out of all leads; n_beats is the coverage of all beats
    x = _two_lead_record(500)
    pk = [100, 200, 300, 400]
    y = x.copy()
    y[0, 205] = np.nan
    a, n = avg_beat_multilead(y, pk, 20, 20, method="best_beat")
    b, _ = avg_beat_multilead(x, [100, 300, 400], 20, 20, method="best_beat")
    assert np.array_equal(a, b)
    assert n[25] == 3 and n[0] == 4
    a, _ = avg_beat_multilead(y, pk, 20, 20, method="robust_median")
    b, _ = avg_beat_multilead(x, [100, 300, 400], 20, 20, method="robust_median")
    assert np.array_equal(a, b)


# ---- ecg_morphology_qrs_12lead (06-04, 06-09)

def test_broad_s_without_an_r_wave_needs_broad_s_ms():
    n = 400
    t = _g(n, 200, 300, 20)
    narrow_qs = _g(n, -800, 170, 2.5) + t                      # QS of 26 ms
    wide_qs = _g(n, -800, 170, 7.0) + t                        # QS of more than 40 ms
    r_s = _g(n, 300, 165, 3.0) + _g(n, -800, 178, 4.0) + t     # rS: S longer than R
    pts = {"qrs_onset": 150, "qrs_offset": 195, "t_onset": 260, "t_peak": 300, "t_offset": 340}
    o = ecg_morphology_qrs_12lead(_delineation(("V1", "V2", "V3"), [narrow_qs, wide_qs, r_s], [pts] * 3), FS)
    assert o["broad_S"] == [False, True, True]
    w = qrs_wave_segments(narrow_qs, FS, 150, 195)["waves"]
    assert [q["name"] for q in w] == ["QS"] and w[0]["dur_ms"] < 40.0
    w = qrs_wave_segments(wide_qs, FS, 150, 195)["waves"]
    assert [q["name"] for q in w] == ["QS"] and w[0]["dur_ms"] > 40.0


def test_delta_wave_polarity_can_be_zero():
    # 06-09 (help only): the documented third value, isoelectric initial forces
    b = _pqrst()
    pts = dict(GOOD, qrs_onset=140)
    o = ecg_morphology_qrs_12lead(_delineation(("I", "II", "aVF"), [b, b, b], [pts] * 3), FS)
    assert np.isnan(o["delta_wave_polarity"][0]) and o["delta_wave_polarity"][1:].tolist() == [0.0, 0.0]


# ---- smooth, split_signed (06-05)

def _integer_beat():
    # integer uV; the 3-sample means at samples 100 and 106 are exactly 20 uV, the wave threshold
    x = np.zeros(200)
    x[100:107] = [25, 35, 300, 600, 300, 35, 25]
    return x


def test_moving_average_of_integer_samples_is_exact():
    x = _integer_beat()
    y = smooth(x, FS, 6.0)  # 3 samples
    exact = np.array([(x[i - 1] + x[i] + x[i + 1]) / 3 for i in range(1, 199)])
    assert np.array_equal(y[1:199], exact)
    assert y[100] == 20.0 and y[106] == 20.0
    k = np.arange(300)
    x = np.round(400 * np.sin(k / 9.0) + 150 * np.cos(k / 2.3))  # any integer-valued beat, 5 and 9 sample windows
    for ms, w in ((10.0, 5), (18.0, 9)):
        y = smooth(x, FS, ms)
        h = w // 2
        exact = np.array([x[i - h:i + h + 1].sum() / w for i in range(h, 300 - h)])
        assert np.array_equal(y[h:300 - h], exact)


def test_wave_duration_with_levels_exactly_on_the_threshold():
    r = qrs_wave_segments(_integer_beat(), FS, 80, 130, {"smooth_ms": 6.0})
    assert [w["name"] for w in r["waves"]] == ["R"]
    assert r["waves"][0]["dur_ms"] == 14.0  # samples 100 to 106: the two samples at exactly 20 uV count


def test_sample_on_the_level_has_no_sign():
    assert [(w["sign"], w["start"], w["end"]) for w in split_signed([1e-13, 50, 30, -1e-13, -40], 0, 20.0)] == \
        [(1, 1, 2), (-1, 4, 4)]
    # through qrs_wave_segments: the samples beside the level differ from it by round-off only
    x = np.full(200, 100.0)
    x[81:86] = [100 + 1e-13, 150, 130, 100 - 1e-13, 60]
    assert x[81] > 100.0 > x[84]
    r = qrs_wave_segments(x, FS, 80, 120)
    assert [(w["name"], w["start"], w["end"]) for w in r["waves"]] == [("R", 82, 83), ("S", 85, 85)]


# ---- wave_synchrony_index (06-10)

def _locked_record(n_beats=12, noise=5.0):
    # one lead pair with a P wave (100 uV) locked 80 samples before each R wave (1000 uV), plus deterministic noise
    n = 500 * (n_beats + 1)
    k = np.arange(n)
    pk = 400 + 500 * np.arange(n_beats)
    x = np.vstack([noise * np.sin(k / 3.1) + noise * np.cos(1.7 * k), noise * np.cos(k / 4.3) + noise * np.sin(2.3 * k)])
    for p in pk:
        x += np.vstack([_g(n, 1000, p, 5) + _g(n, 100, p - 80, 10), _g(n, 700, p, 5) + _g(n, 80, p - 80, 10)])
    return x, pk


def test_wave_synchrony_index():
    x, pk = _locked_record()
    pre, post = 125, 225
    avg, _ = avg_beat_multilead(x, pk, pre, post)
    c = pre
    # the P wave, locked to the beats: correlation and energy ratio near 1
    r, er, n = wave_synchrony_index(x, pk, avg, c, c - 110, c - 50)
    assert r > 0.9 and er > 0.8 and n == len(pk)
    # the same segment of beats aligned at shifted samples: not locked
    shift = np.array([-140, 90, -60, 150, -100, 30, 120, -150, 70, -30, 140, -80])
    pos = pk + shift
    avg2, _ = avg_beat_multilead(x, pos, pre, post)
    r2, er2, n2 = wave_synchrony_index(x, pos, avg2, c, c - 110, c - 50)
    assert r2 < 0.3 and er2 < 0.5 and n2 == len(pk)
    # no beat whose segment lies inside the record
    r3, er3, n3 = wave_synchrony_index(x, [0, 1], avg, c, c - 110, c - 50)
    assert np.isnan(r3) and np.isnan(er3) and n3 == 0
    # a flat record: correlation 0, energy ratio NaN, every beat counted
    z = np.zeros_like(x)
    r4, er4, n4 = wave_synchrony_index(z, pk, np.zeros_like(avg), c, c - 110, c - 50)
    assert r4 == 0.0 and np.isnan(er4) and n4 == len(pk)
    # a single lead given as a 1-D vector
    r5, _, n5 = wave_synchrony_index(x[0], pk, avg[0], c, c - 110, c - 50)
    assert r5 > 0.9 and n5 == len(pk)


# ---- conventions pinned (ecg-diagnosis review F6, F1); rs_interval: the 5.0.0 convention is now the option
# rs_definition "any_r_then_s", the default follows Brugada et al. 1991 (test_v510_rs_interval.py)

def test_rs_interval_any_r_then_s_counts_qrs_and_measures_from_the_qrs_onset():
    n = 300
    x = _g(n, -150, 110, 3) + _g(n, 900, 122, 4) + _g(n, -500, 136, 4)  # q, R, S
    waves = qrs_wave_segments(x, FS, 100, 150)["waves"]
    assert [w["name"] for w in waves] == ["Q", "R", "S"]
    res = rs_interval(waves, 100, FS, "any_r_then_s")
    assert res["rs"] is True
    assert res["interval_ms"] == 1000.0 * (waves[2]["peak"] - 100) / FS  # from the QRS onset: the Q wave is included
    assert res["interval_ms"] > 1000.0 * (waves[2]["peak"] - waves[1]["start"]) / FS
    default = rs_interval(waves, 100, FS)       # Brugada et al. 1991: a qRS complex is not an RS complex
    assert default["rs"] is False and np.isnan(default["interval_ms"])


def _coved(j_uv, n=300, j=100, tp=180):
    # J point at j_uv, a convex descending ST into a negative T peak (-200 uV) at tp
    x = np.full(n, float(j_uv))  # the level before J is that of J, so that the smoothing does not lower J
    u = np.arange(tp - j + 1) / (tp - j)
    x[j:tp + 1] = j_uv - (j_uv + 200.0) * u ** 2
    x[tp + 1:] = -200.0 * np.exp(-np.arange(n - tp - 1) / 20.0)
    return x


def test_coved_needs_coved_min_elev_uv():
    # Item 160 as decided for 5.1.0 (test_v510_ecg_decisions.py): the 200 uV floor is the option coved_min_elev_uV
    # = 200 (the 5.0.0 default); by default a coved shape needs the 50 uV of brugada_min_elev_uV
    type1 = {"coved_min_elev_uV": 200.0}
    assert st_segment_shape(_coved(260.0), FS, 100, type1, t_peak=180)["brugada"] == "coved"
    assert st_segment_shape(_coved(150.0), FS, 100, type1, t_peak=180)["brugada"] == "other"
    assert st_segment_shape(_coved(150.0), FS, 100, t_peak=180)["brugada"] == "coved"
