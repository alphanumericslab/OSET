"""Tests of the six decisions taken for OSET 5.1.0 on the questions raised by the ecg-diagnosis review. Each default
is the standard reading; the value that reproduces OSET 5.0.0 is tested next to it. Mirrored by
matlab/tests/unit/test_v510_ecg_decisions.m.

- st_segment_shape: 'coved' is a shape. Its J elevation floor ``coved_min_elev_uV`` defaults to
  ``brugada_min_elev_uV`` (50 uV; 200 uV in 5.0.0); the 200 uV of the type 1 pattern is a test on ``j_uV`` made by
  the caller. ``saddleback_needs_positive_t`` (True) lets a saddle-back be followed by a T wave that is not
  positive.
- beat_clustering_correlation, ecg_delineate_12lead: a beat whose clustering window leaves the record, or runs into
  a constant run of all leads that reaches the record's edge, is incomplete: in no cluster, in no template, and
  reported; its R peak is kept (``exclude_incomplete`` / ``cluster_exclude_incomplete`` False: 5.0.0).
- pacing_analysis_12lead: a spike inside a QRS complex belongs to no beat (``spike_in_qrs``: 'unknown',
  'ventricular', or 'next_beat' as in 5.0.0); ``in_qrs_chamber`` of pace_spike_classify.
- atrial_activity_12lead: the event selection tests the marched atrial rhythm against the mean RR interval
  (``march_select_rr_stat``; 'median': 5.0.0).
- beat_class_rhythm: the beat after a premature beat is exempt from the lateness test only when the two RR
  intervals around the premature beat span at most 2 x the reference RR x ``compensatory_pause_tol`` (1.2).
- ecg_features_12lead: ``ptf_monophasic`` ('whole_p', or 'zero') for the P terminal force of an entirely negative P.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
import scipy.io as sio

from oset.ecg.beats import beat_classify_12lead, beat_clustering_correlation
from oset.ecg.delineation import ecg_delineate_12lead
from oset.ecg.features import ecg_features_12lead
from oset.ecg.morphology import ecg_morphology_st_t_12lead, st_segment_shape
from oset.ecg.pacing import pace_spike_classify, pacing_analysis_12lead
from oset.ecg.rhythm import atrial_activity_12lead, beat_class_rhythm
from oset.ecg.rhythm.atrial_activity_12lead import _select_p

pytestmark = pytest.mark.unit

NEW = Path(__file__).resolve().parents[3]
LEADS = ("I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6")
FS = 500.0                  # Hz: sampling frequency of ecg_0006 and of the synthetic records, unless stated
TYPE1_J_UV = 200.0          # uV: J elevation of the Brugada type 1 pattern (the caller's test on j_uV)


# ------------------------------------------------------------------------------------------ 1. st_segment_shape

def _coved(j_uv, n=300, j=100, tp=180):
    # J point (sample j) at j_uv, a convex descending ST into a negative T peak (-200 uV) at tp
    x = np.full(n, float(j_uv))
    u = np.arange(tp - j + 1) / (tp - j)
    x[j:tp + 1] = j_uv - (j_uv + 200.0) * u ** 2
    x[tp + 1:] = -200.0 * np.exp(-np.arange(n - tp - 1) / 20.0)
    return x


def _saddle(t_uv, n=300, j=100, tp=200):
    # J point at 250 uV, a trough at 120 uV, a rise to 200 uV, then the T peak (t_uv) at tp
    return np.interp(np.arange(n) - j, [0, 20, 50, tp - j, n - j], [250.0, 120.0, 200.0, t_uv, 0.0])


def test_coved_is_a_shape_from_brugada_min_elev_uv():
    for j_uv in (60.0, 150.0, 199.0, 260.0):
        r = st_segment_shape(_coved(j_uv), FS, 100, t_peak=180)
        assert r["brugada"] == "coved"
        # the type 1 pattern is the caller's test on the J elevation
        assert (r["brugada"] == "coved" and r["j_uV"] >= TYPE1_J_UV) == (j_uv >= TYPE1_J_UV)
    assert st_segment_shape(_coved(40.0), FS, 100, t_peak=180)["brugada"] == "other"    # below brugada_min_elev_uV
    # the floor follows brugada_min_elev_uV when not given
    assert st_segment_shape(_coved(60.0), FS, 100, {"brugada_min_elev_uV": 100.0}, t_peak=180)["brugada"] == "other"
    # OSET 5.0.0: coved_min_elev_uV = 200
    v500 = {"coved_min_elev_uV": 200.0}
    assert [st_segment_shape(_coved(j), FS, 100, v500, t_peak=180)["brugada"] for j in (60.0, 150.0, 199.0, 260.0)] \
        == ["other", "other", "other", "coved"]


def test_saddleback_needs_positive_t_option():
    assert st_segment_shape(_saddle(300.0), FS, 100, t_peak=200)["brugada"] == "saddleback"
    opt = {"saddleback_needs_positive_t": False}
    for t_uv in (-200.0, 0.0):
        assert st_segment_shape(_saddle(t_uv), FS, 100, t_peak=200)["brugada"] == "other"   # default, as 5.0.0
        assert st_segment_shape(_saddle(t_uv), FS, 100, opt, t_peak=200)["brugada"] == "saddleback"
    assert st_segment_shape(_saddle(300.0), FS, 100, opt, t_peak=200)["brugada"] == "saddleback"
    # the option changes nothing of a coved or a flat segment
    assert st_segment_shape(_coved(150.0), FS, 100, opt, t_peak=180)["brugada"] == "coved"
    assert st_segment_shape(np.full(300, 150.0), FS, 100, opt, t_peak=200)["brugada"] == "other"


def test_st_morphology_of_the_12lead_function_follows_the_default():
    # ecg_morphology_st_t_12lead is the caller of st_segment_shape: ST_morphology is the shape; st_params restores
    # the 200 uV floor of 5.0.0
    n = 300
    beat = _coved(150.0, n) + 1000.0 * np.exp(-0.5 * ((np.arange(n) - 85) / 4.0) ** 2)
    beat[:75] = 0.0                     # the isoelectric level (that of the QRS onset) is 0: J is at 150 uV
    pts = {"qrs_onset": 70, "qrs_offset": 100, "t_onset": 140, "t_peak": 180, "t_offset": 260}
    leads = ("V1", "V2")
    d = {"leads": leads, "ecg_filtered": np.zeros((2, 2000)), "r_peaks": np.array([500, 1000, 1500]),
         "dominant": np.array([True] * 3), "avg_beat": np.tile(beat, (2, 1)), "beat_labels": np.zeros(3, int),
         "beat_lags": np.zeros(3, int), "cluster_corr": np.ones(3), "info": {},
         "named_points": {"beats": [{}, {}, {}], "leads": [pts, pts], "global": {}, "own": {}}}
    assert ecg_morphology_st_t_12lead(d, FS)["ST_morphology"] == ["coved", "coved"]
    out = ecg_morphology_st_t_12lead(d, FS, st_params={"coved_min_elev_uV": 200.0})
    assert out["ST_morphology"] == ["other", "other"]


# --------------------------------------------------------------- 2. incomplete beats at the edges of the record

CL_FS = 500.0                           # Hz
CL_N = 3000                             # samples
CL_PEAKS = np.arange(300, 2800, 400)    # 0-based R peaks of the synthetic record (7 beats)


def _cluster_record():
    """Three leads of identical beats (QRS and T waves) on a slow 20 uV wander, so that no stretch is constant."""
    t = np.arange(CL_N)
    b = sum(1000.0 * np.exp(-0.5 * ((t - r) / 5.0) ** 2) + 250.0 * np.exp(-0.5 * ((t - r - 120) / 25.0) ** 2)
            for r in CL_PEAKS)
    w = 20.0 * np.sin(2 * np.pi * t / 700.0)
    return np.vstack([b + w, 0.6 * b - w, -0.8 * b + 0.5 * w])


def test_clustering_complete_record_is_unchanged():
    x = _cluster_record()
    out = beat_clustering_correlation(x, CL_FS, CL_PEAKS)
    assert len(out) == 3                                    # the three outputs of 5.0.0 by default
    labels, lags, corr, inc = beat_clustering_correlation(x, CL_FS, CL_PEAKS, return_incomplete=True)
    assert np.array_equal(labels, out[0]) and not inc.any() and inc.dtype == bool
    old = beat_clustering_correlation(x, CL_FS, CL_PEAKS, exclude_incomplete=False)
    for a, b in zip(out, old):
        assert np.array_equal(a, b)
    assert np.all(labels == 0)


def test_clustering_beat_cut_by_a_flat_tail_is_incomplete():
    x = _cluster_record()
    cut = CL_PEAKS[-1] + 3                                  # the record is constant from 3 samples after the last R
    x[:, cut:] = x[:, [cut]]
    labels, lags, corr, inc = beat_clustering_correlation(x, CL_FS, CL_PEAKS, return_incomplete=True)
    assert inc.tolist() == [False] * 6 + [True]
    assert labels.tolist() == [0] * 6 + [-1] and lags[-1] == 0 and math.isnan(corr[-1])
    assert np.all(corr[:-1] > 0.99)
    # OSET 5.0.0: every beat is clustered, the cut beat makes a cluster of its own; it is still reported
    l5, _, c5, i5 = beat_clustering_correlation(x, CL_FS, CL_PEAKS, exclude_incomplete=False, return_incomplete=True)
    assert l5.tolist() == [0] * 6 + [1] and math.isfinite(c5[-1]) and i5.tolist() == inc.tolist()
    # the flat run must be of all leads and reach the edge: one lead still moving, or a flat run inside, is data
    y = x.copy()
    y[2, cut:] = _cluster_record()[2, cut:]
    assert not beat_clustering_correlation(y, CL_FS, CL_PEAKS, return_incomplete=True)[3].any()
    z = _cluster_record()
    z[:, 1000:1080] = z[:, [1000]]
    assert not beat_clustering_correlation(z, CL_FS, CL_PEAKS, return_incomplete=True)[3].any()


def test_clustering_window_leaving_the_record_and_edge_signal():
    x = _cluster_record()
    first = 20                                              # the first beat's window (60 ms + 10 ms lag) starts before 0
    x0 = x[:, CL_PEAKS[0] - first:]
    pk = CL_PEAKS - (CL_PEAKS[0] - first)
    labels, _, _, inc = beat_clustering_correlation(x0, CL_FS, pk, return_incomplete=True)
    assert inc.tolist() == [True] + [False] * 6 and labels.tolist() == [-1] + [0] * 6
    # edge_signal: the flat run is looked for in the signal before filtering (a filter turns it into a transient)
    raw = _cluster_record()
    cut = CL_PEAKS[-1] + 3
    raw[:, cut:] = raw[:, [cut]]
    flt = raw + np.linspace(0.0, 5.0, CL_N)                 # stands for the filtered signal: no constant run left
    assert not beat_clustering_correlation(flt, CL_FS, CL_PEAKS, return_incomplete=True)[3].any()
    inc = beat_clustering_correlation(flt, CL_FS, CL_PEAKS, edge_signal=raw, return_incomplete=True)[3]
    assert inc.tolist() == [False] * 6 + [True]
    with pytest.raises(ValueError, match="edge_signal"):
        beat_clustering_correlation(flt, CL_FS, CL_PEAKS, edge_signal=raw[:, :-1])


@pytest.fixture(scope="module")
def cut_record():
    """ecg_0006 (12 leads x 5000 samples, uV, 500 Hz) held constant from sample 4814 on: 11 ms after its last R peak."""
    x = np.asarray(sio.loadmat(NEW / "datasets" / "sample-data" / "ecg_0006.mat")["data"], dtype=float)
    y = x.copy()
    y[:, 4814:] = y[:, [4814]]
    return {"x": x, "y": y}


def test_delineation_reports_the_incomplete_beat(cut_record):
    full = ecg_delineate_12lead(cut_record["x"], FS, LEADS, fiducial_source="average")
    assert full["incomplete_beats"].size == 0 and np.all(full["beat_labels"] == 0)
    d = ecg_delineate_12lead(cut_record["y"], FS, LEADS, fiducial_source="average")
    r = d["r_peaks"]
    assert r.size == full["r_peaks"].size                   # the R peak stays: RR intervals and rate are unchanged
    assert d["incomplete_beats"].tolist() == [int(r[-1])]
    assert d["beat_labels"].tolist() == [0] * (r.size - 1) + [-1]
    assert not d["dominant"][-1] and all(d["dominant"][:-1])
    assert math.isnan(d["cluster_corr"][-1])
    assert d["info"]["params"]["cluster_exclude_incomplete"] is True
    # the incomplete beat is no beat of the average: the global points are those of the complete record's beats
    for k in ("QRSon", "QRSoff"):
        assert abs(d["global_points"][k] - full["global_points"][k]) <= 2
    f = ecg_features_12lead(cut_record["y"], FS, LEADS, delineation=d)
    f0 = ecg_features_12lead(cut_record["x"], FS, LEADS, delineation=full)
    assert f["R_peaks_count"] == f0["R_peaks_count"]
    assert f["ventricular_rate_bpm"] == pytest.approx(f0["ventricular_rate_bpm"], abs=0.5)
    # its class is not decided
    b = beat_classify_12lead(cut_record["y"], FS, d, LEADS)
    assert b["beat_class"][-1] == "unclassified" and not b["usable"][-1]
    assert all(c == "dominant" for c in b["beat_class"][:-1])
    # OSET 5.0.0: the cut beat is clustered (a shape of its own) and classified
    d5 = ecg_delineate_12lead(cut_record["y"], FS, LEADS, fiducial_source="average", cluster_exclude_incomplete=False)
    assert d5["beat_labels"].tolist() == [0] * (r.size - 1) + [1]
    assert d5["incomplete_beats"].tolist() == [int(r[-1])]  # reported whatever the option
    assert d5["info"]["params"]["cluster_exclude_incomplete"] is False
    assert beat_classify_12lead(cut_record["y"], FS, d5, LEADS)["usable"][-1]


# ------------------------------------------------------------------------------- 3. a pace spike inside a QRS

PACE_R = (300, 500, 700, 900, 1100)     # 0-based R peaks (fs 500 Hz: RR 400 ms)
PACE_SPIKE = 330                        # 0-based: 60 ms after the first R peak, inside its QRS (R - 60 .. R + 100 ms)


def _paced_record():
    """Five wide beats in 12 leads and one 3000 uV spike inside the first QRS complex; its delineation by hand."""
    t = np.arange(1400)
    b = sum(1000.0 * np.exp(-0.5 * ((t - r) / 12.0) ** 2) for r in PACE_R)
    x = np.tile(b, (12, 1))
    x[:, PACE_SPIKE] += 3000.0
    n = len(PACE_R)
    d = {"leads": LEADS, "ecg_filtered": x.copy(), "r_peaks": np.array(PACE_R), "dominant": np.array([True] * n),
         "avg_beat": np.zeros((12, 200)), "beat_labels": np.zeros(n, int), "beat_lags": np.zeros(n, int),
         "cluster_corr": np.ones(n), "info": {},
         "named_points": {"beats": [{"qrs_onset": r - 30, "qrs_offset": r + 50} for r in PACE_R],
                          "leads": [{} for _ in LEADS], "global": {}, "own": {}}}
    return x, d


def test_spike_inside_a_qrs_belongs_to_no_beat():
    x, d = _paced_record()
    out = pacing_analysis_12lead(x, FS, d, LEADS)
    assert out["pace_spikes"].tolist() == [PACE_SPIKE]
    assert out["spike_chamber"] == ["unknown"] and out["spike_beat"].tolist() == [-1]
    assert out["beat_paced"] == [None] * 5 and out["pace_spike_associated_count"] == 0.0
    # a pseudo-fusion spike: ventricular, its beat not paced
    out = pacing_analysis_12lead(x, FS, d, LEADS, spike_in_qrs="ventricular")
    assert out["spike_chamber"] == ["ventricular"] and out["spike_beat"].tolist() == [-1]
    assert out["beat_paced"] == [None] * 5 and out["pace_spike_associated_count"] == 1.0
    # OSET 5.0.0: the QRS offsets are not used, the spike is an atrial spike of the next beat
    out = pacing_analysis_12lead(x, FS, d, LEADS, spike_in_qrs="next_beat")
    assert out["spike_chamber"] == ["atrial"] and out["spike_beat"].tolist() == [1]
    assert out["beat_paced"] == [None, "atrial", None, None, None]
    with pytest.raises(ValueError, match="spike_in_qrs"):
        pacing_analysis_12lead(x, FS, d, LEADS, spike_in_qrs="atrial")


def test_pace_spike_classify_in_qrs_chamber():
    on = [r - 30 for r in PACE_R]
    off = [r + 50 for r in PACE_R]
    ch, bo, bp = pace_spike_classify([PACE_SPIKE], PACE_R, FS, qrs_onsets=on, qrs_offsets=off)
    assert (ch, bo.tolist(), bp) == (["unknown"], [-1], [None] * 5)
    ch, bo, bp = pace_spike_classify([PACE_SPIKE], PACE_R, FS, qrs_onsets=on, qrs_offsets=off,
                                     in_qrs_chamber="ventricular")
    assert (ch, bo.tolist(), bp) == (["ventricular"], [-1], [None] * 5)
    # a spike before the QRS is not concerned
    ch, bo, bp = pace_spike_classify([PACE_R[1] - 40], PACE_R, FS, qrs_onsets=on, qrs_offsets=off,
                                     in_qrs_chamber="ventricular")
    assert (ch, bo.tolist(), bp[1]) == (["ventricular"], [1], "ventricular")
    with pytest.raises(ValueError, match="in_qrs_chamber"):
        pace_spike_classify([PACE_SPIKE], PACE_R, FS, qrs_onsets=on, qrs_offsets=off, in_qrs_chamber="atrial")


# ------------------------------------------------------------- 4. the RR statistic of the P-wave selection

WB_FS = 1000.0                                          # Hz: one sample per ms
WB_RR_MS = (900, 860, 840, 1400) * 2                    # ms: two 5:4 Wenckebach cycles (mean 1000, median 880)
WB_PP_MS = 800.0                                        # ms: the atrial cycle, 5 P waves per 4 QRS complexes
WB_R = tuple(int(v) for v in 1000 + np.concatenate(([0], np.cumsum(WB_RR_MS))))     # 0-based R peaks
WB_BLOCKED = (WB_R[3] + 500, WB_R[7] + 500)             # 0-based onsets of the blocked P waves, in the pauses


def _wenckebach_select(**kw):
    """The onsets kept by the event selection for the beats' own P waves and the two blocked P waves, which match
    the template only as well as the march asks (0.7)."""
    empty = {"leads": ["II"], "ecg_filtered": np.zeros((1, 100)), "r_peaks": np.zeros(0, int), "dominant": [],
             "beat_labels": [], "beat_lags": [], "cluster_corr": [], "named_points": {}, "info": {},
             "avg_beat": np.zeros((1, 0))}
    p = dict(atrial_activity_12lead(empty, WB_FS, **kw)["params"])
    p.update(select_corr_min=0.9, select_fill=False)
    beats = [{"r_peak": r, "normal": True,
              "points": {"p_onset": r - 200, "qrs_onset": r - 40, "qrs_offset": r + 40, "t_offset": r + 300}}
             for r in WB_R]
    v = SimpleNamespace(fs=WB_FS, beats=beats, beat_p_corr=[None] * len(beats), detection_points={},
                        signals=np.zeros((1, WB_R[-1] + 1000)), p_sync=None)
    own = [r - 200 for r in WB_R]
    merged = sorted([(o, 0.95, True) for o in own] + [(o, 0.7, False) for o in WB_BLOCKED])
    a = {"march": {"accepted": True, "on_grid": np.ones(len(merged), bool), "cycle_ms": WB_PP_MS},
         "core_p": [(i, o, o + 40) for i, o in enumerate(own)], "tpl": np.ones(10)}
    out, _, _ = _select_p(v, a, merged, p)
    return [int(o) for o, _, _ in out], own


def test_wenckebach_blocked_p_waves_are_kept_with_the_mean_rr():
    # more P waves than QRS complexes: the atrial cycle (800 ms) is below the mean RR (1000 ms), but not below 0.9 x
    # the median RR (880 ms), which is the RR of the conducted beats
    kept, own = _wenckebach_select()
    assert kept == sorted(own + list(WB_BLOCKED))
    kept, own = _wenckebach_select(march_select_rr_stat="median")       # OSET 5.0.0
    assert kept == own
    # march_rr_stat is the statistic of the 'marched' evidence only: it does not move the selection
    kept, own = _wenckebach_select(march_rr_stat="median")
    assert kept == sorted(own + list(WB_BLOCKED))


# ------------------------------------------------------------------ 5. the beat after a premature beat

CP_FS = 1000.0      # Hz
CP_RR_MS = 800      # ms: the sinus cycle
CP_PREM_MS = 500    # ms: the coupling interval of the premature atrial beat


def _after_premature(pause_ms, dominant_shape=True, **kw):
    """Classes of a premature atrial beat and of the beat without P wave that ends the pause after it."""
    r = [1000 + CP_RR_MS * k for k in range(5)]
    r.append(r[-1] + CP_PREM_MS)
    r.append(r[-1] + pause_ms)
    r += [r[-1] + CP_RR_MS * k for k in (1, 2, 3)]
    n = len(r)
    dom = [True] * n
    dom[6] = dominant_shape
    pr = [160.0] * n
    pc = [0.95] * n
    pr[6] = pc[6] = float("nan")
    cls, _ = beat_class_rhythm(r, CP_FS, dom, qrs_ms=[90.0] * n, pr_ms=pr, p_corr=pc, **kw)
    return cls[6]


def test_beat_after_premature_exempt_up_to_compensatory_pause():
    # the two RR intervals around the premature beat: 500 + pause, against 2 x 800 ms x the tolerance (1.2: 1920 ms)
    assert _after_premature(1100) == "dominant"             # 1600 ms: a full compensatory pause
    assert _after_premature(1300) == "dominant"             # 1800 ms: within the tolerance
    assert _after_premature(1600) == "junctional_escape"    # 2100 ms: longer than any compensatory pause
    assert _after_premature(2400) == "junctional_escape"
    # the tolerance is an input
    assert _after_premature(1300, compensatory_pause_tol=1.0) == "junctional_escape"
    assert _after_premature(1100, compensatory_pause_tol=1.0) == "dominant"
    # OSET 5.0.0, dominant shape: always exempt
    assert _after_premature(2400, compensatory_pause_tol=float("inf")) == "dominant"
    # a narrow beat of another shape: the same rule (5.0.0 had no exemption there: compensatory_pause_tol = 0)
    assert _after_premature(1100, dominant_shape=False) == "unclassified"
    assert _after_premature(1600, dominant_shape=False) == "junctional_escape"
    assert _after_premature(1100, dominant_shape=False, compensatory_pause_tol=0.0) == "junctional_escape"


# ------------------------------------------------------- 6. P terminal force of an entirely negative P wave

PTF_N = 600                             # samples of the synthetic average beat
#: (sample, uV) knots of the beat: P, Q -50, R 1000, S -300, T 300 uV; the P wave (130 to 170) is given per test
PTF_QRST = ((235, 0.0), (240, -50.0), (244, 0.0), (250, 1000.0), (256, 0.0), (262, -300.0), (270, 0.0), (340, 0.0),
            (400, 300.0), (450, 0.0), (PTF_N - 1, 0.0))
PTF_POINTS = {"p_onset": 130, "p_peak": 150, "p_offset": 170, "qrs_onset": 235, "qrs_offset": 270, "t_onset": 340,
              "t_peak": 400, "t_offset": 450, "u_onset": None, "u_peak": None, "u_offset": None}
MS = 1000.0 / FS                        # ms per sample


def _ptf(p_knots, **kw):
    t, v = zip(*(((0, 0.0), (130, 0.0)) + tuple(p_knots) + ((170, 0.0),) + PTF_QRST))
    x = np.interp(np.arange(PTF_N), t, v)
    d = {"leads": LEADS, "avg_beat": np.tile(x, (len(LEADS), 1)), "r_peaks": np.arange(250, 5250, 500),
         "named_points": {"global": dict(PTF_POINTS), "leads": [dict(PTF_POINTS) for _ in LEADS],
                          "beats": [{"p_onset": 130 + 500 * k} for k in range(10)]}}
    f = ecg_features_12lead(None, FS, LEADS, delineation=d, **kw)
    return f["P_terminal_force_uVms"], f["P_terminal_neg_amp_uV"], f["P_terminal_neg_dur_ms"]


def test_ptf_monophasic_switch():
    negative = ((150, -100.0),)                             # an entirely negative P wave of 100 uV
    assert _ptf(negative) == (100.0 * 40 * MS, 100.0, 40 * MS)                      # the whole wave (as 5.0.0)
    assert _ptf(negative, ptf_monophasic="whole_p") == _ptf(negative)
    assert _ptf(negative, ptf_monophasic="zero") == (0.0, 0.0, 0.0)                 # no terminal component
    # a biphasic P wave (+80 uV, then -60 uV) is measured the same way with both values
    biphasic = ((140, 80.0), (150, 0.0), (160, -60.0))
    assert _ptf(biphasic)[1] == 60.0 and _ptf(biphasic)[0] > 0.0
    assert _ptf(biphasic, ptf_monophasic="zero") == _ptf(biphasic)
    # an upright P wave has no terminal component with either
    assert _ptf(((150, 100.0),)) == _ptf(((150, 100.0),), ptf_monophasic="zero") == (0.0, 0.0, 0.0)
    with pytest.raises(ValueError, match="ptf_monophasic"):
        _ptf(negative, ptf_monophasic="half")
