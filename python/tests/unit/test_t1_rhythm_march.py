"""Tracker items 171, 172 and 173 (OSET review, 2026-12-22) of the 12-lead rhythm analysis, mirrored by
matlab/tests/unit/test_t1_rhythm_march.m:

- 171: av_conduction_pattern gives NaN (not -1) in p_of_beat for a beat without a conducting P wave, as MATLAB and
  p_qrs_pairing.
- 172: the evidence of atrial_activity_12lead keeps the spectrum's organization index and relative power (NaN when
  missing); the 0 that replaces a missing value stays inside the flutter test.
- 173: march_rr_stat ('median' default, or 'mean') is the RR statistic of the tests of a marched atrial rhythm
  faster than the ventricles (the event selection used the mean RR, the marched-P test of rhythm_analysis_12lead
  the median); any other value raises.

The stub views are built so that the median RR (600 ms) and the mean RR (1000 ms) put a marched atrial cycle of
700 ms on either side of the 10 % tolerance.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from types import SimpleNamespace

import numpy as np
import pytest

from oset.ecg.rhythm import atrial_activity_12lead, av_conduction_pattern, rhythm_analysis_12lead
from oset.ecg.rhythm.atrial_activity_12lead import _classify, _evidence_out, _select_p
from oset.ecg.rhythm.rhythm_analysis_12lead import _marched_p

FS_HZ = 1000.0                          # Hz: one sample per ms
R_PEAKS = (1000, 1600, 2200, 4000)      # 0-based samples: RR 600, 600, 1800 ms (median 600, mean 1000)
N_SAMPLES = 5000                        # samples
MARCH_CYCLE_MS = 700.0                  # ms: below 0.9 x mean RR, above 0.9 x median RR
OFF_BEAT_P = 3000                       # 0-based onset of a candidate in the pause, on the march only
P_CORR = 0.95                           # template correlation of the beats' own P waves
OFF_BEAT_CORR = 0.7                     # below select_corr_min, above select_rhythm_corr_min


def _empty_delineation():
    """A delineation without beats (the layout of a failed ecg_delineate_12lead)."""
    return {"leads": ["II"], "ecg_filtered": np.zeros((1, 100)), "r_peaks": np.zeros(0, int), "dominant": [],
            "beat_labels": [], "beat_lags": [], "cluster_corr": [], "named_points": {}, "info": {},
            "avg_beat": np.zeros((1, 0))}


def _default_params():
    """The parameters of atrial_activity_12lead at their defaults."""
    return dict(atrial_activity_12lead(_empty_delineation(), FS_HZ)["params"])


def _stub_view():
    """Four dominant beats at R_PEAKS with QRS onset/offset 40 ms before/after the R peak, T offset 300 ms after it
    and the P onset 200 ms before it."""
    beats = [{"r_peak": r, "normal": True,
              "points": {"p_onset": r - 200, "qrs_onset": r - 40, "qrs_offset": r + 40, "t_offset": r + 300}}
             for r in R_PEAKS]
    return SimpleNamespace(fs=FS_HZ, beats=beats, beat_p_corr=[None] * len(beats), detection_points={},
                           signals=np.zeros((1, N_SAMPLES)), p_sync=None)


def _select(stat):
    """The onsets that _select_p keeps with march_select_rr_stat ``stat``: the beats' own P waves and one candidate in the
    pause that only the march can keep."""
    p = _default_params()
    p.update(select_corr_min=0.9, select_fill=False, march_select_rr_stat=stat)
    own = [r - 200 for r in R_PEAKS]
    merged = sorted([(o, P_CORR, True) for o in own] + [(OFF_BEAT_P, OFF_BEAT_CORR, False)])
    a = {"march": {"accepted": True, "on_grid": np.ones(len(merged), bool), "cycle_ms": MARCH_CYCLE_MS},
         "core_p": [(i, o, o + 40) for i, o in enumerate(own)], "tpl": np.ones(10)}
    out, _, _ = _select_p(_stub_view(), a, merged, p)
    return [int(o) for o, _, _ in out]


def test_select_p_march_rr_stat_flips_the_selection():
    # 173: the median RR rejects the march (700 >= 0.9 x 600); the mean RR accepts it. Since 5.1.0 the selection
    # has its own statistic, march_select_rr_stat, default 'mean'; march_rr_stat ('median') is the evidence test's
    assert _default_params()["march_rr_stat"] == "median"
    assert _default_params()["march_select_rr_stat"] == "mean"
    own = [r - 200 for r in R_PEAKS]
    assert _select("median") == own
    assert _select("mean") == sorted(own + [OFF_BEAT_P])


def test_marched_p_march_rr_stat():
    # 173: the marched-P test of rhythm_analysis_12lead with the median (default) or the mean RR
    rr = np.diff(np.asarray(R_PEAKS, float)) * 1000.0 / FS_HZ
    g = np.arange(800, 4000, 700)
    a = {"march": {"accepted": True, "cycle_ms": MARCH_CYCLE_MS, "grid": g, "event": np.arange(g.size),
                   "hidden": np.zeros(g.size, bool)}}
    p = {"pp_tol_pct": 10.0, "march_edge_ms": 100.0}
    v = _stub_view()
    assert _marched_p(v, a, rr, {**p, "march_rr_stat": "median"}) is None
    np.testing.assert_array_equal(_marched_p(v, a, rr, {**p, "march_rr_stat": "mean"}), g)


def test_march_rr_stat_invalid_value_raises():
    with pytest.raises(ValueError, match="march_rr_stat"):
        atrial_activity_12lead(_empty_delineation(), FS_HZ, march_rr_stat="mode")
    with pytest.raises(ValueError, match="march_select_rr_stat"):
        atrial_activity_12lead(_empty_delineation(), FS_HZ, march_select_rr_stat="Mean")
    with pytest.raises(ValueError, match="march_rr_stat"):
        rhythm_analysis_12lead(_empty_delineation(), FS_HZ, atrial=None, beats=None, march_rr_stat="Median")


def _classify_evidence(oi, rel_power):
    """The evidence output of _classify on three beats without atrial events, the spectrum's organization index and
    relative power given (None: missing), the dominant frequency in the flutter band."""
    p = _default_params()
    p["march"] = False
    a = {"spectrum": {"df_hz": 5.0, "oi": oi, "rel_power": rel_power}, "tpl": None,
         "residual": np.zeros((1, N_SAMPLES)), "mask": np.zeros(N_SAMPLES, bool)}
    v = _stub_view()
    v.beats = v.beats[:3]
    activity, _, ev = _classify(v, a, [], p, None)
    return activity, _evidence_out(ev)


def test_classify_evidence_keeps_missing_spectrum_values():
    # 172: a missing organization index or relative power is NaN in the evidence (was 0)
    _, ev = _classify_evidence(None, None)
    assert np.isnan(ev["oi"]) and np.isnan(ev["rel_power"])
    assert not ev["spec_flutter"]
    # a value is kept as it is; a zero stays zero
    _, ev = _classify_evidence(0.0, 0.3)
    assert ev["oi"] == 0.0 and ev["rel_power"] == 0.3
    # the flutter test is unchanged: an organized residual with enough power in the band is flutter
    activity, ev = _classify_evidence(0.9, 0.3)
    assert ev["spec_flutter"] and activity == "flutter"
    assert ev["oi"] == 0.9 and ev["rel_power"] == 0.3


def test_av_conduction_p_of_beat_nan():
    # 171: a beat without a conducting P wave is NaN in p_of_beat (was -1); the indexes of the others are unchanged
    fs = 500.0
    q = np.array([250, 650, 1050, 1450], float)
    p = np.array([170, 570, 1370], float)          # no P wave before the third beat
    out = av_conduction_pattern(p, q, fs)
    pob = out["p_of_beat"]
    assert pob.dtype == float
    np.testing.assert_array_equal(np.isnan(pob), [False, False, True, False])
    np.testing.assert_array_equal(pob[~np.isnan(pob)], [0, 1, 2])
