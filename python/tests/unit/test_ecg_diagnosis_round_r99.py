"""Unit tests of the ECG functions from the ecg-diagnosis project, ported from its tests/delineate/test_round_r99.py
(the tests that need the ecg_diagnosis package or external records stay there).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.delineation.ecg_delineate_avg_beat import DEFAULTS, ecg_delineate_avg_beat

FS = 500.0


N = 600


R_AT = 200


R_TO_QRS_ON = 20


QRS_ON_TO_P = 60


RAMP = 50


LEAD2_GAIN = 0.6


def _gauss(t, at, sd, amp):
    """A Gaussian wave: peak `at` and SD `sd` (samples), amplitude `amp` (µV)."""
    return amp * np.exp(-0.5 * ((t - at) / sd) ** 2)


def _beat(pr_slope):
    """Two leads, 1.2 s; R at 0.4 s; QRS onset 40 ms before R; P peak 120 ms before the QRS onset (a Gaussian of
    24 ms SD, steepest slope about 4 uV per sample); the PR segment ramps by `pr_slope` uV over the 100 ms before the
    QRS onset (a baseline that does not sit at the QRS-onset level), steeper than p_slope_frac of the P slope, so
    that the slope curve never falls to that fraction before the QRS onset."""
    ramp_samples = 50.0             # samples, the same ramp as a float
    s_delay, t_delay = 12, 150      # samples, R peak to S peak and to T peak
    t = np.arange(N, dtype=float)
    r = R_AT
    on = r - R_TO_QRS_ON
    pk = on - QRS_ON_TO_P
    p = _gauss(t, at=pk, sd=12.0, amp=80)
    ramp = np.where(t < on - RAMP, pr_slope, np.where(t < on, pr_slope * (on - t) / ramp_samples, 0.0))
    qrs = _gauss(t, at=r, sd=5, amp=1200) - _gauss(t, at=r + s_delay, sd=5, amp=200)
    tw = _gauss(t, at=r + t_delay, sd=25, amp=250)
    x = p + ramp + qrs + tw
    return np.vstack([x, LEAD2_GAIN * x]), r, on, pk


def _p_end(rule, pr_slope):
    x, r, _on, pk = _beat(pr_slope)
    out = ecg_delineate_avg_beat(x, FS, r, rr_ms=1000.0, params={"p_end_edge_rule": rule})
    g = out["global"]
    return g.get("p_offset"), g.get("qrs_onset"), pk


def test_default_is_the_knee():
    assert DEFAULTS["p_end_edge_rule"] == "knee"


def test_flat_pr_segment_is_unchanged():
    assert _p_end(None, 0.0)[0] == _p_end("knee", 0.0)[0]
