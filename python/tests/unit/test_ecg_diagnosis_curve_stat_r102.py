"""Unit tests of the ECG functions from the ecg-diagnosis project, ported from its tests/delineate/test_curve_stat_r102.py
(the tests that need the ecg_diagnosis package or external records stay there).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.ecg.delineation.ecg_delineate_avg_beat import ecg_delineate_avg_beat

RR_MS = 800.0


P_LEAD = 80


P_SD = 12


R_SD = 6


T_DELAY = 160


T_SD = 30


R3_DELAY = 4


def _beat(fs=500.0, n=600, r=250, offsets=(0.0, 0.0, 0.0)):
    """Three leads of a synthetic beat (P, QRS, T) with a per-lead constant `offsets` (µV) after the reference window;
    `fs` (Hz), `n` (samples) long, the R peak at sample `r`."""
    t = np.arange(n)
    g = lambda c, w, a: a * np.exp(-0.5 * ((t - c) / w) ** 2)      # G12: the Gaussian exponent -x²/2
    base = [g(c=r - P_LEAD, w=P_SD, a=100) + g(c=r, w=R_SD, a=1000) + g(c=r + T_DELAY, w=T_SD, a=250),
            g(c=r - P_LEAD, w=P_SD, a=60) - g(c=r, w=R_SD, a=600) + g(c=r + T_DELAY, w=T_SD, a=150),
            g(c=r - P_LEAD, w=P_SD, a=30) + g(c=r + R3_DELAY, w=R_SD, a=800) - g(c=r + T_DELAY, w=T_SD, a=100)]
    return np.vstack([b + o for b, o in zip(base, offsets)]), fs, r


def test_rms_is_the_default_and_unchanged():
    x, fs, r = _beat()
    a = ecg_delineate_avg_beat(x, fs, r, rr_ms=800.0)
    b = ecg_delineate_avg_beat(x, fs, r, rr_ms=800.0, params={"curve_stat": "rms"})
    assert a["global"] == b["global"]
    assert np.array_equal(a["curves"]["t_rms"], b["curves"]["t_rms"])


def test_std_curve_is_the_sd_across_leads():
    x, fs, r = _beat()
    out = ecg_delineate_avg_beat(x, fs, r, rr_ms=800.0, params={"curve_stat": "std"})
    t = out["curves"]["t_rms"]
    # the SD across leads does not see a component common to all leads: adding one leaves the curve unchanged
    common_uv, common_period = 50, 40.0     # µV, samples per radian: a slow component common to all leads
    common = ecg_delineate_avg_beat(x + common_uv * np.sin(np.arange(x.shape[1]) / common_period), fs, r, RR_MS,
                                    {"curve_stat": "std"})
    assert np.allclose(common["curves"]["t_rms"], t, atol=1e-6)
    for k in ("qrs_onset", "qrs_offset"):
        assert out["global"][k] is not None


def test_std_signal_and_bad_values():
    x, fs, r = _beat()
    out = ecg_delineate_avg_beat(x, fs, r, rr_ms=800.0, params={"curve_stat": "std_signal"})
    assert out["global"]["qrs_onset"] < r < out["global"]["qrs_offset"]
    with pytest.raises(ValueError):
        ecg_delineate_avg_beat(x, fs, r, RR_MS, {"curve_stat": "variance"})
