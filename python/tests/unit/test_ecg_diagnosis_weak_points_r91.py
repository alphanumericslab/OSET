"""Unit tests of the ECG functions from the ecg-diagnosis project, ported from its tests/delineate/test_weak_points_r91.py
(the tests that need the ecg_diagnosis package or external records stay there).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.ecg.delineation.ecg_delineate_avg_beat import ecg_delineate_avg_beat
from oset.ecg.morphology.qrs_wave_segments import qrs_wave_segments
from oset.ecg.morphology.wave_notches import wave_notches

FS = 500.0


N = 600


T = np.arange(N) * 1000.0 / FS


N_LONG = 700


def g(amp, mu, sd, t=T):
    """A Gaussian wave of amplitude `amp` (µV), peak at `mu` (ms) and SD `sd` (ms) on the time axis `t` (ms)."""
    return amp * np.exp(-0.5 * ((t - mu) / sd) ** 2)


def at(ms):
    """The sample (int) of a time `ms` (ms) at FS."""
    return int(ms * FS / 1000)


def test_terminal_wave_must_turn_back():
    """An S wave rising into an elevated ST segment (V1-V3 of LBBB) is not an R' wave; a terminal r' that returns
    toward the J level is."""
    st_uv = 300.0                   # µV, the ST plateau
    st_rise_ms = 540.0              # ms, the midpoint of the ST rise (a logistic)
    st_rise_tau_ms = 3.0            # ms, its time constant
    st_decline = 0.05               # fraction of the plateau lost per 60 ms after the peak
    st_peak_ms = 552.0              # ms, where the ST level peaks
    st_decline_ms = 60.0            # ms, the decline's time scale
    win_from_ms, win_to_ms = 460, 580   # ms, the QRS window
    rsr_from_ms, rsr_to_ms = 466, 540   # ms, the QRS window of the rSr′
    # the ST level peaks inside the QRS window (at ~552 ms) and declines slowly: 6 µV lower 24 ms later
    st = st_uv / (1.0 + np.exp(-(T - st_rise_ms) / st_rise_tau_ms)) \
        * (1.0 - st_decline * np.clip((T - st_peak_ms) / st_decline_ms, 0, None))
    x = g(amp=150, mu=470, sd=6) + g(amp=-2000, mu=505, sd=10) + st
    on, off = at(win_from_ms), at(win_to_ms)
    names_off = [w["name"] for w in qrs_wave_segments(x, FS, on, off, {"terminal_return": False})["waves"]]
    names_on = [w["name"] for w in qrs_wave_segments(x, FS, on, off)["waves"]]
    assert "R'" in names_off and "R'" not in names_on
    # an rSr' whose r' returns to the baseline keeps its R'
    y = g(amp=300, mu=480, sd=6) + g(amp=-600, mu=500, sd=6) + g(amp=200, mu=520, sd=5)
    names = [w["name"] for w in qrs_wave_segments(y, FS, at(rsr_from_ms), at(rsr_to_ms))["waves"]]
    assert names == ["R", "S", "R'"]


def test_plateau_topped_wave():
    """A flat-topped R (aha5:4 'plateau-topped R waves') has a plateau; a sharp R has none."""
    flat_uv = 800.0                 # µV, the plateau of the flat-topped R
    flat_from_ms, flat_to_ms = 470, 550   # ms, the plateau
    smooth = 9                      # samples, the moving average that rounds its corners
    win_from_ms, win_to_ms = 460, 560     # ms, the search window
    plateau_min_ms = 60             # ms, the plateau duration expected at least
    sharp_from, sharp_to = 230, 270  # samples, the window of the sharp R (460-540 ms)
    flat_to = 280                   # samples, the window end of the flat R without the plateau rule (560 ms)
    flat = np.convolve(flat_uv * ((T > flat_from_ms) & (T < flat_to_ms)), np.ones(smooth) / smooth, mode="same")
    r = wave_notches(flat, FS, at(win_from_ms), at(win_to_ms), +1, 0.0)
    assert r["plateau"] is not None and r["plateau"]["dur_ms"] >= plateau_min_ms
    assert wave_notches(g(amp=800, mu=500, sd=8), FS, sharp_from, sharp_to, +1, 0.0)["plateau"] is None
    assert wave_notches(flat, FS, sharp_from, flat_to, +1, 0.0, {"plateau_ms": None})["plateau"] is None


def test_p_wave_nearest_the_qrs():
    """A larger hump early in the P search window (the end of the preceding T wave) does not take the P wave from
    the smaller wave just before the QRS (p_hump_frac)."""
    p_lead_ms = 140                 # ms, the P peak before the R peak
    p_tol_ms = 10                   # ms, accepted P-peak error
    gains = (1.0, 0.8, 0.6, 0.9)    # unitless, lead gains of the average beat
    t = np.arange(N_LONG) * 1000.0 / FS
    r_ms = 700.0                    # ms, the R peak
    t_prev_lead_ms = 290            # ms, the preceding T wave's end before the R peak
    s_delay_ms = 22                 # ms, the S peak after the R peak
    t_delay_ms = 280                # ms, the T peak after the R peak
    beat = g(amp=150, mu=r_ms - t_prev_lead_ms, sd=35, t=t) + g(amp=90, mu=r_ms - p_lead_ms, sd=20, t=t) \
        + g(amp=1200, mu=r_ms, sd=9, t=t) + g(amp=-200, mu=r_ms + s_delay_ms, sd=7, t=t) \
        + g(amp=300, mu=r_ms + t_delay_ms, sd=50, t=t)
    avg = np.vstack([beat * k for k in gains])
    r = at(r_ms)
    new = ecg_delineate_avg_beat(avg, FS, r)["global"]
    old = ecg_delineate_avg_beat(avg, FS, r, params={"p_hump_frac": None})["global"]
    assert new["p_peak"] is not None and abs(new["p_peak"] * 1000 / FS - (r_ms - p_lead_ms)) <= p_tol_ms
    assert old["p_peak"] is not None and old["p_peak"] < new["p_peak"]


@pytest.mark.parametrize('rule', ['level', 'both'])
def test_p_bound_rules_run(rule):
    r_ms = 700                      # ms, the R peak
    gain2 = 0.7                     # unitless, gain of the second lead
    t = np.arange(N_LONG) * 1000.0 / FS
    beat = g(amp=100, mu=560, sd=20, t=t) + g(amp=1200, mu=700, sd=9, t=t) + g(amp=300, mu=980, sd=50, t=t)
    out = ecg_delineate_avg_beat(np.vstack([beat, gain2 * beat]), FS, at(r_ms),
                                 params={"p_bound_rule": rule})["global"]
    assert out["p_onset"] < out["p_peak"] < out["p_offset"] <= out["qrs_onset"]
