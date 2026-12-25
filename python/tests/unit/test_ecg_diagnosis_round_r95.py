"""Unit tests of the ECG functions from the ecg-diagnosis project, ported from its tests/delineate/test_round_r95.py
(the tests that need the ecg_diagnosis package or external records stay there).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import importlib

import numpy as np

M = importlib.import_module("oset.ecg.delineation.ecg_delineate_avg_beat")
from oset.ecg.delineation.ecg_delineate_avg_beat import ecg_delineate_avg_beat

FS = 500.0


def g(t, amp, mu, sd):
    """A Gaussian wave: amplitude `amp` (µV), peak `mu` and SD `sd` (ms) on the time axis `t` (ms)."""
    return amp * np.exp(-0.5 * ((t - mu) / sd) ** 2)


def _sm(t, a, b):
    """A smoothstep from 0 at `a` to 1 at `b` (ms)."""
    u = np.clip((t - a) / (b - a), 0.0, 1.0)
    return u * u * (3.0 - 2.0 * u)


def test_slope_bounds_end_at_the_p_downstroke_not_at_the_reference_window():
    """The RMS curve of 12798 (PTB-XL) from the P peak to the QRS onset falls 50 -> 13 µV and only reaches 0 in the
    reference window before the QRS onset, where the area indicator put the P end; its slope falls off at the end of
    the P wave's downstroke."""
    t_from, t_to, step = -100.0, 104.0, 2.0     # ms from the P peak, 2 ms per sample
    plateau_uv = 13.0               # µV, the curve's level after the P wave
    rise_from = -40                 # ms, where the plateau starts
    rise_from_ms = -40.0            # ms, the start of its smooth rise
    p_uv, p_sd_ms = 37.0, 28.0      # µV, ms: the P peak above the plateau and its SD
    drop_uv = 12.0                  # µV, the drop in the reference window
    ref_from, ref_to = 92.0, 102.0  # ms, the reference window before the QRS onset
    slope_frac = 0.2                # fraction of the slope peak that ends the wave
    max_samples = 30                # samples, the search limit
    off_max_ms = 80.0               # ms, the P end lies before the reference window
    on_max_ms = -30.0               # ms, the P onset lies before this
    t = np.arange(t_from, t_to, step)                          # ms from the P peak; QRS onset at 102 ms
    c = plateau_uv * (t > rise_from) * _sm(t, rise_from_ms, 0.0) \
        + p_uv * np.exp(-0.5 * (t / p_sd_ms) ** 2) - drop_uv * _sm(t, ref_from, ref_to)  # G12: Gaussian -x²/2
    slope = np.abs(np.gradient(c))
    pk = int(np.argmax(c))
    on, off = M._slope_bounds(slope, 0, pk, len(t) - 1, slope_frac, max_samples)
    assert off is not None and t[off] <= off_max_ms             # not in the reference window (92-102 ms)
    assert on is not None and t[on] < on_max_ms


def test_slope_bound_only_tightens_and_leaves_a_clean_p_wave_alone():
    n = 600                         # samples, beat length
    step_ms = 2.0                   # ms per sample
    tail_at = 264                   # ms, the P peak of the decaying tail
    tail_tau_ms = 70.0              # ms, the tail's decay
    tail_uv = 90.0                  # µV, the tail at its peak
    hump_uv = 12.0                  # µV, a low hump on the PR segment
    gains = (1.0, 0.8, 0.6, 0.9)    # unitless, lead gains
    r_at = 212                      # sample, the R peak (424 ms)
    rr_ms = 900.0                   # ms, the RR
    onset_tol = 5                   # samples, the P onset may move (10 ms)
    t = np.arange(n) * step_ms
    qrs = g(t, amp=1200.0, mu=425.0, sd=9.0) + g(t, amp=-200.0, mu=447.0, sd=7.0) + g(t, amp=250.0, mu=700.0, sd=40.0)
    clean = g(t, amp=100.0, mu=250.0, sd=15.0) + qrs
    tail = np.where(t < tail_at, g(t, amp=90.0, mu=264.0, sd=14.0), tail_uv * np.exp(-(t - tail_at) / tail_tau_ms)) \
        + hump_uv * _sm(t, a=220, b=300) * (1 - _sm(t, a=376, b=394)) + qrs        # a slowly decaying P tail
    for beat, same in ((clean, True), (tail, False)):
        avg = np.vstack([beat * k for k in gains])
        new = ecg_delineate_avg_beat(avg, FS, r_at, rr_ms=rr_ms)["global"]
        old = ecg_delineate_avg_beat(avg, FS, r_at, rr_ms=rr_ms, params={"p_slope_frac": None})["global"]
        assert old["p_onset"] <= new["p_onset"] < new["p_peak"] < new["p_offset"] <= old["p_offset"]
        if same:
            assert new["p_offset"] == old["p_offset"] and new["p_onset"] - old["p_onset"] <= onset_tol
