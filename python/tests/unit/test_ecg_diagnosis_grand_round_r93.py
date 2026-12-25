"""Unit tests of the ECG functions from the ecg-diagnosis project, ported from its tests/delineate/test_grand_round_r93.py
(the tests that need the ecg_diagnosis package or external records stay there).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.delineation.ecg_delineate_avg_beat import _zhang_end, ecg_delineate_avg_beat

FS = 500.0


MS_PER_SAMPLE = 2.0


GAINS = (1.0, 0.8, 0.6, 0.9)


def g(t, amp, mu, sd):
    """A Gaussian wave: amplitude `amp` (µV), peak `mu` and SD `sd` (ms) on the time axis `t` (ms)."""
    return amp * np.exp(-0.5 * ((t - mu) / sd) ** 2)


def test_t_end_window_starts_at_the_qrs_offset():
    n = 400                         # samples, signal length
    min_end_ms = 40.0               # ms, the T end lies at least this far past the T peak
    t = np.arange(n) * MS_PER_SAMPLE                     # ms
    s = g(t, amp=2000.0, mu=100.0, sd=12.0) + g(t, amp=200.0, mu=250.0, sd=30.0)  # a large QRS, then an early T peak
    a, b, w = 125, 200, 80                               # T peak .. +150 ms, window 160 ms
    assert _zhang_end(s, a, b, w, +1.0) == a            # unclipped: pinned on the T peak by the QRS samples
    te = _zhang_end(s, a, b, w, +1.0, floor=70)          # window from the QRS offset (140 ms)
    assert te is not None and (te - a) * MS_PER_SAMPLE >= min_end_ms


def test_next_p_wave_is_not_the_t_peak_in_tachycardia():
    n = 600                         # samples, beat length
    s_delay_ms = 22                 # ms, R peak to S peak
    t_delay_ms = 220                # ms, R peak to the (low) T peak
    p_lead_ms = 110                 # ms, the next P peak before the next R peak
    t_tol_ms = 20                   # ms, accepted T-peak error
    p_after_ms = 350                # ms, the former reading's T peak lay beyond R + 350 ms (the next P wave)
    t = np.arange(n) * MS_PER_SAMPLE
    r_ms, rr = 400.0, 560.0         # ms, the R peak and the RR
    beat = (g(t, amp=1200, mu=r_ms, sd=9) + g(t, amp=-200, mu=r_ms + s_delay_ms, sd=7)
            + g(t, amp=90, mu=r_ms + t_delay_ms, sd=35)                                         # a low T wave
            + g(t, amp=160, mu=r_ms + rr - p_lead_ms, sd=16))                                   # the next P wave
    avg = np.vstack([beat * k for k in GAINS])
    r = int(r_ms / 2)
    new = ecg_delineate_avg_beat(avg, FS, r, rr_ms=rr)["global"]
    old = ecg_delineate_avg_beat(avg, FS, r, rr_ms=rr, params={"t_peak_max_corr_ms": None})["global"]
    assert abs(new["t_peak"] * MS_PER_SAMPLE - (r_ms + t_delay_ms)) <= t_tol_ms
    assert old["t_peak"] * MS_PER_SAMPLE > r_ms + p_after_ms
