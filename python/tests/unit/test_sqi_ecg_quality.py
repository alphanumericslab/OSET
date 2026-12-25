"""Unit tests of the SQI functions sqi_baseline_slope, sqi_beat_snr, sqi_flat_segments and sqi_stroke_count
on synthetic records, ported from the ecg-diagnosis project (tests/delineate/test_quality.py).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.sqi.sqi_baseline_slope import sqi_baseline_slope
from oset.sqi.sqi_beat_snr import sqi_beat_snr
from oset.sqi.sqi_flat_segments import sqi_flat_segments
from oset.sqi.sqi_stroke_count import sqi_stroke_count

FS = 500.0


LEADS = ("I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6")


FIRST_QRS_MS = 300.0


END_MARGIN_MS = 600


def _g(t, mu, sd, a):
    """A Gaussian wave: peak at `mu` and SD `sd` (ms) on the time axis `t` (ms), amplitude `a` (µV)."""
    return a * np.exp(-0.5 * ((t - mu) / sd) ** 2)


def synth(n_s=10.0, rr_ms=800.0, wide=False, seed=0, noise_uV=5.0):
    """12-lead record (µV, leads x samples): I, II and V1-V6 independent, the other limb leads derived.
    Returns (x, qrs_onsets, r_peaks). `wide`: a 160 ms LBBB-like QRS (V1 negative, I positive). `n_s`: length (s);
    `rr_ms`: RR (ms); `seed`: of the noise; `noise_uV`: SD of the white noise (µV)."""
    rng = np.random.default_rng(seed)
    n = int(n_s * FS)
    t = np.arange(n) / FS * 1000.0
    onsets = np.arange(FIRST_QRS_MS, n_s * 1000 - END_MARGIN_MS, rr_ms)
    gains_i = {"I": 1.0, "II": 0.8, "V1": -0.7, "V2": -0.4, "V3": 0.3, "V4": 0.8, "V5": 1.0, "V6": 0.9}
    p_lead_ms, p_sd_ms, p_uv = 120, 25, 100     # ms, ms, µV: the P wave before the QRS onset
    wide_r_ms, wide_sd_ms = 80, 35              # ms: the broad R (or broad S where the gain < 0)
    r_ms, r_sd_ms = 40, 10                      # ms: the narrow R
    r_uv = 1200                                 # µV, R amplitude (lead gain 1)
    t_ms, t_sd_ms, t_uv = 300, 50, 250          # ms, ms, µV: the T wave
    x = {}
    for lead, g in gains_i.items():
        s = np.zeros(n)
        for q in onsets:
            s += _g(t, q - p_lead_ms, p_sd_ms, p_uv)            # P
            if wide:
                s += g * _g(t, q + wide_r_ms, wide_sd_ms, r_uv)  # broad R (or broad S where g < 0)
            else:
                s += g * _g(t, q + r_ms, r_sd_ms, r_uv)
            s += np.sign(g) * _g(t, q + t_ms, t_sd_ms, t_uv)     # T
        x[lead] = s + rng.normal(0, noise_uV, n)
    x["III"] = x["II"] - x["I"]
    x["aVR"] = -(x["I"] + x["II"]) / 2
    x["aVL"] = x["I"] - x["II"] / 2
    x["aVF"] = x["II"] - x["I"] / 2
    sig = np.vstack([x[l] for l in LEADS])
    q_idx = np.round(onsets * FS / 1000).astype(int)
    r_idx = q_idx + int((wide_r_ms if wide else r_ms) * FS / 1000)
    return sig, q_idx, r_idx


N = 5000


SQI_MIN = 10


def t_s(n):
    return np.arange(n) / FS


def test_stroke_count():
    big_uv, small_uv = 300, 30      # µV, a large and a small oscillation
    fast_hz = 10                    # Hz, a fast oscillation (strokes)
    n_leads, n_windows = 3, 10      # count, leads and 1 s windows
    window = 500                    # samples, one window (1 s)
    fast_strokes = 20               # count, strokes per second of the 10 Hz oscillation
    t = t_s(N)
    x = np.vstack([big_uv * np.sin(2 * np.pi * fast_hz * t), small_uv * np.sin(2 * np.pi * fast_hz * t),
                   big_uv * np.sin(2 * np.pi * t)])
    counts, starts = sqi_stroke_count(x, FS)
    assert counts.shape == (n_leads, n_windows) and starts[1] == window
    assert np.all(counts[0] == fast_strokes) and np.all(counts[1] == 0) and np.all(counts[2] == 2)


def test_baseline_slope():
    slope_uv_s = 1500.0             # µV/s, a linear drift
    t = t_s(N)
    x = np.vstack([slope_uv_s * t, np.zeros_like(t)])
    slope, _, base = sqi_baseline_slope(x, FS)
    assert np.allclose(slope[0, 1:-1], slope_uv_s, rtol=0.02) and np.allclose(slope[1], 0)
    assert base.shape == x.shape


def test_flat_segments():
    half = 2500                     # samples, the flat first half of the second lead
    amp_uv, period = 500, 10        # µV, samples per radian: the second half's oscillation
    x = np.vstack([np.zeros(N), np.r_[np.zeros(half), amp_uv * np.sin(np.arange(half) / period)]])
    flat, _starts = sqi_flat_segments(x, FS)
    assert flat[0].all() and flat[1, 0] and not flat[1, -1]


def test_beat_snr_falls_with_noise():
    sig, _, r = synth(noise_uV=5.0)
    noisy, _, _ = synth(noise_uV=100.0)
    a, nb = sqi_beat_snr(sig, r, FS)
    b, _ = sqi_beat_snr(noisy, r, FS)
    assert nb == len(r)
    assert np.all(a > b) and np.all(a > SQI_MIN)   # III is small (II - I) in this synthetic record
    assert np.isnan(sqi_beat_snr(sig, r[:2], FS)[0]).all()
