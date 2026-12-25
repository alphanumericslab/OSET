"""Unit tests of the ECG functions from the ecg-diagnosis project, ported from its tests/delineate/test_round_r100.py
(the tests that need the ecg_diagnosis package or external records stay there).

The Open-Source Electrophysiological Toolbox
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.ecg.delineation.ecg_wave_components_nsca import ecg_wave_components_nsca

N_CH = 4


N_SRC = 3


BURST_LEN = 30


SLOW_PERIOD = 700.0


CH_NOISE = 0.01


def _gauss(t, at, sd, amp):
    """A Gaussian wave: peak `at` and SD `sd` (samples), amplitude `amp` (µV)."""
    return amp * np.exp(-0.5 * ((t - at) / sd) ** 2)


def _mixture(seed=0):
    """Three sources mixed into 4 channels: a burst active 30 samples in every 200 (the 'wave'), a slow sine and
    white noise; the burst's direction is the first column of the mixing matrix."""
    rng = np.random.default_rng(seed)
    n, period = 4000, 200
    r = np.arange(100, n - 100, period)
    burst = np.zeros(n)
    for k in r:
        burst[k:k + BURST_LEN] = np.hanning(BURST_LEN)
    s = np.vstack([burst, np.sin(2 * np.pi * np.arange(n) / SLOW_PERIOD), rng.standard_normal(n)])
    h = rng.standard_normal((N_CH, N_SRC))
    x = h @ s + CH_NOISE * rng.standard_normal((N_CH, n))
    return x, r, burst, h


def test_first_component_is_the_burst():
    x, r, burst, _ = _mixture()
    out = ecg_wave_components_nsca(x, r, {"B": (0, 29)})
    y = out["B"]["y"]
    corr_min = 0.98                 # unitless, correlation of the first component with the burst
    assert abs(np.corrcoef(y, burst)[0, 1]) > corr_min
    assert out["B"]["eig"][0] == max(out["B"]["eig"])


def test_component_scale_is_the_largest_back_projection():
    """The first component is scaled to its back-projection in the channel where that is largest (units of x)."""
    x, r, burst, h = _mixture()
    out = ecg_wave_components_nsca(x, r, {"B": (0, 29)})
    a, y = out["B"]["a"], out["B"]["y"]
    back = np.outer(a, y / np.max(np.abs(a)))          # a y_unscaled
    assert np.max(np.abs(back), axis=1).max() == pytest.approx(np.max(np.abs(y)), rel=1e-9)
    assert np.max(np.abs(y[burst > 0.5])) == pytest.approx(np.max(np.abs(h[:, 0])), rel=0.1)


def test_subspace_keeps_the_signal_when_all_components_are_kept():
    x, r, _, _ = _mixture()
    out = ecg_wave_components_nsca(x, r, {"B": (0, 29)}, keep=4)
    assert np.allclose(out["B"]["x"], x)
    one = ecg_wave_components_nsca(x, r, {"B": (0, 29)}, keep=1)["B"]["x"]
    assert np.linalg.matrix_rank(one) == 1


def test_too_few_active_samples_and_skipped_waves():
    x, r, _, _ = _mixture()
    assert ecg_wave_components_nsca(x, r[:1], {"B": (0, 2)}) == {"B": None}         # RQ-942: fixed key set
    assert ecg_wave_components_nsca(x, r, {"B": None, "C": (5, 1)}) == {"B": None, "C": None}


def test_wavedet_slr_leads():
    """`slr_leads` restricts the multilead rules to the given rows; the per-lead marks are unchanged."""
    pytest.importorskip("oset_wavedet", reason='the wavedet port is optional: pip install ./third_party/wavedet/python')
    from oset.ecg.delineation.ecg_delineate_wavedet import ecg_delineate_wavedet
    fs = 500.0                      # Hz, sampling rate
    n = 5000                        # samples, 10 s
    first_r, last_r, rr = 250, 4750, 400    # samples, R peaks every 800 ms
    t_delay = 150                   # samples, R peak to T peak
    gains = (1.0, 0.8, 0.6, -0.5)   # unitless, lead gains (the last lead inverted)
    t = np.arange(n)
    r = np.arange(first_r, last_r, rr)
    beat = np.zeros(t.size)
    for k in r:
        beat += _gauss(t, at=k, sd=5.0, amp=1000) + _gauss(t, at=k + t_delay, sd=25.0, amp=200)
    x = np.vstack([beat * g for g in gains])
    full = ecg_delineate_wavedet(x, fs, r)
    sub = ecg_delineate_wavedet(x, fs, r, params={"slr_leads": [0, 1, 2]})
    for a, b in zip(full["per_lead"], sub["per_lead"]):
        assert np.array_equal(a["QRSon"], b["QRSon"], equal_nan=True)
    assert sub["multilead_mode"] == "SLR"
    few = ecg_delineate_wavedet(x, fs, r, params={"slr_leads": [0, 1]})
    assert few["multilead_mode"] == "lead 0"
