"""Small synthetic signals shared by the unit tests."""

import numpy as np


def ecg_like(fs=250, seconds=10, hr=1.2, seed=0):
    """Gaussian-kernel ECG-like pulse train with known R-peak locations (0-based)."""
    rng = np.random.default_rng(seed)
    n = int(fs * seconds)
    t = np.arange(n)
    r = np.arange(int(0.3 * fs), n - int(0.3 * fs), int(fs / hr))
    x = sum(np.exp(-0.5 * ((t - k) / (0.01 * fs)) ** 2) for k in r)
    return x + 0.01 * rng.standard_normal(n), r
