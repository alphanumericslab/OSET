"""Synthetic components of the similarity tests: three event-locked waveforms, and a permuted, inverted, scaled and
noisier copy of them.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

FS = 250.0
ORDER = [2, 0, 1]  # row i of b is the component ORDER[i] of a


def components(seed=2):
    """a, b (3 x 15000) and the event indexes (0-based): b = -3 a[ORDER] + noise."""
    g = np.random.default_rng(seed)
    n = 15000
    peaks = np.arange(200, n - 200, 220)
    train = np.zeros(n)
    train[peaks] = 1
    shapes = [np.hanning(15), np.diff(np.hanning(30)), np.sin(np.arange(60) / 5) * np.hanning(60)]
    clean = np.array([np.convolve(train * (1 + 0.3 * g.standard_normal(n)), h, "same") for h in shapes])
    clean /= clean.std(axis=1, keepdims=True)
    a = clean + 0.05 * g.standard_normal(clean.shape)
    b = -3 * clean[ORDER] + 0.15 * g.standard_normal(clean.shape)
    return a, b, peaks
