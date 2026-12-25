"""Unit tests of the source separation methods on synthetic mixtures: NSCA isolates a source
active in a burst, PiCA ranks the periodic source first, and jade_r separates non-Gaussian sources.
"""

import numpy as np
import pytest

from oset.bss.nonstationary import nsca
from oset.bss.periodic import pica

pytestmark = pytest.mark.unit


def test_nsca_separates_a_burst():
    rng = np.random.default_rng(0)
    s = rng.standard_normal((3, 1000))
    s[0, 600:800] *= 20  # nonstationary burst in source 0
    A = rng.standard_normal((3, 3))
    x = A @ s
    y, W, Ainv, _, _, lam = nsca(x, np.arange(600, 800), np.arange(0, 1000))
    assert np.all(np.diff(lam) <= 0)
    np.testing.assert_allclose(W @ Ainv, np.eye(3), atol=1e-9)
    assert abs(np.corrcoef(y[0], s[0])[0, 1]) > 0.99
    with pytest.raises(ValueError):
        nsca(x, [0, 1], [2, 3], "BOGUS")


def test_pica_ranks_periodic_source_first():
    rng = np.random.default_rng(1)
    n = 2000
    peaks = np.zeros(n)
    peaks[50:n:100] = 1
    periodic = np.convolve(peaks, np.hanning(21), "same")
    s = np.vstack([periodic, rng.standard_normal(n), rng.standard_normal(n)])
    x = rng.standard_normal((3, 3)) @ s
    y, _, _ = pica(x, peaks)
    assert abs(np.corrcoef(y[0], periodic)[0, 1]) > 0.95


def test_jade_r_separates_non_gaussian_sources():
    from oset.bss.ica import jade_r

    rng = np.random.default_rng(2)
    n = 4000
    s = np.vstack([np.sign(np.sin(2 * np.pi * np.arange(n) / 50)),  # square wave
                   rng.uniform(-1, 1, n),                            # uniform noise
                   rng.laplace(size=n)])                             # super-Gaussian
    x = rng.standard_normal((3, 3)) @ s
    B = jade_r(x)
    G = np.abs(np.corrcoef(B @ x, s)[:3, 3:])
    assert np.all(G.max(axis=1) > 0.98)  # each estimate matches one source
    assert np.all(B[:, 0] >= 0)  # sign convention
    assert jade_r(x, 2).shape == (2, 3)
    with pytest.raises(ValueError):
        jade_r(x, 4)
