"""Unit tests of bandlimited_noise_gen: zero mean and unit standard deviation, the power is inside the band,
reproducible after rng, the number of draws, and input validation. Mirrored by
matlab/tests/unit/test_bandlimited_noise_gen.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset import _compat
from oset.generic.filters import butterworth_filter_zero_phase
from oset.generic.noise import bandlimited_noise_gen
from oset.generic.random import rng

pytestmark = pytest.mark.unit


def test_unit_variance_and_band():
    rng(0)
    y = bandlimited_noise_gen(20000, 100.0, 5, 10)
    assert y.shape == (20000,)
    assert abs(y.mean()) < 1e-12 and y.std(ddof=1) == pytest.approx(1)
    p = np.abs(np.fft.rfft(y)) ** 2
    f = np.fft.rfftfreq(y.size, 0.01)
    assert p[(f > 3) & (f < 14)].sum() / p.sum() > 0.97
    assert p[(f >= 5) & (f <= 10)].sum() / p.sum() > 0.75


def test_reproducible_and_draws():
    rng(3)
    a = bandlimited_noise_gen(500, 250.0, 1.0, 40.0, 4)
    rng(3)
    b = bandlimited_noise_gen(500, 250.0, 1.0, 40.0, 4)
    assert np.array_equal(a, b)
    # known answer: the central part of the filtered draws, normalized
    rng(3)
    w = _compat.randn(500 + 2 * 750)
    u = butterworth_filter_zero_phase(w, 250.0, [1.0, 40.0], "bandpass", 4)[750:1250]
    assert np.allclose(a, (u - u.mean()) / u.std(ddof=1), rtol=0, atol=1e-12)
    # transient_cycles sets the number of discarded samples: 2 ceil(1.5 * 250 / 1) more draws
    with _compat.replay_random(randn=np.random.default_rng(0).standard_normal(500 + 2 * 375)) as rep:
        bandlimited_noise_gen(500, 250.0, 1.0, 40.0, 2, 1.5)
    assert not rep.left


def test_bad_input():
    for args in ((1, 100.0, 5, 10), (10.5, 100.0, 5, 10), (100, 100.0, 0, 10), (100, 100.0, 10, 5),
                 (100, 100.0, 5, 50), (100, 100.0, 5, 5)):
        with pytest.raises(ValueError):
            bandlimited_noise_gen(*args)
