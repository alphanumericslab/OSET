"""Unit tests of common_mode_noise_canceller: a rank-one common-mode component is
removed, the channel means are returned, and lambda = 0 disables the smoothing.
"""

import numpy as np
import pytest

from oset.generic.filters import common_mode_noise_canceller

pytestmark = pytest.mark.unit


def test_removes_rank_one_common_mode():
    rng = np.random.default_rng(0)
    cm = np.sin(np.linspace(0, 20, 600))
    x = 0.01 * rng.standard_normal((4, 600)) + np.arange(1, 5)[:, None] * cm
    x_den, x_sm, s, alpha, bl = common_mode_noise_canceller(x, 100)
    assert bl is None
    assert alpha.shape == (4, 1) and s.shape == (1, 600)
    assert np.std(x_den) < 0.05 * np.std(x)
    assert x_sm.shape == x.shape


def test_mean_removal_returns_channel_means():
    x = np.random.default_rng(1).standard_normal((3, 200)) + 5
    *_, bl = common_mode_noise_canceller(x, 100, 0)
    np.testing.assert_allclose(bl.ravel(), x.mean(axis=1))


def test_lambda_zero_disables_smoothing():
    x = np.random.default_rng(2).standard_normal((3, 200))
    x_den, x_sm, *_ = common_mode_noise_canceller(x, 100, None, 5, 0)
    np.testing.assert_array_equal(x_den, x_sm)
