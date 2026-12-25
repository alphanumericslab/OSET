"""Unit test of notch_filter_cls: a mains tone added to a signal is removed."""

import numpy as np
import pytest

from oset.generic.filters import notch_filter_cls

pytestmark = pytest.mark.unit


def test_removes_mains_tone():
    fs, f0 = 500, 50
    t = np.arange(400) / fs
    x = np.sin(2 * np.pi * f0 * t)
    y = notch_filter_cls(x, f0 / fs, 1e4)
    assert np.std(y[50:-50]) < 0.05 * np.std(x)
    assert y.shape == x.shape


def test_optional_svd_and_response_plot():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    x = np.random.default_rng(0).standard_normal(64)
    y, U, S, V, s = notch_filter_cls(x, 0.1, 10.0, return_svd=True, plot_response=True)
    np.testing.assert_allclose(y, notch_filter_cls(x, 0.1, 10.0))  # same filter output
    H = U @ S @ V.T
    assert H.shape == (62, 64) and np.allclose(H[0, :3], [1, -2 * np.cos(0.2 * np.pi), 1])
    np.testing.assert_allclose(s, np.sort(np.linalg.eigvalsh(H.T @ H))[::-1], atol=1e-10)
    assert len(plt.gcf().axes[0].lines) == 64
    plt.close("all")
