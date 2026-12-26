"""Unit tests of adaptive_filter_rls (recursive least squares): output shapes and the definition of the error,
and the rejection of order one.
"""

import numpy as np
import pytest
from scipy.signal import lfilter

from oset.generic.filters import adaptive_filter_rls

pytestmark = pytest.mark.unit


def test_shapes_and_error_definition():
    rng = np.random.default_rng(0)
    x = rng.standard_normal(200)
    d = lfilter([1, 0.5, -0.3], 1, x)
    y, e, P = adaptive_filter_rls(x, d, 3, 0.99, 0.01)
    assert y.shape == e.shape == (200,) and P.shape == (3, 3, 200)
    np.testing.assert_allclose(e, d - y)


def test_order_one_and_identification():
    """p = 1 runs; for p >= the system order the a priori error converges to the noise floor."""
    rng = np.random.default_rng(5)
    u = rng.standard_normal(500)
    d = np.convolve(u, [1, 0.5, -0.3])[:500] + 0.01 * rng.standard_normal(500)
    y1, _, _ = adaptive_filter_rls(u, d, 1, 0.99, 0.01)
    assert np.all(np.isfinite(y1))
    for p in (3, 4):
        y, _, P = adaptive_filter_rls(u, d, p, 0.99, 0.01)
        assert np.sqrt(np.mean(y[-100:] ** 2)) < 0.02
        assert np.allclose(P[:, :, 0], np.eye(p) / 0.01)
    with pytest.raises(ValueError):
        adaptive_filter_rls(np.ones(10), np.ones(10), 0, 0.99, 0.01)


def test_record_shorter_than_the_order_has_one_slice_per_sample():
    # audit 07-06 (v5.1.0): P is p x p x T also for T < p - 1 (MATLAB returned p - 1 slices)
    y, e, P = adaptive_filter_rls([1.0, 2.0], [1.0, 2.0], 4, 0.99, 1e-2)
    assert y.shape == e.shape == (2,) and P.shape == (4, 4, 2)
    for k in range(2):
        np.testing.assert_array_equal(P[:, :, k], np.eye(4) / 1e-2)
