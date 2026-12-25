"""Unit tests of smoothness_prior_filter_tikhonov: lambda = 0 is the identity, a second-order
penalty preserves a linear trend, and a difference order equals the corresponding
filter coefficients.
"""

import numpy as np
import pytest

from oset.generic.filters import smoothness_prior_filter_tikhonov

pytestmark = pytest.mark.unit


def test_lambda_zero_is_identity():
    x = np.random.default_rng(0).standard_normal((2, 50))
    np.testing.assert_allclose(smoothness_prior_filter_tikhonov(x, 2, 0.0), x, atol=1e-12)


def test_linear_trend_preserved_by_second_order():
    x = np.linspace(0, 1, 80)
    np.testing.assert_allclose(smoothness_prior_filter_tikhonov(x, 2, 1e3), x, atol=1e-8)


def test_order_equals_filter_coefficients():
    x = np.random.default_rng(1).standard_normal(60)
    np.testing.assert_allclose(smoothness_prior_filter_tikhonov(x, 2, 5.0),
                               smoothness_prior_filter_tikhonov(x, [1, -2, 1], 5.0))


def test_column_vector_is_one_channel():
    # a column vector is smoothed as one channel and returned as a column (as in MATLAB)
    x = np.cumsum(np.random.default_rng(1).standard_normal(120))
    y_col = smoothness_prior_filter_tikhonov(x[:, None], 2, 50.0)
    assert y_col.shape == (120, 1)
    np.testing.assert_allclose(y_col[:, 0], smoothness_prior_filter_tikhonov(x, 2, 50.0),
                               atol=1e-12)
