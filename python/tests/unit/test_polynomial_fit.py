"""Unit tests of polynomial_fit: an exact polynomial is recovered, the least-squares and
pseudo-inverse methods agree, and invalid inputs are rejected.
"""

import numpy as np
import pytest

from oset.generic.modeling import polynomial_fit

pytestmark = pytest.mark.unit


def test_exact_polynomial_recovered():
    fs = 50
    t = np.arange(200) / fs
    x = 2 - t + 0.5 * t**2
    y, p = polynomial_fit(x, fs, 2)
    np.testing.assert_allclose(p, [2, -1, 0.5], atol=1e-8)
    np.testing.assert_allclose(y, x, atol=1e-8)


def test_methods_agree_and_validation():
    x = np.random.default_rng(0).standard_normal(100)
    np.testing.assert_allclose(polynomial_fit(x, 10, 1)[1], polynomial_fit(x, 10, 1, "PINV")[1])
    with pytest.raises(ValueError):
        polynomial_fit(x, 10, -1)
    with pytest.raises(ValueError):
        polynomial_fit(x, 10, 1, "QR")
