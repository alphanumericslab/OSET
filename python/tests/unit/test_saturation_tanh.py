"""Unit tests of saturation_tanh: the shape is kept and the output bounded, vectors stay
vectors, the default mode is 'ksigma', the absolute mode validates its thresholds, and
unknown modes are rejected; channels with a zero saturation level return zeros (item 25).
"""

import numpy as np
import pytest

from oset.generic.filters import saturation_tanh

pytestmark = pytest.mark.unit


def test_shape_preserved_and_bounded():
    x = np.random.default_rng(0).standard_normal((3, 200))
    y = saturation_tanh(x, 2)
    assert y.shape == x.shape
    assert np.all(np.abs(y) <= 2 * np.std(x, axis=1, ddof=1)[:, None] + 1e-12)


def test_vector_input_returns_vector():
    assert saturation_tanh(np.arange(10.0), 3).shape == (10,)


def test_default_mode_is_ksigma():
    x = np.random.default_rng(1).standard_normal((2, 50))
    np.testing.assert_array_equal(saturation_tanh(x, 3), saturation_tanh(x, 3, "ksigma"))


def test_absolute_mode_validates_length():
    with pytest.raises(ValueError):
        saturation_tanh(np.zeros((3, 10)) + 1, [1, 2], "absolute")


def test_unknown_mode():
    with pytest.raises(ValueError):
        saturation_tanh(np.ones(5), 1, "bogus")


def test_zero_std_channel_returns_zeros():
    # item 25: a channel with a zero saturation level (constant in 'ksigma' mode, or a zero
    # absolute threshold) returns zeros, the limit of alpha*tanh(x/alpha) as alpha -> 0+, instead
    # of NaN; the other channels are bitwise those computed without the zero channel
    rng = np.random.default_rng(2)
    others = rng.standard_normal((2, 100))
    x = np.vstack([np.zeros(100), others[0], 3.0 * np.ones(100), others[1]])
    y = saturation_tanh(x, 3)
    assert np.all(np.isfinite(y))
    np.testing.assert_array_equal(y[[0, 2]], 0.0)
    np.testing.assert_array_equal(y[[1, 3]], saturation_tanh(others, 3))
    y_abs = saturation_tanh(x, [0.0, 1.0, 0.0, 2.0], "absolute")
    np.testing.assert_array_equal(y_abs[[0, 2]], 0.0)
    np.testing.assert_array_equal(y_abs[[1, 3]], saturation_tanh(others, [1.0, 2.0], "absolute"))
    np.testing.assert_array_equal(saturation_tanh(np.zeros(7), 8), np.zeros(7))
