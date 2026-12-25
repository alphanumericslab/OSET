"""Unit tests of baseline_sliding_window: a constant signal is its own baseline,
vector and matrix inputs agree, and an unknown approach returns zeros.
"""

import numpy as np
import pytest

from oset.generic.filters import baseline_sliding_window

pytestmark = pytest.mark.unit


def test_constant_signal_is_its_own_baseline():
    x = np.full(100, 3.0)
    for approach in ("md", "mn"):
        np.testing.assert_allclose(baseline_sliding_window(x, 11, approach), x)


def test_vector_and_matrix_agree():
    x = np.random.default_rng(0).standard_normal((2, 120))
    b = baseline_sliding_window(x, 15, "md")
    np.testing.assert_array_equal(b[0], baseline_sliding_window(x[0], 15, "md"))


def test_unknown_approach_is_an_error():
    from oset.generic.filters import baseline_sliding_window_twice
    with pytest.raises(ValueError):
        baseline_sliding_window(np.ones(20), 5, "xx")
    with pytest.raises(ValueError):
        baseline_sliding_window_twice(np.ones(20), 5, 5, "xx")


def test_two_stage_half_window_is_floor():
    # item 99: each stage of baseline_sliding_window_twice is baseline_sliding_window (half window
    # floor(L/2)): L samples for odd L (round gave L + 2), L + 1 for even L
    from oset.generic.filters import baseline_sliding_window_twice

    x = np.random.default_rng(2).standard_normal((2, 200))
    for L in (4, 5, 7, 10):
        for approach in ("mn", "md"):
            b, b1 = baseline_sliding_window_twice(x, L, L + 3, approach)
            b1_ref = baseline_sliding_window(x, L, approach)
            np.testing.assert_allclose(b1, b1_ref, atol=1e-12)
            np.testing.assert_allclose(b, baseline_sliding_window(b1_ref, L + 3, approach), atol=1e-12)
    imp = np.zeros(41)
    imp[20] = 1
    assert np.count_nonzero(baseline_sliding_window_twice(imp, 5, 1, "mn")[1]) == 5
