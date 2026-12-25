"""Unit tests of skew: symmetric data have zero skewness, and matrices give one value per
channel.
"""

import numpy as np
import pytest

from oset.generic.statistics import skew

pytestmark = pytest.mark.unit


def test_symmetric_data_has_zero_skew():
    skw, m, sd = skew(np.array([-2.0, -1, 0, 1, 2]))
    assert abs(skw) < 1e-12 and m == 0 and sd == pytest.approx(np.std([-2, -1, 0, 1, 2], ddof=1))


def test_matrix_returns_per_channel():
    skw, m, sd = skew(np.random.default_rng(0).standard_normal((3, 100)))
    assert skw.shape == m.shape == sd.shape == (3,)


def test_equals_matlab_skewness():
    # item 102: MATLAB skewness(data, flag, 2) (scipy.stats.skew with nan_policy="omit" is the
    # same estimator); independent of the mean
    from scipy.stats import skew as sp_skew
    rs = np.random.default_rng(5)
    X = np.vstack([rs.exponential(size=100), rs.standard_normal(100) ** 3 + 4, rs.random(100)])
    X[2, 6] = np.nan
    for flag in (1, 0):
        ref = sp_skew(X, axis=1, bias=bool(flag), nan_policy="omit")
        np.testing.assert_allclose(skew(X, flag)[0], ref, rtol=1e-12)
    x = X[0]
    assert skew(x + 100)[0] == pytest.approx(skew(x)[0], abs=1e-10)
    assert skew(x - 100)[0] == pytest.approx(skew(x)[0], abs=1e-10)
    # values of MATLAB skew/skewness on [2 -1 0 1 5] (flag 1 and 0)
    assert skew([2.0, -1, 0, 1, 5], 1)[0] == pytest.approx(0.6927284074925395, rel=1e-13)
    assert skew([2.0, -1, 0, 1, 5], 0)[0] == pytest.approx(1.032658539398995, rel=1e-13)
    with pytest.raises(ValueError):
        skew(x, 2)
