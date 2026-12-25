"""mmod: MATLAB mod(x, y), round-off snapping included.

The finite edge values (multiples of non-integer y with round-off error, negative x, negative and
non-integer y, element-wise y) are parity cases against MATLAB (tests/reference/cases/_compat_mmod.json).
Here: the values JSON cannot carry (Inf, NaN, the smallest subnormal), with the outputs of MATLAB R2024b
mod, and the scalar path (per-sample loops) against the array path.
"""

import numpy as np
import pytest

from oset._compat import mmod

pytestmark = pytest.mark.unit

TINY = 5e-324  # smallest positive subnormal double


def _same(a, b):
    a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
    return np.array_equal(a, b, equal_nan=True)


# (x, y, MATLAB mod(x, y))
SPECIAL = [
    (0.3, 0.1, 0.0),               # 0.3/0.1 = 2.9999999999999996: x - floor(x/y)*y would give about 0.1
    (-0.3, 0.1, 0.0),
    (0.10000000000000002, 0.1, 0.0),
    (0.29999999999999993, 0.3, 0.29999999999999993),  # x/y = 1 - eps/2 is not within eps*|x/y| of 1
    (-TINY, 3.0, 3.0),             # the exact remainder -TINY plus y rounds to y
    (TINY, 3.0, TINY),
    (7.0, 0.0, 7.0),               # mod(x, 0) = x
    (1.0, np.inf, 1.0),            # mod(x, Inf) = x for x >= 0
    (-1.0, np.inf, np.inf),        # and Inf for x < 0
    (5.5, -np.inf, -np.inf),
    (np.inf, 1.0, np.nan),
    (-np.inf, 0.1, np.nan),
    (np.nan, 1.0, np.nan),
    (1.0, np.nan, np.nan),
    (3.0, 0.0, 3.0),
]


@pytest.mark.parametrize("x, y, expected", SPECIAL)
def test_mmod_special_values_match_matlab(x, y, expected):
    assert _same(mmod(x, y), expected)
    assert _same(mmod(np.array([x]), y), [expected])


def test_mmod_scalar_and_array_paths_agree():
    rng = np.random.default_rng(20261222)
    y = np.r_[rng.choice([-1, 1], 500) * 10.0 ** rng.uniform(-2, 2, 500), rng.integers(-9, 10, 500) + 0.125]
    y[y == 0] = 0.25
    x = rng.integers(-1000, 1001, y.size) * y
    x[::3] += np.spacing(x[::3]) * rng.integers(-3, 4, x[::3].size)
    x[::5] = rng.normal(0, 1e3, x[::5].size)
    r = mmod(x, y)
    assert _same(r, [mmod(a, b) for a, b in zip(x, y)])
    assert np.all((r == 0) | (np.sign(r) == np.sign(y)))  # the sign of y


def test_mmod_broadcasts_and_keeps_the_shape():
    x = np.arange(6.0).reshape(2, 3) * 0.1
    assert mmod(x, 0.1).shape == (2, 3)
    assert _same(mmod(x, 0.1), np.zeros((2, 3)))
    assert _same(mmod(0.3, np.array([0.1, 0.2, 0.0])), [0.0, 0.09999999999999998, 0.3])
