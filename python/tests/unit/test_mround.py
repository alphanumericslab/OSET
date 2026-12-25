"""mround: C99 round() / MATLAB round (halves away from zero), exact for every double.

The rounding is checked bitwise (sign of zero included) against the round() of the platform's C
library, on random doubles spread over all magnitudes and on the edge cases (ties, the largest
double below 0.5, values around 2^52 and 2^53, signed zeros, NaN, infinities).
"""

import ctypes
import ctypes.util
import sys

import numpy as np
import pytest

import oset._compat
import oset.generic
from oset.generic.quantization import mround

pytestmark = pytest.mark.unit

N_RANDOM = 1_000_000        # random doubles compared with the C library
RANDOM_SEED = 20261221      # fixed draws, reproducible
MAX_EXPONENT = 60           # random magnitudes 2^-8 ... 2^60: below 1/2, around ties and past 2^53
MIN_EXPONENT = -8
TWO52 = 2.0**52             # from here on every double is an integer
TWO53 = 2.0**53


def _libc_round():
    """The C library's round(double) through ctypes, or None if it cannot be loaded."""
    names = [ctypes.util.find_library("m"), ctypes.util.find_library("c")]
    if sys.platform == "darwin":
        names.append("/usr/lib/libSystem.B.dylib")
    for name in filter(None, names):
        try:
            lib = ctypes.CDLL(name)
            fn = lib.round
        except (OSError, AttributeError):
            continue
        fn.restype, fn.argtypes = ctypes.c_double, [ctypes.c_double]
        return fn
    return None


C_ROUND = _libc_round()


def _edge_values():
    ties = [k + 0.5 for k in range(-6, 6)]
    near = [np.nextafter(v, d) for v in ties for d in (-np.inf, np.inf)]
    big = [TWO52 + d for d in (-1.5, -1.0, -0.5, 0.0, 1.0, 2.0, 3.0)] + [TWO53 + d for d in (-1.0, 0.0, 2.0)]
    big += [TWO52 / 2 + d for d in (-0.5, 0.5, 1.5)]
    tiny = [5e-324, 2.2250738585072014e-308, 1e-300]
    vals = ties + near + big + tiny + [0.49999999999999994, 0.5000000000000001, 0.4, 1.0, 1e300, 1.7976931348623157e308]
    vals = np.array(vals + [-v for v in vals] + [0.0, -0.0, np.inf, -np.inf, np.nan], dtype=float)
    return vals


def _random_values():
    rng = np.random.default_rng(RANDOM_SEED)
    mant = rng.uniform(-1.0, 1.0, N_RANDOM)
    expo = rng.integers(MIN_EXPONENT, MAX_EXPONENT, N_RANDOM)
    x = np.ldexp(mant, expo)
    # one quarter exactly on a tie or one ulp from it
    k = N_RANDOM // 4
    ties = np.floor(x[:k]) + 0.5
    x[:k] = np.nextafter(ties, ties + rng.integers(-1, 2, k))
    return x


def _bits(a):
    return np.asarray(a, dtype=float).view(np.uint64)


def _same_as_c(x):
    """Elementwise mismatches between mround(x) and the C round(), compared bitwise."""
    y = mround(x)
    ref = np.array([C_ROUND(float(v)) for v in x])
    nan = np.isnan(ref)
    assert np.array_equal(np.isnan(y), nan)
    return np.flatnonzero((_bits(y) != _bits(ref)) & ~nan)


@pytest.mark.skipif(C_ROUND is None, reason="the C library's round() cannot be loaded with ctypes")
def test_edge_values_match_c_round_bitwise():
    x = _edge_values()
    bad = _same_as_c(x)
    assert bad.size == 0, [(x[i], mround(x)[i], C_ROUND(x[i])) for i in bad[:10]]


@pytest.mark.skipif(C_ROUND is None, reason="the C library's round() cannot be loaded with ctypes")
def test_random_doubles_match_c_round_bitwise():
    x = _random_values()
    bad = _same_as_c(x)
    assert bad.size == 0, [(x[i], C_ROUND(x[i])) for i in bad[:10]]


def test_known_values():
    x = np.array([-2.5, -1.5, -0.5, 0.5, 1.5, 2.5, 0.49999999999999994, -0.49999999999999994,
                  TWO52 + 1, TWO52 - 0.5, TWO53, -0.4, -0.0, np.inf, -np.inf])
    want = np.array([-3, -2, -1, 1, 2, 3, 0, -0.0, TWO52 + 1, TWO52, TWO53, -0.0, -0.0, np.inf, -np.inf])
    y = mround(x)
    np.testing.assert_array_equal(_bits(y), _bits(want))
    assert np.isnan(mround([np.nan]))[0]
    assert mround(0.05 * 250) == 13 and round(0.05 * 250) == 12  # 50 ms at 250 Hz: 12.5 samples


def test_scalar_returns_int_and_nonfinite_returns_float():
    for v, want in [(12.5, 13), (-2.5, -3), (np.float32(2.5), 3), (7, 7), (np.array(1.5), 2), (TWO52 + 1, 2**52 + 1)]:
        r = mround(v)
        assert type(r) is int and r == want
    assert isinstance(mround(np.inf), float) and mround(np.inf) == np.inf
    assert isinstance(mround(-np.inf), float) and mround(-np.inf) == -np.inf
    assert isinstance(mround(np.nan), float) and np.isnan(mround(np.nan))


def test_shapes_and_orientation():
    row, col = np.array([[0.5, 1.5, 2.5]]), np.array([[0.5], [1.5], [2.5]])
    for x in (row, col, row.ravel(), np.arange(24.0).reshape(2, 3, 4) / 2, [0.5, -0.5], [[1.5, 2.5]], np.zeros(0)):
        y = mround(x)
        assert isinstance(y, np.ndarray) and y.dtype == np.float64 and y.shape == np.shape(x)
    np.testing.assert_array_equal(mround(col), [[1.0], [2.0], [3.0]])
    np.testing.assert_array_equal(mround(row), [[1.0, 2.0, 3.0]])


def test_compat_alias_is_the_public_function():
    from oset._compat import mround as compat_mround

    assert compat_mround is mround is oset.generic.mround is oset._compat.mround
