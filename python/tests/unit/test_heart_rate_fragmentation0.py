"""heart_rate_fragmentation0, the deprecated earlier OSET implementation of the heart rate
fragmentation indexes: it warns, and its outputs are those it gave before it was deprecated (the
values below were computed with the under-development version, 2026-12-23; MATLAB test_deprecated
checks the same values)."""

import warnings

import numpy as np
import pytest

import oset.ecg
from oset.ecg.features import heart_rate_fragmentation0

pytestmark = pytest.mark.unit

RR_MS = [800, 810, 790, 805, 805, 820, 780, 800, 815, 795, 800, 830, 790, 792, 840, 800]


def _call(*args):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return heart_rate_fragmentation0(*args)


def test_warns_deprecated():
    with pytest.warns(DeprecationWarning, match="heart_rate_fragmentation0 has been deprecated. Use hrf instead."):
        heart_rate_fragmentation0(RR_MS)
    assert oset.ecg.heart_rate_fragmentation0 is heart_rate_fragmentation0


@pytest.mark.parametrize("args, expected", [
    ((RR_MS,), (0.75, 5 / 6, 0.75, 0.125)),           # fs default 250 Hz (4 ms)
    ((RR_MS, 500), (0.6875, 10 / 13, 0.8125, 0.1875)),
], ids=["default_fs", "fs_500"])
def test_outputs_unchanged(args, expected):
    np.testing.assert_allclose(_call(*args), expected, rtol=1e-15, atol=0)


def test_seconds_guess_and_too_short_series_unchanged():
    with pytest.warns(DeprecationWarning), pytest.warns(UserWarning, match="millisecond"):
        out = heart_rate_fragmentation0(np.array(RR_MS) / 1000)
    np.testing.assert_allclose(out, (0.75, 5 / 6, 0.75, 0.125), rtol=1e-15)
    assert all(np.isnan(_call([800, 810])))
