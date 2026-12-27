"""Unit tests of signal_offset_image_xcorr: known delays and amplitude offsets of an ECG-like signal with noise and
a missing segment, robustness to outliers (against the difference of the means), signals of different lengths,
the options, vectors of any orientation, and input validation. Mirrored by
matlab/tests/unit/test_signal_offset_image_xcorr.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import doctest
import sys

import numpy as np
import pytest

from oset._compat import rand
from oset.generic.random import rng
from oset.generic.resampling import signal_offset_image_xcorr

pytestmark = pytest.mark.unit


def _reference():
    """700 samples at 250 Hz of an ECG-like signal: four beats with P, R and T waves (amplitude 1)."""
    t = np.arange(900) / 250
    ecg = np.zeros(900)
    for k in (0.4, 1.25, 2.2, 3.1):
        for a, b, c in ((1, 0.012, k), (0.15, 0.03, k - 0.17), (0.3, 0.05, k + 0.28)):
            ecg += a * np.exp(-(t - c) ** 2 / (2 * b ** 2))
    return ecg[100:800]


def _shifted(ref, lag, offset, noise=0.02):
    """Copy of ref delayed by lag samples (cut for a negative lag) and shifted by offset, with uniform noise."""
    x = np.concatenate([np.full(lag, np.nan), ref]) if lag >= 0 else ref[-lag:].copy()
    rng(1)
    return x + offset + noise * (rand(1, x.size).ravel() - 0.5)


@pytest.mark.parametrize("lag,offset", [(190, 0.73), (-60, -0.4), (0, 0.0)])
def test_known_offsets(lag, offset):
    ref = _reference()
    x = _shifted(ref, lag, offset)
    x[300:380] = np.nan  # a missing segment
    time_offset, amp_offset, amp_offset_mean = signal_offset_image_xcorr(ref, x)
    step = (np.nanmax(x) - min(ref.min(), np.nanmin(x))) / 511 if offset >= 0 else None
    assert time_offset == lag and isinstance(time_offset, int)
    assert abs(amp_offset - offset) < 0.01 and abs(amp_offset_mean - offset) < 0.002
    if step is not None:  # the offset of the correlation is a multiple of the level spacing
        assert abs(amp_offset / step - round(amp_offset / step)) < 1e-6
    # x[n + time_offset] matches x_ref[n]
    n = np.arange(max(0, -lag), min(ref.size, x.size - lag))
    assert np.nanmax(np.abs(x[n + lag] - amp_offset_mean - ref[n])) < 0.02


def test_robust_to_outliers():
    ref = _reference()
    x = _shifted(ref, 25, 0.3)
    x[::20] += 5.0  # 5 % of the samples are outliers
    time_offset, amp_offset, amp_offset_mean = signal_offset_image_xcorr(ref, x)
    assert time_offset == 25 and abs(amp_offset - 0.3) < 0.02
    assert abs(amp_offset_mean - 0.3) > 0.2  # the mean difference is biased by the outliers
    # a range that excludes the outliers gives a finer level spacing
    assert abs(signal_offset_image_xcorr(ref, x, amp_range=(-0.5, 2.0))[1] - 0.3) < 0.01


def test_amp_range_applies_to_the_three_outputs():
    # a sample outside the range does not enter the mean difference either
    assert signal_offset_image_xcorr([0.0, 1, 2], [0.0, 1, 1000], 3, 0, (0, 2)) == (0, 0.0, 0.0)
    assert signal_offset_image_xcorr([0.0, 1, 1000], [0.0, 1, 2], 3, 0, (0, 2)) == (0, 0.0, 0.0)
    ref = _reference()
    x = _shifted(ref, 25, 0.3)
    x[::20] += 5.0
    assert abs(signal_offset_image_xcorr(ref, x, amp_range=(-0.5, 2.0))[2] - 0.3) < 0.002
    # a range that holds all the samples of both signals changes nothing in the mean difference
    x = _shifted(ref, 25, 0.3)
    assert signal_offset_image_xcorr(ref, x, 512, 0.5, (-1.0, 3.0))[2] == signal_offset_image_xcorr(ref, x)[2]
    # no sample of one signal inside the range
    for args in (([0.0, 1, 2], [10.0, 11, 12]), ([10.0, 11, 12], [0.0, 1, 2])):
        with pytest.raises(ValueError, match="inside amp_range"):
            signal_offset_image_xcorr(*args, 3, 0, (0, 2))


def test_help_example():
    results = doctest.testmod(sys.modules[signal_offset_image_xcorr.__module__])
    assert results.attempted > 0 and results.failed == 0
    # the opposite direction
    x_ref = np.sin(2 * np.pi * np.arange(200) ** 2 / 8000)
    time_offset, amp_offset, amp_offset_mean = signal_offset_image_xcorr(x_ref[30:] + 0.5, x_ref)
    assert time_offset == 30 and abs(amp_offset + 0.5) < 2.5 / 511 and amp_offset_mean == pytest.approx(-0.5)


def test_options():
    ref = _reference()
    x = _shifted(ref, 40, -0.25)
    for args in ((512, 0.5), (128, 0), (128, 1.0), (1024, 0.5), (256, 0.5, (-1.0, 2.0))):
        time_offset, amp_offset, amp_offset_mean = signal_offset_image_xcorr(ref, x, *args)
        step = 3.0 / 255 if len(args) == 3 else (ref.max() - np.nanmin(x)) / (args[0] - 1)
        # within the level spacing or the noise (+-0.01), whichever is larger
        assert time_offset == 40 and abs(amp_offset + 0.25) <= max(step, 0.01) and abs(amp_offset_mean + 0.25) < 0.002, args
    # identical signals: zero offsets, also without blur (equal maxima are resolved by the smallest offsets)
    assert signal_offset_image_xcorr(ref, ref, 64, 0) == (0, 0.0, 0.0)
    # a signal with one valid sample matches a reference sample of its level, within the level spacing
    one = np.full(50, np.nan)
    one[10] = ref[100]
    assert abs(signal_offset_image_xcorr(ref, one, 64, 0)[2]) <= np.ptp(ref) / 63


def test_orientation():
    ref = _reference()
    x = _shifted(ref, 12, 0.1)
    out = signal_offset_image_xcorr(ref, x)
    assert signal_offset_image_xcorr(ref[:, None], x[None, :]) == out
    assert signal_offset_image_xcorr(ref.tolist(), x.tolist()) == out


def test_bad_inputs():
    ref = _reference()
    with pytest.raises(ValueError, match="must be vectors"):
        signal_offset_image_xcorr(np.ones((2, 5)), ref)
    with pytest.raises(ValueError, match="num_levels must be"):
        signal_offset_image_xcorr(ref, ref, 1)
    with pytest.raises(ValueError, match="sigma must be"):
        signal_offset_image_xcorr(ref, ref, 64, -1)
    with pytest.raises(ValueError, match="valid sample"):
        signal_offset_image_xcorr(ref, np.full(10, np.nan))
    with pytest.raises(ValueError, match="amplitude range is empty"):
        signal_offset_image_xcorr(np.ones(10), np.ones(10))
    with pytest.raises(ValueError, match="amplitude range is empty"):
        signal_offset_image_xcorr(ref, ref, 64, 0.5, (1.0, 1.0))
    with pytest.raises(ValueError, match="amp_range must be"):
        signal_offset_image_xcorr(ref, ref, 64, 0.5, (1.0, 2.0, 3.0))


def test_infinite_samples_are_ignored_by_the_default_range():
    x_ref = np.sin(2 * np.pi * np.arange(200) ** 2 / 8000)
    x = x_ref[30:] + 0.5
    x[[20, 90]] = np.inf, -np.inf
    time_offset, amp_offset, amp_offset_mean = signal_offset_image_xcorr(x_ref, x)
    assert time_offset == -30
    assert abs(amp_offset - 0.5) < 0.01 and abs(amp_offset_mean - 0.5) < 1e-12
