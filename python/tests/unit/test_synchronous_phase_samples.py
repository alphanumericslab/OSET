"""Unit tests of synchronous_phase_samples: on a regular rhythm each sample maps to the
same phase in the next beat, and too few R-peaks are rejected.
"""

import numpy as np
import pytest

from oset.ecg.phase import find_in_phase_samples, phase_calculator, synchronous_phase_samples

pytestmark = pytest.mark.unit


def test_regular_rhythm_maps_to_next_beat():
    peaks = np.zeros(100)
    peaks[[10, 30, 50, 70]] = 1
    T0, T1 = synchronous_phase_samples(peaks)
    np.testing.assert_array_equal(T0, np.arange(10, 51))
    np.testing.assert_array_equal(T1, T0 + 20)


def test_too_few_peaks():
    T0, T1 = synchronous_phase_samples(np.r_[0, 1, 0, 1, 0])
    assert T0.size == T1.size == 0


def test_phase_mode_maps_to_next_beat_up_to_the_signal_end():
    # regular rhythm: every sample maps one period ahead, also in the last beat (T1 was
    # limited to len(T1) instead of the signal length)
    peaks = np.zeros(100)
    peaks[[10, 30, 50, 70, 90]] = 1
    T0, T1 = synchronous_phase_samples(peaks, phase_calculator(peaks)[0])
    np.testing.assert_array_equal(T0, np.arange(80))
    np.testing.assert_array_equal(T1, T0 + 20)
    # irregular rhythm: the lag stays within the RR range
    peaks = np.zeros(130)
    peaks[[10, 30, 52, 72, 94, 114]] = 1
    T0, T1 = synchronous_phase_samples(peaks, phase_calculator(peaks)[0])
    assert T1.max() <= 129 and (T1 - T0).min() >= 19 and (T1 - T0).max() <= 23


@pytest.mark.parametrize("func", [synchronous_phase_samples, find_in_phase_samples])
def test_phase_difference_is_wrapped(func):
    # matlab_issues item 65: pi - 0.01 is closest to -pi + 0.005 (circular distance 0.015),
    # not to pi - 0.3
    peaks = np.zeros(130)
    peaks[[10, 30, 52, 72, 94, 114]] = 1
    phase = np.zeros(130)
    phase[0], phase[20], phase[22] = np.pi - 0.01, -np.pi + 0.005, np.pi - 0.3
    _T0, T1 = func(peaks, phase)
    assert T1[0] == 20
