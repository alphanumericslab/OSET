"""Smoke tests of uterine_activity_rms (under development): python -m pytest test_uterine_activity_rms_unit.py"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))  # under-development/fetal-monitoring-parameters
from uterine_activity_rms import uterine_activity_rms  # noqa: E402


def _recording(fs=250.0, dur_s=600.0, seed=1):
    """Four channels of noise whose power follows two contractions, with strong 50 Hz interference."""
    t = np.arange(0, dur_s, 1 / fs)
    contraction = np.exp(-(t - 200) ** 2 / (2 * 25 ** 2)) + np.exp(-(t - 450) ** 2 / (2 * 25 ** 2))
    rng = np.random.default_rng(seed)
    x = (0.3 + contraction) * rng.standard_normal((4, t.size)) + 5 * np.sin(2 * np.pi * 50 * t)
    return x, t, contraction


def test_follows_the_power_of_the_channels():
    x, t, contraction = _recording()
    ua, rms, explained, time = uterine_activity_rms(x, 250.0, 50.0)
    assert ua.shape == time.shape == (3000,) and rms.shape == (4, 3000)
    assert np.allclose(time, np.arange(3000) / 5)
    assert abs(ua.mean()) < 1e-9
    assert np.corrcoef(ua, np.interp(time, t, contraction))[0, 1] > 0.95 and explained > 0.8


def test_any_ratio_of_the_sampling_frequencies_and_no_notch():
    x, t, contraction = _recording(fs=256.0, dur_s=300.0)
    ua, rms, _, time = uterine_activity_rms(x - 5 * np.sin(2 * np.pi * 50 * t), 256.0, None, fs_out=3.0)
    assert time[1] == pytest.approx(85 / 256) and time[-1] <= t[-1]  # nearest input sample to 1/3 s
    assert ua.size == time.size == rms.shape[1]


def test_bad_inputs():
    x, _, _ = _recording(dur_s=60.0)
    with pytest.raises(ValueError, match="at least two channels"):
        uterine_activity_rms(x[0], 250.0, 50.0)
    with pytest.raises(ValueError, match="band must be"):
        uterine_activity_rms(x, 100.0, 50.0)
    with pytest.raises(ValueError, match="NaN"):
        uterine_activity_rms(np.where(np.arange(x.shape[1]) == 5, np.nan, x), 250.0, 50.0)
