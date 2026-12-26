"""Unit tests of notch_filter_iir: identical to the direct scipy calls (iirnotch, filtfilt with scipy's default
odd padding of 9 samples, at most N - 1), the forward-backward magnitude response |H|^2, zero phase (a symmetric
pulse stays centered), vectors of either orientation, short and empty records, parameter validation, and the
removal of the 60 Hz line of the synthetic notch-filter test records noise_0004 and noise_0005.
"""

from pathlib import Path

import numpy as np
import pytest
import scipy.io as sio
from scipy.signal import filtfilt, freqz, iirnotch

from oset.generic.filters import notch_filter_iir

pytestmark = pytest.mark.unit
FS = 500.0  # Hz
X = np.random.default_rng(1).standard_normal((3, 2000))
SAMPLES = Path(__file__).resolve().parents[3] / "datasets" / "sample-data"
LINE_HZ = 60.0  # Hz: the line of the synthetic notch-filter test records noise_0004 and noise_0005
MAX_LINE_POWER = 0.01  # power of the line after the notch, relative to before (-20 dB, as the Kalman notch tests)


def sample_record(name):
    """data (channels x samples, arbitrary units) and fs (Hz) of a sample record."""
    d = sio.loadmat(SAMPLES / f"{name}.mat")
    return d["data"].astype(float), float(d["fs"][0, 0])


def line_power(x, fs, f0):
    """Power (units of x squared) of the sinusoid at f0 (Hz) of the least-squares fit of a sinusoid and an offset."""
    n = np.arange(len(x))
    basis = np.column_stack([np.cos(2 * np.pi * f0 * n / fs), np.sin(2 * np.pi * f0 * n / fs), np.ones(len(x))])
    c = np.linalg.lstsq(basis, x, rcond=None)[0]
    return (c[0] ** 2 + c[1] ** 2) / 2


def test_known_answer_scipy():
    b, a = iirnotch(50.0, 30.0, FS)
    np.testing.assert_array_equal(notch_filter_iir(X, FS, 50.0), filtfilt(b, a, X, axis=1))
    b, a = iirnotch(60.0, 10.0, FS)
    np.testing.assert_array_equal(notch_filter_iir(X, FS, 60.0, q=10.0, padlen=100, padtype="even"),
                                  filtfilt(b, a, X, axis=1, padlen=100, padtype="even"))


def test_frequency_response_is_the_squared_single_pass():
    t = np.arange(int(20 * FS)) / FS  # 20 s
    f_test = np.array([10.0, 48.0, 50.0, 52.0, 100.0])  # Hz
    b, a = iirnotch(50.0, 30.0, FS)
    _, h = freqz(b, a, worN=f_test, fs=FS)
    mid = slice(int(5 * FS), int(15 * FS))  # away from the end transients
    for f, hf in zip(f_test, h):
        y = notch_filter_iir(np.cos(2 * np.pi * f * t), FS, 50.0)
        assert np.max(np.abs(y[mid])) == pytest.approx(abs(hf) ** 2, abs=2e-3)
    assert abs(h[2]) < 1e-12  # the line itself is removed


def test_zero_phase_symmetric_pulse_stays_centred():
    n = np.arange(4001)
    c = 2000  # pulse center (sample)
    x = np.exp(-0.5 * ((n - c) / 10.0) ** 2)
    y = notch_filter_iir(x, FS, 50.0)
    assert int(np.argmax(y)) == c  # lag 0 samples
    np.testing.assert_allclose(y, y[::-1], atol=1e-9)


def test_vector_orientations_and_matrix_rows():
    x = X[0]
    y = notch_filter_iir(x, FS, 50.0)
    np.testing.assert_array_equal(notch_filter_iir(x[None, :], FS, 50.0)[0], y)
    np.testing.assert_array_equal(notch_filter_iir(x[:, None], FS, 50.0)[:, 0], y)
    np.testing.assert_array_equal(notch_filter_iir(X, FS, 50.0)[0], y)
    np.testing.assert_array_equal(notch_filter_iir(X.T, FS, 50.0, axis=0).T, notch_filter_iir(X, FS, 50.0))


def test_short_records():
    # the default padding, scipy's 9 samples, is capped at N - 1: any record of one sample or more is filtered
    b, a = iirnotch(50.0, 30.0, FS)
    for n in (1, 2, 5, 9):
        x = X[:, :n]
        np.testing.assert_array_equal(notch_filter_iir(x, FS, 50.0, axis=1), filtfilt(b, a, x, axis=1, padlen=n - 1))
    np.testing.assert_array_equal(notch_filter_iir(X[:, :10], FS, 50.0), filtfilt(b, a, X[:, :10], axis=1))


def test_empty_record_is_an_error():
    for x in (np.zeros(0), np.zeros((2, 0))):
        with pytest.raises(ValueError, match="at least one sample"):
            notch_filter_iir(x, FS, 50.0)


@pytest.mark.parametrize("kwargs", [{"fs": 0.0}, {"fs": np.inf}, {"f0_hz": 0.0}, {"f0_hz": 250.0},
                                    {"q": 0.0}, {"padlen": -1}, {"padlen": 2000}, {"padtype": "zero"}])
def test_parameter_validation(kwargs):
    args = {"fs": FS, "f0_hz": 50.0} | kwargs
    with pytest.raises(ValueError):
        notch_filter_iir(X, **args)


@pytest.mark.parametrize("name", ["noise_0004", "noise_0005"])
def test_removes_the_60hz_line_of_the_synthetic_samples(name):
    # channel 1 is dominated by a 60 Hz line, channel 2 is about 1 with small fluctuations (2500 Hz, arbitrary units)
    x, fs = sample_record(name)
    y = notch_filter_iir(x, fs, LINE_HZ)
    assert line_power(y[0], fs, LINE_HZ) < MAX_LINE_POWER * line_power(x[0], fs, LINE_HZ)
    # the notch passes 0 Hz (gain 1): the level of channel 2 is kept, within a tenth of its fluctuations
    assert abs(np.mean(y[1]) - np.mean(x[1])) < 0.1 * np.std(x[1])
