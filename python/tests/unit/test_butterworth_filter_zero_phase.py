"""Unit tests of butterworth_filter_zero_phase: identical to the direct scipy calls (butter, sosfiltfilt with odd
padding of min(N - 1, floor(3 fs)) samples), the forward-backward magnitude response |H|^2, zero phase (a symmetric
pulse stays centered), vectors of either orientation, short and empty records, and parameter validation.
"""

import numpy as np
import pytest
from scipy.signal import butter, sosfiltfilt, sosfreqz

from oset.generic.filters import butterworth_filter_zero_phase

pytestmark = pytest.mark.unit
FS = 500.0  # Hz
X = np.random.default_rng(0).standard_normal((3, 2000))


def _scipy(x, fs, cutoff, btype, order=2, pad_s=3.0, padtype="odd"):
    sos = butter(order, np.asarray(cutoff) / (fs / 2), btype=btype, output="sos")
    return sosfiltfilt(sos, x, axis=-1, padtype=padtype, padlen=min(x.shape[-1] - 1, int(np.floor(pad_s * fs + 1e-9))))


@pytest.mark.parametrize("btype,cutoff", [("lowpass", 40.0), ("highpass", 0.5), ("bandpass", [5.0, 30.0]),
                                          ("bandstop", [45.0, 55.0])])
def test_known_answer_scipy(btype, cutoff):
    np.testing.assert_array_equal(butterworth_filter_zero_phase(X, FS, cutoff, btype), _scipy(X, FS, cutoff, btype))
    np.testing.assert_array_equal(butterworth_filter_zero_phase(X, FS, cutoff, btype, order=4, pad_s=0.5,
                                                                padtype="even"),
                                  _scipy(X, FS, cutoff, btype, order=4, pad_s=0.5, padtype="even"))


def test_padding_capped_at_n_minus_1():
    x = X[:, :700]  # 1.4 s: the 3 s padding is capped at 699 samples
    np.testing.assert_array_equal(butterworth_filter_zero_phase(x, FS, 0.5, "highpass"),
                                  sosfiltfilt(butter(2, 0.5 / (FS / 2), "highpass", output="sos"), x, padlen=699))


@pytest.mark.parametrize("btype,cutoff", [("lowpass", 40.0), ("highpass", 2.0), ("bandpass", [5.0, 30.0]),
                                          ("bandstop", [45.0, 55.0])])
def test_frequency_response_is_the_squared_single_pass(btype, cutoff):
    t = np.arange(int(20 * FS)) / FS  # 20 s
    f_test = np.array([1.0, 10.0, 40.0, 50.0, 100.0])  # Hz
    _, h = sosfreqz(butter(2, np.asarray(cutoff) / (FS / 2), btype, output="sos"), worN=f_test, fs=FS)
    mid = slice(int(5 * FS), int(15 * FS))  # away from the end transients
    for f, hf in zip(f_test, h):
        y = butterworth_filter_zero_phase(np.cos(2 * np.pi * f * t), FS, cutoff, btype)
        gain = np.max(np.abs(y[mid]))
        assert gain == pytest.approx(abs(hf) ** 2, abs=2e-3)


def test_minus_6_db_at_the_cutoff():
    t = np.arange(int(20 * FS)) / FS
    y = butterworth_filter_zero_phase(np.cos(2 * np.pi * 40.0 * t), FS, 40.0)
    assert np.max(np.abs(y[2500:7500])) == pytest.approx(0.5, abs=1e-3)


@pytest.mark.parametrize("btype,cutoff", [("lowpass", 20.0), ("highpass", 1.0), ("bandpass", [2.0, 30.0])])
def test_zero_phase_symmetric_pulse_stays_centred(btype, cutoff):
    n = np.arange(4001)
    c = 2000  # pulse center (sample)
    x = np.exp(-0.5 * ((n - c) / 10.0) ** 2)
    y = butterworth_filter_zero_phase(x, FS, cutoff, btype)
    assert int(np.argmax(y)) == c  # lag 0 samples
    np.testing.assert_allclose(y, y[::-1], atol=1e-9)  # symmetric about the center


def test_vector_orientations_and_matrix_rows():
    x = X[0]
    y = butterworth_filter_zero_phase(x, FS, 40.0)
    np.testing.assert_array_equal(butterworth_filter_zero_phase(x[None, :], FS, 40.0)[0], y)
    np.testing.assert_array_equal(butterworth_filter_zero_phase(x[:, None], FS, 40.0)[:, 0], y)
    np.testing.assert_array_equal(butterworth_filter_zero_phase(X, FS, 40.0)[0], y)
    np.testing.assert_array_equal(butterworth_filter_zero_phase(X.T, FS, 40.0, axis=0).T,
                                  butterworth_filter_zero_phase(X, FS, 40.0))


def test_short_records():
    for n in (1, 2, 5, 12):
        x = X[:, :n]
        y = butterworth_filter_zero_phase(x, FS, 0.5, "highpass", axis=1)  # (3 x 1): channels, not a column
        assert y.shape == x.shape and np.all(np.isfinite(y))
        np.testing.assert_array_equal(y, sosfiltfilt(butter(2, 0.5 / (FS / 2), "highpass", output="sos"), x,
                                                     padlen=n - 1))
    # without the axis, a (3 x 1) matrix is a column vector of 3 samples
    np.testing.assert_array_equal(butterworth_filter_zero_phase(X[:, :1], FS, 0.5, "highpass")[:, 0],
                                  butterworth_filter_zero_phase(X[:, 0], FS, 0.5, "highpass"))


def test_empty_record_is_an_error():
    for x in (np.zeros(0), np.zeros((2, 0))):
        with pytest.raises(ValueError, match="at least one sample"):
            butterworth_filter_zero_phase(x, FS, 40.0)


@pytest.mark.parametrize("kwargs", [{"fs": 0.0}, {"fs": np.nan}, {"cutoff_hz": 0.0}, {"cutoff_hz": 250.0},
                                    {"cutoff_hz": [5.0, 30.0]}, {"btype": "bandpass"},
                                    {"btype": "bandpass", "cutoff_hz": [30.0, 5.0]}, {"btype": "low"},
                                    {"order": 0}, {"order": 2.5}, {"order": True}, {"order": np.nan},
                                    {"order": np.inf}, {"order": "2"}, {"pad_s": -1.0}, {"padtype": "zero"}])
def test_parameter_validation(kwargs):
    args = {"fs": FS, "cutoff_hz": 40.0} | kwargs
    with pytest.raises(ValueError):
        butterworth_filter_zero_phase(X, **args)


WHOLE_FLOAT_ORDER = 2.0     # a whole float order: the same filter as the int


def test_whole_float_order_is_the_integer_order():
    np.testing.assert_array_equal(butterworth_filter_zero_phase(X, FS, 40.0, order=WHOLE_FLOAT_ORDER),
                                  butterworth_filter_zero_phase(X, FS, 40.0, order=int(WHOLE_FLOAT_ORDER)))


@pytest.mark.parametrize("order", [1, 2, 4])
@pytest.mark.parametrize("fc", [40.0, 150.0])
def test_exact_design_cutoff_for_minus_3_db_zero_phase(order, fc):
    # audit 07-07 (v5.1.0): the help gives the design cutoff that puts the -3 dB point of the
    # forward-backward filter at fc exactly (on the prewarped frequency); fc/k and fc*k are its
    # approximation for fc << fs/2
    fs = 500.0
    k = (np.sqrt(2) - 1) ** (1 / (2 * order))
    design = {"lowpass": fs / np.pi * np.arctan(np.tan(np.pi * fc / fs) / k),
              "highpass": fs / np.pi * np.arctan(np.tan(np.pi * fc / fs) * k)}
    approx = {"lowpass": fc / k, "highpass": fc * k}
    for btype in design:
        gain = lambda cut: np.abs(sosfreqz(butter(order, cut, btype=btype, fs=fs, output="sos"),
                                           worN=[fc], fs=fs)[1][0]) ** 2
        assert abs(gain(design[btype]) - 1 / np.sqrt(2)) < 1e-9
        assert abs(gain(approx[btype]) - 1 / np.sqrt(2)) > 1e-3
    # and on a signal: a tone at fc through the low-pass designed at the exact cutoff
    t = np.arange(20000) / fs
    x = np.cos(2 * np.pi * fc * t)
    y = butterworth_filter_zero_phase(x, fs, design["lowpass"], order=order)
    m = slice(5000, 15000)
    assert abs(np.sqrt(np.mean(y[m] ** 2) / np.mean(x[m] ** 2)) - 1 / np.sqrt(2)) < 1e-6
