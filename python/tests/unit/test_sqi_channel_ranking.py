"""Channel quality indexes and channel rankings (fetal ECG channel selection)."""

import numpy as np
import pytest

from oset.ecg.peak_detection import peak_det_local_search
from oset.sqi import (
    sqi_envelope_periodicity,
    sqi_fetal_band_energy,
    sqi_hr_deviation,
    sqi_matched_filter_rr_regularity,
    sqi_periodic_noise_detector,
    sqi_power_deviation,
    sqi_rank_non_gaussianity,
    sqi_rank_periodicity,
    sqi_rank_power_variability,
    sqi_rank_pseudo_periodicity,
    sqi_rank_rpeak_amplitude,
    sqi_rank_spectral_energy,
    sqi_rank_voting,
)

pytestmark = pytest.mark.unit

FS = 1000


@pytest.fixture(scope="module")
def channels():
    """Channel 0: clean ECG-like pulses; 1: the same in noise; 2: noise; 3: a 4 Hz square wave."""
    rs = np.random.default_rng(0)
    t = np.arange(6 * FS) / FS
    ecg = np.zeros_like(t)
    for c in np.arange(0.3, 6, 0.45):
        ecg += np.exp(-((t - c) / 0.008) ** 2)
    x = np.vstack([ecg, ecg + 0.5 * rs.standard_normal(len(t)), rs.standard_normal(len(t)),
                   np.sign(np.sin(2 * np.pi * 4 * t))])
    x = (x - x.mean(axis=1, keepdims=True)) / x.std(axis=1, keepdims=True)
    peaks = [np.ravel(peak_det_local_search(c, 2.2 / FS, 1)[0]) for c in x]
    return x, peaks


def test_indexes_rank_the_clean_channel_first(channels):
    x, _ = channels
    assert np.argmin(sqi_hr_deviation(x[:3], 2.2, FS, 0.3)) == 0
    _ind, peaks, ch = sqi_matched_filter_rr_regularity(x[:3], 2.2, FS)
    assert ch == 0 and peaks.shape == (x.shape[1],)
    assert np.argmax(sqi_envelope_periodicity(x[:3], 2.2, FS, 50, 2)) in (0, 1)
    assert np.argmax(sqi_power_deviation(x[:3], 200)) == 0
    assert sqi_fetal_band_energy(x, FS).shape == (4,)


def test_fetal_band_filter_designed_at_1khz():
    # matlab_issues item 206: the filter record documents its design rate (1 kHz, the rate of its
    # legacy use); its -3 dB passband is 8.6 to 61.4 Hz. x is resampled from fs to 1 kHz, so the
    # band in Hz is the same at 500, 1000 and 2000 Hz; fs = 1000 on data at another rate is the
    # legacy filtering at the rate of x (the band in Hz scales with the rate)
    from pathlib import Path

    import scipy.io as sio

    import oset

    rec = sio.loadmat(Path(oset.__file__).parent / "data" / "sqi_fetal_band_filter.mat")
    assert rec["fs"].item() == 1000 and rec["data"].shape == (1, 190)

    def sig(f, fs):
        return np.sin(2 * np.pi * f * np.arange(round(20 * fs)) / fs)

    for fs in (500.0, 1000.0, 2000.0):
        assert all(sqi_fetal_band_energy(sig(f, fs), fs)[0] > 50 for f in (10, 30, 55))  # inside the band (percent)
        assert all(sqi_fetal_band_energy(sig(f, fs), fs)[0] < 10 for f in (2, 5, 70, 120))  # outside it
        # the index of a sine does not depend on fs (resampling and the 190-tap transient only)
        assert abs(sqi_fetal_band_energy(sig(30, fs), fs)[0] - sqi_fetal_band_energy(sig(30, 1000), 1000)[0]) < 1
    # legacy: data at 500 Hz filtered at its own rate (fs = 1000 passed): the band is halved in Hz
    assert sqi_fetal_band_energy(sig(55, 500), 1000)[0] < 10 and sqi_fetal_band_energy(sig(27.5, 500), 1000)[0] > 50
    from scipy.signal import lfilter

    x = sig(30, 1000)
    ref = 100 * np.var(lfilter(rec["data"].ravel(), 1, x), ddof=1) / np.var(x, ddof=1)
    assert sqi_fetal_band_energy(x, 1000)[0] == ref  # no resampling at 1 kHz
    for bad in (None, 0, -5.0, np.inf):
        with pytest.raises(ValueError, match="fs"):
            sqi_fetal_band_energy(x, bad)


def test_periodic_noise_detector_flags_the_square_wave(channels):
    x, _ = channels
    ind, xcore = sqi_periodic_noise_detector(x[2:], FS, 4)
    assert ind[1] < ind[0] and xcore.shape == (2, 2 * x.shape[1] - 1)


def test_non_gaussianity_is_scale_invariant(channels):
    # every channel is standardized first: the index and the ranking do not depend on the unit,
    # scale or offset of each channel; standardize=False keeps the former index (x as given)
    x = channels[0][:3]
    v, r = sqi_rank_non_gaussianity(x)
    y = np.array([[1000.0], [1e-3], [5.0]]) * x + np.array([[2.0], [-1.0], [0.5]])
    vy, ry = sqi_rank_non_gaussianity(y)
    np.testing.assert_allclose(vy, v, rtol=1e-9, atol=1e-12)
    np.testing.assert_array_equal(ry, r)
    z = (x - x.mean(axis=1, keepdims=True)) / x.std(axis=1, ddof=1, keepdims=True)
    vz, rz = sqi_rank_non_gaussianity(z, standardize=False)
    np.testing.assert_allclose(vz, v, rtol=1e-12, atol=1e-15)
    np.testing.assert_array_equal(rz, r)
    assert not np.allclose(sqi_rank_non_gaussianity(1000 * x, standardize=False)[0],
                           sqi_rank_non_gaussianity(x, standardize=False)[0])
    # a constant channel gets the index 0 (ranked last)
    vc, rc = sqi_rank_non_gaussianity(np.vstack([x, np.full(x.shape[1], 3.0)]))
    assert rc[-1] == 3 and vc[-1] == 0
    with pytest.raises(ValueError, match="standardize"):
        sqi_rank_non_gaussianity(x, standardize="yes")


def test_rankings_and_voting(channels):
    x, peaks = channels
    x3, p3 = x[:3], peaks[:3]
    rankings = [sqi_rank_pseudo_periodicity(x3, p3)[1], sqi_rank_rpeak_amplitude(x3, p3)[1],
                sqi_rank_non_gaussianity(x3)[1], sqi_rank_spectral_energy(x3, FS)[1],
                sqi_rank_power_variability(x3, 120)[1], sqi_rank_periodicity(x3, p3)[1]]
    for r in rankings:
        assert sorted(r) == [0, 1, 2]
    ranking, score = sqi_rank_voting(np.vstack(rankings))
    assert ranking[0] == 0 and np.all(np.diff(score) >= 0)
    np.testing.assert_array_equal(sqi_rank_voting([[1, 0], [1, 0], [0, 1]])[0], [1, 0])
    # the score is the mean position (open issue 20): channel 1 at positions 1, 1, 2
    np.testing.assert_allclose(sqi_rank_voting([[1, 0], [1, 0], [0, 1]])[1], [4 / 3, 5 / 3])


def test_envelope_periodicity_bins_of_the_harmonics():
    # matlab_issues item 133: on an exactly periodic envelope with guard = 0, the harmonic bins
    # are hit (the bands were one bin low and DC dominated the mean: 4.76)
    x = np.zeros((1, 2500))
    x[0, ::250] = 1
    assert sqi_envelope_periodicity(x, 1.0, 250.0, 25, 0)[0] > 20


def test_matched_filter_rr_regularity_needs_two_intervals():
    # matlab_issues item 136: six peaks leave one RR interval after excluding two at each end;
    # its STD was 0, the best possible score
    x = np.zeros((1, 1500))
    x[0, 100::250] = 1
    ind, _, _ = sqi_matched_filter_rr_regularity(x, 1.0, 250.0)
    assert ind[0] != 0
