"""Regression tests of the v5.1.0 fixes in oset.sqi and oset.bss: the DFT-based sqi_rank_spectral_energy, the
sorted-output sqi_rank_* functions as voters of sqi_rank_channels, undefined (NaN) indexes ranked last, dead channels
in the beat-based indexes, a column vector in sqi_baseline_slope, and the seeding of easi. Mirrored by
matlab/tests/unit/test_v510_sqi.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.bss.ica.easi import easi
from oset.generic.random import rng
from oset.sqi import (
    sqi_baseline_slope,
    sqi_beat_shape_variability,
    sqi_multi_matched_filter,
    sqi_negentropy,
    sqi_pseudo_periodicity,
    sqi_rank_channels,
    sqi_rank_non_gaussianity,
    sqi_rank_periodicity,
    sqi_rank_power_variability,
    sqi_rank_pseudo_periodicity,
    sqi_rank_rpeak_amplitude,
    sqi_rank_spectral_energy,
)

pytestmark = pytest.mark.unit


def _sine(f, fs, seconds):
    return np.sin(2 * np.pi * f * np.arange(round(fs * seconds)) / fs)


def _ecg_dead_noise(fs=250.0, seconds=20.0):
    """Three channels: a synthetic ECG (1.2 beats/s), a dead (all-zero) channel and white noise; and the R-peak
    impulse train of the ECG."""
    n = int(fs * seconds)
    t = np.arange(n) / fs
    x1 = np.zeros(n)
    peaks = np.zeros(n)
    for b in np.arange(0.4, seconds - 0.3, 1 / 1.2):
        x1 += (np.exp(-(t - b) ** 2 / 0.012 ** 2) - 0.15 * np.exp(-(t - b + 0.03) ** 2 / 0.01 ** 2)
               + 0.25 * np.exp(-(t - b - 0.25) ** 2 / 0.05 ** 2))
        peaks[round(b * fs)] = 1
    rs = np.random.default_rng(0)
    x1 += 0.02 * rs.standard_normal(n)
    return np.vstack([x1, np.zeros(n), rs.standard_normal(n)]), peaks


# sqi_rank_spectral_energy: the index is the 1-70 Hz power share (it was dominated by filter transients)

def test_spectral_energy_is_the_band_power_share():
    v10 = sqi_rank_spectral_energy(_sine(10, 250, 10), 250)[0][0]
    assert 0.95 <= v10 <= 1.0  # in band (it was 2.12)
    v60 = sqi_rank_spectral_energy(_sine(10, 250, 60), 250)[0][0]
    assert abs(v60 - v10) < 0.01  # no dependence on the record length (it was 3.01)
    assert sqi_rank_spectral_energy(_sine(100, 500, 10), 500)[0][0] < 0.05  # out of band
    # a constant offset is not out-of-band power (the index was 0.71 with an offset of 1)
    assert sqi_rank_spectral_energy(1 + _sine(10, 250, 10), 250)[0][0] == pytest.approx(v10, abs=1e-9)


@pytest.mark.parametrize("fs", [250, 1000, 257.3])
def test_spectral_energy_of_white_noise(fs):
    x = np.random.default_rng(1).standard_normal((2, int(60 * fs)))
    values, _ = sqi_rank_spectral_energy(x, fs)
    np.testing.assert_allclose(values, 69 / (fs / 2), rtol=0.1)
    assert np.all(values <= 1)


def test_spectral_energy_orientation_band_and_low_fs():
    x = _sine(10, 250, 10) + _sine(100, 250, 10)
    row = sqi_rank_spectral_energy(x[None, :], 250)
    for other in (x, x[:, None]):  # a vector of any orientation is one channel
        np.testing.assert_array_equal(sqi_rank_spectral_energy(other, 250)[0], row[0])
    assert row[0][0] == pytest.approx(0.5, abs=1e-6)
    assert sqi_rank_spectral_energy(x, 250, [90, 110])[0][0] == pytest.approx(0.5, abs=1e-6)
    # fs below 140 Hz: the band is capped at fs/2
    assert sqi_rank_spectral_energy(_sine(10, 100, 10), 100)[0][0] == pytest.approx(1.0, abs=1e-6)
    with pytest.raises(ValueError, match="band"):
        sqi_rank_spectral_energy(x, 250, [70, 1])


def test_spectral_energy_undefined_channels_are_last():
    x = np.vstack([_sine(10, 250, 4), np.full(1000, 3.0), _sine(100, 250, 4), _sine(10, 250, 4)])
    x[3, 5] = np.nan
    values, ranking = sqi_rank_spectral_energy(x, 250)
    np.testing.assert_array_equal(ranking, [0, 2, 1, 3])
    assert np.isnan(values[2:]).all() and not np.isnan(values[:2]).any()


# sqi_rank_channels: a sorted-output sqi_rank_* voter reproduces its standalone ranking

@pytest.mark.parametrize("perm", [[0, 1, 2, 3], [2, 0, 3, 1], [3, 2, 1, 0]])
def test_rank_channels_single_sorted_output_voter(perm):
    fs = 250.0
    x3, pk = _ecg_dead_noise(fs)
    rs = np.random.default_rng(3)
    x = np.vstack([x3[0], x3[2], x3[0] + 0.5 * rs.standard_normal(x3.shape[1]), _sine(100, fs, 20)])[perm]
    peaks = [pk] * 4
    voters = [
        (sqi_rank_spectral_energy, "sqi_rank_spectral_energy", [fs], "higher"),
        (sqi_rank_non_gaussianity, "sqi_rank_non_gaussianity", [], "higher"),
        (sqi_rank_power_variability, "sqi_rank_power_variability", [50], "higher"),
        (sqi_rank_periodicity, "sqi_rank_periodicity", [peaks], "higher"),
        (sqi_rank_pseudo_periodicity, "sqi_rank_pseudo_periodicity", [peaks], "lower"),
        (sqi_rank_rpeak_amplitude, "sqi_rank_rpeak_amplitude", [peaks], "lower"),
    ]
    for fn, name, args, better in voters:
        values, standalone = fn(x, *args)
        for voter in (name, fn):  # by name and as the function itself
            ranking, _, details = sqi_rank_channels(x, [{"name": voter, "args": args, "weight": 1, "better": better}])
            np.testing.assert_array_equal(ranking, standalone, err_msg=name)
            np.testing.assert_allclose(details["index"][standalone, 0], values, err_msg=name)


def test_rank_channels_sorted_output_voter_of_the_audit():
    t = np.arange(5000) / 500
    x = np.vstack([np.sin(2 * np.pi * 120 * t), np.sin(2 * np.pi * 10 * t)])
    ranking = sqi_rank_channels(x, [{"name": "sqi_rank_spectral_energy", "args": [500], "weight": 1,
                                     "better": "higher"}])[0]
    np.testing.assert_array_equal(ranking, [1, 0])  # the 10 Hz channel (it was [0, 1])


# Undefined indexes (NaN sample, dead channel) are NaN and ranked last

def test_rank_functions_put_a_nan_channel_last():
    x = np.random.default_rng(0).standard_normal((3, 2000))
    x[1, 10] = np.nan
    for values, ranking in (sqi_rank_non_gaussianity(x), sqi_rank_power_variability(x, 50)):
        assert ranking[-1] == 1 and np.isnan(values[-1]) and not np.isnan(values[:2]).any()


def test_rank_functions_put_a_dead_channel_last():
    x, pk = _ecg_dead_noise()
    peaks = [pk] * 3
    for values, ranking in (sqi_rank_non_gaussianity(x), sqi_rank_non_gaussianity(x, False),
                            sqi_rank_power_variability(x, 50), sqi_rank_pseudo_periodicity(x, peaks),
                            sqi_rank_rpeak_amplitude(x, peaks), sqi_rank_periodicity(x, peaks),
                            sqi_rank_spectral_energy(x, 250.0)):
        assert ranking[-1] == 1 and np.isnan(values[-1]) and not np.isnan(values[:2]).any()


def test_beat_based_indexes_with_a_dead_channel():
    fs = 250.0
    x, _ = _ecg_dead_noise(fs)
    calls = [
        lambda mode: sqi_pseudo_periodicity(x, 1.2, fs, None, None, mode),  # STACKED_BEATS (it raised)
        lambda mode: sqi_pseudo_periodicity(x, 1.2, fs, "AUTOCORR", None, mode),
        lambda mode: sqi_beat_shape_variability(x, 1.2, fs, None, None, None, mode),  # (it raised)
        lambda mode: sqi_beat_shape_variability(x, 1.2, fs, "AVG_BEAT_MAX", None, None, mode),
        lambda mode: sqi_negentropy(x, mode),
    ]
    for call in calls:
        for mode in ("ascend", "descend"):
            index, rank = call(mode)
            assert np.isnan(index[1]) and not np.isnan(index[[0, 2]]).any()
            assert rank[-1] == 1  # the dead channel is last in either order
        assert call("descend")[1][0] == 0  # the clean ECG wins
    with pytest.raises(ValueError):
        sqi_pseudo_periodicity(x, 1.2, fs, "NO_SUCH_METHOD")
    with pytest.raises(ValueError):
        sqi_beat_shape_variability(x, 1.2, fs, "NO_SUCH_METHOD")


def test_multi_matched_filter_with_a_dead_channel():
    fs = 250.0
    x, _ = _ecg_dead_noise(fs)
    score1, score2, peaks1, _, rank1, rank2 = sqi_multi_matched_filter(x, 1.2, fs)
    assert np.isnan(score1[1]) and np.isnan(score2[1])
    assert rank1[0] == 0 and rank1[-1] == 1 and rank2[-1] == 1
    assert 20 <= np.count_nonzero(peaks1) <= 26  # the peaks of the ECG channel (24 beats), not of the dead one
    # no channel with a score: empty peaks
    out = sqi_multi_matched_filter(np.zeros((2, 2000)), 1.2, fs)
    assert np.isnan(out[0]).all() and out[2].size == 0 and out[3].size == 0
    np.testing.assert_array_equal(out[4], [0, 1])


# sqi_baseline_slope: a column vector is one channel

def test_baseline_slope_vector_orientations():
    ramp = 500.0 * np.arange(2000) / 250.0  # 500 units/s
    ref = sqi_baseline_slope(ramp[None, :], 250.0)[0]
    assert ref.shape == (1, 8)
    # the edge-padded medians flatten the ramp over their half-length at the two record ends
    np.testing.assert_allclose(ref[0, 1:-1], 500.0, atol=1e-6)
    for other in (ramp, ramp[:, None]):
        np.testing.assert_array_equal(sqi_baseline_slope(other, 250.0)[0], ref)


# easi: the initial matrix follows the OSET generator

def test_easi_is_reproducible_with_the_oset_generator():
    x = np.random.default_rng(0).standard_normal((2, 500))
    rng(1)
    B1 = easi(x, 2, 0.005, 1)[1]
    rng(1)
    B2 = easi(x, 2, 0.005, 1)[1]
    np.testing.assert_array_equal(B1, B2)
