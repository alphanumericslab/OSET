"""sqi_rank_*: NaN channels ranked last; fewer than two R peaks give NaN (tracker items 203, 204)."""

import warnings

import numpy as np
import pytest

from oset.sqi import sqi_rank_periodicity, sqi_rank_rpeak_amplitude, sqi_rank_spectral_energy

pytestmark = pytest.mark.unit


def _channels():
    """Three channels (randn, fixed); channel 0 is dead (all zeros), giving a 0/0 index."""
    x = np.random.default_rng(0).standard_normal((3, 4000))
    x[0] = 0.0
    pk = np.zeros(4000)
    pk[200::400] = 1  # R peaks every 400 samples
    return x, [pk, pk, pk]


def test_periodicity_ranks_a_dead_channel_last():
    x, pk = _channels()
    values, ranking = sqi_rank_periodicity(x, pk)
    assert ranking[-1] == 0 and np.isnan(values[-1]) and not np.isnan(values[:2]).any()


def test_spectral_energy_ranks_a_dead_channel_last():
    x, _ = _channels()
    values, ranking = sqi_rank_spectral_energy(x, 500.0)
    assert ranking[-1] == 0 and np.isnan(values[-1]) and not np.isnan(values[:2]).any()


def test_rpeak_amplitude_fewer_than_two_peaks_is_nan():
    x = np.array([[1.0, 0.0, 2.0, 0.0, 1.5, 0.0], [3.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                  [0.5, 0.0, 0.0, 0.0, 0.0, 0.0]])
    pk = [np.array([1, 0, 1, 0, 1, 0]), np.array([1, 0, 0, 0, 0, 0]), np.zeros(6)]
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # no degrees-of-freedom warning for 0 or 1 peak
        values, ranking = sqi_rank_rpeak_amplitude(x, pk)
    np.testing.assert_array_equal(ranking, [0, 1, 2])
    assert values[0] == pytest.approx(np.var([1.0, 2.0, 1.5], ddof=1))
    assert np.isnan(values[1:]).all()
