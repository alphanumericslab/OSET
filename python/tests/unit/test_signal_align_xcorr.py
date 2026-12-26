"""Unit tests of signal_align_xcorr: known delays of both signs between signals of different lengths, gains and
offsets, the aligned outputs, the minimum overlap, the fill value, equal correlations, orientation and input
validation. Mirrored by matlab/tests/unit/test_signal_align_xcorr.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest

from oset.generic.resampling import signal_align_xcorr

pytestmark = pytest.mark.unit


def _chirp(n):
    """Aperiodic test signal: a sinusoid of increasing frequency on a slow trend."""
    k = np.arange(n)
    return np.sin(k ** 1.5 / 300) + 0.3 * np.sin(k / 170)


@pytest.mark.parametrize("delay", [-25, 0, 1, 40])
def test_known_delay(delay):
    z = _chirp(3000)
    x = z[500:2500]
    y = 5 + 2 * z[500 - delay:2300 - delay]  # another gain, offset and length
    xa, ya, lag, corr = signal_align_xcorr(x, y, 60)
    assert lag == delay and isinstance(lag, int) and corr == pytest.approx(1, abs=1e-12)
    assert xa.shape == ya.shape and xa.ndim == 1
    both = np.isfinite(xa) & np.isfinite(ya)
    assert np.allclose(ya[both], 5 + 2 * xa[both], rtol=1e-12)
    # the padding: at the beginning of the signal that starts later, at the end of the shorter one
    assert np.count_nonzero(np.isnan(xa[:max(delay, 0)])) == max(delay, 0)
    assert np.count_nonzero(np.isnan(ya[:max(-delay, 0)])) == max(-delay, 0)
    assert np.array_equal(xa[~np.isnan(xa)], x) and np.array_equal(ya[~np.isnan(ya)], y)
    assert xa.size == max(x.size + max(delay, 0), y.size + max(-delay, 0))


def test_noise_and_polarity():
    g = np.random.default_rng(8)
    z = _chirp(4000)
    x = z[100:3900] + 0.3 * g.standard_normal(3800)
    y = z[130:3930] + 0.3 * g.standard_normal(3800)
    _, _, lag, corr = signal_align_xcorr(x, y, 100)
    assert lag == -30 and 0.7 < corr < 0.95
    # the correlation is signed: an inverted copy is aligned after a sign change
    _, _, lag_inv, corr_inv = signal_align_xcorr(x, -y, 100)
    assert corr_inv < corr
    _, _, lag_both, corr_both = signal_align_xcorr(-x, -y, 100)
    assert lag_both == -30 and corr_both == pytest.approx(corr)


def test_min_overlap_and_fill_value():
    z = _chirp(400)
    x, y = z[:200], z[150:350]  # 50 common samples: x[n + 150] = y[n]
    xa, ya, lag, corr = signal_align_xcorr(x, y, 180, 20, 0.0)
    assert lag == -150 and corr == pytest.approx(1)
    assert xa.size == 350 and np.all(xa[200:] == 0.0) and np.all(ya[:150] == 0.0)
    # by default half of the shorter signal must overlap: the lag -150 is not searched
    assert abs(signal_align_xcorr(x, y, 180)[2]) <= 100
    # max_lag = 0: no shift, the shorter signal is padded at its end
    xa, ya, lag, _ = signal_align_xcorr(z[:100], z[:60], 0)
    assert lag == 0 and xa.size == 100 and np.isnan(ya[60:]).all() and np.array_equal(ya[:60], z[:60])


def test_equal_correlations_and_orientation():
    x = np.sin(2 * np.pi * np.arange(200) / 20)  # periodic: the lags -20, 0 and 20 fit equally
    lag = signal_align_xcorr(x, x, 25, 150)[2]
    assert lag in (-20, 0, 20)
    z = _chirp(500)
    a = signal_align_xcorr(z[:400], z[30:480], 50)
    b = signal_align_xcorr(z[:400].reshape(-1, 1), z[30:480].reshape(1, -1), 50)
    assert a[2] == b[2] == -30 and np.array_equal(a[0], b[0], equal_nan=True)
    assert np.array_equal(a[1], b[1], equal_nan=True)


def test_bad_input():
    z = _chirp(100)
    bad = [(z, [], 5), ([], z, 5), (np.r_[z, np.nan], z, 5), (z, z, -1), (z, z, 2.5), (z, z, 5, 1), (z, z, 5, 3.5),
           (z, z, 5, 200),  # no lag has 200 overlapping samples
           (z, np.ones(100), 5)]  # a constant signal has no correlation
    for args in bad:
        with pytest.raises(ValueError):
            signal_align_xcorr(*args)
