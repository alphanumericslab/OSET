"""Unit tests of similarity_autocorr_spectral: permuted, inverted and scaled components are matched in both modes;
invariance to sign, scale, offset and delay; a known autocorrelation; sinusoids of equal and different frequencies;
signals of different lengths; constant channels; and input validation. Mirrored by
matlab/tests/unit/test_similarity_autocorr_spectral.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest
from _similarity_inputs import ORDER, components

from oset.bss.similarity import similarity_autocorr_spectral

pytestmark = pytest.mark.unit


@pytest.mark.parametrize("mode", ["xcorr", "spectral", "SPECTRAL"])
def test_matches_permuted_components(mode):
    a, b, _peaks = components()
    sim = similarity_autocorr_spectral(a, b, mode)
    assert sim.shape == (3, 3) and sim.max() <= 1 + 1e-12
    assert sim.argmax(axis=0).tolist() == ORDER


@pytest.mark.parametrize("mode", ["xcorr", "spectral"])
def test_invariances(mode):
    a, _b, _peaks = components()
    a = a[:, :4000]
    sim = similarity_autocorr_spectral(a, a, mode, 0.1)
    assert np.allclose(np.diag(sim), 1) and np.allclose(sim, sim.T)
    # sign, scale and offset of each channel
    moved = np.diag([-2.0, 5.0, 0.1]) @ a + np.array([[3.0], [0.0], [-1.0]])
    assert np.allclose(similarity_autocorr_spectral(a, moved, mode, 0.1), sim, atol=1e-9)
    # a delay changes the autocorrelation of a periodic signal only through the ends of the record
    t = np.arange(1000)
    s = np.sin(2 * np.pi * t / 50) + 0.5 * np.sin(2 * np.pi * t / 20)
    assert similarity_autocorr_spectral(s, np.roll(s, 13), mode, 0.2)[0, 0] > 0.999


def test_known_autocorrelation():
    # x = [1, 2, 3]: lagged sums 14, 8, 3; mean removed: [-1, 0, 1], lagged sums 2, 0, -1
    r = np.array([-1, 0, 2, 0, -1]) / 2.0
    r = r - r.mean()
    y = np.array([1.0, -1.0, 1.0])  # mean removed: [1/3, -4/3, 1/3] * ... computed below
    yc = y - y.mean()
    ry = np.array([yc[0] * yc[2], yc[0] * yc[1] + yc[1] * yc[2], yc @ yc, yc[0] * yc[1] + yc[1] * yc[2],
                   yc[0] * yc[2]]) / (yc @ yc)
    ry = ry - ry.mean()
    expected = r @ ry / np.linalg.norm(r) / np.linalg.norm(ry)
    assert similarity_autocorr_spectral([1, 2, 3], y, "xcorr", 0.7)[0, 0] == pytest.approx(expected, abs=1e-12)


def test_sinusoids_and_lengths():
    t = np.arange(2000)
    x1 = np.vstack([np.sin(2 * np.pi * 0.05 * t), np.sin(2 * np.pi * 0.2 * t)])
    x2 = np.cos(2 * np.pi * 0.05 * t[:1500] + 1.0)
    for mode in ("xcorr", "spectral"):
        sim = similarity_autocorr_spectral(x1, x2, mode, 0.2)
        assert sim.shape == (2, 1) and sim[0, 0] > 0.99 and sim[1, 0] < 0.2
    # spectral mode: the autocorrelation is cut to the nfft central lags
    assert similarity_autocorr_spectral(x1, x2, "spectral", 0.5, 64)[0, 0] > 0.99


def test_constant_channel_is_nan():
    a, b, _peaks = components()
    sim = similarity_autocorr_spectral(np.vstack([a[0, :500], np.ones(500)]), b[:, :500])
    assert np.all(np.isfinite(sim[0])) and np.all(np.isnan(sim[1]))


def test_bad_input():
    x = np.random.default_rng(0).standard_normal((2, 100))
    for args in ((x, x, "psd"), (x, x, "xcorr", 0), (x, x, "xcorr", 1), (x, x, "spectral", 0.5, 0),
                 (x, x, "spectral", 0.5, 12.5), ([[1.0]], x)):
        with pytest.raises(ValueError):
            similarity_autocorr_spectral(*args)
