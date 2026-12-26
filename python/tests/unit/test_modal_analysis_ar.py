"""Unit tests of modal_analysis_ar: the frequency, decay time, damping and dominance of a noise-driven resonance
(both estimators), the modes of a known impulse response, two modes, the surrogate threshold and its
reproducibility, constant windows, and input validation. Mirrored by matlab/tests/unit/test_modal_analysis_ar.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
import pytest
from scipy.signal import lfilter

from oset.generic.modeling import modal_analysis_ar
from oset.generic.random import rng

pytestmark = pytest.mark.unit

FS, F0, R0 = 4.0, 0.25, 0.97


def _resonance(n=3000, seed=5):
    e = np.random.default_rng(seed).standard_normal(n)
    return lfilter([1], [1, -2 * R0 * np.cos(2 * np.pi * F0 / FS), R0 ** 2], e)


@pytest.mark.parametrize("method", ["burg", "ls"])
def test_resonance(method):
    rng(1)
    m = modal_analysis_ar(_resonance(), FS, 4, 200, 20, method, 2)
    nw = m["last"].size
    assert m["freq"].shape == m["poles"].shape == (4, nw) and m["dominance"].shape == (nw,)
    assert np.array_equal(m["last"], np.arange(203, 3000, 20))
    assert np.nanmedian(m["dominant_freq"]) == pytest.approx(F0, abs=0.02)
    assert np.allclose(np.nansum(m["share"], axis=0), 1)
    assert np.nanmedian(m["dominance"]) > m["dominance_threshold"] > 0.25
    k = np.nanargmax(m["share"], axis=0)
    cols = np.arange(nw)
    assert np.median(m["tau"][k, cols]) == pytest.approx(-1 / (FS * np.log(R0)), rel=0.35)
    # damping ratio of the pole r exp(j a): -log(r) / sqrt(log(r)^2 + a^2)
    zeta = -np.log(R0) / np.hypot(np.log(R0), 2 * np.pi * F0 / FS)
    assert np.median(m["damping"][k, cols]) == pytest.approx(zeta, rel=0.4)
    assert np.all((m["n_effective"] >= 1) & (m["n_effective"] <= 4))


def test_exact_poles_of_a_noiseless_ar2():
    # free response of an AR(2) resonance: the least-squares fit of order 2 recovers its poles exactly
    a = 2 * np.pi * F0 / FS
    x = lfilter([1], [1, -2 * R0 * np.cos(a), R0 ** 2], np.r_[1.0, np.zeros(199)])
    m = modal_analysis_ar(x, FS, 2, 100, 50, "ls")
    assert np.allclose(m["poles"][1], R0 * np.exp(1j * a)) and np.allclose(m["poles"][0], R0 * np.exp(-1j * a))
    assert np.allclose(m["freq"][1], F0) and np.all(np.isnan(m["freq"][0]))  # one row per conjugate pair
    assert np.allclose(m["tau"][1], -1 / (FS * np.log(R0)))
    assert np.allclose(m["share"][1], 1) and np.allclose(m["dominance"], 1) and np.allclose(m["n_effective"], 1)
    assert np.isnan(m["dominance_threshold"])


def test_two_real_modes():
    # x[k] = 0.9^k + (-0.5)^k: real poles 0.9 (0 Hz) and -0.5 (fs/2), sorted by angle
    k = np.arange(120)
    x = 0.9 ** k + (-0.5) ** k
    m = modal_analysis_ar(x, 10.0, 2, 30, 30, "ls")
    assert np.allclose(m["poles"][:, 0], [0.9, -0.5])
    assert np.allclose(m["freq"][:, 0], [0, 5.0]) and np.allclose(m["tau"][:, 0], [-0.1 / np.log(0.9), -0.1 / np.log(0.5)])
    assert np.allclose(m["damping"][:, 0], [1, np.log(2) / np.hypot(np.log(2), np.pi)])
    assert m["dominant_freq"][0] == 0


def test_white_noise_is_below_its_threshold_and_seeded():
    x = np.random.default_rng(11).standard_normal(1500)
    rng(4)
    m1 = modal_analysis_ar(x, 1.0, 6, 100, 25, n_surrogates=5, surrogate_percentile=95)
    rng(4)
    m2 = modal_analysis_ar(x, 1.0, 6, 100, 25, n_surrogates=5, surrogate_percentile=95)
    assert m1["dominance_threshold"] == m2["dominance_threshold"]
    assert np.mean(m1["dominance"] > m1["dominance_threshold"]) < 0.25
    rng(4)
    m3 = modal_analysis_ar(x, 1.0, 6, 100, 25, n_surrogates=5, surrogate_percentile=50)
    assert m3["dominance_threshold"] < m1["dominance_threshold"]


def test_constant_window_and_orientation():
    x = np.r_[np.zeros(100), _resonance(400)]
    m = modal_analysis_ar(x.reshape(-1, 1), FS, 4, 40, 10)
    flat = m["last"] < 100
    assert np.all(np.isnan(m["poles"][:, flat])) and np.all(np.isnan(m["dominance"][flat]))
    assert np.all(np.isnan(m["dominant_freq"][flat])) and np.all(np.isfinite(m["dominance"][m["last"] > 150]))


def test_bad_input():
    x = _resonance(200)
    for kwargs in ({"method": "yule"}, {"order": 0}, {"order": 2.5}, {"wlen": 0}, {"step": 0}, {"n_surrogates": -1},
                   {"wlen": 200}):
        with pytest.raises(ValueError):
            modal_analysis_ar(x, FS, **kwargs)
