"""Sum-of-Gaussians (GMM) delineation: segments of interest, Gaussian Q/T fits and QT intervals
on a synthetic ECG with known waves (Q: -0.03 s, width 8 ms; T: 0.25 s, width 40 ms)."""

import numpy as np
import pytest

from oset.ecg.delineation import (
    ecg_waves_soi_crr,
    ecg_waves_soi_k,
    ecg_waves_soi_rr,
    ecg_waves_soi_rrt,
    qt_analysis_gaussian_fit,
    qt_int_gaus_fit,
    qt_params_gaus_fit,
    qt_params_gaus_fit_cl,
)

pytestmark = pytest.mark.unit

FS, NB = 500, 25
QT = 0.37 - (-0.03 - 3 * 0.008)  # T offset - Q onset (beta = 3)


@pytest.fixture(scope="module")
def ecg():
    R = np.round((0.5 + 0.8 * np.arange(NB)) * FS).astype(int)
    t = np.arange(int(R[-1] + FS))
    x = 0.005 * np.random.default_rng(2).standard_normal(len(t))
    for k in R:
        tau = (t - k) / FS
        x += (1.2 * np.exp(-tau ** 2 / (2 * 0.01 ** 2)) - 0.25 * np.exp(-(tau + 0.03) ** 2 / (2 * 0.008 ** 2))
              + 0.3 * np.exp(-(tau - 0.25) ** 2 / (2 * 0.04 ** 2)))
    return x, R


@pytest.mark.parametrize("func", [ecg_waves_soi_rr, ecg_waves_soi_crr, ecg_waves_soi_k,
                                  lambda x, r, ref: ecg_waves_soi_rrt(x, r, FS, ref)])
def test_waves_soi_find_the_q_and_t_peaks(ecg, func):
    x, R = ecg
    P, Q, Rw, S, T = func(x, R, True)
    assert Q.shape == T.shape == (NB, 3)
    assert np.all(Rw[:, 1] == 0)
    assert np.nanmedian(Q[:, 1]) / FS == pytest.approx(-0.03, abs=0.004)  # 2 samples
    assert np.nanmedian(T[:, 1]) / FS == pytest.approx(0.25, abs=0.004)
    # segments contain their peaks
    assert np.all(Q[:, 0] <= Q[:, 1]) and np.all(Q[:, 1] <= Q[:, 2])
    # 0-based sample indexes = R-peak offsets + R-peaks; a binary R-peak vector is the same input
    absolute = func(x, R, False)
    binary = np.zeros(len(x))
    binary[R] = 1
    for a, b, c in zip(absolute, (P, Q, Rw, S, T), func(x, binary, False)):
        np.testing.assert_array_equal(a, b + R[:, None])
        np.testing.assert_array_equal(a, c)


def test_waves_soi_beyond_the_record_are_nan(ecg):
    x, R = ecg
    _, Q, _, _, T = ecg_waves_soi_rr(x[: R[-1] + 100], R, False)  # last T wave cut
    assert np.isnan(T[-1]).all() == False and np.isnan(T[-1, 2])
    assert not np.isnan(Q).any()


def test_qt_params_gaus_fit_cl_recovers_the_waves(ecg):
    x, R = ecg
    soi = {"q": [-0.08, -0.02], "t": [0.1, 0.5]}
    g, rp, s, wave, qt = qt_params_gaus_fit_cl(x, FS, R, None, soi)
    np.testing.assert_array_equal(rp, R)
    assert g["t"].shape == (3, NB) and qt.shape == (NB,) and s["q"].shape == (NB, 2)
    assert np.median(g["t"], axis=1) == pytest.approx([0.3, 0.04, 0.25], abs=0.002)
    assert np.median(qt) == pytest.approx(QT, abs=0.005)
    np.testing.assert_allclose(qt, wave["t"][1] - wave["q"][0], atol=1e-12)


def test_qt_params_multichannel_and_polarity(ecg):
    x, R = ecg
    soi = {"q": [-0.08, -0.02], "t": [0.1, 0.5]}
    g, *_ = qt_params_gaus_fit_cl(np.vstack([x, -x]), FS, R, None, soi)
    assert g["t"].shape == (3, NB, 2)
    np.testing.assert_allclose(g["t"][0, :, 1], -g["t"][0, :, 0], atol=1e-6)  # inverted T wave
    np.testing.assert_allclose(g["t"][1:, :, 1], g["t"][1:, :, 0], atol=1e-6)


def test_qt_params_gaus_fit_without_level_correction(ecg):
    x, R = ecg
    g, *_, qt = qt_params_gaus_fit(x, FS, R, None, {"q": [-0.08, -0.02], "t": [0.1, 0.5]})
    assert np.median(g["t"], axis=1) == pytest.approx([0.3, 0.04, 0.25], abs=0.002)
    assert np.median(qt) == pytest.approx(QT, abs=0.005)


def test_qt_params_bounds_and_initial_values(ecg):
    x, R = ecg
    p0 = {"q": [-0.2, 0.01, -0.03], "t": [0.2, 0.05, 0.27]}
    lb = {"q": [-1, 0.001, -0.08], "t": [-1, 0.01, 0.1]}
    ub = {"q": [0, 0.02, -0.02], "t": [1, 0.035, 0.5]}  # T width bounded below its true 40 ms
    g, *_ = qt_params_gaus_fit_cl(x, FS, R, p0, {"q": [-0.08, -0.02], "t": [0.1, 0.5]}, lb, ub)
    assert np.all(g["t"][1] <= 0.035 + 1e-12)
    assert np.all(g["q"][0] <= 0)


def test_bayesian_fit_with_a_tight_prior_stays_at_the_prior(ecg):
    x, R = ecg
    mu = {"q": [-0.25, 0.008, -0.03], "t": [0.3, 0.04, 0.26]}
    cov = {"q": np.diag([1e-12] * 3), "t": np.diag([1e-12] * 3)}
    g, *_ = qt_params_gaus_fit_cl(x, FS, R, None, {"q": [-0.08, -0.02], "t": [0.1, 0.5]}, None, None, 3,
                                  mu, cov, 1.0)
    np.testing.assert_allclose(np.median(g["t"], axis=1), mu["t"], atol=1e-4)


@pytest.mark.parametrize("soi_method", ["fixed", "rr", "knots"])
def test_qt_int_gaus_fit(ecg, soi_method):
    x, R = ecg
    qt = qt_int_gaus_fit(x, FS, soi_method, R)
    assert qt.shape == (NB,)
    assert np.nanmedian(qt) == pytest.approx(QT, abs=0.005)
    # internal R-peak detection gives the same beats; beta scales the boundaries
    np.testing.assert_allclose(qt_int_gaus_fit(x, FS, soi_method), qt, atol=1e-9)
    assert np.nanmedian(qt_int_gaus_fit(x, FS, soi_method, R, 2, 2)) < np.nanmedian(qt)


@pytest.mark.parametrize("soi_method", ["Fixed", "v1", "", None, 1])
def test_qt_int_gaus_fit_rejects_an_unknown_soi_method(ecg, soi_method):
    x, R = ecg
    with pytest.raises(ValueError, match="soi_method must be 'fixed', 'rr' or 'knots'"):
        qt_int_gaus_fit(x, FS, soi_method, R)


def test_qt_analysis_gaussian_fit(ecg):
    x, _ = ecg
    qt_ml, qt_bys = qt_analysis_gaussian_fit(np.vstack([x, x]), FS)
    assert len(qt_ml) == len(qt_bys) == 2
    assert np.nanmedian(qt_ml[0]) == pytest.approx(QT, abs=0.005)
    np.testing.assert_allclose(qt_bys[0], qt_ml[0], atol=1e-3)  # the prior is the ML estimate
    np.testing.assert_array_equal(qt_ml[0], qt_ml[1])


def test_ecg_waves_soi_k_uses_the_next_rr_for_s_and_t():
    # matlab_issues item 80: S offset and T onset/offset scale with the RR interval after the beat
    rp = np.array([200, 600, 1100, 1450, 1950, 2300])
    t = np.arange(1, 2601)
    ecg = np.zeros(2600)
    for r in rp:
        ecg += (np.exp(-(t - r) ** 2 / 32) - 0.2 * np.exp(-(t - r - 12) ** 2 / 32)
                + 0.3 * np.exp(-(t - r - 120) ** 2 / 1250) + 0.1 * np.exp(-(t - r + 80) ** 2 / 288))
    _P, _Q, _R, S, T = ecg_waves_soi_k(ecg, rp, False)
    rr_next = np.r_[np.diff(rp), np.median(np.diff(rp))]
    np.testing.assert_array_equal(S[:, 2] - S[:, 1], np.ceil(0.05 * rr_next))
    np.testing.assert_array_equal(T[:, 2] - T[:, 1], np.floor(0.25 * rr_next))
    np.testing.assert_array_equal(T[:, 1] - T[:, 0], np.floor(0.20 * rr_next))
