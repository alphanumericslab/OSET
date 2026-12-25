"""Sum-of-Gaussians QT estimator on a synthetic ECG with a known QT interval."""

import numpy as np
import pytest

from oset.ecg.delineation import qt_estimator_sum_of_gaussians

pytestmark = pytest.mark.unit


def test_qt_matches_the_synthesis():
    fs, nb, rr = 500, 25, 0.8
    R = (0.5 + rr * np.arange(nb)) * fs
    t = np.arange(int(R[-1] + fs))
    rng = np.random.default_rng(2)
    x = 0.005 * rng.standard_normal(len(t))
    for k in R:
        tau = (t - k) / fs
        x += (1.2 * np.exp(-tau ** 2 / (2 * 0.01 ** 2)) - 0.25 * np.exp(-(tau + 0.03) ** 2 / (2 * 0.008 ** 2))
              + 0.3 * np.exp(-(tau - 0.25) ** 2 / (2 * 0.04 ** 2)))
    f = qt_estimator_sum_of_gaussians(x[None], fs, {"BayesianEstimation": False})
    assert len(f["R_peaks"][0]) == nb and "QT_BYS" not in f
    # Q onset = -0.03 - 3 * 0.008 and T offset = 0.25 + 3 * 0.04 (beta = 3)
    assert np.nanmedian(f["QT_ML"][0]) == pytest.approx(0.37 + 0.054, abs=0.005)
    assert np.nanmedian(f["T_offsets_ML"][0]) == pytest.approx(0.37, abs=0.005)


def _synthetic(nb=12, fs=500, rr=0.8):
    R = (0.5 + rr * np.arange(nb)) * fs
    t = np.arange(int(R[-1] + fs))
    x = 0.005 * np.random.default_rng(2).standard_normal(len(t))
    for k in R:
        tau = (t - k) / fs
        x += (1.2 * np.exp(-tau ** 2 / (2 * 0.01 ** 2)) - 0.25 * np.exp(-(tau + 0.03) ** 2 / (2 * 0.008 ** 2))
              + 0.3 * np.exp(-(tau - 0.25) ** 2 / (2 * 0.04 ** 2)))
    return x, fs


def test_widest_qt_cleans_both_estimates_and_plot():
    # widest_qt applies to QT_ML and QT_BYS (as MATLAB now does); the plot option runs
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x, fs = _synthetic()
    f0 = qt_estimator_sum_of_gaussians(x[None], fs)
    assert np.sum(f0["QT_BYS"][0] > 0.2) > 0  # QT is about 0.42 s
    f = qt_estimator_sum_of_gaussians(x[None], fs, {"widest_qt": 0.2})
    assert not np.any(f["QT_ML"][0] > 0.2) and not np.any(f["QT_BYS"][0] > 0.2)
    np.testing.assert_array_equal(np.isnan(f["QT_BYS"][0]), np.isnan(f0["QT_BYS"][0]) | (f0["QT_BYS"][0] > 0.2))
    fp = qt_estimator_sum_of_gaussians(x[None], fs, {"plot_results": True})
    plt.close("all")
    np.testing.assert_array_equal(fp["QT_ML"][0], f0["QT_ML"][0])


def test_qt_params_scalar_heart_rate_and_row_parameters():
    # As MATLAB (isscalar, isrow): a one-element rpeaks is the heart rate (Hz), and a 1 x 3 row of
    # kernel parameters is one column (a single parameter set)
    from oset.ecg.delineation import qt_params_gaus_fit_cl
    from oset.ecg.delineation._qt_params import _columns
    x, fs = _synthetic()
    a = qt_params_gaus_fit_cl(x, fs, 1.25)
    b = qt_params_gaus_fit_cl(x, fs, np.array([1.25]))
    np.testing.assert_array_equal(a[4], b[4])
    assert _columns(np.array([[0.3, 0.04, 0.25]])).shape == (3, 1)
    assert _columns(np.array([0.3, 0.04, 0.25])).shape == (3, 1)
    assert _columns(np.zeros((3, 2))).shape == (3, 2)


def test_shortest_qt_and_legacy():
    # Item 81: QT estimates below shortest_qt (default 0.2 s), including negative ones, are NaN in
    # both estimates; legacy=True has no lower limit
    x, fs = _synthetic()
    f0 = qt_estimator_sum_of_gaussians(x[None], fs)
    f = qt_estimator_sum_of_gaussians(x[None], fs, {"shortest_qt": 0.5})
    for k in ("QT_ML", "QT_BYS"):
        assert not np.any(f[k][0] < 0.5)
        np.testing.assert_array_equal(np.isnan(f[k][0]), np.isnan(f0[k][0]) | (f0[k][0] < 0.5))
    fl = qt_estimator_sum_of_gaussians(x[None], fs, {"shortest_qt": 0.5, "legacy": True})
    assert np.sum(fl["QT_ML"][0] < 0.5) > 0  # QT is about 0.42 s
    f_inf = qt_estimator_sum_of_gaussians(x[None], fs, {"shortest_qt": -np.inf})
    np.testing.assert_array_equal(fl["QT_BYS"][0], f_inf["QT_BYS"][0])
