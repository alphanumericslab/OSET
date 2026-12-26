"""Regression tests of the trivial fixes of the review round in oset.generic, oset.bss and oset.eeg (2026): the
first a priori covariance of the Kalman notch filters with a scalar P0, the NaN handling and the parameter size
check of saturation_tanh, the NaN-free default variances of arma_filter_kalman, the output size of bp_filter_dft and
bp_filter_dft_varlen for an empty band, one-sample records in outlier_filter, vectors of any orientation in
spatio_temp_innovs_flt_designer, fusion_blue_fit and masked_lag_correlation, one-element Q and P0 in
tvar_identify_kalman_adaptive, the single-channel check of plv_raw_sig, the plots of more than 9 steps in pw_coherence
and pw_plv, the NaN angles of column_subspace_angle, the toolbox named by sca_bp and the aliased cut-off
warning of lp_filter_zero_phase. Mirrored by
matlab/tests/unit/test_review_fixes_generic.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import json
import warnings

import matplotlib
import numpy as np
import pytest

from oset.bss.spectral.sca_bp import sca_bp
from oset.eeg.connectivity.plv_raw_sig import plv_raw_sig
from oset.eeg.connectivity.pw_coherence import pw_coherence
from oset.eeg.connectivity.pw_plv import pw_plv
from oset.generic.events.event_stacker import event_stacker
from oset.generic.filters.arma_filter_kalman import arma_filter_kalman
from oset.generic.filters.bp_filter_dft import bp_filter_dft
from oset.generic.filters.bp_filter_dft_varlen import bp_filter_dft_varlen
from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase
from oset.generic.filters.notch_filter_kalman import notch_filter_kalman
from oset.generic.filters.notch_filter_kalman_adaptive import notch_filter_kalman_adaptive
from oset.generic.filters.notch_filter_kalman_ar import notch_filter_kalman_ar
from oset.generic.filters.outlier_filter import outlier_filter
from oset.generic.filters.saturation_tanh import saturation_tanh
from oset.generic.linear_algebra.column_subspace_angle import column_subspace_angle
from oset.generic.modeling.spatio_temp_innovs_flt_designer import spatio_temp_innovs_flt_designer
from oset.generic.modeling.tvar_identify_kalman_adaptive import tvar_identify_kalman_adaptive
from oset.generic.statistics.fusion_blue_fit import fusion_blue_fit
from oset.generic.statistics.masked_lag_correlation import masked_lag_correlation

pytestmark = pytest.mark.unit


def _notch_signal():
    fs = 500.0
    t = np.arange(400) / fs
    return np.sin(2 * np.pi * 1.3 * t) + 0.5 * np.sin(2 * np.pi * 50 * t), fs


@pytest.mark.parametrize("which", ["kalman", "ar", "adaptive"])
def test_notch_scalar_p0_first_pbar_is_identity(which):
    # a scalar P0 means P0 * eye(2): the first a priori covariance was P0 in every entry (singular)
    x, fs = _notch_signal()
    if which == "kalman":
        run = lambda P0: notch_filter_kalman(x, 50, fs, 0.1, 1e-3, 1.0, 1.0, None, P0)
    elif which == "ar":
        run = lambda P0: notch_filter_kalman_ar(x, 50, fs, 0.1, 1e-3, 1.0, 1.0, None, P0)
    else:
        run = lambda P0: notch_filter_kalman_adaptive(x, 50, fs, 0.1, 1e-3, None, P0)
    out_s = run(5.0)
    out_m = run(5.0 * np.eye(2))
    np.testing.assert_array_equal(out_s[2][:, :, 0], 5.0 * np.eye(2))
    for a, b in zip(out_s, out_m):
        np.testing.assert_allclose(a, b, rtol=1e-12, atol=1e-12)


def test_saturation_tanh_nan_stays_in_its_sample():
    rng = np.random.default_rng(0)
    x = rng.standard_normal((3, 6))
    x[0, 1] = np.nan
    expected = np.zeros((3, 6), dtype=bool)
    expected[0, 1] = True
    np.testing.assert_array_equal(np.isnan(saturation_tanh(x, 2.0, "absolute")), expected)
    expected = np.zeros((3, 6), dtype=bool)
    expected[0, :] = True  # the NaN channel has a NaN standard deviation
    np.testing.assert_array_equal(np.isnan(saturation_tanh(x, 2.0)), expected)
    # finite channels are unchanged by the NaN of another channel
    np.testing.assert_allclose(saturation_tanh(x, 2.0)[1:], saturation_tanh(x[1:], 2.0), rtol=0, atol=1e-15)


def test_saturation_tanh_absolute_param_size_error():
    x = np.random.default_rng(1).standard_normal((2, 10))
    with pytest.raises(ValueError, match="same number of elements"):
        saturation_tanh(x, np.ones((3, 3)), "absolute")
    y = saturation_tanh(np.vstack([x, x]), np.ones((2, 2)), "absolute")  # 4 values for 4 channels
    np.testing.assert_allclose(y, np.tanh(np.vstack([x, x])), rtol=0, atol=1e-15)


def test_arma_filter_kalman_default_q_r_omit_nan():
    y = np.sin(2 * np.pi * np.arange(500) / 50) + 0.1 * np.cos(np.arange(500) * 0.37)
    y[100:111] = np.nan
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = arma_filter_kalman(y, 1, [1, -1.5, 0.7], None, None, None, 50)
        v = np.var(y[~np.isnan(y)], ddof=1)
        ref = arma_filter_kalman(y, 1, [1, -1.5, 0.7], v, v, None, 50)
    for k in range(3):
        assert not np.any(np.isnan(out[k]))
        np.testing.assert_allclose(out[k], ref[k], rtol=1e-12, atol=1e-12)


def test_bp_filter_dft_empty_band_keeps_shape():
    x = np.random.default_rng(2).standard_normal((3, 100))
    np.testing.assert_array_equal(bp_filter_dft(x, 0, 0), np.zeros((3, 100)))
    np.testing.assert_array_equal(bp_filter_dft_varlen(x, 0, 0, 128), np.zeros((3, 100)))
    assert bp_filter_dft(x[0], 0, 0).shape == (100,)
    assert bp_filter_dft_varlen(x[0], 0, 0, 128).shape == (100,)


def test_outlier_filter_one_sample_record_unchanged():
    x = np.arange(5.0)[:, None]  # (5, 1): one channel of five samples since v5.1.0
    assert outlier_filter(x, "MEDIAN", 2, 90).shape == (5, 1)
    x = np.array([[3.0]])  # a one-sample record
    np.testing.assert_array_equal(outlier_filter(x, "MEDIAN", 2, 90), x)
    with pytest.raises(ValueError, match="Undefined method"):
        outlier_filter(x, "MODE", 2, 90)


def test_spatio_temp_designer_column_is_one_channel():
    x = np.random.default_rng(3).standard_normal(4000)
    params = {"plot_results": False, "spatial_filter_type": "BY_PASS", "normalize_records": True,
              "keep_mean": True, "spectral_len": 128, "filter_len": 65, "smooth_spectrum": True, "lambda": 100.0,
              "spectral_averaging_method": "MEDIAN", "innovation_filter_type": "LINEAR_PHASE", "fs": 1.0}
    h_row = spatio_temp_innovs_flt_designer(x[None, :], params)[0]
    h_col = spatio_temp_innovs_flt_designer(x[:, None], params)[0]
    np.testing.assert_array_equal(h_col, h_row)


def test_tvar_adaptive_one_element_q_p0_are_scalars():
    y = np.sin(0.3 * np.arange(500)) + 0.1 * np.cos(np.arange(500) * 1.7)
    ref = tvar_identify_kalman_adaptive(y, 2, 1e-4, None, None, 50, P0=10.0)
    out = tvar_identify_kalman_adaptive(y, 2, np.array([1e-4]), None, None, 50, P0=np.array([[10.0]]))
    for a, b in zip(ref, out):
        np.testing.assert_array_equal(a, b)


def test_fusion_blue_fit_vector_one_method():
    e = np.random.default_rng(4).standard_normal(50)
    ref = json.dumps(fusion_blue_fit(e[:, None], ["a"]), sort_keys=True)
    assert json.dumps(fusion_blue_fit(e, ["a"]), sort_keys=True) == ref
    assert json.dumps(fusion_blue_fit(e[None, :], ["a"]), sort_keys=True) == ref


def test_masked_lag_correlation_column_is_one_channel():
    fs = 250.0
    x = np.sin(2 * np.pi * 6.0 * np.arange(2000) / fs) + 0.3 * np.random.default_rng(5).standard_normal(2000)
    c_row, l_row = masked_lag_correlation(x[None, :], fs, [100])
    c_col, l_col = masked_lag_correlation(x[:, None], fs, [100])
    np.testing.assert_array_equal(c_col, c_row)
    np.testing.assert_array_equal(l_col, l_row)
    assert np.all(np.isfinite(c_col))


def test_plv_raw_sig_single_channel_error():
    x = np.random.default_rng(6).standard_normal(1000)
    for args in [(), (None, None, None)]:
        with pytest.raises(ValueError, match="at Least TWO Channels"):
            plv_raw_sig("Trad", x, 250.0, 10, *args)


@pytest.mark.parametrize("which", ["coherence", "plv"])
def test_pw_maps_plot_more_than_nine_steps(which):
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rng = np.random.default_rng(7)
    fs = 100.0
    eeg = [rng.standard_normal((3, 3000)), rng.standard_normal((3, 3000))]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if which == "coherence":
            maps = pw_coherence(eeg, fs, 15.0, [12, 32], [-5, 5], "plot")
        else:
            maps = pw_plv(eeg, fs, 15.0, [12, 32], [-5, 5], 2, "plot")
    assert len(maps) == 10
    assert len(plt.gcf().axes) >= 10  # 10 contour maps (plus their colorbars, if any) on a 3 x 4 grid
    plt.close("all")


def test_column_subspace_angle_zero_column_is_nan():
    with np.errstate(invalid="ignore"):  # the 0/0 cosine of the all-zero column
        ang, tmin, tmax, tmean, tmed = column_subspace_angle([[1, 0], [0, 0]], [[1], [1]])
    np.testing.assert_allclose(ang[0, 0], 45.0, rtol=1e-12)
    assert np.isnan(ang[1, 0])
    assert all(np.isnan(v) for v in (tmin, tmax, tmean, tmed))
    # (anti)parallel columns stay real 0 / 180 degrees
    a = np.random.default_rng(8).standard_normal((5, 1))
    np.testing.assert_allclose(column_subspace_angle(a, np.hstack([3 * a, -2 * a]))[0], [[0.0, 180.0]], atol=1e-6)


def test_sca_bp_design_filter_names_signal_processing_toolbox():
    x = np.random.default_rng(9).standard_normal((2, 200))
    with pytest.raises(NotImplementedError, match="Signal Processing Toolbox"):
        sca_bp(x, 0.1, 0.2, "DESIGN_FILTER")


def test_lp_filter_zero_phase_alias_warning():
    # fc > 0.5 aliases to 1 - fc; warned unless free_alias is True
    x = np.random.default_rng(3).standard_normal((2, 300))
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        y_ok = lp_filter_zero_phase(x, 0.4)
        y_free = lp_filter_zero_phase(x, 0.6, free_alias=True)
        lp_filter_zero_phase(x, 0.5)
    with pytest.warns(UserWarning, match="Nyquist"):
        y_alias = lp_filter_zero_phase(x, 0.6)
    np.testing.assert_allclose(y_alias, y_ok, atol=1e-12)
    np.testing.assert_allclose(y_free, y_ok, atol=1e-12)


def test_event_stacker_event_outside_signal():
    # an event whose window lies outside the signal: zero row, num_non_zeros 0 (it raised; MATLAB gave a negative count)
    s, nz = event_stacker(np.arange(1, 11.0), np.array([2, 29]), np.array([2, 2]))
    np.testing.assert_array_equal(s, [[1, 2, 3, 4, 5], [0, 0, 0, 0, 0]])
    np.testing.assert_array_equal(nz, [5, 0])
    s, nz = event_stacker(np.arange(1, 11.0), np.array([2, 29]), 5)
    np.testing.assert_array_equal(s[1], np.zeros(5))
    assert nz[1] == 0
