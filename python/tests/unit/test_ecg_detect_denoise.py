"""Likelihood-based R-peak detection, Gaussian process denoisers and MODWT."""

import warnings

import numpy as np
import pytest
from _signals import ecg_like

from oset._compat import imodwt, modwt
from oset.ecg.denoising import ecg_den_phase_domain_gp, ecg_den_time_domain_gp
from oset.ecg.peak_detection import peak_det_likelihood, peak_det_likelihood_long_recs

pytestmark = pytest.mark.unit
FS = 250


@pytest.fixture(scope="module")
def ecg():
    x, r = ecg_like(FS, 12, 1.2)
    return x, r


def test_modwt_perfect_reconstruction():
    x = np.random.default_rng(0).standard_normal(256)
    np.testing.assert_allclose(imodwt(modwt(x, 4)), x, atol=1e-10)
    np.testing.assert_allclose(imodwt(modwt(x, "db2", 3), "db2"), x, atol=1e-10)


def test_peak_det_likelihood_finds_all_beats(ecg):
    x, r = ecg
    _peaks, idx, cons, lik = peak_det_likelihood(x, FS)
    assert lik.shape == x.shape and np.max(lik) <= 1
    for found in (idx, cons):
        assert all(np.min(np.abs(found - k)) <= 2 for k in r[1:-1])
    with pytest.raises(ValueError):
        peak_det_likelihood(x, FS, {"filter_type": "BOGUS"})


def test_peak_det_likelihood_multichannel_same_as_single_lead(ecg):
    # The same lead stacked 2 or 3 times: its multilead power envelope is n x^2, whose peaks are
    # those of |x|, so the result equals the single lead's with PEAK_SIGN 'ABS' (the peak search
    # runs along the sample axis, not over the interleaved channels).
    x, _r = ecg
    _p, idx1, cons1, _lik = peak_det_likelihood(x, FS, {"PEAK_SIGN": "ABS"})
    for n in (2, 3):
        _p, idx, cons, _lik = peak_det_likelihood(np.tile(x, (n, 1)), FS, {"PEAK_SIGN": "ABS"})
        np.testing.assert_array_equal(peak_det_likelihood(np.tile(x, (n, 1)), FS)[1], idx)  # sign ignored
        np.testing.assert_array_equal(idx, idx1)
        np.testing.assert_array_equal(cons, cons1)


def test_peak_det_likelihood_two_leads_at_r_peaks(ecg):
    # Synthetic 2-lead ECG: the second lead is inverted and smaller, with a little noise; the
    # detected peaks are at the known R samples.
    x, r = ecg
    lead2 = -0.6 * x + 0.01 * np.random.default_rng(2).standard_normal(len(x))
    _p, idx, cons, _lik = peak_det_likelihood(np.vstack([x, lead2]), FS)
    for found in (idx, cons):
        assert all(np.min(np.abs(found - k)) <= 2 for k in r[1:-1])


def _three_leads(x):
    # rank-1 mixture plus a little independent noise: the first principal axis is close to w
    w = np.array([[0.8], [-0.5], [0.3]])
    return w * x + 0.005 * np.random.default_rng(3).standard_normal((3, len(x)))


def test_peak_det_likelihood_multilead_modes(ecg):
    x, r = ecg
    leads = _three_leads(x)
    default = peak_det_likelihood(leads, FS)
    env = peak_det_likelihood(leads, FS, {"MULTILEAD_MODE": "ENV"})
    for a, b in zip(default, env, strict=True):
        np.testing.assert_array_equal(a, b)  # 'ENV' is the default
    eig = peak_det_likelihood(leads, FS, {"MULTILEAD_MODE": "EIG"})
    eig_abs = peak_det_likelihood(leads, FS, {"MULTILEAD_MODE": "EIG", "PEAK_SIGN": "ABS"})
    eig_env1 = peak_det_likelihood(leads, FS, {"MULTILEAD_MODE": "EIG-ENV", "PEAK_SIGN": "NEG"})
    for a, b in zip(eig_abs, eig_env1, strict=True):
        np.testing.assert_array_equal(a, b)  # one component: its envelope is its square
    eig_env3 = peak_det_likelihood(leads, FS, {"MULTILEAD_MODE": "EIG-ENV", "NUM_EIG_COMPONENTS": 3})
    for res in (eig, eig_env1, eig_env3):
        for found in res[1:3]:
            assert all(np.min(np.abs(found - k)) <= 2 for k in r[1:-1])
    # lead order and global sign do not matter (axes signed by their largest weight; AUTO polarity)
    for other in (leads[[2, 0, 1]], -leads):
        np.testing.assert_array_equal(peak_det_likelihood(other, FS, {"MULTILEAD_MODE": "EIG"})[2], eig[2])


def test_peak_det_likelihood_multilead_mode_single_lead_and_errors(ecg):
    x, _r = ecg
    single = peak_det_likelihood(x, FS)
    for mode in ("EIG", "EIG-ENV"):  # ignored for one channel (PEAK_SIGN keeps its meaning)
        np.testing.assert_array_equal(peak_det_likelihood(x, FS, {"MULTILEAD_MODE": mode})[2], single[2])
    leads = _three_leads(x)
    for bad in ({"MULTILEAD_MODE": "PCA"}, {"MULTILEAD_MODE": "EIG-ENV", "NUM_EIG_COMPONENTS": 0},
                {"MULTILEAD_MODE": "EIG-ENV", "NUM_EIG_COMPONENTS": 4},
                {"MULTILEAD_MODE": "EIG-ENV", "NUM_EIG_COMPONENTS": 1.5},
                {"MULTILEAD_MODE": "EIG", "NUM_EIG_COMPONENTS": 2}):
        with pytest.raises(ValueError):
            peak_det_likelihood(leads, FS, bad)


def test_long_records_agree(ecg):
    x, r = ecg
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p, idx, _cons, lik = peak_det_likelihood_long_recs(x, FS, 4.0, 1.0)
    assert p.shape == x.shape and lik.shape == x.shape
    assert all(np.min(np.abs(idx - k)) <= 2 for k in r[1:-1])


def test_gp_denoisers_reduce_noise(ecg):
    x, r = ecg
    noisy = x + 0.1 * np.random.default_rng(1).standard_normal(len(x))
    peaks = np.zeros(len(x))
    peaks[r] = 1
    for f in (ecg_den_phase_domain_gp, ecg_den_time_domain_gp):
        post, _prior, nvar = f(noisy, peaks, {"BEAT_AVG_METHOD": "MEAN"})
        assert post.shape == x.shape and nvar > 0
        assert np.std(post - x) < np.std(noisy - x)
    with pytest.warns(UserWarning):
        ecg_den_phase_domain_gp(noisy, peaks, {})
    with pytest.raises(ValueError):
        ecg_den_time_domain_gp(noisy, peaks, {"BEAT_AVG_METHOD": "MEAN",
                                              "NOISE_VAR_EST_METHOD": "BOGUS"})


def test_peak_det_likelihood_non_default_options(ecg):
    # options that raised an error before 2026 (undefined fields or variables)
    x, r = ecg
    _p, idx0, cons0, lik0 = peak_det_likelihood(x, FS)
    same_as_default = [
        {"OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC": True}, {"OMIT_LOW_POWER_BEATS": True},
        {"OMIT_LOW_CORRCOEF_BEATS": True}, {"OMIT_LOW_CORR_BEATS": True},
        {"OMIT_LOW_AMP_PEAKS_PRCTL_ABS": True}, {"OMIT_HIGH_STD_AMP": True},
        {"peak_amps_hist_prctile": 25.0}, {"power_env_wlen2": 0.075},
        {"left_pad_len": FS, "right_pad_len": FS}, {"saturate": True, "sat_k_sigma": []},
    ]
    for params in same_as_default:
        _p, idx, cons, lik = peak_det_likelihood(x, FS, params)
        np.testing.assert_array_equal(idx, idx0, err_msg=str(params))
        np.testing.assert_array_equal(cons, cons0, err_msg=str(params))
        np.testing.assert_allclose(lik, lik0, rtol=1e-12, atol=1e-12, err_msg=str(params))
    others = [
        {"saturate": False}, {"saturate": False, "filter_type": "BYPASS"},
        {"peak_amps_hist_prctile": 40.0}, {"NUM_VOTES_TO_KEEP_PEAK": 5},
        {"left_pad_len": 100, "right_pad_len": 50},
        {"OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC": False, "OMIT_LOW_AMP_PEAKS_PRCTL_FRAC": False,
         "OMIT_LOW_CORR_BEATS": False},
    ]
    for params in others:
        _p, idx, cons, lik = peak_det_likelihood(x, FS, params)
        assert lik.shape == x.shape, str(params)
        for found in (idx, cons):
            assert all(np.min(np.abs(found - k)) <= 2 for k in r[1:-1]), str(params)
    with pytest.raises(ValueError):  # more votes than voting algorithms
        peak_det_likelihood(x, FS, {"NUM_VOTES_TO_KEEP_PEAK": 100})


def test_peak_det_likelihood_omits_beats_most_impacted_by_pre_proc():
    # item 61: OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC omits the beats whose pre/post filter power
    # ratio exceeds the threshold (it kept them, and omitted the unaffected beats). Only this
    # criterion votes (the others off) and a peak needs every vote (threshold 1).
    fs = 500.0
    t = np.arange(int(10 * fs)) / fs
    r = np.arange(0.5, 10, 0.8)  # R peaks every 0.8 s
    x = sum(np.exp(-(t - tr) ** 2 / (2 * 0.01 ** 2)) for tr in r)
    k = 6  # a large 4.5 Hz burst on beat k, mostly removed by the QRS filter
    x = x + 2.0 * np.sin(2 * np.pi * 4.5 * (t - r[k])) * np.exp(-(t - r[k]) ** 2 / (2 * 0.12 ** 2))
    params = {name: False for name in (
        "ENHANCE_MATCHED_FILTER", "OMIT_BEAT_HRV_INCR_BEATS", "OMIT_BEAT_SNR_REDUC_BEATS",
        "OMIT_HIGH_STD_AMP", "OMIT_LOW_AMP_PEAKS_PRCTL_ABS", "OMIT_LOW_AMP_PEAKS_PRCTL_FRAC",
        "OMIT_LOW_CORRCOEF_BEATS", "OMIT_LOW_CORR_BEATS", "OMIT_LOW_POWER_BEATS",
        "OMIT_NEG_CORRCOEF_BEATS", "RETURN_SIGNAL_PEAKS")}
    params.update(OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC=True, CONSENSUS_WEIGHTS_THRESHOLD=1.0)
    _p, idx, cons, _lik = peak_det_likelihood(x, fs, params)
    r_idx = np.round(r * fs).astype(int)
    assert len(idx) == len(r)  # every beat detected before the refinement
    assert np.min(np.abs(cons - r_idx[k])) > 0.1 * fs  # the impacted beat is omitted
    unaffected = np.delete(r_idx, k)
    assert all(np.min(np.abs(cons - j)) <= 2 for j in unaffected)  # the others are kept
    # a user threshold above the burst beat's ratio keeps it (item 61: the threshold is a param)
    params["pre_to_post_filter_power_ratio_th"] = 1e6
    _p, _idx, cons_high, _lik = peak_det_likelihood(x, fs, params)
    assert all(np.min(np.abs(cons_high - j)) <= 2 for j in r_idx)


def test_peak_det_likelihood_impacted_beats_params(ecg):
    # item 61: the OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC settings are params; the explicit
    # defaults give bitwise the default result, a non-default threshold changes the vote
    x, _r = ecg
    default = peak_det_likelihood(x, FS)
    explicit = peak_det_likelihood(x, FS, {
        "impacted_beats_low_cutoff": 3.0, "impacted_beats_high_cutoff": 50.0,
        "pre_to_post_filter_power_ratio_th": 3.0, "impacted_beats_power_prctile": 90.0,
        "impacted_beats_power_prctile_frac": 0.25})
    for a, b in zip(default, explicit):
        np.testing.assert_array_equal(a, b)
    # threshold 0: the criterion votes against every beat, so the likelihood drops at the peaks
    lik0 = peak_det_likelihood(x, FS, {"pre_to_post_filter_power_ratio_th": 0.0})[3]
    assert np.max(np.abs(lik0 - default[3])) > 0.05
    assert np.all(lik0 <= default[3] + 1e-12)


def test_optimal_smoothness_factor_modes_4_to_7():
    # Modes 4 and 5 return the costs at the returned factor (they were None); modes 6 and 7 need
    # an L-curve sweep (clear error for LCurveSweepLength < 1)
    from oset.ecg.denoising import (
        ecg_den_seg_wise_smoother_adaptive,
        ecg_den_seg_wise_smoother_filtfilt,
        optimal_smoothness_factor,
    )
    rng = np.random.default_rng(0)
    xx, bb, ss = rng.standard_normal(50), 0.1 * rng.standard_normal(50), np.abs(rng.standard_normal(50))
    for n in (0, 3):
        pf4, cc4, ee4, lc4, le4 = optimal_smoothness_factor(xx, bb, ss, 4, 0.5, 0.2, 1.3, 1e-8, 250, 0.8, n, 25)
        _, c0, e0, _, _ = optimal_smoothness_factor(xx, bb, ss, 0, pf4, 0, 1, 1e-8, 250, 1, 0, 25)
        np.testing.assert_allclose([cc4, ee4], [c0, e0], rtol=1e-12)  # smoothness, fidelity
        assert lc4.shape == le4.shape == (n,) and not lc4.any() and not le4.any()
        pf5, cc5, ee5, lc5, le5 = optimal_smoothness_factor(xx, bb, ss, 5, 0.5, 0.2, 1.3, 1e-8, 250, 0.8, n, 25)
        _, c0, e0, _, _ = optimal_smoothness_factor(xx, bb, ss, 0, pf5, 0, 1, 1e-8, 250, 1, 0, 25)
        np.testing.assert_allclose([cc5, ee5], [e0 / 50, c0], rtol=1e-12)  # fidelity per sample, smoothness
        assert lc5.shape == le5.shape == (n,) and not lc5.any() and not le5.any()
    x = np.sin(2 * np.pi * np.arange(400) / 100) + 0.1 * rng.standard_normal(400)
    for m in (4, 5):
        out = ecg_den_seg_wise_smoother_adaptive(x, 1.0, m)
        assert out[1].shape == x.shape and all(np.all(np.isfinite(v)) for v in out[4:8])
    for m in (6, 7):
        with pytest.raises(ValueError, match="LCurveSweepLength"):
            optimal_smoothness_factor(xx, bb, ss, m, 0.5, 0, 1, 1e-8, 250, 1, 0, 25)
        with pytest.raises(ValueError, match="LCurveSweepLength"):
            ecg_den_seg_wise_smoother_adaptive(x, 1.0, m)
        with pytest.raises(ValueError, match="LCurveSweepLength"):
            ecg_den_seg_wise_smoother_filtfilt(x, 1.0, m)
        assert np.all(np.isfinite(ecg_den_seg_wise_smoother_adaptive(x, 1.0, m, LCurveSweepLength=20)[1]))


def test_optimal_smoothness_factor_mode5_returns_lambda():
    # matlab_issues item 71: mode 5 (gamma = SmoothnessFactor * rms/signorm) returns lambda =
    # 1/gamma, as modes 1, 3 and 7; it returned gamma, so a louder segment was smoothed more.
    # Mode 5 with gamma0 = 0.5 equals mode 4 with lambda0 = 2; legacy=True keeps the former value
    from oset.ecg.denoising import (
        ecg_den_seg_wise_smoother_adaptive,
        ecg_den_seg_wise_smoother_filtfilt,
        optimal_smoothness_factor,
    )
    n = np.arange(1, 51)
    xx, bb, ss = np.sin(0.3 * n), 0.1 * np.cos(0.7 * n), 1 + (n - 1) / 49
    pf5 = {}
    for c in (0.5, 1.0, 2.0):
        pf5[c] = optimal_smoothness_factor(c * xx, bb, ss, 5, 0.5, 0.2, 1.3, 1e-8, 250, 1, 0, 25)[0]
        pf5_ff = optimal_smoothness_factor(c * xx, bb, ss, 5, 0.5, 0.2, 1.3, 1e-8, 250, 0.8, 0, 25)[0]
        pf4 = optimal_smoothness_factor(c * xx, bb, ss, 4, 2.0, 0.2, 1.3, 1e-8, 250, 0.8, 0, 25)[0]
        np.testing.assert_allclose(pf5_ff, pf4, rtol=1e-12)
    np.testing.assert_allclose([pf5[0.5], pf5[2.0]], [2 * pf5[1.0], pf5[1.0] / 2], rtol=1e-12)
    old = optimal_smoothness_factor(xx, bb, ss, 5, 0.5, 0.2, 1.3, 1e-8, 250, 1, 0, 25, True)[0]
    assert old == 1 / 1.3 * np.sqrt(1 / 50) * np.linalg.norm(xx) * 0.5
    new = optimal_smoothness_factor(xx, bb, ss, 5, 0.5, 0.2, 1.3, 1e-8, 250, 1, 0, 25)[0]
    np.testing.assert_allclose(new, 1 / old, rtol=1e-14)
    for m in (0, 1, 2, 3, 4, 6, 7):  # legacy changes mode 5 only
        a = optimal_smoothness_factor(xx, bb, ss, m, 0.5, 0.2, 1.3, 1e-8, 250, 0.8, 3, 25)
        b = optimal_smoothness_factor(xx, bb, ss, m, 0.5, 0.2, 1.3, 1e-8, 250, 0.8, 3, 25, True)
        for u, v in zip(a, b):
            np.testing.assert_array_equal(u, v)
    x = np.sin(2 * np.pi * np.arange(400) / 100) + 0.1 * np.sin(2 * np.pi * 0.37 * np.arange(400))
    y5 = ecg_den_seg_wise_smoother_adaptive(x, 0.5, 5)[1]
    np.testing.assert_allclose(y5, ecg_den_seg_wise_smoother_adaptive(x, 2.0, 4)[1], atol=1e-10)
    assert np.max(np.abs(ecg_den_seg_wise_smoother_adaptive(x, 0.5, 5, legacy=True)[1] - y5)) > 1e-3
    f5 = ecg_den_seg_wise_smoother_filtfilt(x, 0.5, 5)
    np.testing.assert_allclose(f5[1], ecg_den_seg_wise_smoother_filtfilt(x, 2.0, 4)[1], atol=1e-10)


def test_seg_wise_smoothers_all_zero_segment_modes_4_5():
    # An all-zero segment gives an infinite factor in modes 4 and 5; the forgetting step of the
    # next segment gave NaN (1*pf + 0*Inf) and every later factor was NaN. Now applied only for a
    # finite previous factor (as modes 2, 3, 6, 7); legacy=True keeps the NaN
    from oset.ecg.denoising import (
        ecg_den_seg_wise_smoother_adaptive,
        ecg_den_seg_wise_smoother_filtfilt,
    )
    t = np.arange(1000)
    x = np.sin(2 * np.pi * t / 100) + 0.1 * np.sin(2 * np.pi * 0.37 * t)
    x[300:500] = 0
    for m, sf in ((4, 2.0), (5, 0.5)):
        a = ecg_den_seg_wise_smoother_adaptive(x, sf, m, 2, 100)
        assert np.isinf(a[3]).any() and np.all(np.isfinite(a[0])) and np.all(np.isfinite(a[1]))
        f = ecg_den_seg_wise_smoother_filtfilt(x, sf, m, 2, 100)
        assert all(np.all(np.isfinite(v)) for v in f[:3])
    assert np.isnan(ecg_den_seg_wise_smoother_adaptive(x, 2.0, 4, 2, 100, legacy=True)[1]).any()


def test_seg_wise_smoother_filtfilt_infinite_factor():
    # matlab_issues item 72: an infinite factor (mode 3, segment energy below the noise level)
    # gives the limits of the adaptive smoother (null-space projection, then -D\b; item 148), and
    # x_smoothed3 the recursive filter output; legacy=True keeps the unfiltered segment
    from oset.ecg.denoising import (
        ecg_den_seg_wise_smoother_adaptive,
        ecg_den_seg_wise_smoother_filtfilt,
    )
    t = np.arange(400)
    x = np.sin(2 * np.pi * t / 100) + 0.1 * np.sin(2 * np.pi * 0.37 * t)
    x[200:] *= 0.05  # quiet second half: infinite factor there only
    for sigma2 in (100.0, 1e-3):  # all segments infinite; a mix of infinite and finite factors
        s1, s2, s3, g1, g2 = ecg_den_seg_wise_smoother_filtfilt(x, sigma2, 3)
        g1, g2 = g1[0], g2[0]
        a = ecg_den_seg_wise_smoother_adaptive(x, sigma2, 3)
        assert np.isinf(g2).any() and (np.isinf(g2).all() == (sigma2 == 100.0))
        np.testing.assert_allclose(s1, a[0], atol=1e-12)
        np.testing.assert_allclose(s2, a[1], atol=1e-12)
        assert np.all(np.isfinite(s3)) and np.all(s3[np.isinf(g2)] != x[np.isinf(g2)])
        o1, o2, o3, h1, h2 = ecg_den_seg_wise_smoother_filtfilt(x, sigma2, 3, legacy=True)
        inf1, inf2 = np.isinf(h1[0]), np.isinf(h2[0])
        assert inf2.any()
        np.testing.assert_array_equal(o1[inf1], x[inf1])
        np.testing.assert_array_equal(o2[inf2], x[inf2])
        np.testing.assert_array_equal(o3[inf2], x[inf2])
    s1, s2, s3, *_ = ecg_den_seg_wise_smoother_filtfilt(x, 100.0, 0)  # finite factors: legacy no effect
    for u, v in zip((s1, s2, s3), ecg_den_seg_wise_smoother_filtfilt(x, 100.0, 0, legacy=True)):
        np.testing.assert_array_equal(u, v)


def test_seg_wise_smoother_infinite_factor_is_the_limit():
    # matlab_issues item 148: lambda = inf gives the limit of the finite-lambda solution: lambda =
    # 1e8 agrees to round-off level (20-sample segments) and closer than lambda = 1e6, for
    # difference orders 1, 2 and 3; the first round is the least-squares polynomial of degree
    # order - 1 of each segment (the segment mean, used before, only for order 1, kept with
    # legacy=True)
    from oset.ecg.denoising import (
        ecg_den_seg_wise_smoother_adaptive,
        ecg_den_seg_wise_smoother_filtfilt,
    )

    def rel(a, b):
        return np.max(np.abs(a - b)) / np.max(np.abs(b))

    t = np.arange(200)
    x = np.sin(2 * np.pi * t / 80) + 0.3 * np.cos(2 * np.pi * t / 23) + 0.01 * t
    seg = 20
    for order in (1, 2, 3):
        out = ecg_den_seg_wise_smoother_adaptive(x, np.inf, 0, order, seg)
        i1, i2, knots0 = out[0], out[1], out[12]
        assert np.isinf(out[2]).all()
        f1, f2 = ecg_den_seg_wise_smoother_adaptive(x, 1e8, 0, order, seg)[:2]
        g1, g2 = ecg_den_seg_wise_smoother_adaptive(x, 1e6, 0, order, seg)[:2]
        assert rel(i1, f1) < 1e-5 and rel(i2, f2) < 1e-5
        assert rel(i1, f1) < rel(i1, g1) / 10 and rel(i2, f2) < rel(i2, g2) / 10
        o1 = ecg_den_seg_wise_smoother_adaptive(x, np.inf, 0, order, seg, legacy=True)[0]
        for k in range(len(knots0) - 1):
            n = np.arange(knots0[k], knots0[k + 1])
            fit = np.polyval(np.polyfit(n + 1, x[n], order - 1), n + 1)
            np.testing.assert_allclose(i1[n], fit, rtol=0, atol=1e-9)
            np.testing.assert_allclose(o1[n], np.mean(x[n]), rtol=0, atol=1e-12)
    # filtfilt variant (all factors infinite in mode 3): the same first round, the least-squares
    # line of each segment (default order 2)
    t = np.arange(400)
    x = np.sin(2 * np.pi * t / 100) + 0.1 * np.sin(2 * np.pi * 0.37 * t)
    s1, _, _, h1, _ = ecg_den_seg_wise_smoother_filtfilt(x, 100.0, 3)
    a = ecg_den_seg_wise_smoother_adaptive(x, 100.0, 3)
    assert np.isinf(h1).all()
    np.testing.assert_allclose(s1, a[0], rtol=0, atol=1e-12)
    knots0 = a[12]
    for k in range(len(knots0) - 1):
        n = np.arange(knots0[k], knots0[k + 1])
        np.testing.assert_allclose(s1[n], np.polyval(np.polyfit(n + 1, x[n], 1), n + 1), rtol=0, atol=1e-9)


def test_seg_wise_smoother_first_order_difference():
    # DiffOrder = 1 (an error in MATLAB before); one segment: y = (I + lambda^2 D'D) \ x
    from oset.ecg.denoising import ecg_den_seg_wise_smoother
    rng = np.random.default_rng(1)
    x = np.sin(2 * np.pi * np.arange(100) / 50) + 0.1 * rng.standard_normal(100)
    y, y1 = ecg_den_seg_wise_smoother(x, 1, 100, 2.0)
    D = np.diff(np.eye(100), axis=0)
    np.testing.assert_allclose(y1, np.linalg.solve(np.eye(100) + 4.0 * D.T @ D, x), atol=1e-10)
    assert y.shape == x.shape and np.std(np.diff(y)) < np.std(np.diff(x))


def test_time_domain_gp_plot_option(ecg):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x, r = ecg
    peaks = np.zeros(len(x))
    peaks[r] = 1
    noisy = x + 0.05 * np.random.default_rng(1).standard_normal(len(x))
    post = ecg_den_time_domain_gp(noisy, peaks, {"BEAT_AVG_METHOD": "MEAN", "plotresults": True})[0]
    plt.close("all")
    assert post.shape == x.shape


def test_low_power_beats_rescales_boundary_std_by_square_root():
    # matlab_issues item 60: a zero-padded boundary beat (151 of 201 samples) of 0.4 times the
    # amplitude is a low-power beat; the ratio (w-1)/(n-1) instead of its square root kept it
    from oset.ecg.peak_detection.peak_det_likelihood import _low_power_beats
    data, pk = np.zeros(1000), np.array([50, 250, 450, 650, 850])
    for p in pk:
        data[p - 20:p + 21] += np.hanning(41)
    data[:100] *= 0.4
    out, _ = _low_power_beats(data, pk, 90.0, 0.5, False)
    np.testing.assert_array_equal(out, pk[1:])


ITEM25_FILTERS = ("GAUSSIAN_MATCHED_FILTER", "MULT_MATCHED_FILTER_ENV", "BYPASS")


def test_peak_det_likelihood_item25_filters_on_sample_ecg():
    # item 25: the matched filters (output cropped to the unpadded length) and BYPASS with the
    # default saturation (NaN from a zero residual) crashed; on a sample 12-lead ECG they find every
    # R peak of the default detector within 50 ms
    from pathlib import Path

    import scipy.io as sio
    path = Path(__file__).resolve().parents[3] / "datasets" / "sample-data" / "ecg_0006.mat"
    if not path.exists():
        pytest.skip("datasets/ not available")
    x, fs = sio.loadmat(path)["data"].astype(float), 500.0
    ref = peak_det_likelihood(x, fs)[2]
    assert len(ref) >= 10
    for ft in ITEM25_FILTERS:
        peaks, _idx, cons, lik = peak_det_likelihood(x, fs, {"filter_type": ft})
        assert peaks.shape == lik.shape == (x.shape[1],) and np.all(np.isfinite(lik)), ft
        assert all(np.min(np.abs(cons - k)) <= 0.05 * fs for k in ref), ft


def test_peak_det_likelihood_matched_filters_align_padded_segments(ecg):
    # item 25: peak_det_likelihood_long_recs passes the neighbouring samples as left_pad/right_pad;
    # the matched filter output of a padded segment equals the filter of the whole record over the
    # segment (and pads, away from the FIR half-span at the ends), so the segments join seamlessly
    from oset.ecg.peak_detection.peak_det_likelihood import _preprocess
    x, _r = ecg
    x = np.atleast_2d(x)
    first, last, pad = 4 * FS, 8 * FS, FS
    half = round(0.05 * FS)  # FIR half-span of the default gaus_match_filt_span (0.1 s)
    for ft in ("GAUSSIAN_MATCHED_FILTER", "MULT_MATCHED_FILTER_ENV"):
        whole = _preprocess(x, FS, {"filter_type": ft, "verbose": False}, 1)
        seg = _preprocess(x[:, first - pad:last + pad], FS, {"filter_type": ft, "verbose": False}, 1)
        assert seg.shape == (1, last - first + 2 * pad), ft
        np.testing.assert_allclose(seg[:, half + 1:-half - 1],
                                   whole[:, first - pad + half + 1:last + pad - half - 1],
                                   rtol=0, atol=1e-12 * np.max(np.abs(whole)), err_msg=ft)


def test_peak_det_likelihood_beat_std_and_corrcoef_flags():
    # item 25: the 'BEAT-STD' vote ran under OMIT_LOW_CORRCOEF_BEATS; it has its own flag
    # OMIT_BEAT_STD_OUTLIER_BEATS, and the 'CORRCOEF' vote keeps OMIT_LOW_CORRCOEF_BEATS. Beat k is
    # inverted (its power envelope is normal: only CORRCOEF omits it), beat j is wider (its envelope
    # differs: only BEAT-STD omits it). Only these votes run and a peak needs every vote.
    fs = 250.0
    t = np.arange(int(24 * fs)) / fs
    r = np.arange(0.5, 24, 0.8)
    k, j = 14, 20
    amp, width = np.ones(r.size), np.full(r.size, 0.01)
    amp[k], width[j] = -1.0, 0.02
    x = sum(a * np.exp(-(t - tr) ** 2 / (2 * s ** 2)) for a, s, tr in zip(amp, width, r))
    params = {name: False for name in (
        "ENHANCE_MATCHED_FILTER", "OMIT_BEAT_HRV_INCR_BEATS", "OMIT_BEAT_SNR_REDUC_BEATS",
        "OMIT_HIGH_STD_AMP", "OMIT_LOW_AMP_PEAKS_PRCTL_ABS", "OMIT_LOW_AMP_PEAKS_PRCTL_FRAC",
        "OMIT_LOW_CORR_BEATS", "OMIT_LOW_POWER_BEATS", "OMIT_NEG_CORRCOEF_BEATS",
        "OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC", "RETURN_SIGNAL_PEAKS")}
    params["CONSENSUS_WEIGHTS_THRESHOLD"] = 1.0
    r_idx = np.round(r * fs).astype(int)

    def kept(beat_std, corrcoef):
        p = dict(params, OMIT_BEAT_STD_OUTLIER_BEATS=beat_std, OMIT_LOW_CORRCOEF_BEATS=corrcoef)
        cons = peak_det_likelihood(x, fs, p)[2]
        return [np.min(np.abs(cons - r_idx[b])) <= 2 for b in (k, j)]

    assert kept(False, False) == [True, True]
    assert kept(True, False) == [True, False]  # BEAT-STD alone omits the wide beat
    assert kept(False, True) == [False, True]  # CORRCOEF alone omits the inverted beat
    assert kept(True, True) == [False, False]
    # backward compatibility: OMIT_LOW_CORRCOEF_BEATS = False alone switches off both votes (as
    # before 2026), and weight_OMIT_LOW_CORRCOEF_BEATS alone weights both
    for given, explicit in (
            ({"OMIT_LOW_CORRCOEF_BEATS": False},
             {"OMIT_LOW_CORRCOEF_BEATS": False, "OMIT_BEAT_STD_OUTLIER_BEATS": False}),
            ({"weight_OMIT_LOW_CORRCOEF_BEATS": 3.0},
             {"weight_OMIT_LOW_CORRCOEF_BEATS": 3.0, "weight_OMIT_BEAT_STD_OUTLIER_BEATS": 3.0}),
            ({}, {"OMIT_LOW_CORRCOEF_BEATS": True, "OMIT_BEAT_STD_OUTLIER_BEATS": True,
                  "weight_OMIT_LOW_CORRCOEF_BEATS": 1.0, "weight_OMIT_BEAT_STD_OUTLIER_BEATS": 1.0})):
        for a, b in zip(peak_det_likelihood(x, fs, given), peak_det_likelihood(x, fs, explicit)):
            np.testing.assert_array_equal(a, b)


def test_peak_det_likelihood_hrv_incr_candidate():
    # item 166: the OMIT_BEAT_HRV_INCR_BEATS vote tested only the beat whose removal maximized the
    # envelope beat SNR; HRV_INCR_CANDIDATE 'RR' tests the beat whose removal minimizes the RR STD.
    # An extra beat of normal morphology 150 samples after a regular beat disturbs the rhythm only:
    # the 'RR' vote omits the extra beat, the 'SNR' vote omits the regular beat before it instead
    # (a vote moves the likelihood by its share of the weight, 3/15).
    fs, n = 500.0, 5000
    regular = list(np.arange(250, n - 100, 400))
    extra = 2400
    t = np.arange(n)
    x = sum(np.exp(-0.5 * ((t - p) / 4.0) ** 2) for p in sorted(regular + [extra]))
    x = x + 0.01 * np.sin(2 * np.pi * 37.0 * t / fs) + 0.005 * np.cos(2 * np.pi * 53.0 * t / fs)
    default = peak_det_likelihood(x, fs)
    snr = peak_det_likelihood(x, fs, {"HRV_INCR_CANDIDATE": "SNR"})
    rr = peak_det_likelihood(x, fs, {"HRV_INCR_CANDIDATE": "RR"})
    empty = peak_det_likelihood(x, fs, {"HRV_INCR_CANDIDATE": ""})  # empty: the default
    for a, b, c in zip(default, snr, empty):
        np.testing.assert_array_equal(a, b)
        np.testing.assert_array_equal(c, a)
    before = 2250
    others = [p for p in regular if p != before]
    np.testing.assert_allclose(snr[3][extra] - rr[3][extra], 3.0 / 15.0, atol=1e-12)
    np.testing.assert_allclose(rr[3][before] - snr[3][before], 3.0 / 15.0, atol=1e-12)
    np.testing.assert_allclose(snr[3][others], rr[3][others], atol=1e-12)
    with pytest.raises(ValueError, match="HRV_INCR_CANDIDATE"):
        peak_det_likelihood(x, fs, {"HRV_INCR_CANDIDATE": "AMP"})
