"""Regression tests of the v5.1.0 fixes in oset.ecg.denoising and oset.ecg.modeling: the boundary residual, the
defaults, the infinite-factor limit and the bracket expansion of optimal_smoothness_factor; zero-energy channels and
segments in the segment-wise smoothers; the state equation of ecg_den_ekf_smoother; the unit-independent bounds of
ecg_beat_fitter_gmm_optimize and the bound orientation of ecg_beat_fitter_gmm; zero variances in the Gaussian process
denoisers; the parameter orientation of gaus_val; the first sample of the state-space generators. Mirrored by
matlab/tests/unit/test_v510_ecg_denoising_modeling.m.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np
import pytest

from oset.ecg.denoising import (
    ecg_den_ekf_smoother,
    ecg_den_phase_domain_gp,
    ecg_den_seg_wise_smoother,
    ecg_den_seg_wise_smoother_adaptive,
    ecg_den_seg_wise_smoother_filtfilt,
    ecg_den_time_domain_gp,
    optimal_smoothness_factor,
)
from oset.ecg.modeling import (
    ecg_beat_fitter_gmm,
    ecg_beat_fitter_gmm_optimize,
    ecg_gen_from_phase,
    ecg_gen_stochastic,
    gaus_val,
    vcg_gen_abnormal,
    vcg_gen_direct_sum,
    vcg_gen_state_space,
    vcg_gen_stochastic,
)

pytestmark = pytest.mark.unit


def _test_signal(n=200):
    # Deterministic "noisy" signal (the same in the MATLAB twin)
    k = np.arange(n)
    return np.sin(k / 7) + 0.3 * np.cos(1.3 * k) + 0.2 * np.sin(2.9 * k + 1)


def _second_round_costs(x, s1, s2, knots, order=2):
    # Direct ||D y + b||^2 and ||x - y||^2 of each second-round segment (b from the first-round guards)
    h = np.diff(np.r_[np.zeros(order), 1.0, np.zeros(order)], order)
    g, n = len(h) - 1, len(x)
    smooth, fid = [], []
    for k in range(len(knots) - 1):
        idx = np.arange(knots[k], knots[k + 1])
        cols = len(idx) + 2 * g
        Dd = np.zeros((cols - g, cols))
        for i in range(cols - g):
            Dd[i, i:i + g + 1] = h
        il = np.maximum(np.arange(idx[0] - g, idx[0]), 0)
        ir = np.minimum(np.arange(idx[-1] + 1, idx[-1] + g + 1), n - 1)
        b = Dd[:, :g] @ s1[il] + Dd[:, cols - g:] @ s1[ir]
        smooth.append(np.sum((Dd[:, g:cols - g] @ s2[idx] + b) ** 2))
        fid.append(np.sum((x[idx] - s2[idx]) ** 2))
    return np.array(smooth), np.array(fid)


# ---- optimal_smoothness_factor (05-03, X-04, X-05, 05-07, 05-08)

def test_smoothness_cost_includes_boundary_residual():
    # 05-03: the returned second-round costs equal the costs computed from the returned signal
    x = _test_signal()
    out = ecg_den_seg_wise_smoother_adaptive(x, 5.0, 0, 2, 50)
    smooth, fid = _second_round_costs(x, out[0], out[1], out[13])
    np.testing.assert_allclose(out[6][0], smooth, rtol=0, atol=1e-10)
    np.testing.assert_allclose(out[7][0], fid, rtol=0, atol=1e-10)
    # mode 2: the achieved smoothness cost is the target (it exceeded it by up to 2 %)
    target = 0.05
    out = ecg_den_seg_wise_smoother_adaptive(x, target, 2, 2, 50)
    smooth, _ = _second_round_costs(x, out[0], out[1], out[13])
    np.testing.assert_allclose(smooth, target, rtol=0, atol=1e-6)
    np.testing.assert_allclose(out[6][0], target, rtol=0, atol=1e-6)


def test_boundary_residual_changes_the_selected_factor():
    # D = [1; 0], b = [0; 2], x = 1: the smoothness cost at lambda = 1 is 0.25 + 4
    lam, cc, ee, lc, le = optimal_smoothness_factor([1], [0, 2], [1], 2, 4.25, np.inf, 1, 1e-8, 250, 1, 3, 5)
    assert lam == pytest.approx(1, abs=1e-6)  # was 0
    assert cc == pytest.approx(4.25, abs=1e-6) and ee == pytest.approx(0.25, abs=1e-6)
    assert np.all(lc >= 4)
    # a target below the irreducible cost (4) cannot be reached: it applies to the reducible part,
    # (1/(1 + lambda))^2 = 0.25 at lambda = 1, and the returned cost is the complete one
    lam, cc, ee = optimal_smoothness_factor([1], [0, 2], [1], 2, 0.25)[:3]
    assert lam == pytest.approx(1, abs=1e-6) and cc == pytest.approx(4.25, abs=1e-6)
    assert optimal_smoothness_factor([1], [0, 2], [1], 2, 3.0)[0] == 0  # reducible part already below
    lam, cc, ee = optimal_smoothness_factor([1], [0, 2], [1], 2, 0.0)[:3]  # a zero target: maximal smoothing
    assert np.isinf(lam) and cc == pytest.approx(4) and ee == pytest.approx(1)


def test_costs_equal_direct_least_squares():
    # A tall D (guard rows) with a nonzero boundary term: the costs of mode 0 are those of the solved system
    D = np.array([[1.0, 0, 0], [-2, 1, 0], [1, -2, 1], [0, 1, -2], [0, 0, 1]])
    b = np.array([0.3, -0.2, 0.0, 0.5, -0.4])
    x = np.array([1.0, -0.5, 2.0])
    U, s, Vh = np.linalg.svd(D, full_matrices=True)
    for lam in (0.0, 0.7, 30.0):
        y = np.linalg.solve(np.eye(3) + lam * D.T @ D, x - lam * D.T @ b)
        pf, cc, ee = optimal_smoothness_factor(Vh @ x, U.T @ b, s, 0, lam)[:3]
        assert pf == lam
        assert cc == pytest.approx(np.sum((D @ y + b) ** 2), abs=1e-12)
        assert ee == pytest.approx(np.sum((x - y) ** 2), abs=1e-12)
    # lambda = inf: the least-squares solution of D y = -b
    y = -np.linalg.lstsq(D, b, rcond=None)[0]
    pf, cc, ee = optimal_smoothness_factor(Vh @ x, U.T @ b, s, 0, np.inf)[:3]
    assert cc == pytest.approx(np.sum((D @ y + b) ** 2), abs=1e-12)
    assert ee == pytest.approx(np.sum((x - y) ** 2), abs=1e-12)


def test_shortest_call_of_every_mode():
    # X-04 / 05-08: the optional arguments have defaults (they failed with AttributeError/TypeError)
    xx, bb, ss = [1.0, 2.0, 3.0], [0.0, 0.0], [1.0, 0.5]
    for mode in range(8):
        kw = {"signorm": 1.0} if mode in (4, 5) else {}
        if mode in (6, 7):
            kw["LCurveSweepLength"] = 3
        pf, cc, ee, lc, le = optimal_smoothness_factor(xx, bb, ss, mode, 0.5, **kw)
        assert np.isfinite([pf, cc, ee]).all(), mode
        assert lc.shape == le.shape == ((3,) if mode in (6, 7) else (0,))
    assert optimal_smoothness_factor(np.ones(5), np.zeros(3), np.ones(3), 0, 1.0)[0] == 1.0
    # the defaults are those of the segment-wise smoothers
    full = optimal_smoothness_factor(xx, bb, ss, 2, 0.5, np.inf, None, 1e-8, 250, 1, 0, 25)
    assert optimal_smoothness_factor(xx, bb, ss, 2, 0.5)[:3] == full[:3]
    for mode in (4, 5):
        with pytest.raises(ValueError, match="signorm"):
            optimal_smoothness_factor(xx, bb, ss, mode, 0.5)
    for mode in (6, 7):
        with pytest.raises(ValueError, match="LCurveSweepLength"):
            optimal_smoothness_factor(xx, bb, ss, mode, 0.5)
    # the former (misspelt) keyword is an alias
    a = optimal_smoothness_factor(xx, bb, ss, 6, 0.5, LCurveSweepLength=4, LCurveSweepFator=5)
    b = optimal_smoothness_factor(xx, bb, ss, 6, 0.5, LCurveSweepLength=4, LCurveSweepFactor=5)
    assert a[0] == b[0] and np.array_equal(a[3], b[3])
    with pytest.raises(ValueError):
        optimal_smoothness_factor(xx, bb, ss, 6, 0.5, LCurveSweepLength=4, LCurveSweepFator=5, LCurveSweepFactor=5)


def test_infinite_factor_costs_are_the_limits():
    # X-05: a zero singular value at lambda = inf gave a NaN smoothness cost
    lam, cc, ee, lc, le = optimal_smoothness_factor([1, 1], [0, 0], [0, 1], 3, 10, np.inf, 1, 1e-8, 250, 1, 3, 5)
    assert np.isinf(lam) and cc == 0.5 and ee == 0
    np.testing.assert_array_equal(lc, [0.5, 0.5, 0.5])
    np.testing.assert_array_equal(le, [0, 0, 0])
    # 05-07
    lam, cc, ee = optimal_smoothness_factor(np.ones(3), np.ones(3), [1, 0.5, 0], 0, np.inf, None, 1, 1e-8, 250, 1, 0, 25)[:3]
    assert np.isinf(lam) and cc == 1 and ee == 13
    # an L-curve sweep around an infinite factor is finite-valued
    lam, cc, ee, lc, le = optimal_smoothness_factor([1], [0, 2], [1], 6, 0.0, LCurveSweepLength=3)
    assert np.isinf(lam) and np.all(lc == 4) and np.all(le == 1)
    # a zero noise target in mode 3: no smoothing, without an endless bracket expansion
    lam, cc, ee = optimal_smoothness_factor([1.0, 2.0], [0.0, 0.0], [1.0, 0.5], 3, 0.0)[:3]
    assert lam == 0 and cc == 0


# ---- zero energy in the segment-wise smoothers (05-05)

def test_seg_wise_smoother_adapt_zero_segment_and_channel():
    x = _test_signal()
    x[60:120] = 0
    y, y1 = ecg_den_seg_wise_smoother(x, 2, 20, 5.0, None, None, True)
    assert y.shape == x.shape and np.isfinite(y).all() and np.isfinite(y1).all()  # 40 NaN before
    # the zero segments join their neighbors: bounded by the first-round values around them
    assert np.max(np.abs(y[60:120])) <= np.max(np.abs(y1[50:130]))
    # a second-round segment whose samples and guards are all zero stays zero
    np.testing.assert_allclose(y[70:89], 0, atol=1e-12)
    # an all-zero channel beside it is returned as zeros
    y2 = ecg_den_seg_wise_smoother(np.vstack([x, np.zeros_like(x)]), 2, 20, 5.0, None, None, True)[0]
    np.testing.assert_array_equal(y2[0], y)
    np.testing.assert_array_equal(y2[1], 0)


def test_adaptive_smoothers_zero_energy():
    ramp = np.r_[np.zeros(50), np.arange(50.0)]
    x = np.vstack([ramp, np.zeros(100)])
    for mode in range(8):
        for ff in (0, 0.8, 1):
            out = ecg_den_seg_wise_smoother_adaptive(x, 2, mode, 2, 20, None, None, ff, 3)
            for v in out[:2] + out[4:12]:
                assert np.isfinite(v).all(), (mode, ff)
            for v in (out[0], out[1], out[4], out[5], out[6], out[7]):  # zero channel: zero waveform and costs
                np.testing.assert_array_equal(v[1], 0)
            alone = ecg_den_seg_wise_smoother_adaptive(np.zeros(100), 2, mode, 2, 20, None, None, ff, 3)
            np.testing.assert_array_equal(alone[0], 0)
            np.testing.assert_array_equal(alone[1], 0)
    for mode in range(6):
        out = ecg_den_seg_wise_smoother_filtfilt(x, 2, mode, 2, 20)
        for v in out[:3]:
            assert np.isfinite(v).all(), mode
            np.testing.assert_array_equal(v[1], 0)


# ---- ecg_den_ekf_smoother (05-01, 05-10)

def _ekf_model():
    fs = 500.0
    w = 2 * np.pi * 1.2
    inits = np.r_[[-0.1, 1.0, -0.15], [0.05, 0.05, 0.05], [-0.1, 0.0, 0.1], w, fs]
    return inits, w, fs


def _ekf_two_steps(theta, inits, P0, Q, z0=0.2):
    # Two samples with observations that do not correct the state (R huge): the second filtered state is the state
    # equation applied to X0, and its covariance is A P0 A' + F Q F'
    w, fs = inits[-2], inits[-1]
    Y = np.array([[theta, theta + w / fs], [z0, z0]])
    out = ecg_den_ekf_smoother(Y, [theta, z0], P0, Q, 1e12 * np.eye(2), np.zeros(len(inits)), np.zeros(2), inits,
                               0.01, None, 1, 0.01)
    return out[0][:, 1], out[1][:, :, 1]


def test_ekf_state_jacobians_match_finite_differences():
    inits, w, fs = _ekf_model()
    nk = 3
    h = 1e-5
    tiny_q = 1e-30 * np.eye(3 * nk + 2)
    for theta in (-0.06, -0.03, 0.0, 0.03, 0.06):
        # A(2,1) = dz(k+1)/dtheta(k): from the propagated covariance, P(2,1) = A(2,1) P0(1,1)
        P0 = 1e-4 * np.eye(2)
        _, P = _ekf_two_steps(theta, inits, P0, tiny_q)
        a21 = P[1, 0] / P0[0, 0]
        fd = (_ekf_two_steps(theta + h, inits, P0, tiny_q)[0][1] - _ekf_two_steps(theta - h, inits, P0, tiny_q)[0][1]) / (2 * h)
        assert a21 == pytest.approx(fd, abs=1e-5), theta  # the state equation used theta(k+1) before
        # F(2,j) = dz(k+1)/d(parameter j): a unit process noise variance on parameter j adds F(:,j) F(:,j)' to
        # the propagated covariance
        P0 = 1e-6 * np.eye(2)
        P_ref = _ekf_two_steps(theta, inits, P0, tiny_q)[1]
        for j in range(3 * nk + 1):
            Q = np.zeros((3 * nk + 2, 3 * nk + 2))
            Q[j, j] = 1.0
            dP = _ekf_two_steps(theta, inits, P0, Q)[1] - P_ref
            hj = 1e-6 * max(1.0, abs(inits[j]))
            ip, im = inits.copy(), inits.copy()
            ip[j] += hj
            im[j] -= hj
            fd = (_ekf_two_steps(theta, ip, P0, tiny_q)[0][1] - _ekf_two_steps(theta, im, P0, tiny_q)[0][1]) / (2 * hj)
            assert np.sqrt(max(dP[1, 1], 0)) == pytest.approx(abs(fd), abs=2e-5), (theta, j)
            if j == 3 * nk:  # angular velocity: F(1,j) = dt gives the sign, dP(1,2) = dt F(2,j)
                assert dP[0, 1] * fs == pytest.approx(fd, abs=2e-5), theta


def test_ekf_row_and_column_inputs():
    inits, w, fs = _ekf_model()
    n = 40
    th = -0.3 + w / fs * np.arange(n)
    Y = np.vstack([th, 0.1 * np.cos(th)])
    Q = 1e-4 * np.eye(11)
    args = (np.eye(2) * 1e-2, Q, np.eye(2) * 1e-2)
    col = ecg_den_ekf_smoother(Y, np.array([[th[0]], [0.1]]), args[0], args[1], args[2], np.zeros((11, 1)),
                               np.zeros((2, 1)), inits, 0.02, None, 1, 0.02)
    row = ecg_den_ekf_smoother(Y, np.array([[th[0], 0.1]]), args[0], args[1], args[2], np.zeros((1, 11)),
                               np.zeros((1, 2)), inits, 0.02, None, 1, 0.02)
    for a, b in zip(col, row):
        np.testing.assert_array_equal(a, b)
    one = ecg_den_ekf_smoother(Y[:, :1], [th[0], 0.1], args[0], args[1], args[2], np.zeros(11), np.zeros(2), inits,
                               0.02, None, 1, 0.02)
    assert one[0].shape == (2, 1) and one[2].shape == (2, 1)


# ---- beat fitters (05-02, 05-09) and gaus_val (05-06)

def test_gmm_optimize_does_not_depend_on_the_amplitude_unit():
    phase = np.linspace(-np.pi, np.pi, 500)
    beat = ecg_gen_from_phase([0.1, 1, 0.3, 0.2, 0.1, 0.4, -1.2, 0, 1.6], phase)
    idx = [int(np.argmax(phase >= v)) for v in (-1.0, 0.05, 1.3)]  # ordinary (off-centre) starting points
    p1, m1, e1 = ecg_beat_fitter_gmm_optimize(beat, idx, phase)
    assert e1 < 1e-6
    for scale in (1000.0, 0.001):
        p, m, e = ecg_beat_fitter_gmm_optimize(scale * beat, idx, phase)
        assert e == pytest.approx(e1, abs=1e-6)  # 2.454 % in uV before
        np.testing.assert_allclose(p[:3] / scale, [0.1, 1, 0.3], atol=1e-4)
        np.testing.assert_allclose(p[3:], p1[3:], atol=1e-4)
    # the optional bounds and initial width: the defaults are 2, 2, 2 and 0.01
    pd, md, ed = ecg_beat_fitter_gmm_optimize(beat, idx, phase, 2, 2, 2, 0.01)
    np.testing.assert_array_equal(pd, p1)
    # a narrow amplitude bound is active: the amplitudes stay within amp_bound*max|x| of the starting samples
    pb = ecg_beat_fitter_gmm_optimize(1000 * beat, idx, phase, 0.01)[0]
    assert np.all(np.abs(pb[:3] - 1000 * beat[idx]) <= 0.01 * np.max(np.abs(1000 * beat)) + 1e-9)
    pw = ecg_beat_fitter_gmm_optimize(beat, idx, phase, None, 0.05, 0.02, 0.1)[0]
    assert np.all(np.abs(pw[3:6] - 0.1) <= 0.05 + 1e-12) and np.all(np.abs(pw[6:] - phase[idx]) <= 0.02 + 1e-12)


def test_gmm_bounds_any_orientation():
    phase = np.linspace(-np.pi, np.pi, 500)
    x = ecg_gen_from_phase([0.1, 1, 0.3, 0.2, 0.1, 0.4, -1.2, 0, 1.6], phase)
    p0 = np.array([0.12, 0.9, 0.25, 0.25, 0.12, 0.35, -1.1, 0.05, 1.5])
    row = ecg_beat_fitter_gmm(x, phase, p0, {"lb": p0 - 2, "ub": p0 + 2})
    col = ecg_beat_fitter_gmm(x, phase, p0, {"lb": (p0 - 2).reshape(-1, 1), "ub": (p0 + 2).reshape(-1, 1)})
    np.testing.assert_array_equal(row[0], col[0])
    assert row[2] == col[2]
    with pytest.raises(ValueError, match="lb"):
        ecg_beat_fitter_gmm(x, phase, p0, {"lb": np.zeros(4)})


def test_gaus_val_parameter_vector_orientation():
    t = np.linspace(0, 1, 5)
    p = np.array([1, 0.1, 0.3, 0.5, 0.2, 0.7])
    ref = gaus_val(t, p)
    np.testing.assert_allclose(ref, [0.0122, 0.9223, 0.4386, 0.4847, 0.1623], atol=5e-5)
    np.testing.assert_allclose(gaus_val(t, p.reshape(6, 1)), ref, rtol=0, atol=1e-12)  # first kernel only before
    np.testing.assert_allclose(gaus_val(t, p.reshape(1, 6)), ref, rtol=0, atol=1e-12)  # IndexError before
    np.testing.assert_allclose(gaus_val(t, p.reshape(2, 3).T), ref, rtol=0, atol=1e-12)
    np.testing.assert_allclose(gaus_val(t, p[:3].reshape(3, 1)), gaus_val(t, p[:3]), rtol=0, atol=1e-12)
    np.testing.assert_allclose(gaus_val(t, p[:3].reshape(1, 3)), gaus_val(t, p[:3]), rtol=0, atol=1e-12)


# ---- Gaussian process denoisers (05-04, 05-12)

def test_gp_denoisers_zero_variances():
    n = 2500
    t = np.arange(n)
    pk = np.arange(100, n, 200)
    peaks = np.zeros(n)
    peaks[pk] = 1
    x = sum(np.exp(-((t - p) ** 2) / (2 * 5**2)) + 0.2 * np.exp(-((t - p - 60) ** 2) / (2 * 15**2)) for p in pk)
    par = {"BEAT_AVG_METHOD": "MEAN"}
    for f in (ecg_den_phase_domain_gp, ecg_den_time_domain_gp):
        # a flat second channel beside an active one (2500 NaN before)
        post, prior, _ = f(np.vstack([x + 0.05 * np.sin(0.37 * t), np.zeros(n)]), peaks, par)
        assert np.isfinite(post).all() and np.isfinite(prior).all()
        np.testing.assert_array_equal(post[1], 0)
        # a noise-free periodic record is returned unchanged between the first and last beats (the phase-domain
        # filter to the resolution of its phase bins)
        post, prior, n_var = f(x, peaks, par)
        assert np.isfinite(post).all()  # 540 and 1341 NaN before
        assert n_var == pytest.approx(0, abs=1e-20)
        tol = 1e-12 if f is ecg_den_time_domain_gp else 5e-3
        np.testing.assert_allclose(post[pk[0]:pk[-1]], x[pk[0]:pk[-1]], rtol=0, atol=tol)
        # params may be omitted (as in MATLAB since v5.1.0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            np.testing.assert_array_equal(f(x, peaks)[0], f(x, peaks, {})[0])


# ---- state-space generators (05-13)

def test_state_space_generators_first_sample():
    al = {"x": [1, 0.5], "y": [0.3], "z": [0.2, 0.1]}
    b = {"x": [0.1, 0.2], "y": [0.3], "z": [0.2, 0.4]}
    th = {"x": [0, 1], "y": [0.5], "z": [-1, 1]}
    ref = vcg_gen_direct_sum(1, 250, 1, al, b, th, 0)[0]
    one = vcg_gen_state_space(1, 250, 1, al, b, th, 0)[0]
    more = vcg_gen_state_space(5, 250, 1, al, b, th, 0)[0]
    for k in "xyz":
        assert one[k].shape == (1,)
        assert one[k][0] == pytest.approx(ref[k][0], abs=1e-12)  # 0 before
        assert more[k][0] == one[k][0]
    assert vcg_gen_stochastic(1, 250, 1, 0, al, 0, b, 0, th, 0, 0)[0]["x"][0] == pytest.approx(ref["x"][0], abs=1e-12)
    assert vcg_gen_abnormal(1, 250, 1, al, b, th, 0, np.ones((1, 1)), 0)[0]["x"][0] == pytest.approx(ref["x"][0], abs=1e-12)
    assert ecg_gen_stochastic(1, 250, 1, 0, al["x"], 0, b["x"], 0, th["x"], 0, 0)[0][0] == pytest.approx(ref["x"][0], abs=1e-12)
    # kernel vectors of mixed orientation (a size error in MATLAB before)
    mixed = {"x": np.array([[1], [0.5]]), "y": [0.3], "z": np.array([[0.2, 0.1]])}
    out = vcg_gen_state_space(50, 250, 1, mixed, b, th, 0)[0]
    ref50 = vcg_gen_state_space(50, 250, 1, al, b, th, 0)[0]
    for k in "xyz":
        np.testing.assert_array_equal(out[k], ref50[k])
