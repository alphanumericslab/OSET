"""Kalman filters: warnings for a user-given zero Q or R, and the initial values X0 and P0.

Maintainer's decisions (2026-12-21): with a zero Q the measurements only correct the initial
uncertainty P0 and with a zero R they are taken as exact, so a user-given all-zero Q or R warns (no error; a partly zero Q, the
defaults and the internal adaptation do not); X0 and P0 are inputs of every Kalman filter, a large
P0 being only the default. Defaults of 2026-12-21 ("fix them all as suggested"): the default P0 of
the notch, tf and ARMA filters is 1e4 times the signal power per state, independent of Q; the
default Q of the notch filters is 1e-4*max(abs(x))**2 (a variance); the default X0 of the
controller and corrected forms reproduces the first sample (tf) or the median (ARMA).
"""

import warnings

import numpy as np
import pytest
from scipy.signal import lfilter

from oset._compat import filtfilt, var
from oset.bss.deflation import deflation_pica_den_kf
from oset.ecg.denoising import ecg_den_ekf_smoother, ecg_den_smoothness_priors_kf
from oset.generic.filters import (
    arma_filter_kalman,
    lp_filter_kalman,
    notch_filter_kalman,
    notch_filter_kalman_adaptive,
    notch_filter_kalman_ar,
    smoothness_prior_filter_kalman,
    tf_filter_kalman,
)
from oset.generic.modeling import tvar_identify_kalman, tvar_identify_kalman_adaptive

pytestmark = pytest.mark.unit

FS = 500.0
_T = np.arange(1000) / FS
X = np.sin(2 * np.pi * 1.3 * _T) + 0.5 * np.sin(2 * np.pi * 50 * _T) + 0.3
AR2 = lfilter([1], [1, -1.5, 0.7], np.random.default_rng(0).standard_normal(600))


def _ekf_problem(n=1000):
    """A synthetic phase and three-kernel ECG, with the inputs of ecg_den_ekf_smoother."""
    t = np.arange(n) / FS
    w = 2 * np.pi * 1.2
    ph = np.angle(np.exp(1j * (w * t - np.pi)))
    prm = np.array([1.0, -0.2, 0.3, 0.1, 0.1, 0.3, 0.0, -0.3, 1.5])
    ecg = sum(prm[k] * np.exp(-np.angle(np.exp(1j * (ph - prm[6 + k]))) ** 2 / (2 * prm[3 + k] ** 2))
              for k in range(3))
    Y = np.vstack([ph, ecg + 0.05 * np.random.default_rng(1).standard_normal(n)])
    Q = np.diag(np.r_[(0.1 * prm[:3]) ** 2, np.full(6, 0.05 ** 2), 0.01, 0.01 ** 2])
    R = np.diag([1e-3, 0.05 ** 2])
    rest = (np.r_[prm, w, 0], np.zeros(2), np.r_[prm, w, FS], 0.5, None, 1, 1)
    return Y, Q, R, rest


_Y, _QE, _RE, _REST = _ekf_problem()

# name -> (call(Q, R), Q name, R name or None, a partly zero Q or None for a scalar Q). P0 = 1 where
# the default P0 was proportional to Q before 2026-12-21 (zero with Q = 0, the smoother singular).
CASES = {
    "notch_filter_kalman": (lambda Q, R: notch_filter_kalman(X, 50, FS, 0.2, Q, R, None, None, 1.0), "Q", "R",
                            None),
    "notch_filter_kalman_ar": (lambda Q, R: notch_filter_kalman_ar(X, 50, FS, 0.2, Q, R, None, None, 1.0), "Q",
                               "R", None),
    "notch_filter_kalman_adaptive": (lambda Q, R: notch_filter_kalman_adaptive(X, 50, FS, 0.2, Q, None, 1.0),
                                     "Qbar", None, None),
    "tf_filter_kalman": (lambda Q, R: tf_filter_kalman(X, [1], [1, -1.6, 0.8], Q, R, None, 50, None, None, 1.0),
                         "Q", "R", None),
    "arma_filter_kalman": (lambda Q, R: arma_filter_kalman(X, [1], [1, -1.6, 0.8], Q, R, None, 50, None, None,
                                                           None, 1.0), "q", "r", None),
    "tvar_identify_kalman": (lambda Q, R: tvar_identify_kalman(AR2, 2, [0, 0], 1e-5 if Q is None else Q, 1.0 if R is None else R,
                                             1.0, 1.0), "q", "R", None),
    "tvar_identify_kalman_adaptive": (lambda Q, R: tvar_identify_kalman_adaptive(AR2, 2, 1e-5 if Q is None else Q, R, None, 50),
                             "Q", "R", np.diag([1e-5, 0.0])),
    "smoothness_prior_filter_kalman": (lambda Q, R: smoothness_prior_filter_kalman(
        X, 0.01 if R is None else R, 2, Q, 0.9, True, 50, hinf=False), "Q", "R", None),
    "ecg_den_smoothness_priors_kf": (lambda Q, R: ecg_den_smoothness_priors_kf(
        X, 2, 0.01 if R is None else R, Q, 0.9, True, 50), "Q", "R", None),
    "ecg_den_ekf_smoother": (lambda Q, R: ecg_den_ekf_smoother(
        _Y, [-np.pi, 0], np.diag([4 * np.pi ** 2, 1]), _QE if Q is None else Q, _RE if R is None else R,
        *_REST), "Q", "R", np.diag(np.r_[np.diag(_QE)[:-1], 0.0])),
}


def _zero_noise_warnings(call):
    """Messages of the zero-Q/R warnings raised by call()."""
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        call()
    return [str(w.message) for w in rec if issubclass(w.category, UserWarning) and " noise) is zero, so the " in
            str(w.message)]


def _run_degenerate(call):
    """Run a filter with a zero Q or R: the warning comes first; the degenerate model may then make
    the smoother singular (numpy raises where MATLAB warns and returns Inf or NaN)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        try:
            call()
        except np.linalg.LinAlgError:
            pass


@pytest.mark.parametrize("fn", list(CASES))
def test_zero_noise_warning(fn):
    call, qname, rname, q_partly_zero = CASES[fn]
    q_zero = 0.0 if q_partly_zero is None else np.zeros_like(q_partly_zero)
    with pytest.warns(UserWarning, match=f"^{fn}: {qname} \\(process noise\\) is zero, so the states evolve"):
        _run_degenerate(lambda: call(q_zero, None))
    if rname is not None:
        r_zero = np.zeros((2, 2)) if fn == "ecg_den_ekf_smoother" else 0.0
        with pytest.warns(UserWarning, match=f"^{fn}: {rname} \\(observation noise\\) is zero, so the measurements are "):
            _run_degenerate(lambda: call(None, r_zero))
    assert _zero_noise_warnings(lambda: call(None, None)) == []  # defaults: no warning
    if q_partly_zero is not None:  # a partly zero Q: no warning
        assert _zero_noise_warnings(lambda: call(q_partly_zero, None)) == []


def test_zero_noise_warning_once_through_the_ecg_wrapper():
    """ecg_den_smoothness_priors_kf warns under its own name only (not twice)."""
    msgs = _zero_noise_warnings(lambda: _run_degenerate(
        lambda: ecg_den_smoothness_priors_kf(X, 2, 0.0, 0.0, 0.9, True, 50)))
    assert sorted(m.split(":")[0] for m in msgs) == ["ecg_den_smoothness_priors_kf"] * 2


def test_partly_zero_r_vector_does_not_warn():
    r = np.full(X.size, 0.1)
    r[:10] = 0.0
    assert _zero_noise_warnings(lambda: tf_filter_kalman(X, [1], [1, -1.6, 0.8], 1.0, r, None, 50)) == []
    assert _zero_noise_warnings(lambda: arma_filter_kalman(X, [1], [1, -1.6, 0.8], 1.0, r, None, 50)) == []


def _lp_defaults(y, fc):
    """Default X0 (in the units of y) and P0 of lp_filter_kalman, per channel."""
    k = np.sqrt(2) / 2
    c, s = np.cos(2 * np.pi * fc), np.sin(2 * np.pi * fc)
    alpha = (1 - k * c - np.sqrt(2 * k * (1 - c) - k ** 2 * s ** 2)) / (1 - k)
    X0, P0 = [], []
    for ch in np.atleast_2d(y):
        bw = filtfilt([1 - alpha], [1, -alpha], ch - np.mean(ch))
        X0.append(bw[0] + np.mean(ch))
        P0.append(1000 * var(bw))
    return np.array(X0), np.array(P0)


def _check_initial_values(run, explicit_default, other, first, rtol=0.0):
    """The explicit defaults reproduce the default output; other initial values change the start."""
    default = run({})
    same = run(explicit_default)
    for a, b in zip(default, same):
        np.testing.assert_allclose(b, a, rtol=rtol, atol=0)
    changed = run(other)
    assert not np.allclose(first(changed), first(default))


def test_initial_values_lp_filter_kalman():
    y = np.vstack([X, 2 * X + 1])
    X0, P0 = _lp_defaults(y, 0.02)
    run = lambda kw: lp_filter_kalman(y, 0.02, 100, 50, None, **kw)
    _check_initial_values(run, {"X0": X0, "P0": P0}, {"X0": 5.0, "P0": 1e-6}, lambda o: o[3][:, 0], rtol=1e-12)
    with pytest.raises(ValueError, match="X0"):
        lp_filter_kalman(y, 0.02, 100, 50, None, X0=[1, 2, 3])
    with pytest.raises(ValueError, match="P0"):
        lp_filter_kalman(y, 0.02, 100, 50, None, P0=[1, 2, 3])


@pytest.mark.parametrize("func", [notch_filter_kalman, notch_filter_kalman_ar, notch_filter_kalman_adaptive])
def test_initial_values_notch_filters(func):
    Q = 1e-4
    run = lambda kw: func(X, 50, FS, 0.2, Q, **kw)
    _check_initial_values(run, {"X0": [X[1], X[0]], "P0": 1e4 * np.mean(X ** 2) * np.eye(2)},
                          {"X0": [1.0, -1.0], "P0": np.eye(2)}, lambda o: o[0][:5])
    with pytest.raises(ValueError, match="X0"):
        func(X, 50, FS, 0.2, Q, X0=[1, 2, 3])
    with pytest.raises(ValueError, match="P0"):
        func(X, 50, FS, 0.2, Q, P0=np.eye(3))


@pytest.mark.parametrize("mode", ["obsvr", "contr"])
def test_initial_values_tf_filter_kalman(mode):
    run = lambda kw: tf_filter_kalman(X, [1], [1, -1.6, 0.8], 1.0, 0.5, None, 50, mode, **kw)
    X0 = [X[0], 0.0] if mode == "obsvr" else [0.0, X[0]]  # pinv(H) x[0]: H = [1, 0], b = [0, 1]
    _check_initial_values(run, {"X0": X0, "P0": 1e4 * np.mean(X ** 2) * np.eye(2)},
                          {"X0": [3.0, 3.0], "P0": 1e-6}, lambda o: o[0][:5])
    with pytest.raises(ValueError, match="X0"):
        run({"X0": [1, 2, 3]})
    with pytest.raises(ValueError, match="P0"):
        run({"P0": np.eye(3)})


@pytest.mark.parametrize("mode", ["observer", "controller", "corrected"])
def test_initial_values_arma_filter_kalman(mode):
    q = 0.5
    run = lambda kw: arma_filter_kalman(X, [1], [1, -1.6, 0.8], q, 0.25, None, 50, mode, None, **kw)
    h = np.array([1.6, -0.8])  # H of the corrected form, -a[1:]
    X0 = {"observer": [np.median(X), 0.0], "controller": [0.0, np.median(X)],
          "corrected": h * (np.median(X) / (h @ h))}[mode]  # pinv(H) median(X)
    _check_initial_values(run, {"X0": X0, "P0": 1e4 * np.mean(X ** 2) * np.eye(2)},
                          {"X0": [3.0, 3.0], "P0": 1e-6}, lambda o: o[1][:5])
    with pytest.raises(ValueError, match="X0"):
        run({"X0": [1, 2, 3]})
    with pytest.raises(ValueError, match="P0"):
        run({"P0": np.eye(3)})


def test_initial_values_tvar_identify_kalman():
    """x0 and p0 are required; p0 may be a matrix (equal to the scalar times the identity)."""
    a = tvar_identify_kalman(AR2, 2, [0, 0], 1e-5, 1.0, 10.0, 1.0)
    b = tvar_identify_kalman(AR2, 2, [0, 0], 1e-5, 1.0, 10.0 * np.eye(2), 1.0)
    c = tvar_identify_kalman(AR2, 2, [-1.0, 0.5], 1e-5, 1.0, 1e-4, 1.0)
    for u, v in zip(a, b):
        np.testing.assert_array_equal(v, u)
    assert not np.allclose(c[0][:, :5], a[0][:, :5])
    with pytest.raises(ValueError, match="x0"):
        tvar_identify_kalman(AR2, 2, [0, 0, 0], 1e-5, 1.0, 1.0, 1.0)
    with pytest.raises(ValueError, match="p0"):
        tvar_identify_kalman(AR2, 2, [0, 0], 1e-5, 1.0, np.eye(3), 1.0)


def test_initial_values_tvar_identify_kalman_adaptive():
    run = lambda kw: tvar_identify_kalman_adaptive(AR2, 2, 1e-5, 1.0, None, 50, **kw)
    _check_initial_values(run, {"X0": [0.0, 0.0], "P0": 1e4 * 2 ** 2}, {"X0": [-1.0, 0.5], "P0": 1e-4},
                          lambda o: o[1][:, :5])


@pytest.mark.parametrize("func", [smoothness_prior_filter_kalman, ecg_den_smoothness_priors_kf])
def test_initial_values_smoothness_priors(func):
    if func is smoothness_prior_filter_kalman:
        run = lambda kw: func(X, 0.01, 2, 1e-5, 0.9, True, 50, hinf=False, **kw)
    else:
        run = lambda kw: func(X, 2, 0.01, 1e-5, 0.9, True, 50, **kw)
    _check_initial_values(run, {"X0": [X[0], -X[0]], "P0": 1e4 * np.mean(X ** 2) * np.eye(2)},
                          {"X0": [3.0, 3.0], "P0": 1e-6}, lambda o: o[0][:5])


def test_initial_values_ecg_den_ekf_smoother():
    """X0 and P0 are required inputs; a different start changes the first estimates."""
    a = ecg_den_ekf_smoother(_Y, [-np.pi, 0], np.diag([4 * np.pi ** 2, 1]), _QE, _RE, *_REST)
    b = ecg_den_ekf_smoother(_Y, [-np.pi, 2.0], np.diag([1e-6, 1e-6]), _QE, _RE, *_REST)
    assert not np.allclose(b[0][1, :5], a[0][1, :5])


@pytest.mark.filterwarnings("ignore:ecg_beat_fitter_gmm_auto_segments")  # the synthetic beat has 3 kernels
def test_initial_values_periodic_deflation_kf():
    """X0 and P0 of the extended Kalman smoother. The default P0 depends on the component of each
    iteration, so only the explicit default X0 is compared with the default output."""
    Y = _ekf_problem(4000)[0]  # 4 s: about 10 beats
    xm = np.vstack([Y[1], 0.5 * Y[1] + 0.1 * np.random.default_rng(2).standard_normal(Y.shape[1])])
    peaks = np.zeros(Y.shape[1])
    peaks[np.flatnonzero(np.diff(np.r_[Y[0, 0], Y[0]]) < -np.pi)] = 1
    run = lambda kw: deflation_pica_den_kf(xm, 1, peaks, 100, 0.7, FS, "auto", 0.5, 0.5, **kw)
    _check_initial_values(run, {"X0": [-np.pi, 0.0]}, {"X0": [0.0, 5.0], "P0": np.diag([1e-6, 1e-6])},
                          lambda o: o[0][:, :5])
    with pytest.raises(ValueError, match="X0"):
        run({"X0": [1, 2, 3]})
    with pytest.raises(ValueError, match="P0"):
        run({"P0": np.eye(3)})


# ---- Defaults of 2026-12-21 (P0 independent of Q, notch Q in amplitude^2, X0 of the first sample)

_TS = np.arange(1000) / FS
SINE = 0.5 * np.sin(2 * np.pi * 50 * _TS + 0.3)
NOISE = 0.05 * np.random.default_rng(3).standard_normal(1000)


def _min_eig(P):
    return min(np.linalg.eigvalsh((P[:, :, k] + P[:, :, k].T) / 2).min() for k in range(P.shape[2]))


@pytest.mark.parametrize("func", [notch_filter_kalman, notch_filter_kalman_ar, notch_filter_kalman_adaptive])
def test_default_p0_q_zero_notch_filters_move(func):
    """Q = 0 with the default P0: the filter fits the interference (a deterministic sinusoid) and the
    smoother is regular (before: P0 = 1000*Q or 2*Qbar = 0, a frozen filter and a singular smoother)."""
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", f"{func.__name__}: Q")
        warnings.simplefilter("error", RuntimeWarning)
        out = func(SINE + NOISE, 50, FS, 0.2, 0.0)
    assert np.all(np.isfinite(out[1]))
    assert np.sqrt(np.mean((out[1] - NOISE) ** 2)) < 0.02  # the 0.5 amplitude sinusoid is removed
    assert _min_eig(out[2][:, :, 1:]) > 0


@pytest.mark.parametrize("mode", ["obsvr", "contr"])
def test_default_p0_q_zero_tf_filter_kalman_moves(mode):
    """Q = 0 with the default P0: the first gain is not zero and the smoother is regular."""
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "tf_filter_kalman: Q")
        warnings.simplefilter("error", RuntimeWarning)
        out = tf_filter_kalman(AR2[:200], [1, 0.5], [1, -1.5, 0.7], 0.0, 1.0, None, 50, mode)
    assert np.linalg.norm(out[5][:, 0]) > 0.5  # gain near 1 at the first sample
    assert np.all(np.isfinite(out[1]))
    assert _min_eig(out[2]) > 0


@pytest.mark.parametrize("mode", ["observer", "controller", "corrected"])
def test_default_p0_q_zero_arma_filter_kalman_moves(mode):
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "arma_filter_kalman: q")
        warnings.simplefilter("error", RuntimeWarning)
        out = arma_filter_kalman(AR2[:200], [1, 0.5], [1, -1.5, 0.7], 0.0, 1.0, None, 50, mode)
    assert np.linalg.norm(out[6][:, 0]) > 0.5
    assert np.all(np.isfinite(out[2]))
    assert _min_eig(out[3]) > 0


@pytest.mark.parametrize("q", [1e-4, 1e-2])
def test_default_p0_does_not_depend_on_q(q):
    """The first a priori covariance is the default P0: 1e4 times the signal power per state (the
    power over b'b in the controller form), the same for two values of Q."""
    pw = np.mean(X ** 2)
    b = np.array([1.0, 0.5])
    bb = b @ b
    a = [1, -1.6, 0.8]
    expected = [
        (notch_filter_kalman(X, 50, FS, 0.2, q)[2], pw),
        (notch_filter_kalman_ar(X, 50, FS, 0.2, q)[2], pw),
        (notch_filter_kalman_adaptive(X, 50, FS, 0.2, q)[2], pw),
        (tf_filter_kalman(X, b, a, q, 0.5, None, 50, "obsvr")[2], pw),
        (tf_filter_kalman(X, b, a, q, 0.5, None, 50, "contr")[2], pw / bb),
        (arma_filter_kalman(X, b, a, q, 0.5, None, 50, "observer")[3], pw),
        (arma_filter_kalman(X, b, a, q, 0.5, None, 50, "controller")[3], pw / bb),
        (arma_filter_kalman(X, b, a, q, 0.5, None, 50, "corrected")[3], pw),
    ]
    for P, p in expected:
        np.testing.assert_allclose(P[:, :, 0], 1e4 * p * np.eye(2), rtol=1e-12)


@pytest.mark.parametrize("func", [notch_filter_kalman, notch_filter_kalman_ar])
def test_notch_default_q_scales_with_amplitude_squared(func):
    """Default Q = 1e-4*max(abs(x))**2, R = var(x) and P0 all scale with the squared amplitude, so
    the outputs scale linearly with the input (before, Q scaled with the amplitude)."""
    y1, y2 = func(X, 50, FS, 0.2)[:2]
    for c in (1e-3, 1e3):
        z1, z2 = func(c * X, 50, FS, 0.2)[:2]
        np.testing.assert_allclose(z1, c * y1, rtol=1e-9, atol=1e-9 * c)
        np.testing.assert_allclose(z2, c * y2, rtol=1e-9, atol=1e-9 * c)


def test_notch_adaptive_default_qbar():
    """notch_filter_kalman_adaptive: default Qbar = 1e-6*var(x); with defaults='legacy' (fixed unit
    observation variance, not scale-invariant) 1e-4*max(abs(x))**2, checked directly."""
    y = notch_filter_kalman_adaptive(X, 50, FS, 0.2)[:2]
    z = notch_filter_kalman_adaptive(X, 50, FS, 0.2, 1e-6 * np.var(X, ddof=1))[:2]
    for u, v in zip(y, z):
        np.testing.assert_array_equal(v, u)
    y = notch_filter_kalman_adaptive(X, 50, FS, 0.2, defaults="legacy")[:2]
    z = notch_filter_kalman_adaptive(X, 50, FS, 0.2, 1e-4 * np.max(np.abs(X)) ** 2, defaults="legacy")[:2]
    for u, v in zip(y, z):
        np.testing.assert_array_equal(v, u)


@pytest.mark.parametrize("b", [[1.0], [1.0, 0.5]])
def test_default_x0_reproduces_the_first_sample(b):
    """tf_filter_kalman: H X0 = x[0], so the first innovation is zero in both forms;
    arma_filter_kalman: H X0 = median(y), the first one-step prediction, in every form."""
    x = AR2 + 3
    for mode in ("obsvr", "contr"):
        innovations = tf_filter_kalman(x, b, [1, -1.5, 0.7], 1.0, 0.5, None, 50, mode)[6]
        assert abs(innovations[0]) < 1e-12 * abs(x[0])
    for mode in ("observer", "controller", "corrected"):
        y_prior = arma_filter_kalman(x, b, [1, -1.5, 0.7], 1.0, 0.5, None, 50, mode)[0]
        np.testing.assert_allclose(y_prior[0], np.median(x), rtol=1e-12)
