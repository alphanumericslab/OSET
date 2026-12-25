"""Unit tests of fusion_blue, fusion_blue_fit and fusion_blue_load: the BLUE weights against the closed form, the
non-negativity constraint, the tie order, the degenerate fallback, unusable variances, the outlier gate, the
vectorised form, and the fit with its schema and strict loader.
"""

import json
import warnings

import numpy as np
import pytest

from oset.generic.statistics import (
    FusionCalibrationError,
    fusion_blue,
    fusion_blue_fit,
    fusion_blue_load,
)
from oset.generic.statistics._fusion_blue_common import WEIGHT_EPS, _blue_weights

pytestmark = pytest.mark.unit

TOL = 1e-12     # unitless: agreement of the weights with the closed form


def _cal(S, bias=None, names=None):
    """The run-time part of a calibration (method_names, bias, cov)."""
    S = np.asarray(S, dtype=float)
    m = S.shape[0]
    return {"method_names": names or [chr(ord("a") + j) for j in range(m)],
            "bias": [0.0] * m if bias is None else list(bias), "cov": S.tolist()}


def _closed_form(S):
    """Unconstrained BLUE weights S^-1 1 / (1' S^-1 1) and fused variance 1 / (1' S^-1 1)."""
    a = np.linalg.solve(S, np.ones(S.shape[0]))
    return a / a.sum(), 1.0 / a.sum()


@pytest.mark.parametrize("S", [
    [[4.0, 1.0], [1.0, 9.0]],
    [[4.0, 1.0, 0.5], [1.0, 9.0, -1.0], [0.5, -1.0, 16.0]],
])
def test_known_answer_against_closed_form(S):
    S = np.asarray(S)
    bias = np.arange(S.shape[0], dtype=float)            # units: 0, 1, 2
    x = np.array([10.0, 12.0, 9.0])[:S.shape[0]]
    w0, v0 = _closed_form(S)
    assert np.all(w0 > 0)                                # every unconstrained weight is positive here
    est, w, info = fusion_blue(x, _cal(S, bias))
    assert np.allclose(w, w0, rtol=0, atol=TOL) and info["variance"] == pytest.approx(v0, rel=TOL)
    assert est == pytest.approx(float(w0 @ (x - bias)), rel=TOL)
    assert info["used"].all() and info["events"] == []


def test_diagonal_is_inverse_variance():
    var = np.array([1.0, 4.0, 16.0])
    _, w, info = fusion_blue([0.0, 0.0, 0.0], _cal(np.diag(var)))
    assert np.allclose(w, (1 / var) / np.sum(1 / var), rtol=0, atol=TOL)
    assert info["variance"] == pytest.approx(1 / np.sum(1 / var))


def test_weights_are_non_negative():
    # var 1 and 4 with correlation 0.9: the unconstrained weight of b is negative (S^-1 1 ~ [2.2, -0.8])
    S = np.array([[1.0, 1.8], [1.8, 4.0]])
    assert _closed_form(S)[0][1] < 0
    est, w, info = fusion_blue([5.0, 50.0], _cal(S))
    assert list(w) == [1.0, 0.0] and est == 5.0 and info["variance"] == 1.0
    assert info["used"].all()                            # b is used, with weight 0


def test_tie_order():
    # perfectly correlated equal methods (singular pair): the singletons tie and the first position wins
    assert _blue_weights([[1.0, 1.0], [1.0, 1.0]]) == ({0: 1.0, 1: 0.0}, 1.0)
    # b smaller by less than WEIGHT_EPS relative to the best is a tie (a kept); by more, b wins
    small = WEIGHT_EPS / 2
    assert _blue_weights([[1.0, 1.0], [1.0, 1.0 - small]])[0] == {0: 1.0, 1: 0.0}
    assert _blue_weights([[1.0, 1.0], [1.0, 1.0 - 1e-6]])[0] == {0: 0.0, 1: 1.0}
    # within a size, the lexicographic order of the positions: {b, c} and {a, c} tie, {a, b} is singular
    S = np.array([[1.0, 1.0, 0.0], [1.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    w, v = _blue_weights(S)
    assert w == {0: 0.5, 1: 0.0, 2: 0.5} and v == 0.5


def test_tie_rule_is_relative():
    # the same relative margin decides at any scale of the variances: a tie at 1 units^2 is a tie at 1e-8 and 1e8
    for scale in (1e-8, 1.0, 1e8):
        assert _blue_weights(scale * np.array([[1.0, 1.0], [1.0, 1.0 - WEIGHT_EPS / 2]]))[0] == {0: 1.0, 1: 0.0}
        assert _blue_weights(scale * np.array([[1.0, 1.0], [1.0, 1.0 - 1e-6]]))[0] == {0: 0.0, 1: 1.0}


def test_same_weights_in_seconds_and_milliseconds():
    # the review's example (item 150): S = sigma^2 [[1, rho], [rho, 1]] with rho = 1 - 1e-6 and x = (0.100, 0.102) s.
    # The pair's variance sigma^2 (1 + rho) / 2 is below a singleton's by sigma^2 (1 - rho) / 2 = 5e-13 s^2 at sigma
    # = 1 ms, under an absolute 1e-12 but far over it in ms^2 (5e-7): only a relative tie test gives one answer.
    rho = 1.0 - 1e-6
    R = np.array([[1.0, rho], [rho, 1.0]])
    sigma_s, ms_per_s = 1e-3, 1e3                       # s; ms per s
    x_s = np.array([0.100, 0.102])                      # s
    est_s, w_s, info_s = fusion_blue(x_s, _cal(sigma_s ** 2 * R))
    est_ms, w_ms, info_ms = fusion_blue(x_s * ms_per_s, _cal((sigma_s * ms_per_s) ** 2 * R))
    # S is near singular (condition number about 2 / (1 - rho) = 2e6), so the solves agree to about 2e6 * 2.2e-16
    cond_tol = 1e-9                                     # unitless
    assert np.allclose(w_s, [0.5, 0.5], rtol=0, atol=cond_tol)
    assert np.allclose(w_s, w_ms, rtol=0, atol=cond_tol)
    assert est_ms == pytest.approx(est_s * ms_per_s, rel=cond_tol)
    assert info_ms["variance"] == pytest.approx(info_s["variance"] * ms_per_s ** 2, rel=cond_tol)


def test_degenerate_fallback(monkeypatch):
    # variances so small that 1 / var overflows: the LU solve fails, the bordered (KKT) solve of the scaled subset
    # gives the BLUE weights (inverse-variance 1/2 : 1 : 1), the variance recomputed from them (subnormal: coarse)
    tiny = 1e-320                                        # units^2: subnormal, 1 / tiny is inf
    S = np.diag([2 * tiny, tiny, tiny])
    est, w, info = fusion_blue([1.0, 2.0, 3.0], _cal(S))
    assert np.allclose(w, [0.2, 0.4, 0.4], rtol=0, atol=TOL) and est == pytest.approx(2.2, rel=TOL)
    assert info["variance"] == pytest.approx(0.4 * tiny, rel=1e-2)
    # no subset solvable: the smallest variance (the first on a tie) gets weight 1
    import oset.generic.statistics._fusion_blue_common as common
    monkeypatch.setattr(common, "_subset_weights", lambda Ss: None)
    assert _blue_weights(np.diag([2.0, 1.0, 1.0])) == ({0: 0.0, 1: 1.0, 2: 0.0}, 1.0)
    # no usable variance at all: nothing to weight
    w, v = _blue_weights(np.diag([np.nan, 0.0]))
    assert w == {} and np.isnan(v)


def _fit_errors(*columns):
    """A calibration fitted (covariance mode) from error columns."""
    return fusion_blue_fit(np.column_stack(columns), [chr(ord("a") + j) for j in range(len(columns))])


E_PM = np.tile([-1.0, 1.0], 20)                          # units: errors -1, +1, ... (n = 40)


def test_singular_negative_correlation_has_zero_variance():
    # the review's example (item 04): errors e and -e, a singular positive semidefinite covariance (40/39 [[1, -1],
    # [-1, 1]]); the equal weights cancel the errors: estimate 12, variance 0 (not the first method alone)
    cal = _fit_errors(E_PM, -E_PM)
    est, w, info = fusion_blue([10.0, 14.0], cal)
    assert est == pytest.approx(12.0, rel=TOL) and np.allclose(w, [0.5, 0.5], rtol=0, atol=TOL)
    assert info["variance"] == pytest.approx(0.0, abs=TOL)
    # unequal scales: e and -2 e cancel with weights 2/3 and 1/3
    est, w, info = fusion_blue([10.0, 13.0], _fit_errors(E_PM, -2 * E_PM))
    assert np.allclose(w, [2 / 3, 1 / 3], rtol=0, atol=TOL) and est == pytest.approx(11.0, rel=TOL)
    assert info["variance"] == pytest.approx(0.0, abs=TOL)


def test_singular_positive_correlation_keeps_a_singleton():
    # errors e and e: every combination has the same variance, the first method wins the tie; errors e and 2 e: the
    # zero-variance combination (2, -1) extrapolates, so the non-negative optimum is the first method alone
    v = float(np.cov(E_PM))
    for cols in ((E_PM, E_PM), (E_PM, 2 * E_PM)):
        est, w, info = fusion_blue([10.0, 14.0], _fit_errors(*cols))
        assert list(w) == [1.0, 0.0] and est == 10.0 and info["variance"] == pytest.approx(v, rel=TOL)


@pytest.mark.parametrize("delta", [1e-4, 1e-8, 1e-12])
def test_near_singular_perturbation_is_continuous(delta):
    # S = [[1, -1 + delta], [-1 + delta, 1]] (units^2): weights (0.5, 0.5), variance delta / 2 -> the singular limit
    S = np.array([[1.0, -1.0 + delta], [-1.0 + delta, 1.0]])
    w, v = _blue_weights(S)
    assert w[0] == pytest.approx(0.5, abs=1e-6) and w[1] == pytest.approx(0.5, abs=1e-6)
    assert v == pytest.approx(delta / 2, rel=1e-3, abs=1e-15)
    w, v = _blue_weights(np.array([[1.0, -1.0], [-1.0, 1.0]]))
    assert w[0] == pytest.approx(0.5, abs=TOL) and w[1] == pytest.approx(0.5, abs=TOL) and v == pytest.approx(0, abs=TOL)


def test_singular_permutation_missing_methods_and_units():
    # a third, independent method: permuting the methods permutes the weights; a missing value leaves the cancelling
    # pair; the same data in other units (x 1000) give the same weights and the scaled estimate and variance
    e = np.tile([-1.0, 1.0], 100)                       # units: 200 records, enough for the covariance mode
    noise = np.random.default_rng(0).standard_normal(e.size)
    E = np.column_stack([e, -e, noise])
    x = np.array([10.0, 14.0, 11.0])
    cal = fusion_blue_fit(E, ["a", "b", "c"])
    assert cal["mode"] == "covariance"
    est, w, info = fusion_blue(x, cal)
    assert np.allclose(w, [0.5, 0.5, 0.0], rtol=0, atol=TOL) and est == pytest.approx(12.0, rel=TOL)
    assert info["variance"] == pytest.approx(0.0, abs=TOL)
    perm = [2, 0, 1]
    est_p, w_p, _ = fusion_blue(x[perm], fusion_blue_fit(E[:, perm], ["c", "a", "b"]))
    assert np.allclose(w_p, w[perm], rtol=0, atol=TOL) and est_p == pytest.approx(est, rel=TOL)
    est_m, w_m, info_m = fusion_blue([10.0, 14.0, np.nan], fusion_blue_fit(E, ["a", "b", "c"]))
    assert np.allclose(w_m, [0.5, 0.5, 0.0], rtol=0, atol=TOL) and est_m == pytest.approx(12.0, rel=TOL)
    assert not info_m["used"][2]
    k = 1000.0                                          # e.g. s -> ms
    est_k, w_k, info_k = fusion_blue(k * x, fusion_blue_fit(k * E, ["a", "b", "c"]))
    assert np.allclose(w_k, w, rtol=0, atol=TOL) and est_k == pytest.approx(k * est, rel=TOL)
    assert info_k["variance"] == pytest.approx(0.0, abs=TOL * k ** 2)


@pytest.mark.parametrize("bad", [0.0, np.nan, np.inf, -1.0])
def test_unusable_variance_is_left_out(bad):
    # a, b, c = 100 with variances 25, 25 and an unusable one: c is left out of both the selection and the weights
    est, w, info = fusion_blue([100.0, 100.0, 100.0], _cal(np.diag([25.0, 25.0, bad])))
    assert est == 100.0 and list(w) == [0.5, 0.5, 0.0]
    assert list(info["present"]) == [True, True, False] and list(info["used"]) == [True, True, False]


def test_unusable_variance_does_not_count_for_the_gate():
    # with c unusable only two methods are present: the gate (3 methods) does not apply, a 100 off is kept
    cal = _cal(np.diag([25.0, 25.0, 0.0]))
    est, _w, info = fusion_blue([0.0, 100.0, 0.0], cal, gate=40.0)
    assert est == 50.0 and not info["gated"].any()


def test_nan_bias_or_value_is_not_present():
    cal = _cal(np.eye(3), bias=[0.0, np.nan, None])
    est, w, info = fusion_blue([1.0, 2.0, 3.0], cal)
    assert est == 1.0 and list(info["present"]) == [True, False, False]
    est, w, info = fusion_blue([np.nan, np.nan, np.nan], _cal(np.eye(3)))
    assert np.isnan(est) and not w.any() and np.isnan(info["variance"]) and info["events"] == []


def test_gate_on_and_off():
    cal = _cal(np.eye(3))
    off, w_off, _ = fusion_blue([0.0, 1.0, 100.0], cal)
    assert off == pytest.approx(101.0 / 3) and np.all(w_off > 0)
    on, w_on, info = fusion_blue([0.0, 1.0, 100.0], cal, gate=40.0)
    assert on == 0.5 and list(info["gated"]) == [False, False, True] and w_on[2] == 0.0
    # with fewer methods than gate_min_methods the gate does not apply
    two, _, info = fusion_blue([0.0, 1.0, 100.0], cal, gate=40.0, gate_min_methods=4)
    assert two == off and not info["gated"].any()
    # the gate is on the bias-corrected estimates: a 100 bias brings c back
    back, _, info = fusion_blue([0.0, 1.0, 100.0], _cal(np.eye(3), bias=[0.0, 0.0, 100.0]), gate=40.0)
    assert not info["gated"].any() and back == pytest.approx(1.0 / 3)


def test_all_gated_out_is_not_estimated():
    # two pairs 100 apart: every method is more than 40 from the median
    est, w, info = fusion_blue([0.0, 1.0, 100.0, 101.0], _cal(np.eye(4)), gate=40.0)
    assert np.isnan(est) and not w.any() and info["gated"].all() and info["events"] == ["all methods gated out"]


def test_vectorised_equals_looped():
    rng = np.random.default_rng(7)
    A = rng.standard_normal((4, 4))
    cal = _cal(A @ A.T + 0.5 * np.eye(4), bias=rng.standard_normal(4))
    X = 10.0 * rng.standard_normal((300, 4))
    X[rng.random(X.shape) < 0.2] = np.nan
    X[::17, 2] += 300.0                                  # outliers for the gate
    est, W, info = fusion_blue(X, cal, gate=40.0)
    assert est.shape == (300,) and W.shape == X.shape
    for i in range(X.shape[0]):
        e1, w1, i1 = fusion_blue(X[i], cal, gate=40.0)
        assert np.array_equal([e1], est[i:i + 1], equal_nan=True) and np.array_equal(w1, W[i])
        assert np.array_equal(i1["used"], info["used"][i]) and i1["events"] == info["events"][i]


def test_values_and_calibration_are_checked():
    cal = _cal(np.eye(2))
    with pytest.raises(ValueError, match="columns"):
        fusion_blue([1.0, 2.0, 3.0], cal)
    with pytest.raises(FusionCalibrationError, match="cov"):
        fusion_blue([1.0, 2.0], {**cal, "cov": [[1.0]]})
    with pytest.raises(FusionCalibrationError, match="method_names"):
        fusion_blue([1.0, 2.0], {**cal, "method_names": ["a", "a"]})
    assert issubclass(FusionCalibrationError, ValueError)


# ------------------------------------------------------------------------------------------------- the fit
def _errors(n, seed=3):
    """Correlated errors of three methods on n records, with missing values and one outlying record."""
    rng = np.random.default_rng(seed)
    common = 6.0 * rng.standard_normal(n)
    E = np.column_stack([2.0 + common + 3.0 * rng.standard_normal(n), -4.0 + 0.5 * common + 5.0 * rng.standard_normal(n),
                         1.0 + 8.0 * rng.standard_normal(n)])
    E[::7, 1] = np.nan
    E[0, 2] = 200.0                                      # an outlier, trimmed from the covariance
    return E


def test_fit_robust_bias_sd_and_trimming():
    E = _errors(200)
    cal = fusion_blue_fit(E, ["a", "b", "c"])
    for j in range(3):
        e = E[np.isfinite(E[:, j]), j]
        assert cal["bias"][j] == np.median(e)
        assert cal["sd"][j] == 1.4826 * np.median(np.abs(e - np.median(e)))
    full = np.isfinite(E).all(axis=1)
    keep = full & np.all(np.abs(E - cal["bias"]) <= 3.0 * np.asarray(cal["sd"]), axis=1)
    assert not keep[0] and cal["n_covariance"] == keep.sum() < full.sum()
    assert cal["mode"] == "covariance" and np.array_equal(cal["cov"], np.cov(E[keep].T))
    assert cal["n_records"] == [200, 200 - len(range(0, 200, 7)), 200] and cal["n_needed"] == 60
    # a wider trim keeps the outlier
    assert fusion_blue_fit(E, ["a", "b", "c"], trim_sd=100.0)["n_covariance"] == full.sum()


def test_fit_univariate_fallback():
    E = _errors(40)                                      # 40 records < 10 x 6 entries
    cal = fusion_blue_fit(E, ["a", "b", "c"])
    assert cal["mode"] == "univariate" and np.array_equal(cal["cov"], np.diag(np.square(cal["sd"])))
    assert fusion_blue_fit(E, ["a", "b", "c"], min_records_per_entry=1)["mode"] == "covariance"
    one = fusion_blue_fit(E[:, :1], ["a"])
    assert one["mode"] == "univariate" and one["cov"] == [[one["sd"][0] ** 2]]


def test_fit_sd_floor():
    E = np.column_stack([np.zeros(100), np.r_[np.zeros(99), 1.0]])   # constant errors: robust SD 0
    with pytest.warns(UserWarning, match="robust SD 0"):
        raw = fusion_blue_fit(E, ["a", "b"])
    assert raw["sd"] == [0.0, 0.0] and raw["sd_floor"] is None
    floor = 2.0 / np.sqrt(6)                             # units: the sampling floor of a 2-unit grid
    cal = fusion_blue_fit(E, ["a", "b"], sd_floor=floor)
    assert cal["sd"] == [floor, floor] and cal["sd_floor"] == floor
    assert np.all(np.diag(cal["cov"]) >= floor ** 2)
    # an unfloored zero variance is not used by the fusion
    with pytest.warns(UserWarning, match="method a: robust SD 0"):
        one = fusion_blue_fit(E[:, :1], ["a"])
    est, w, _ = fusion_blue([3.0], one)
    assert np.isnan(est) and not w.any()


def test_fit_method_without_values():
    E = _errors(200)
    E[:, 2] = np.nan
    cal = fusion_blue_fit(E, ["a", "b", "c"])
    assert cal["bias"][2] is None and cal["sd"][2] is None and cal["mode"] == "univariate"
    est, _w, info = fusion_blue([1.0, 2.0, 3.0], cal)
    assert not info["present"][2] and np.isfinite(est)


def test_schema_round_trip(tmp_path):
    cal = fusion_blue_fit(_errors(200), ["a", "b", "c"], sd_floor=0.5, quantity="qrs_onset", units="ms",
                          reference="annotator 1", provenance={"dataset": "synthetic", "split": "all"})
    assert cal["provenance"] == {"dataset": "synthetic", "split": "all", "oset_commit": None}
    path = tmp_path / "cal.json"
    path.write_text(json.dumps(cal, allow_nan=False))      # plain JSON: no NaN
    back = fusion_blue_load(path)
    assert back == cal and fusion_blue_load(str(path)) == cal
    x = np.array([[1.0, 2.0, np.nan], [0.0, -3.0, 4.0]])
    assert np.array_equal(fusion_blue(x, back)[0], fusion_blue(x, cal)[0])
    copy = fusion_blue_load(cal)
    copy["bias"][0] = 99.0
    assert cal["bias"][0] != 99.0                        # a deep copy


def _bad(cal, **change):
    out = json.loads(json.dumps(cal))
    for k, v in change.items():
        if v is KeyError:
            del out[k]
        else:
            out[k] = v
    return out


@pytest.mark.parametrize("change,match", [
    ({"mode": KeyError}, "missing keys"),
    ({"extra": 1}, "unknown keys"),
    ({"schema_version": 2}, "schema_version"),
    ({"schema_version": True}, "schema_version"),
    ({"mode": "full"}, "mode"),
    ({"units": 3}, "units"),
    ({"bias": [0.0, 1.0]}, "bias"),
    ({"sd": [1.0, -1.0, 1.0]}, "negative"),
    ({"cov": [[1.0, 0.5, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]}, "symmetric"),
    ({"cov": [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]}, "negative"),
    ({"n_records": [1, 2]}, "n_records"),
    ({"n_needed": -1}, "n_needed"),
    ({"trim_sd": 0}, "trim_sd"),
    ({"sd_floor": "x"}, "sd_floor"),
    ({"provenance": {"dataset": None}}, "provenance"),
    ({"method_names": ["a", "b", 3]}, "method_names"),
])
def test_loader_is_strict(change, match):
    cal = fusion_blue_fit(_errors(200), ["a", "b", "c"])
    with pytest.raises(FusionCalibrationError, match=match):
        fusion_blue_load(_bad(cal, **change))


def test_loader_univariate_needs_a_diagonal(tmp_path):
    cal = fusion_blue_fit(_errors(40), ["a", "b", "c"])
    cal["cov"][0][1] = cal["cov"][1][0] = 1.0
    with pytest.raises(FusionCalibrationError, match="must have a diagonal cov"):
        fusion_blue_load(cal)
    path = tmp_path / "bad.json"
    path.write_text("{not json")
    with pytest.raises(FusionCalibrationError, match="JSON"):
        fusion_blue_load(path)
    with pytest.raises(FusionCalibrationError):
        fusion_blue_load(42)


def test_fit_arguments_are_checked():
    E = _errors(50)
    with pytest.raises(ValueError, match="columns"):
        fusion_blue_fit(E, ["a", "b"])
    with pytest.raises(ValueError, match="distinct"):
        fusion_blue_fit(E, ["a", "a", "b"])
    with pytest.raises(ValueError, match="trim_sd"):
        fusion_blue_fit(E, ["a", "b", "c"], trim_sd=0)
    with pytest.raises(ValueError, match="sd_floor"):
        fusion_blue_fit(E, ["a", "b", "c"], sd_floor=-1)
    with pytest.raises(ValueError, match="provenance"):
        fusion_blue_fit(E, ["a", "b", "c"], provenance={"who": "me"})


def test_loader_refuses_nan_covariance_between_usable_methods():
    # the fit never writes a NaN covariance between two methods of usable variance: such a calibration is invalid
    cal = fusion_blue_fit(_errors(200), ["a", "b", "c"])
    cal["cov"][0][1] = cal["cov"][1][0] = None
    with pytest.raises(FusionCalibrationError, match="not finite"):
        fusion_blue_load(cal)
    # fusion_blue makes the same check on a hand-built calibration
    with pytest.raises(FusionCalibrationError, match="not finite"):
        fusion_blue([1.0, 2.0, 3.0], cal)
    # the covariances of a method without a usable variance are not checked
    hand = _cal([[1.0, np.nan], [np.nan, 0.0]])
    assert fusion_blue([1.0, 2.0], hand)[0] == 1.0


# ------------------------------------------------------------------------------------------------- review batch 13
def test_fit_needs_records_for_the_covariance():
    # 151: min_records_per_entry must be an integer >= 1; the covariance needs max(need, m + 1) trimmed records
    E = _errors(200)
    for bad in (0, -1, 1.5, True):
        with pytest.raises(ValueError, match="min_records_per_entry"):
            fusion_blue_fit(E, ["a", "b", "c"], min_records_per_entry=bad)
    few = np.column_stack([np.arange(5.0), np.arange(5.0) ** 2, -np.arange(5.0)])   # 5 < 6 = 1 x 3 x 4 / 2
    assert fusion_blue_fit(few, ["a", "b", "c"], min_records_per_entry=1, trim_sd=1e6)["mode"] == "univariate"
    six = np.vstack([few, [[9.0, 1.0, 2.0]]])
    cal = fusion_blue_fit(six, ["a", "b", "c"], min_records_per_entry=1, trim_sd=1e6)
    assert cal["mode"] == "covariance" and all(v is not None for row in cal["cov"] for v in row)


def test_fit_warns_on_zero_robust_sd():
    # 152: errors [0 x 8, 1, 1, -1]: robust SD 0, so the method is left out of the fusion; the fit says so
    E = np.column_stack([np.r_[np.zeros(8), 1.0, 1.0, -1.0], np.arange(11.0) - 5.0])
    with pytest.warns(UserWarning, match="method a: robust SD 0; it will be left out of the fusion; set sd_floor"):
        cal = fusion_blue_fit(E, ["a", "b"])
    _est, w, info = fusion_blue([0.0, 3.0], cal)
    assert list(w) == [0.0, 1.0] and not info["present"][0]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        fusion_blue_fit(E, ["a", "b"], sd_floor=0.5)                  # floored: no warning


@pytest.mark.parametrize("literal", ["NaN", "Infinity", "-Infinity"])
def test_loader_refuses_non_json_literals(tmp_path, literal):
    # 153: plain JSON only
    cal = fusion_blue_fit(_errors(200), ["a", "b", "c"])
    text = json.dumps(cal).replace('"trim_sd": 3.0', f'"trim_sd": {literal}')
    path = tmp_path / "cal.json"
    path.write_text(text)
    with pytest.raises(FusionCalibrationError, match="plain JSON"):
        fusion_blue_load(path)


def test_loader_finite_trim_and_floor_and_utf8(tmp_path):
    cal = fusion_blue_fit(_errors(200), ["a", "b", "c"], reference="Dr Lévesque's marks")
    for change in ({"trim_sd": float("inf")}, {"sd_floor": float("nan")}):
        with pytest.raises(FusionCalibrationError):
            fusion_blue_load(cal | change)
    with pytest.raises(ValueError, match="trim_sd"):
        fusion_blue_fit(_errors(50), ["a", "b", "c"], trim_sd=float("inf"))
    with pytest.raises(ValueError, match="sd_floor"):
        fusion_blue_fit(_errors(50), ["a", "b", "c"], sd_floor=float("nan"))
    path = tmp_path / "cal.json"
    path.write_text(json.dumps(cal, allow_nan=False, ensure_ascii=False), encoding="utf-8")
    assert fusion_blue_load(path)["reference"] == "Dr Lévesque's marks"


def test_gate_arguments_are_checked():
    # 154
    cal = _cal(np.eye(3))
    for bad in (0.0, -1.0, float("inf"), float("nan")):
        with pytest.raises(ValueError, match="gate"):
            fusion_blue([0.0, 1.0, 2.0], cal, gate=bad)
    with pytest.raises(TypeError, match="gate"):
        fusion_blue([0.0, 1.0, 2.0], cal, gate="40")
    with pytest.raises(ValueError, match="gate_min_methods"):
        fusion_blue([0.0, 1.0, 2.0], cal, gate=40.0, gate_min_methods=0)
    with pytest.raises(TypeError, match="gate_min_methods"):
        fusion_blue([0.0, 1.0, 2.0], cal, gate=40.0, gate_min_methods=2.5)


def test_gate_with_two_methods_is_all_or_nothing():
    # 154: with gate_min_methods = 2 the median of two is their midpoint: both kept or both gated out
    cal = _cal(np.eye(2))
    est, _w, info = fusion_blue([0.0, 100.0], cal, gate=5.0, gate_min_methods=2)
    assert np.isnan(est) and info["gated"].all() and info["events"] == ["all methods gated out"]
    est, _, info = fusion_blue([0.0, 8.0], cal, gate=5.0, gate_min_methods=2)
    assert est == 4.0 and not info["gated"].any()


def test_covariance_invariants():
    # 155: symmetry and finiteness also in fusion_blue; positive semidefinite and the mode in the loader
    with pytest.raises(FusionCalibrationError, match="symmetric"):
        fusion_blue([1.0, 2.0], _cal([[4.0, 1.0], [2.0, 4.0]]))
    cal = fusion_blue_fit(_errors(200), ["a", "b"] + ["c"])
    bad = json.loads(json.dumps(cal))
    bad["cov"] = [[4.0, 10.0, 0.0], [10.0, 4.0, 0.0], [0.0, 0.0, 1.0]]       # eigenvalue -6
    with pytest.raises(FusionCalibrationError, match="positive semidefinite"):
        fusion_blue_load(bad)
    with pytest.raises(FusionCalibrationError, match="mode"):
        fusion_blue_load(cal | {"n_covariance": cal["n_needed"] - 1})
    uni = fusion_blue_fit(_errors(40), ["a", "b", "c"])
    with pytest.raises(FusionCalibrationError, match="mode"):
        fusion_blue_load(uni | {"n_covariance": 100, "n_needed": 60})


def test_at_most_twelve_methods():
    # 157: 2^m - 1 subsets are searched; above 12 methods the call is refused
    assert fusion_blue(np.zeros(12), _cal(np.eye(12)))[0] == 0.0
    with pytest.raises(ValueError, match="at most 12"):
        fusion_blue(np.zeros(13), _cal(np.eye(13)))
    with pytest.raises(ValueError, match="at most 12"):
        _blue_weights(np.eye(13))


@pytest.mark.parametrize("arg", ["trim_sd", "sd_floor"])
@pytest.mark.parametrize("value", [True, False])
def test_fit_and_loader_refuse_bools(arg, value):
    """trim_sd and sd_floor are numbers, not bools (a bool is a numbers.Real, so True passed as 1), in the fit and in
    the loader; the integer arguments and fields already refuse bools."""
    with pytest.raises(ValueError, match=arg):
        fusion_blue_fit(_errors(50), ["a", "b", "c"], **{arg: value})
    cal = fusion_blue_fit(_errors(200), ["a", "b", "c"])
    with pytest.raises(FusionCalibrationError, match=arg):
        fusion_blue_load(cal | {arg: value})
    with pytest.raises(ValueError, match="min_records_per_entry"):
        fusion_blue_fit(_errors(50), ["a", "b", "c"], min_records_per_entry=True)
    for key in ("n_covariance", "n_needed"):
        with pytest.raises(FusionCalibrationError, match=key):
            fusion_blue_load(cal | {key: True})
