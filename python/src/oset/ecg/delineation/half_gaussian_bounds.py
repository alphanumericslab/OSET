"""
half_gaussian_bounds - Onset and offset of an ECG wave from two half-Gaussians fitted by least squares, one on either
side of the wave's peak.

    out = half_gaussian_bounds(x, fs, peak, a, b, params=None, pol=+1, k=3.0)

Each side of the wave is modeled as d + A exp(-(t - c)^2 / (2 s^2)) with its center c fixed at the wave's peak and its
own amplitude A, width s and baseline d (so a wave whose preceding and following levels differ, e.g. a P wave over a
PR segment that is not at the TP level, keeps both levels). For each candidate width s the model is linear in A and d,
which are solved exactly by least squares; s is chosen by the smallest residual over a grid of widths. The onset is
c - k s_left and the offset c + k s_right (Fattahi and Sameni 2022, p. 7: onsets and offsets at the Gaussian
model's center minus and plus beta times its width, beta = 3, where the Gaussian has fallen to 1.1 % of its peak).
Waves are often asymmetric, so the two sides have their own widths.

Two other shapes can replace the half-Gaussian (`shape`): the half raised cosine, a model of finite support whose
fitted support ends where the wave reaches its level, so no multiplier is needed; and the partial sigmoid, whose
inflection point is free and whose tangent there meets the fitted level at t0 +/- 2 tau. Sample indices are 0-based
(fractional for the boundaries); a boundary that is not found is None, a fit field that is not fitted is NaN.

See the function help for the parameters and outputs.

Revision History:
    2026: First release (ecg-diagnosis project, R97; one width per side), with the "sigmoid" and "hann" shapes
        (R98)
    2026: Moved to OSET: a fixed key set (the fit fields of a side that is not fitted, and k_<side> without
        k "noise", are NaN instead of left out); envelope_poly_peak, model_curve, segment_line and
        tangent_baseline_bound moved to their own modules, re-exported here
    2026 (v5.1.0): The argument order is that of the MATLAB function, (x, fs, peak, a, b, params, pol, k) (the 5.0.0
        order (..., pol, k, params) is still read when a number is given in the place of params); x is a vector of
        any orientation (a 1 x n or n x 1 array raised); a float sigmoid_steps is accepted (it raised)

Authors:
    Reza Sameni, 2026

References:
    D. Fattahi, R. Sameni, Cramer-Rao lower bounds of model-based electrocardiogram parameter estimation, IEEE Trans
    Signal Process 2022;70:3181-3192, doi:10.1109/TSP.2022.3182113.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.delineation._wave_kernel import EXP_CLIP, _kernel

# helpers of the half-wave fits, re-exported (`from oset.ecg.delineation.half_gaussian_bounds import <name>` works)
from oset.ecg.delineation.envelope_poly_peak import envelope_poly_peak
from oset.ecg.delineation.model_curve import model_curve
from oset.ecg.delineation.segment_line import segment_line
from oset.ecg.delineation.tangent_baseline_bound import tangent_baseline_bound

__all__ = ["envelope_poly_peak", "half_gaussian_bounds", "model_curve", "segment_line", "tangent_baseline_bound"]

DEFAULTS = {
    "fit": "grid",          # "grid": center at the given peak, width on a grid, amplitude and level by linear LS;
    #                         "nls": center, width, amplitude and level by nonlinear least squares (scipy
    #                         least_squares, trust-region reflective), started from the grid fit
    "segment": "range",     # "range": each half fitted over the whole given range; "to_minimum": the right half ends
    #                         at the curve's minimum after the peak (the left half starts at the minimum before it),
    #                         where the wave's descent ends and the neighboring wave or baseline begins
    "s_min_ms": 2.0,        # the width grid: from 2 ms ...
    "s_max_ms": 200.0,      # ... to 200 ms (a half-wave of 3 x 200 = 600 ms covers any T wave)
    "s_steps": 120,         # geometric grid
    "shape": "gauss",       # "gauss" (the half-Gaussian, boundary at k widths), "sigmoid" (a partial sigmoid
    #                         on each limb, d + A / (1 + exp(+/-(t - t0) / tau)), its inflection t0 free: boundary
    #                         where the tangent at the inflection meets the fitted level, t0 +/- 2 tau, no k), or
    #                         "hann" (a half raised cosine,
    #                         d + A (1 + cos(pi t / s)) / 2 for |t| < s, d beyond: a model of finite support that
    #                         reaches its level, so the fitted support s is the boundary and no k is needed; its
    #                         widths are searched up to 3 x s_max_ms, the support of the widest Gaussian at k = 3)
    "hann_s_max_factor": 3.0,   # unitless: the "hann" widths are searched up to this x s_max_ms
    "min_side_samples": 4,      # count: a side with fewer samples is not fitted
    "sigmoid_steps": 40,        # count: the geometric grid of tau of the "sigmoid" shape (s_min_ms / 2 to s_max_ms / 2)
    "nls_centre_frac": 0.25,    # unitless: the "nls" fit's center stays within +/- this fraction of the side's length
}



def _fit_sigmoid(t, y, s_grid, side):
    """Best (t0, tau, A, d, mse) of a partial sigmoid on one limb: y ~ d + A / (1 + exp(sgn (t - t0) / tau)), sgn +1
    on the right (falling) limb, -1 on the left (rising) one; t0 on the inner samples of t, tau on s_grid (both in
    samples, t measured from the peak); A and d by linear least squares (closed form, all t0 at once). mse is the mean
    squared residual of the best fit (input units squared)."""
    sgn = 1.0 if side == "right" else -1.0
    # For a fixed (t0, tau) the model is linear in A and d: A = cov(g, y) / var(g), d = mean(y) - A mean(g), and the
    # mean squared residual is var(y) - cov(g, y)^2 / var(g).
    ym, yv = y.mean(), y.var()
    best = None
    # Candidate inflection points: the inner samples of the limb.
    t0s = t[1:-1]
    for tau in s_grid:
        # One row per candidate t0; the exponent is clipped against overflow (the sigmoid is 0 or 1 beyond it).
        g = 1.0 / (1.0 + np.exp(np.clip(sgn * (t[None, :] - t0s[:, None]) / tau, -EXP_CLIP, EXP_CLIP)))
        gm = g.mean(axis=1)
        gv = g.var(axis=1)
        cov = (g * y[None, :]).mean(axis=1) - gm * ym
        # A sigmoid that is constant over the limb fits no amplitude: its residual is set to infinity. The floor drops
        # such candidate kernels, not data points; the kernels lie in [0, 1], so 1e-12 is about 1e4 times the machine
        # epsilon of a unit-scale variance.
        ok = gv > 1e-12
        e = np.where(ok, yv - cov ** 2 / np.where(ok, gv, 1.0), np.inf)  # 1.0: no division by a zero variance
        # Keep the best t0 of this tau if it beats the best so far.
        j = int(np.argmin(e))
        if best is None or e[j] < best[4]:  # field 4 (the mean squared residual) of the tuple below
            a = cov[j] / gv[j]
            best = (float(t0s[j]), float(tau), float(a), float(ym - a * gm[j]), float(max(e[j], 0.0)))
    return best


def _fit_half(t, y, s_grid, shape="gauss"):
    """Best (s, A, d, mse) of y ~ d + A g(t; s) over s in s_grid, t measured from the center (samples); g the
    half-Gaussian exp(-t^2 / (2 s^2)) or the half raised cosine (`shape` "hann"). For each width the two coefficients
    are the closed-form least-squares solution (A = cov(g, y) / var(g), d = mean(y) - A mean(g)), all widths at once; a
    width whose kernel is constant over the segment fits only the level (A = 0). mse is the mean squared residual of the
    best width (input units squared)."""
    t = np.asarray(t, dtype=float)
    y = np.asarray(y, dtype=float)
    # One row of the kernel per width of the grid.
    G = _kernel(t[None, :], np.asarray(s_grid, dtype=float)[:, None], shape)
    ym, yv = float(y.mean()), float(y.var())
    gm = G.mean(axis=1)
    gv = G.var(axis=1)
    cov = (G * y[None, :]).mean(axis=1) - gm * ym
    # A kernel whose variance over the segment is negligible against its squared mean is constant there: level only,
    # residual var(y). The floor drops such candidate kernels, not data points; relative to the kernel's squared mean
    # (at least 1), about 1e4 times the machine epsilon.
    ok = gv > 1e-12 * max(1.0, float(np.max(gm ** 2)))
    amp = np.where(ok, cov / np.where(ok, gv, 1.0), 0.0)  # 1.0: no division by a zero variance
    e = np.where(ok, yv - cov ** 2 / np.where(ok, gv, 1.0), yv)
    j = int(np.argmin(e))
    return (float(s_grid[j]), float(amp[j]), float(ym - amp[j] * gm[j]), float(max(e[j], 0.0)))


def half_gaussian_bounds(x, fs, peak, a, b, params=None, pol=+1, k=3.0):
    """Onset and offset of a wave from two half-Gaussians fitted on either side of its peak (see the module help).

    Parameters
    ----------
    x : array_like
        One curve (a lead in uV, or the RMS curve over leads) on the average-beat axis, a vector of any orientation
        ((n,), (1, n) or (n, 1)).
    fs : float
        Sampling frequency (Hz).
    peak : int
        0-based sample index of the wave's peak (the center of both halves).
    a, b : int
        0-based search range (clipped into the curve): the left half is fitted on [a, peak], the right half on
        [peak, b].
    params : dict, optional
        Overrides of DEFAULTS, all its options: fit ("grid" or "nls"), segment ("range" or "to_minimum"), s_min_ms
        and s_max_ms (the width grid, ms), s_steps (count of the geometric width grid), shape ("gauss", "sigmoid" or
        "hann"), hann_s_max_factor (the "hann" widths are searched up to this times s_max_ms), min_side_samples
        (count: a side with fewer samples is not fitted), sigmoid_steps (count of the tau grid of "sigmoid") and
        nls_centre_frac (the "nls" center stays within +/- this fraction of the side's length). The counts may be
        given as floats (a parameter set read from MATLAB or JSON); their integer part is used.
    pol : +1 or -1
        The wave's polarity (+1 for an upward wave or an RMS curve). Default +1.
    k : float or "noise"
        Width multiplier of the boundary (beta of Fattahi and Sameni 2022, p. 7), or "noise": per side, the multiplier
        at which the fitted half-Gaussian falls to the fit's residual RMS, sqrt(2 ln(A / rmse)) (no fixed number).
        Default 3.0.

    Returns
    -------
    dict
        A fixed key set: onset, offset (sample indices, float, or None), shape, and per side (left, right) c_<side>
        (the center, samples), s_<side> (the width, samples), s_<side>_ms, amp_<side>, level_<side>, rmse_<side> and
        k_<side> (the multiplier found with k "noise"; NaN otherwise). A side whose segment has fewer than
        `min_side_samples` samples is not fitted: its fit fields are NaN and its onset (left) or offset (right) is
        None. A side whose fitted amplitude does not have the wave's polarity has its fit fields filled and only its
        onset or offset set to None (so does a side whose fitted amplitude does not exceed the residual RMS with k
        "noise", whose k_<side> is then NaN).
    """
    # The 5.0.0 argument order was (..., pol, k, params): a number in the place of params is that call form. Its
    # second value (k) then sits in the place of pol; a value of +/-1 there cannot be told from the default pol and
    # is not read as k.
    if isinstance(params, (int, float, np.integer, np.floating)):
        if isinstance(k, dict):
            params, pol, k = k, params, pol
        elif isinstance(pol, str) or pol not in (1, -1):
            params, pol, k = None, params, pol
        else:
            params, pol = None, params
    p = dict(DEFAULTS, **(params or {}))
    # Work on an upright wave: a negative wave is flipped, and its amplitudes and levels are flipped back in the output.
    # A vector of any orientation is one curve.
    x = np.asarray(x, dtype=float).ravel() * (1.0 if pol >= 0 else -1.0)
    n = len(x)
    peak, a, b = int(peak), max(0, int(a)), min(n - 1, int(b))
    shape = p["shape"]
    # Geometric grid of widths, ms converted to samples; the "hann" support is searched up to the support of the
    # widest Gaussian at k = 3.
    s_hi = p["s_max_ms"] * (p["hann_s_max_factor"] if shape == "hann" else 1.0)
    s_grid = np.geomspace(p["s_min_ms"], s_hi, int(p["s_steps"])) * fs / 1000.0
    # A fixed key set: every fit field is NaN until its side is fitted.
    out = {"onset": None, "offset": None, "shape": shape}
    for side in ("left", "right"):
        out.update({f"{f}_{side}": float("nan") for f in ("c", "s", "amp", "level", "rmse", "k")})
        out[f"s_{side}_ms"] = float("nan")
    # The two halves share the peak sample: the left one is fitted on [a, peak], the right one on [peak, b].
    for side, lo, hi in (("left", a, peak), ("right", peak, b)):
        # "to_minimum": the half ends at the curve's minimum on its side, where the wave's descent ends and the
        # neighboring wave or baseline begins.
        if p["segment"] == "to_minimum" and hi - lo + 1 >= p["min_side_samples"]:
            if side == "right":
                hi = lo + int(np.argmin(x[lo:hi + 1]))
            else:
                lo = lo + int(np.argmin(x[lo:hi + 1]))
        # Too short a side is not fitted: its fields stay NaN and its boundary None.
        if hi - lo + 1 < p["min_side_samples"]:
            continue
        # Time from the peak (samples), the model's center.
        t = np.arange(lo, hi + 1, dtype=float) - peak
        # Partial sigmoid: tau on its own geometric grid, half the range of the widths.
        if shape == "sigmoid":
            sg = np.geomspace(p["s_min_ms"] / 2.0, p["s_max_ms"] / 2.0, int(p["sigmoid_steps"])) * fs / 1000.0
            t0, tau, amp, lev, e = _fit_sigmoid(t, x[lo:hi + 1], sg, side)
            out.update({f"c_{side}": peak + t0, f"s_{side}": tau, f"s_{side}_ms": tau * 1000.0 / fs,
                        f"amp_{side}": amp * (1 if pol >= 0 else -1), f"level_{side}": lev * (1 if pol >= 0 else -1),
                        f"rmse_{side}": float(np.sqrt(e))})
            # A fitted amplitude of the wave's polarity gives the boundary; otherwise the side has no boundary.
            if amp > 0:
                out["onset" if side == "left" else "offset"] = float(peak + t0 + (2.0 if side == "right" else -2.0) * tau)  # t0 +/- 2 tau, the tangent at the inflection meets the level
            continue
        # Grid fit with the center at the peak; the "nls" option refines it from there (half-Gaussian of the wave's
        # polarity only).
        s, amp, lev, e = _fit_half(t, x[lo:hi + 1], s_grid, shape)
        c_shift = 0.0
        if p["fit"] == "nls" and amp > 0 and shape == "gauss":
            from scipy.optimize import least_squares
            sgn = 1.0 if side == "right" else -1.0
            seg = x[lo:hi + 1]

            def res(q):
                c, ss, aa, dd = q
                # the half-Gaussian on its own side of the center; on the other side of the center it is flat at
                # its peak value (the model of one side only)
                u = np.where(sgn * (t - c) > 0, t - c, 0.0)  # noqa: B023 (called inside this iteration)
                return dd + aa * np.exp(-0.5 * (u / ss) ** 2) - seg  # noqa: B023 (called inside this iteration); the Gaussian by design
            # Bounds: the center within +/- nls_centre_frac of the side's length from the peak, the width within the
            # grid, a non-negative amplitude (the wave's polarity), a free level; the start is moved just inside them
            # (the trust-region solver needs a start strictly inside the bounds; 1e-9 in the parameters' units,
            # samples or uV, changes no fit).
            w = (hi - lo + 1)
            q0 = [0.0, s, amp, lev]
            lb = [-w * p["nls_centre_frac"], s_grid[0], 0.0, -np.inf]
            ub = [w * p["nls_centre_frac"], s_grid[-1], np.inf, np.inf]
            q0 = [min(max(v, l + 1e-9), u_ - 1e-9) if np.isfinite(l) or np.isfinite(u_) else v for v, l, u_ in zip(q0, lb, ub)]
            sol = least_squares(res, q0, bounds=(lb, ub), method="trf")
            c_shift, s, amp, lev = (float(v) for v in sol.x)
            # Mean squared residual of the nonlinear fit, as the grid fit returns it.
            e = float(np.mean(sol.fun ** 2))
        out.update({f"c_{side}": peak + c_shift, f"s_{side}": s,
                    f"s_{side}_ms": s * 1000.0 / fs, f"amp_{side}": amp * (1 if pol >= 0 else -1),
                    f"level_{side}": lev * (1 if pol >= 0 else -1), f"rmse_{side}": float(np.sqrt(e))})
        # A fitted amplitude against the wave's polarity: the fit fields stand, the side has no boundary.
        if amp <= 0:
            continue
        # The multiplier of the width: k as given (beta = 3 of Fattahi and Sameni 2022, p. 7, by default).
        kk = k
        if shape == "hann":
            # the support's end; with k "noise", where the fitted wave falls to the fit's residual:
            # A (1 + cos(pi k)) / 2 = rmse, k = arccos(2 rmse / A - 1) / pi; not found when A <= rmse
            kk = 1.0
            if k == "noise":
                rm = float(np.sqrt(e))
                if rm <= 0 or amp <= rm:  # a zero residual gives no noise level
                    continue
                kk = float(np.arccos(2.0 * rm / amp - 1.0) / np.pi)
                out[f"k_{side}"] = kk
        elif k == "noise":
            # the boundary where the fitted wave falls to the fit's residual level (it can no longer be told from
            # the model error): A exp(-k^2 / 2) = rmse, k = sqrt(2 ln(A / rmse)); not found when A <= rmse
            rm = float(np.sqrt(e))
            if rm <= 0 or amp <= rm:  # a zero residual gives no noise level (log of A / 0)
                continue
            kk = float(np.sqrt(2.0 * np.log(amp / rm)))
            out[f"k_{side}"] = kk
        # The boundary is kk widths from the (possibly refined) center.
        if side == "left":
            out["onset"] = float(peak + c_shift - kk * s)
        else:
            out["offset"] = float(peak + c_shift + kk * s)
    return out
