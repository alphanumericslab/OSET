"""
model_curve - A smooth model of one side of a wave on the n samples of its curve, NaN outside the fitted part, for
the `curve` input of tangent_baseline_bound.

The model is on the sample axis 0..n-1.

    out = model_curve(x, n, hg=half_gaussian_bounds(...), side="right")   # the fitted half-wave model
    out = model_curve(x, n, poly=(a, b, order))                           # a polynomial fitted on x[a..b]

With `hg`, the fitted half-Gaussian (or half raised cosine, or partial sigmoid) of half_gaussian_bounds on `side`:
level + amp g(t - c) on its own side of the center c, flat at its peak on the other side; its steepest point is its
inflection point (c +/- s for the Gaussian). With `poly`, a polynomial of that order fitted by least squares on the
wave's descending or rising limb x[a..b] (order 3 is the lowest with an inflection point), evaluated on a..b. A smooth
model is used because the derivative of the recorded beat is noisy, and the tangent at its steepest sample is too
steep. Sample indices are 0-based; the model is NaN where it is not defined.

Revision History:
    2026: First release (ecg-diagnosis project, in half_gaussian_bounds)
    2026: NaN fit fields of `hg` are read as a side not fitted; own module when moved to OSET; comments and help
          text
    2026 (v5.1.0): the curve is a vector of any orientation (a 1 x n or n x 1 array gave None or raised); help: the
          first line no longer names the sample axis (the MATLAB folder README showed 0..n-1 for the MATLAB function)

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.delineation._wave_kernel import EXP_CLIP, _kernel


def model_curve(x, n, hg=None, side="right", poly=None):
    """Smooth model of one side of a wave, NaN outside its fitted part.

    Parameters
    ----------
    x : array_like or None
        The curve (any unit; used by `poly` only), a vector of any orientation ((n,), (1, n) or (n, 1)).
    n : int
        Length of the sample axis (samples).
    hg : dict or None, optional
        The result of half_gaussian_bounds (its c_<side>, s_<side>, amp_<side>, level_<side> and shape).
    side : {"right", "left"}, optional
        The side of `hg` to model. Default "right".
    poly : tuple of int or None, optional
        (a, b, order): 0-based first and last sample of the limb and the polynomial order (used without `hg`).

    Returns
    -------
    ndarray or None
        (n,) model (units of x, or of the amp and level of `hg`), NaN outside the fitted part; None when the side of `hg` is not fitted (a NaN or missing center or
        amplitude, or a zero amplitude), when the polynomial's segment has fewer than order + 3 samples (b - a <
        order + 2 after clipping), or when neither `hg` nor `poly` is given.
    """
    out = np.full(int(n), np.nan)
    # The fitted half-wave model of half_gaussian_bounds.
    if hg is not None:
        c_, a_ = hg.get(f"c_{side}"), hg.get(f"amp_{side}")
        if c_ is None or a_ is None or not np.isfinite(c_) or not np.isfinite(a_) or a_ == 0:
            return None         # the side is not fitted (NaN fit fields)
        c, s_, amp, lev = hg[f"c_{side}"], hg[f"s_{side}"], hg[f"amp_{side}"], hg[f"level_{side}"]
        t = np.arange(int(n), dtype=float)
        # Partial sigmoid: falling after its inflection c on the right limb, rising before it on the left one;
        # the exponent is clipped against overflow (the sigmoid is 0 or 1 beyond the clip).
        if hg.get("shape") == "sigmoid":
            sgn = 1.0 if side == "right" else -1.0
            out[:] = lev + amp / (1.0 + np.exp(np.clip(sgn * (t - c) / s_, -EXP_CLIP, EXP_CLIP)))
            return out
        # Half-Gaussian or half raised cosine on its own side of the center; on the other side t - c is set to 0, so the
        # model stays flat at its peak (a model of one side only).
        u = np.where((t - c) * (1 if side == "right" else -1) > 0, t - c, 0.0)
        out[:] = lev + amp * _kernel(u, s_, hg.get("shape", "gauss"))
        return out
    # A polynomial fitted on the limb x[a..b], evaluated on the limb only.
    if poly is not None:
        a, b, order = int(poly[0]), int(poly[1]), int(poly[2])
        x = np.asarray(x, dtype=float).ravel()  # a vector of any orientation is one curve
        a, b = max(0, a), min(len(x) - 1, b)
        # Too few samples for the fit: no model (no fallback to the recorded samples). A polynomial of order k has
        # k + 1 coefficients and k + 1 samples fit it exactly; k + 3 leave two residual degrees of freedom.
        if b - a < order + 2:
            return None
        # The axis starts at 0 on the limb's first sample, to keep the powers of t small.
        t = np.arange(a, b + 1, dtype=float)
        cf = np.polyfit(t - a, x[a:b + 1], order)
        out[a:b + 1] = np.polyval(cf, t - a)
        return out
    return None
