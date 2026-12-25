"""
saturation_recovery - Recovers a saturated band-limited signal by iterative
band-pass filtering while preserving the power of the unsaturated samples.
Rooted in nonuniform sampling theory of band-limited signals with sparse
saturations.

Revision History:
    2024: First release
    2026: Python implementation
    2026: Renamed from band_lim_sig_sat_recov (purpose-based names), then moved to
        under-development (open issues below)

TODO (under development, 2026-11-02; see also the MATLAB file):
    1) samples equal to the thresholds count as unsaturated (an exactly clipped signal is
       returned unchanged); 2) the output is the last filtered iterate (unsaturated samples not
       restored, saturated ones not kept beyond the thresholds); 3) masks on the raw signal vs
       thresholds after the mean removal; 4) default bounds (help 0.25*|th|, code 1.0*|th|,
       proposed 0.09*|th|).

Authors:
    Reza Sameni, 2024

Further reading:
    1- Marvasti, F. (1988). A unified approach to zero-crossings and nonuniform
       sampling of single and multidimensional signals and systems. Nonuniform.
    2- Marvasti, F. (Ed.). (2001). Nonuniform sampling: Theory and practice.
       Kluwer Academic/Plenum Publishers.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import std
from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase


def saturation_recovery(x, th_bottom, th_top, n_itr, ff_low, ff_high, th_bottom_end=None,
                           th_top_end=None, verbose=False):
    """Recover a saturated signal by iterative band-limited filtering.

    Parameters
    ----------
    x : array_like
        Input signal (vector).
    th_bottom, th_top : float
        Lower and upper saturation thresholds.
    n_itr : int
        Number of iterations.
    ff_low : float or None
        Highpass cut-off normalized by the sampling frequency (None: no highpass).
    ff_high : float
        Lowpass cut-off normalized by the sampling frequency.
    th_bottom_end, th_top_end : float, optional
        Bounds of the recovered saturated samples. Default:
        th_bottom - |th_bottom| and th_top + |th_top|.
    verbose : bool, optional
        Print the iteration number.

    Returns
    -------
    y : ndarray
        Recovered signal.
    """
    x = np.asarray(x, dtype=float)
    scale = 1.0
    if th_bottom_end is None:
        th_bottom_end = th_bottom - scale * abs(th_bottom)
    if th_top_end is None:
        th_top_end = th_top + scale * abs(th_top)
    if np.max(x) <= th_top and np.min(x) >= th_bottom:
        warnings.warn("Signal is not saturated; returning input signal unchanged", stacklevel=2)
        return x
    keep = (x <= th_top) & (x >= th_bottom)
    power0 = std(x[keep])
    x_dc = np.mean(x)
    x = x - x_dc
    y = x.copy()
    y[y > th_top] = th_top_end
    y[y < th_bottom] = th_bottom_end
    for k in range(n_itr):
        y[keep] = x[keep]
        y[y > th_top_end] = th_top_end
        y[y < th_bottom_end] = th_bottom_end
        y_bp = lp_filter_zero_phase(y, ff_high)
        if ff_low is not None:
            y_bp = y_bp - lp_filter_zero_phase(y_bp, ff_low)
        y = y_bp / std(y_bp[keep]) * power0
        if verbose:
            print(f"Iteration = {k + 1}")
    return y + x_dc
