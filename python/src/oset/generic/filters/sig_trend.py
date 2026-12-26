"""
sig_trend - Signal trend from the midpoints of successive local maxima and minima.

Source:
    Adapted from the ERP_Connectivity_EMG_Analysis toolbox (Esmaeil Seraj and Karthiga
    Mahalingam, 2018; https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis; user guide: E.
    Seraj and K. Mahalingam, arXiv:1907.02862). Migrated into OSET in 2026 with these changes:
    help rewritten; the code is unchanged; Python port. Details under Revision History.

Revision History:
    2018: First release (MATLAB, ERP_Connectivity_EMG_Analysis toolbox).
    2026: Python port; included in OSET.
    2026 (v5.1.0): At least three samples are required (the help said two; a two-sample
        input raised inside findpeaks): explicit ValueError.

Authors:
    Esmaeil Seraj, Karthiga Mahalingam, 2018
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import findpeaks


def sig_trend(sig):
    """Signal trend from the midpoints of successive local maxima and minima.

    Finds the local maxima and the local minima of the signal (findpeaks on sig and -sig) and
    pairs the k-th maximum with the k-th minimum (k = 0, ..., the smaller of the two counts
    minus 1). The trend is the midpoint (maximum + minimum)/2 of each pair, i.e. the center line
    of the oscillation envelope, sampled once per cycle at the location of the minimum. Since
    strict local maxima and minima alternate, the pairs are adjacent extrema; for an oscillatory
    signal riding on a slow drift (e.g. an EMG envelope or a respiration-modulated signal) the
    midpoints follow the drift and cancel the oscillation.

    Parameters
    ----------
    sig : array_like
        Input signal (vector, any orientation, at least three samples; any amplitude unit).

    Returns
    -------
    Tr_sig : ndarray
        Trend values, one per (maximum, minimum) pair (units of sig).
    loc : ndarray
        Sample indices (0-based) of the local minima of the pairs, where the trend values are
        placed, e.g. ``plt.plot(loc, Tr_sig)``.

    Notes
    -----
    The record endpoints are not extrema (findpeaks), and an extra maximum or minimum at the end
    of the record is dropped.

    Examples
    --------
    Trend of a slowly drifting oscillation:

    >>> t = np.arange(0, 10.001, 0.001); sig = np.sin(2 * np.pi * 5 * t) + 0.2 * t
    >>> Tr_sig, loc = sig_trend(sig)
    """
    if np.isscalar(sig) or np.size(sig) == 1:
        raise ValueError("input has to be a double vector or matrix")
    x = np.asarray(sig, dtype=float).ravel()
    if x.size < 3:  # a local extremum needs a sample on each side
        raise ValueError("sig_trend: sig must have at least three samples")
    # Local maxima and minima, paired in order (adjacent extrema alternate); the trend is the
    # midpoint of each pair, placed at the minima
    maxima, _ = findpeaks(x)
    _, loc_minima = findpeaks(-x)
    minima = x[loc_minima]
    m = min(len(maxima), len(minima))
    return (maxima[:m] + minima[:m]) / 2, loc_minima[:m]
