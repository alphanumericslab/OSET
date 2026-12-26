"""
tangent_baseline_bound - The boundary of a wave on one side of its peak, as the intersection of the tangent at the
steepest point of the wave's slope on that side with the baseline (the tangent method).

    t = tangent_baseline_bound(x, fs, peak, a, b, pol=+1, side="right", level=lev)        # a constant baseline
    t = tangent_baseline_bound(x, fs, peak, a, b, side="right", line=segment_line(x, c, d))   # a straight baseline
    t = tangent_baseline_bound(x, fs, peak, a, b, side="right", level=lev, curve=model)   # tangent of a model

The AHA/ACCF/HRS recommendations, part IV, p. 5: 'the downslope of the T wave ... extended by drawing a tangent to
the steepest proportion of the downslope until it crosses the TP segment'. For a Gaussian wave and its fitted level
the intersection lies two widths from its center, whatever its amplitude. With `curve` (a smooth model of the wave on
the same sample axis, model_curve) the steepest point and tangent are those of the model: the derivative of the
recorded beat is noisy, and its steepest sample gives too steep a tangent, which meets the baseline early. The
baseline is a constant level or a straight line (segment_line) on the sample axis; the boundary is a fractional
0-based sample index.

Revision History:
    2026: First release (ecg-diagnosis project, inside half_gaussian_bounds); own module when moved to OSET. A NaN
        level is read as no level; `fs` is accepted but not used.
    2026 (v5.1.0): x and curve are vectors of any orientation (a 1 x n or n x 1 array gave None or raised)

Authors:
    Reza Sameni, 2026

References:
    P. M. Rautaharju, B. Surawicz, L. S. Gettes, AHA/ACCF/HRS Recommendations for the standardization and
    interpretation of the electrocardiogram, Part IV: the ST segment, T and U waves, and the QT interval, Circulation
    2009;119:e241-e250 (p. 5, the tangent method), doi:10.1161/CIRCULATIONAHA.108.191096.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def tangent_baseline_bound(x, fs, peak, a, b, pol=+1, side="right", level=None, line=None, curve=None, min_span=3):
    """Onset or end of a wave by the tangent at its steepest point on one side, intersected with a baseline.

    Parameters
    ----------
    x : array_like
        One curve (uV), a vector of any orientation ((n,), (1, n) or (n, 1)).
    fs : float
        Sampling frequency (Hz); accepted for a uniform signature with the other bound functions, not used.
    peak : int
        0-based sample index of the wave's peak.
    a, b : int
        0-based search range (clipped into [1, n - 2]).
    pol : +1 or -1, optional
        The wave's polarity. Default +1.
    side : {"right", "left"}, optional
        "right": the end (steepest descent in [peak, b]); "left": the onset (steepest ascent in [a, peak]).
    level : float or None, optional
        Baseline level (uV) the tangent is intersected with, e.g. half_gaussian_bounds' level_left / level_right;
        None or NaN: no level.
    line : tuple of float or None, optional
        (slope per sample, value at sample 0) of a straight baseline (uV, segment_line), used instead of `level`.
    curve : array_like or None, optional
        A smooth model of the wave on the same sample axis (NaN where not fitted; model_curve), whose steepest
        point and tangent are used instead of the samples of `x`. A vector of any orientation.
    min_span : int, optional
        The side's search range must span at least this many samples (count). Default 3.

    Returns
    -------
    float or None
        The boundary (fractional 0-based sample index), or None when there is no baseline, the range is too short,
        the slope has the wrong sign or is parallel to the baseline, or the model is NaN over the range.

    Notes
    -----
    With s = `x` (or `curve` when given), the steepest point i of np.gradient(s) on the chosen side, slope its
    gradient there, and the baseline m t + c, the boundary is the solution of s[i] + slope (t - i) = m t + c, i.e.
    t = (c - s[i] + slope i) / (slope - m). This is the tangent method of the AHA/ACCF/HRS recommendations for the
    T-wave end, applied here to the onset or end of any wave.
    """
    # Work on an upright wave: flip negative waves (and their level) so the onset rises and the end falls.
    # A vector of any orientation is one curve (x and curve alike).
    x = np.asarray(x, dtype=float).ravel() * (1.0 if pol >= 0 else -1.0)
    lev = None if level is None or not np.isfinite(level) else level * (1.0 if pol >= 0 else -1.0)
    # Keep one sample off each end of the curve, where the gradient is a one-sided difference.
    peak, a, b = int(peak), max(1, int(a)), min(len(x) - 2, int(b))
    lo, hi = (peak, b) if side == "right" else (a, peak)
    # Baseline m t + c in the flipped frame: the straight line when given, otherwise the constant level.
    sg = 1.0 if pol >= 0 else -1.0
    if line is not None:
        m, c = sg * float(line[0]), sg * float(line[1])
    elif lev is not None:
        m, c = 0.0, lev
    # No baseline, or too short a range on this side: no boundary.
    if hi - lo < min_span or (lev is None and line is None):
        return None
    # The slope is taken from the smooth model when given; the recorded beat's derivative is noisy and overestimates it.
    src = x
    if curve is not None:
        src = np.asarray(curve, dtype=float).ravel() * (1.0 if pol >= 0 else -1.0)
    # Steepest point of the slope on this side: maximal descent after the peak (end) or maximal ascent before it
    # (onset). A model that is NaN over the whole range (not fitted there) gives no boundary.
    d = np.gradient(src)
    seg = d[lo:hi + 1]
    if not np.any(np.isfinite(seg)):
        return None
    i = lo + int(np.nanargmin(seg) if side == "right" else np.nanargmax(seg))
    slope = d[i]
    # The tangent passes through the curve the slope was taken from.
    x = src
    # A flat or wrong-signed slope means no wave edge in the range.
    if slope == 0 or (side == "right" and slope > 0) or (side == "left" and slope < 0):
        return None
    # The boundary is where the tangent x[i] + slope (t - i) meets the baseline m t + c; parallel lines never meet.
    if slope == m:
        return None
    t_cross = (c - x[i] + slope * i) / (slope - m)
    return float(t_cross)
