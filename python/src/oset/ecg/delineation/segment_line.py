"""
segment_line - The least-squares straight line through a segment of a curve, as (slope per sample, value at sample 0):
the baseline beside a wave, for the tangent intersection of tangent_baseline_bound.

    line = segment_line(x, a, b)

The line is fitted on the absolute 0-based sample axis, so its value at sample t is slope t + value at 0, the form
tangent_baseline_bound intersects with its tangent. A segment shorter than 3 samples gives a constant level (slope 0,
the mean of its samples).

Revision History:
    2026: First release (ecg-diagnosis project, as a helper of half_gaussian_bounds); own module in OSET, with
        comments and help text
    2026 (v5.1.0): the curve is a vector of any orientation (a 1 x n or n x 1 array gave None or raised)

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def segment_line(x, a, b):
    """Least-squares straight line through x[a..b].

    Parameters
    ----------
    x : array_like
        One curve (any unit), a vector of any orientation ((n,), (1, n) or (n, 1)).
    a, b : int
        0-based sample indexes of the segment (inclusive; clipped into the curve).

    Returns
    -------
    tuple of float or None
        (slope per sample, value at sample 0), in the unit of `x`; (0.0, mean) when the segment has fewer than 3
        samples; None when it is empty (b < a after clipping).
    """
    x = np.asarray(x, dtype=float).ravel()  # a vector of any orientation is one curve
    # Clip the segment into the curve; nothing left gives no line.
    a, b = max(0, int(a)), min(len(x) - 1, int(b))
    if b < a:
        return None
    # Fewer than 3 samples: a constant level, the mean of the samples.
    if b - a < 2:
        return (0.0, float(np.mean(x[a:b + 1])))
    # Least-squares line on the absolute sample axis (c is the value at sample 0, not at a).
    t = np.arange(a, b + 1, dtype=float)
    m, c = np.polyfit(t, x[a:b + 1], 1)
    return (float(m), float(c))
