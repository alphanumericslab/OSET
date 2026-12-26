"""
envelope_poly_peak - Peak of a wave on its power envelope (a sign-free curve: the RMS over leads, or |x| of one lead)
from an even-order polynomial fitted by least squares on the expected wave segment.

    k = envelope_poly_peak(env, a, b, order=4)

Biphasic P and T waves are a frequent cause of failed P and T delineation: on the signal itself the peak can fall on
either lobe. On the sign-free power envelope the two lobes of a biphasic wave become one smooth hump of the polynomial,
so the peak does not jump between them. The sample axis is centered and scaled to [-1, 1] before the fit. The input and
output sample indices are 0-based.

Revision History:
    2026: First release (ecg-diagnosis project, in half_gaussian_bounds); own module in OSET
    2026 (v5.1.0): the curve is a vector of any orientation (a 1 x n or n x 1 array gave None or raised)

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def envelope_poly_peak(env, a, b, order=4):
    """Peak of a wave on its envelope, from a polynomial fitted on [a, b].

    The polynomial of degree `order` is fitted by least squares on env[a..b] (sample axis centered
    and scaled to [-1, 1]) and the peak is the sample of its largest value. The smooth fit merges
    the two lobes of a biphasic wave into one hump, so the peak does not jump between them.

    Parameters
    ----------
    env : array_like
        The envelope (sign-free curve, e.g. the RMS over leads or |x| of one lead), a vector of any orientation
        ((n,), (1, n) or (n, 1)).
    a, b : int
        0-based sample indexes of the expected wave segment (inclusive; clipped into the curve).
    order : int, optional
        Order of the polynomial (even; a low order fits one smooth hump over the wave). Default 4.

    Returns
    -------
    int or None
        0-based sample index of the polynomial's largest value inside [a, b]; None when the segment is shorter than
        order + 2 samples.
    """
    env = np.asarray(env, dtype=float).ravel()  # a vector of any orientation is one curve
    # Clip the segment into the curve; the fit needs order + 2 samples, one more than the polynomial's coefficients.
    a, b = max(0, int(a)), min(len(env) - 1, int(b))
    if b - a + 1 < order + 2:
        return None
    # Center the sample axis and scale it to [-1, 1] so that the powers of t stay of order 1 in the fit
    # (the scale is at least 1 sample for the shortest segments).
    t = np.arange(a, b + 1, dtype=float)
    tc = (t - t.mean()) / max(1.0, (b - a) / 2.0)
    coef = np.polyfit(tc, env[a:b + 1], order)
    # The peak is the largest value of the fitted polynomial on the segment's samples, back on the 0-based axis.
    fit = np.polyval(coef, tc)
    return int(a + int(np.argmax(fit)))
