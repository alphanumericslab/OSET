"""
vcg_rotation_index - Direction of rotation of a vectorcardiographic loop in one plane, -100 to 100.

    r = vcg_rotation_index(vcg, start, stop, plane="horizontal")

Each step of the loop from sample k to k + 1 sweeps the signed area c_k = a_k b_(k+1) - b_k a_(k+1) about the origin
(a, b: the plane's two components, vcg_plane_angle.PLANES). The index is 100 * sum(c_k) / sum(|c_k|): +100 when
every step turns counterclockwise about the origin in the (a, b) axes drawn with a to the right and b upward, -100
when every step turns clockwise, near 0 for a figure-of-eight with equal lobes. Its magnitude says how consistent the
direction is. With `clockwise_positive=True` the sign is reversed. The area is taken about the origin, not about the
loop's own centre: a straight segment that misses the origin turns one way throughout and gives +/-100, and a closed
loop that does not enclose the origin gives less than 100 in magnitude. A loop whose swept area sum(|c_k|) is at
most `area_tol` times the square of its largest radius has no direction (NaN): only radial steps, along lines
through the origin (up to rounding). A sample that is not finite also gives NaN.

For the horizontal plane (a = X left +, b = Z posterior +) the axes drawn this way show the loop as seen from above
(the head), the subject's left to the right and the back upward.

Revision History:
    2026: First release (ecg-diagnosis project)
    2026: Comments and help text

Authors:
    Reza Sameni, 2026

References:
    The signed area of a closed polygon (shoelace formula). The index and its normalisation are this function's
    own definition; no published rotation index is followed.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.features._vcg_window import window_knots
from oset.ecg.features.vcg_at import vcg_at
from oset.ecg.features.vcg_plane_angle import _plane_components

PERCENT = 100.0     # full scale of the index (percent)


def vcg_rotation_index(vcg, start, stop, plane="horizontal", clockwise_positive=False, area_tol=1e-9):
    """Rotation index of the loop `vcg` (3 x n) over [start, stop] (fractional sample indices; the loop is a straight
    line between samples, its ends interpolated) in `plane`.

    Parameters
    ----------
    vcg : array_like
        3 x n loop (rows X, Y, Z; any amplitude unit: the index does not depend on it).
    start, stop : float
        Window, as (fractional) 0-based sample indices, 0 <= start < stop <= n - 1.
    plane : {"frontal", "horizontal", "sagittal"}, optional
        The plane (vcg_plane_angle.PLANES). Default "horizontal".
    clockwise_positive : bool, optional
        Reverse the sign (clockwise positive). Default False.
    area_tol : float, optional
        Unitless: a loop whose swept area is at most this times its largest squared radius has no direction.
        Default 1e-9.

    Returns
    -------
    float
        -100 .. 100 (percent, dimensionless; counterclockwise positive, or clockwise positive with
        `clockwise_positive`); NaN when the loop sweeps no area about the origin (only radial steps)
        or a sample is not finite.

    Raises
    ------
    ValueError
        The window is not inside the loop or has no length.

    Examples
    --------
    Direction of the QRS loop of a Frank-lead VCG (3 x n) in the horizontal plane, between the delineated QRS onset
    and offset (fractional 0-based indices):

    >>> r = vcg_rotation_index(vcg, qrs_on, qrs_off, plane="horizontal")  # doctest: +SKIP

    A quarter circle traced counterclockwise in the frontal plane gives +100:

    >>> th = np.linspace(0, np.pi / 2, 20)
    >>> loop = np.vstack([np.cos(th), np.sin(th), np.zeros_like(th)])
    >>> round(vcg_rotation_index(loop, 0, 19, plane="frontal"))
    100
    """
    vcg = np.asarray(vcg, dtype=float)
    # The window must lie inside the loop and have a length.
    if start < 0 or stop > vcg.shape[1] - 1 or stop <= start:
        raise ValueError(f"window {start}..{stop} is not inside the loop (0..{vcg.shape[1] - 1})")
    # The loop at the knots (window ends interpolated, every whole sample between), projected on the plane.
    pts = np.stack([vcg_at(vcg, t) for t in window_knots(start, stop)], axis=1)
    a, b = _plane_components(pts, plane)
    # Signed area (cross product) of each step about the origin: positive for a counterclockwise turn.
    c = a[:-1] * b[1:] - b[:-1] * a[1:]
    total = float(np.sum(np.abs(c)))
    # No direction (NaN) when the swept area is at most area_tol times the largest squared radius (steps that sweep no
    # area about the origin, up to rounding), or when a sample is not finite.
    scale = float(np.max(a ** 2 + b ** 2))
    if not np.isfinite(total) or total <= area_tol * scale:
        return float("nan")
    # Net over total swept area, in percent: +-100 when every step turns the same way.
    r = PERCENT * float(np.sum(c)) / total
    return -r if clockwise_positive else r
