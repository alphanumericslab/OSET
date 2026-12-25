"""
ecg_axis_angle - Operations on ECG axis angles (degrees): bring an angle into a 360-degree range, the angular
separation of two directions (0 to 180), the signed difference of two angles in a range, and the circular mean
of several estimates of one direction (with an optional largest accepted deviation).

    deg = ecg_axis_angle(a, b=None, kind="normalize", low=-180.0, include_low=False, max_deviation_deg=None)

Angles are directions on a circle, so the mean is the direction of the sum of the unit vectors (350 and 10
average to 0, not 180). NaN estimates (no direction) are left out of the mean; estimates that cancel exactly, or
that deviate from their mean by more than `max_deviation_deg`, give NaN (no single direction).

Angles are in degrees on the hexaxial convention of the frontal axis (lead I at 0, aVF at +90, clockwise positive).

Typical use: comparing or averaging frontal QRS axis estimates (e.g. from different lead pairs), or the QRS-T
angle as the separation of the QRS and T axes.

Revision History:
    2026: First release (ecg-diagnosis project, ecg_diagnosis/measure/axis.py and more_anglemean.py)

Authors:
    Reza Sameni, 2026

References:
    ecg-diagnosis project (2026), the neutral measurement layer, ecg_diagnosis/measure/axis.py and
    more_anglemean.py.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import math

import numpy as np

KINDS = ("normalize", "separation", "difference", "circular_mean")
FULL_TURN_DEG = 360.0  # deg
HALF_TURN_DEG = 180.0  # deg
#: unitless, per estimate: in the circular mean, a resultant of the angle estimates' unit vectors shorter than this
#: times their number means the estimates cancel (rounding error about 1e-16 per vector; the direction is undefined)
CANCEL_TOL = 1e-9


def _normalize_angle(angle, low=-180.0, include_low=False):
    """`angle` (deg) in (low, low + 360], or in [low, low + 360) with include_low=True."""
    a = (angle - low) % FULL_TURN_DEG
    # In the half-open range (low, low + 360] the angle low itself is written low + 360.
    if not include_low and a == 0.0:
        a = FULL_TURN_DEG
    return a + low


def _separation(a, b):
    """The smaller angle (deg, 0 to 180) between the directions a and b (deg)."""
    d = abs(a - b) % FULL_TURN_DEG
    return FULL_TURN_DEG - d if d > HALF_TURN_DEG else d


def ecg_axis_angle(a, b=None, kind="normalize", low=-180.0, include_low=False, max_deviation_deg=None):
    """Angle operations for ECG axes.

    Parameters
    ----------
    a : float or array_like
        An angle in degrees; for kind "circular_mean" the estimates (a vector, NaN = no direction).
    b : float, optional
        The second angle (kinds "separation" and "difference").
    kind : {"normalize", "separation", "difference", "circular_mean"}
        `a` in the range; the smaller angle between `a` and `b` (0 to 180); a - b in the range; the circular mean
        of `a` in the range.
    low : float
        Lower end (deg) of the 360-degree output range (default -180).
    include_low : bool
        False (default): (low, low + 360]; True: [low, low + 360).
    max_deviation_deg : float, optional
        Kind "circular_mean": an estimate farther than this from the mean gives NaN (None: no check).

    Returns
    -------
    deg : float
        The angle in degrees; NaN when an input is missing, no estimate has a direction or the estimates do not
        agree.

    References
    ----------
    ecg-diagnosis project (2026), ecg_diagnosis/measure/axis.py (normalize, normalize_angle,
    angular_separation, angle_difference) and more_anglemean.py (mean_angle).

    See Also
    --------
    oset.ecg.features.ecg_frontal_axis, oset.ecg.features.ecg_angles

    Examples
    --------
    >>> ecg_axis_angle(190.0)                    # (-180, 180]
    -170.0
    >>> ecg_axis_angle(350.0, 10.0, kind="separation")
    20.0
    >>> ecg_axis_angle([350.0, 10.0], kind="circular_mean")
    0.0
    """
    if kind not in KINDS:
        raise ValueError(f"kind must be one of {', '.join(KINDS)}")
    if kind == "circular_mean":
        # NaN estimates have no direction and are left out; with none left there is no mean.
        used = [float(v) for v in np.asarray(a, dtype=float).ravel() if not math.isnan(v)]
        if not used:
            return float("nan")
        # Circular mean: the direction of the sum of the unit vectors of the estimates.
        x = sum(math.cos(math.radians(v)) for v in used)
        y = sum(math.sin(math.radians(v)) for v in used)
        # A resultant of (almost) zero length: the estimates cancel and give no single direction.
        if math.hypot(x, y) < CANCEL_TOL * len(used):
            return float("nan")
        mean = math.degrees(math.atan2(y, x))
        # The estimates agree on one direction only when none lies farther than max_deviation_deg from the mean.
        worst = max(_separation(v, mean) for v in used)
        if max_deviation_deg is not None and worst > max_deviation_deg:
            return float("nan")
        return _normalize_angle(mean, low, include_low)
    a = float(a)
    if kind != "normalize" and b is None:
        raise ValueError(f"kind {kind!r} needs the second angle b")
    if kind == "normalize":
        return float("nan") if math.isnan(a) else _normalize_angle(a, low, include_low)
    b = float(b)
    if math.isnan(a) or math.isnan(b):
        return float("nan")
    if kind == "separation":
        return _separation(a, b)
    # Difference: a - b brought into the output range (signed).
    return _normalize_angle(a - b, low, include_low)
