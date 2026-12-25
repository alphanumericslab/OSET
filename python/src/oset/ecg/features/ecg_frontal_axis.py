"""
ecg_frontal_axis - Frontal-plane electrical axis (degrees) from the projections of the heart vector on two frontal
leads (by default I and aVF, with the augmented-lead gain: atan2((2/sqrt(3)) aVF, I), in (-180, 180]).

    deg = ecg_frontal_axis(lead_i, lead_avf, augmented_gain=2/sqrt(3), lead_a="I", lead_b="aVF", low=-180.0,
                           include_low=False, zero_tol=0.0)

Revision History:
    2026: First release (ecg-diagnosis project)
    2026: Output range (-180, 180], as ecg_angles and vcg_plane_angle; any two frontal leads, other output ranges
        and a zero tolerance

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import math

import numpy as np

from .ecg_axis_angle import _normalize_angle

AUGMENTED_GAIN = 2.0 / np.sqrt(3.0)  # unitless: 2/sqrt(3), Einthoven
LEAD_ANGLES = {"I": 0.0, "II": 60.0, "aVF": 90.0, "III": 120.0, "aVR": -150.0, "aVL": -30.0}  # deg
AUGMENTED = ("aVR", "aVL", "aVF")  # leads whose projection is multiplied by augmented_gain
DEFAULT_LOW = -180.0  # deg: lower end of the default range (-180, 180]
#: unitless: |det| below this, the two lead directions lie on one line. On the 30 deg grid of the frontal leads det =
#: sin(tb - ta) is either at least 0.5 or a rounding zero (about 1e-16); any value between separates them.
COLLINEAR_TOL = 1e-9


def ecg_frontal_axis(lead_i, lead_avf, augmented_gain=AUGMENTED_GAIN, lead_a="I", lead_b="aVF", low=DEFAULT_LOW,
                     include_low=False, zero_tol=0.0):
    """Frontal axis from the projections on two frontal leads (default I and aVF).

    In the Einthoven (equilateral triangle) model a limb lead records the projection of the frontal heart vector v
    of angle theta on its direction, e.g. I = |v| cos(theta), while an augmented lead records sqrt(3)/2 of that
    projection, e.g. aVF = (II + III) / 2 = (sqrt(3)/2) |v| sin(theta). With the default leads I and aVF,
    (2/sqrt(3)) aVF and I are therefore the two orthogonal components of v and the axis is
    ``theta = atan2((2/sqrt(3)) aVF, I)``, in (-180, 180] as in ecg_angles and vcg_plane_angle. With
    ``augmented_gain=1`` the classical approximation atan2(aVF, I) of ecg_angles is returned.

    Any two non-collinear frontal leads may be given. Their directions follow the hexaxial reference system
    (clockwise positive: I 0, II 60, aVF 90, III 120, aVR -150, aVL -30 degrees); the projections on aVR, aVL and
    aVF are multiplied by `augmented_gain`, and the 2 x 2 linear system p = x cos(theta_lead) + y sin(theta_lead)
    of the two projections is solved for the components (x, y) of the vector. Typical inputs are the net
    deflections (or areas) of the QRS complex, the P wave or the T wave of an average beat, all in one unit. `low`
    and `include_low` choose another 360-degree output range, and both projections within `zero_tol` of zero give
    an indeterminate axis (NaN).

    Parameters
    ----------
    lead_i, lead_avf : float
        The projections (amplitudes, net deflections or areas) on `lead_a` and `lead_b` (default I and aVF), in
        one unit.
    augmented_gain : float
        Factor applied to the projections on aVR, aVL and aVF (unitless; default 2/sqrt(3)).
    lead_a, lead_b : str
        Two different, non-collinear frontal leads (I, II, III, aVR, aVL, aVF).
    low : float
        Lower end (deg) of the 360-degree output range (default -180).
    include_low : bool
        False: (low, low + 360]; True: [low, low + 360).
    zero_tol : float
        Both projections within this of zero (unit of lead_i and lead_avf): no vector, NaN (default 0).

    Returns
    -------
    float
        Axis in degrees, in the output range (default -180 < axis <= 180); NaN when both are within `zero_tol` of
        0 or one is not finite.

    Raises
    ------
    ValueError
        A lead that is not a frontal lead, or two leads on one line.

    See Also
    --------
    oset.ecg.features.ecg_angles, oset.ecg.features.ecg_axis_angle, oset.ecg.features.vcg_plane_angle

    References
    ----------
    P. Kligfield, L.S. Gettes, J.J. Bailey, et al., Recommendations for the standardization and interpretation of
    the electrocardiogram, part I: the electrocardiogram and its technology. A scientific statement from the AHA,
    ACCF and HRS, Circulation 2007;115(10):1306-1324, doi:10.1161/CIRCULATIONAHA.106.180200 (hexaxial reference
    system).

    Examples
    --------
    QRS axis from the net QRS deflections (uV) of leads I and aVF:

    >>> round(ecg_frontal_axis(600.0, 400.0), 1)
    37.6
    >>> qrs_axis = ecg_frontal_axis(ii_net, avl_net, lead_a="II", lead_b="aVL")  # doctest: +SKIP
    """
    for lead in (lead_a, lead_b):
        if lead not in LEAD_ANGLES:
            raise ValueError(f"{lead!r} is not a frontal lead ({', '.join(LEAD_ANGLES)})")
    a, b = float(lead_i), float(lead_avf)
    # A zero or undefined vector has no direction.
    if not (np.isfinite(a) and np.isfinite(b)) or (abs(a) <= zero_tol and abs(b) <= zero_tol):
        return float("nan")
    if (lead_a, lead_b) == ("I", "aVF"):
        # aVF scaled to the full inferior component; lead I is the left component.
        deg = float(np.degrees(np.arctan2(augmented_gain * b, a)))
        deg = 180.0 if deg <= -180.0 else deg  # deg: -180 is mapped to 180, the range (-180, 180]
    else:
        # Two other leads: scale the augmented leads to full projections (an augmented lead records sqrt(3)/2 of
        # the component along its direction), then solve the 2 x 2 system of the two projections
        # p = x cos(theta) + y sin(theta) for the vector (x, y), theta the lead direction.
        pa = a * (augmented_gain if lead_a in AUGMENTED else 1.0)
        pb = b * (augmented_gain if lead_b in AUGMENTED else 1.0)
        ta, tb = math.radians(LEAD_ANGLES[lead_a]), math.radians(LEAD_ANGLES[lead_b])
        det = math.cos(ta) * math.sin(tb) - math.sin(ta) * math.cos(tb)  # sin(tb - ta): 0 for leads on one line
        if abs(det) < COLLINEAR_TOL:
            raise ValueError(f"leads {lead_a} and {lead_b} lie on one line; an axis needs two different directions")
        x = (pa * math.sin(tb) - pb * math.sin(ta)) / det
        y = (pb * math.cos(ta) - pa * math.cos(tb)) / det
        deg = _normalize_angle(math.degrees(math.atan2(y, x)))  # into (-180, 180], as the I/aVF branch
    # Another output range only when asked; the default range is already (-180, 180].
    if low == DEFAULT_LOW and not include_low:
        return deg
    return _normalize_angle(deg, low, include_low)
