"""
ecg_angles - Angle (degrees) of a vector given by two orthogonal ECG components: atan2(A, B).

    angle = ecg_angles(A, B)

Revision History:
    2026: First release (ECG feature extraction, MATLAB), as calculate_ecg_angle
    2026: Python port (Reza Sameni); renamed ecg_angles (the MATLAB name calculate_ecg_angle is kept as a
        deprecated wrapper)

Authors:
    Seyedeh Somayyeh Mousavi and Reza Sameni, 2026
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def ecg_angles(A, B):
    """Angle (degrees) of the vector given by two orthogonal ECG components.

    Returns the four-quadrant angle atan2(A, B), in degrees, of the vector whose components along two orthogonal
    directions are A and B. A typical use is the frontal-plane electrical axis of the P wave, the QRS complex or the
    T wave from the net amplitudes (or areas) of two leads: with A from lead aVF (inferior, +90 deg) and B from
    lead I (leftward, 0 deg), the angle follows the hexaxial convention (clockwise positive, inferior axes
    positive). The two components are used as given; no lead gain is corrected here (see
    oset.ecg.features.ecg_frontal_axis for the augmented-lead gain 2/sqrt(3) of aVF).

    Parameters
    ----------
    A : float
        Scalar component along the vertical (numerator) direction, e.g. the net QRS amplitude of lead aVF.
    B : float
        Scalar component along the horizontal (denominator) direction, e.g. the net QRS amplitude of lead I (same
        unit as A).

    Returns
    -------
    float
        atan2(A, B) in degrees, in (-180, 180] (-180 only for A = -0, as atan2); NaN if A or B is not finite.

    Examples
    --------
    QRS axis from the net QRS amplitudes (mV) of leads aVF and I (a normal axis):

    >>> round(ecg_angles(0.6, 0.9), 1)
    33.7
    """
    # A missing component (NaN or Inf) leaves the direction undefined.
    if np.isfinite(A) and np.isfinite(B):
        return float(np.degrees(np.arctan2(A, B)))
    return np.nan
