"""
vcg_plane_angle - Angle (degrees) of a vectorcardiographic vector, or of each vector of a loop, projected on one of
the three body planes.

    deg = vcg_plane_angle(v, plane="frontal", flip_second=False, convention="posterior")

Input frame: rows X (left +), Y (inferior +), Z (posterior +), the frame of Frank's leads standardized by the AHA in
1967 (Malmivuo and Plonsey 1995, Appendix A) and of the outputs of oset.ecg.modeling.vcg_construction (e.g. the Kors
and inverse Dower transforms of the 12-lead ECG). The three components are in one unit (e.g. mV, or mV*ms for
areas); the angles do not depend on it.

Two published conventions differ in the sense of the horizontal-plane angle (the azimuth); `convention` selects one.
Angles are atan2 of the second component over the first, in degrees, in (-180, 180]:
- convention="posterior" (default): +90 deg is posterior.
    "frontal"     atan2(Y, X): 0 = left, +90 = inferior, -90 = superior, 180 = right (hexaxial convention: lead I
                  at 0, aVF at +90; see ecg_frontal_axis).
    "horizontal"  atan2(Z, X): 0 = left, +90 = posterior, -90 = anterior, 180 = right. This is the azimuth of the
                  AHA (1967) system as converted by Malmivuo and Plonsey (1995, Table A.1: their azimuth
                  A = AHA azimuth H + 90 deg, same sense), and the definition stated by Waks et al. (2026) and
                  Rosas Diaz et al. (2026).
    "sagittal"    atan2(Y, Z): 0 = posterior, +90 = inferior, -90 = superior, 180 = anterior.
- convention="anterior": +90 deg is anterior (Sur et al. 2013, with Z posterior positive, designate the left end of
  the X axis and the anterior end of the Z axis as 0 and +90 deg of the azimuth). The Z component enters the angles
  with its sign reversed; the input frame is unchanged:
    "frontal"     unchanged (no Z component).
    "horizontal"  atan2(-Z, X): 0 = left, +90 = anterior, -90 = posterior, 180 = right.
    "sagittal"    atan2(Y, -Z): 0 = anterior, +90 = inferior, -90 = superior, 180 = posterior.
None of the sources cited defines a sagittal-plane angle: its zero direction (the positive Z end of the convention)
and sense (toward inferior) are the choice of this function, consistent with the other two planes.

With `flip_second=True` the sign of the second component is reversed after the convention is applied (a plain sign
reversal, e.g. a superior-positive frontal angle; not a published convention). The angle is NaN where the projection
is zero (no direction) or not finite.

Typical uses are the frontal, horizontal and sagittal angles of the maximal QRS or T vector of a VCG (Frank leads
or leads synthesized from the 12-lead ECG).

Revision History:
    2026: First release (ecg-diagnosis project)
    2026: Option convention ('posterior', the default and previous behaviour, or 'anterior') for the sense of the horizontal-plane angle; references replaced by sources of the frame and of both conventions; a single vector given as 1 x 3 or 3 x 1 is read as a vector (Python as MATLAB)

Authors:
    Reza Sameni, 2026

References:
    J. Malmivuo and R. Plonsey, Bioelectromagnetism: Principles and Applications of Bioelectric and Biomagnetic
    Fields, Oxford University Press, 1995, Appendix A (Sec. A.1: Frank's and the AHA (1967) frame, X left, Y down,
    Z back; Sec. A.5 and Table A.1: conversion of the AHA azimuth), https://www.bem.fi/book/aa/aa.htm.
    J.W. Waks, M.-F. Poulin, P. Tung, et al., Peak QRS/T ratio and the spatial ventricular gradient differentiate
    acute vs chronic left bundle branch block after transcatheter aortic valve replacement, Heart Rhythm O2
    2026;7(5):928-937, doi:10.1016/j.hroo.2026.01.023 (Methods, ECG/VCG analysis: azimuth 0 deg left, +90 deg
    posterior, -90 deg anterior).
    C. Rosas Diaz, H.F. Stabenau, P. Tung, et al., Time-varying spatial ventricular gradient orientation is
    associated with anthracycline heart failure, JACC: Advances 2026;5(11):103353, doi:10.1016/j.jacadv.2026.103353
    (Methods, ECG data and SVG calculation; Figure 2D: transverse plane, positive azimuth posterior).
    S. Sur, L. Han, L.G. Tereshchenko, Comparison of sum absolute QRST integral, and temporal variability in
    depolarization and repolarization, measured by dynamic vectorcardiography approach, in healthy men and women,
    PLoS ONE 2013;8(2):e57175, doi:10.1371/journal.pone.0057175 (Methods, SAI QRST and SVG: azimuth +90 deg at the
    anterior end of Z).
    Related: oset.ecg.features.ecg_frontal_axis (the frontal axis from leads I and aVF, on the hexaxial reference
    system).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

#: plane -> (row of the first component, row of the second component); rows 0 = X, 1 = Y, 2 = Z
PLANES = {"frontal": (0, 1), "horizontal": (0, 2), "sagittal": (2, 1)}
HALF_TURN_DEG = 180.0       # deg: the closed end of the output range (-180, 180]
#: convention -> sign of the Z component in the angles (Z posterior + in the input)
CONVENTIONS = {"posterior": 1.0, "anterior": -1.0}
Z_ROW = 2                   # row of the Z component


def _plane_components(v, plane):
    """(first, second) components of `v` (3,) or 3 x n in `plane` (see PLANES): two scalars for a vector, two
    length-n rows for a loop. Shared with vcg_magnitude and vcg_rotation_index."""
    if plane not in PLANES:
        raise ValueError(f"unknown plane {plane!r} ({', '.join(PLANES)})")
    a, b = PLANES[plane]
    v = np.asarray(v, dtype=float)
    return v[a], v[b]


def vcg_plane_angle(v, plane="frontal", flip_second=False, convention="posterior"):
    """Angle of the projection of `v` on `plane`.

    Parameters
    ----------
    v : array_like
        A vector (3 elements, any orientation) or a loop (3 x n): X (left +), Y (inferior +), Z (posterior +), in
        one unit.
    plane : str
        "frontal" (default), "horizontal" or "sagittal".
    flip_second : bool
        Reverse the sign of the second component, after the convention (a plain sign reversal). Default False.
    convention : str
        "posterior" (default: +90 deg posterior in the horizontal plane) or "anterior" (+90 deg anterior); see the
        module help.

    Returns
    -------
    float or ndarray
        Degrees in (-180, 180]: a float for a vector, n values for a loop; NaN where the projection is zero or not
        finite.

    Examples
    --------
    >>> vcg_plane_angle([1.0, 1.0, 0.0])                                    # left and inferior
    45.0
    >>> vcg_plane_angle([0.0, 0.0, -1.0], plane="horizontal")               # anterior
    -90.0
    >>> vcg_plane_angle([0.0, 0.0, -1.0], plane="horizontal", convention="anterior")
    90.0
    """
    if convention not in CONVENTIONS:
        raise ValueError(f"unknown convention {convention!r} ({', '.join(CONVENTIONS)})")
    v = np.asarray(v, dtype=float)
    # A single vector in any orientation (3,), (1, 3) or (3, 1) is read as (3,).
    if v.size == 3 and np.ndim(v) == 2 and 1 in v.shape:
        v = v.ravel()
    a, b = _plane_components(v, plane)
    # The 'anterior' convention reverses the Z component (the second one in 'horizontal', the first in 'sagittal').
    if CONVENTIONS[convention] < 0:
        rows = PLANES[plane]
        if rows[1] == Z_ROW:
            b = -b
        elif rows[0] == Z_ROW:
            a = -a
    # A plain sign reversal of the second component, after the convention.
    if flip_second:
        b = -b
    deg = np.degrees(np.arctan2(b, a))
    # atan2 gives [-180, 180]; -180 is mapped to 180 so that the range is (-180, 180], as in ecg_frontal_axis.
    deg = np.where(deg <= -HALF_TURN_DEG, deg + 2 * HALF_TURN_DEG, deg)
    # A zero or non-finite projection has no direction.
    deg = np.where((a == 0) & (b == 0), np.nan, deg)
    deg = np.where(np.isfinite(a) & np.isfinite(b), deg, np.nan)
    # A single vector gives a float, a loop an array.
    return float(deg) if np.ndim(deg) == 0 else deg
