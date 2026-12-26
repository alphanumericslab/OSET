"""
vcg_magnitude - Magnitude of every vector of a vectorcardiographic loop, spatial or projected on a body plane.

    m = vcg_magnitude(vcg)                      # spatial magnitude |(X, Y, Z)|
    m = vcg_magnitude(vcg, plane="frontal")     # magnitude of the projection on a plane

The spatial magnitude is (x^2 + y^2 + z^2)^(1/2) of the orthogonal leads (Kligfield et al. 2007, p. 6 of the PDF);
the planar magnitude is that of the two components in one of the body planes (vcg_plane_angle.PLANES). The output is
in the amplitude unit of the input.

Revision History:
    2026: First release (ecg-diagnosis project, in vcg_window_vectors); own module in OSET
    2026: Comments and help text
    2026 (v5.1.0): One vector given as a 1 x 3 row returns its magnitude, as in MATLAB (it returned the three
        absolute values, or raised IndexError with a plane); a 3 x 1 column stays a loop of one sample

Authors:
    Reza Sameni, 2026

References:
    P. Kligfield, L.S. Gettes, J.J. Bailey, et al., Recommendations for the standardization and interpretation of
    the electrocardiogram, part I: the electrocardiogram and its technology. A scientific statement from the AHA,
    ACCF and HRS, Circulation 2007;115(10):1306-1324, doi:10.1161/CIRCULATIONAHA.106.180200 (p. 6 of the PDF: the
    spatial magnitude (x^2 + y^2 + z^2)^(1/2) of the orthogonal leads).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.features.vcg_plane_angle import _plane_components


def vcg_magnitude(vcg, plane=None):
    """Magnitude of every vector of `vcg` (3 x n): spatial (plane None) or of its projection on `plane`.

    The vectorcardiogram (VCG) represents the cardiac dipole by the three orthogonal leads X (left +), Y
    (inferior +) and Z (posterior +), e.g. Frank leads or leads synthesized from the 12-lead ECG. The spatial
    magnitude of a vector is its Euclidean length; the planar magnitude is the length of its projection on one of
    the body planes, i.e. of its two components in the plane (frontal: X, Y; horizontal: X, Z; sagittal: Z, Y;
    see vcg_plane_angle). Typical uses are the magnitude of the maximal QRS or T vector and the magnitude profile
    of a loop.

    Parameters
    ----------
    vcg : array_like
        3 x n loop (rows X, Y, Z), or one vector (3 elements, any orientation: (3,) or a 1 x 3 row; a 3 x 1
        column is a loop of one sample).
    plane : {None, "frontal", "horizontal", "sagittal"}, optional
        None (default): the spatial magnitude; otherwise the magnitude of the two components in the plane.

    Returns
    -------
    ndarray or float
        n magnitudes (a float for a single vector (3,) or 1 x 3; an array of one value for a 3 x 1 column, the
        counterpart of MATLAB's scalar), in the amplitude unit of `vcg`.

    Examples
    --------
    Magnitude profile of the QRS loop and of its frontal-plane projection:

    >>> m3 = vcg_magnitude(vcg[:, qrs_on:qrs_off + 1])  # doctest: +SKIP
    >>> m2 = vcg_magnitude(vcg[:, qrs_on:qrs_off + 1], plane="frontal")  # doctest: +SKIP
    """
    vcg = np.asarray(vcg, dtype=float)
    # A single vector given as a 1 x 3 row is read as (3,) (MATLAB: any orientation); a 3 x 1 column already is a
    # loop of one sample.
    if vcg.shape == (1, 3):
        vcg = vcg.ravel()
    # Spatial magnitude: the Euclidean length of each column.
    if plane is None:
        return np.sqrt(np.sum(vcg ** 2, axis=0))
    # Planar magnitude: the length of the two components that lie in the plane.
    a, b = _plane_components(vcg, plane)
    return np.hypot(a, b)
