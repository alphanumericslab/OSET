"""
cartesian_spherical_transform - Transform between Cartesian and n-dimensional spherical coordinates.

Revision History:
    2021: First release.
    2026: Renamed from CartesianSphericalTransform; Python port. An n x 1 column is one point,
        as in MATLAB, and gives a column output.

Authors:
    Reza Sameni, 2021-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def cartesian_spherical_transform(x, mode):
    """Transform between Cartesian and n-dimensional spherical coordinates.

    Converts a set of points (one per row) between Cartesian coordinates
    [x_1, ..., x_n] and hyperspherical coordinates [r, phi_1, ..., phi_{n-1}]
    of the n-sphere::

        x_1     = r cos(phi_1)
        x_2     = r sin(phi_1) cos(phi_2)
        ...
        x_{n-1} = r sin(phi_1) ... sin(phi_{n-2}) cos(phi_{n-1})
        x_n     = r sin(phi_1) ... sin(phi_{n-2}) sin(phi_{n-1})

    The forward transform uses r = ||x|| and
    phi_k = arccos(x_k / ||[x_k, ..., x_n]||), k = 1, ..., n-1, which gives
    phi_k in [0, pi]; the last angle is then given the sign of x_n so that
    phi_{n-1} spans (-pi, pi] (an azimuth). For 3-vectors, the 'CARTtoSPHR-ISO'
    mode returns the usual physics (ISO 80000-2) convention instead, with the
    polar angle measured from the z axis, e.g. for the direction of a cardiac
    dipole or a vectorcardiogram loop.

    Parameters
    ----------
    x : array_like
        m x n array of row-wise coordinates, one point per row (a 1-D vector or
        an n x 1 column is a single point):
        'CARTtoSPHR' and 'CARTtoSPHR-ISO': rows [x_1, ..., x_n];
        'SPHRtoCART': rows [r, phi_1, ..., phi_{n-1}] (radians).
    mode : {'CARTtoSPHR', 'SPHRtoCART', 'CARTtoSPHR-ISO'}
        'CARTtoSPHR': Cartesian to spherical coordinates (n-sphere convention
        above: phi_1..phi_{n-2} in [0, pi], phi_{n-1} in (-pi, pi]);
        'SPHRtoCART': the inverse; 'CARTtoSPHR-ISO': ISO (physics) convention
        for 3-vectors [x, y, z]: [r, theta, phi] with theta = arccos(z/r) in
        [0, pi] the polar angle from the z axis and phi = arctan2(y, x) in
        (-pi, pi] the azimuth.

    Returns
    -------
    y : ndarray
        Coordinates in the target system (angles in radians), same shape as x
        (a column in gives a column out, a 1-D vector a 1-D vector).

    Raises
    ------
    ValueError
        Unknown mode, or 'CARTtoSPHR-ISO' with points that are not 3-vectors.

    Notes
    -----
    - Undefined angles are NaN: in 'CARTtoSPHR', phi_k when x_k, ..., x_n are
      all zero (e.g. all angles of the origin); in 'CARTtoSPHR-ISO', phi on the
      z axis (x = y = 0) and theta at the origin.
    - For n = 3 the n-sphere convention measures phi_1 from the x_1 axis and
      phi_2 in the (x_2, x_3) plane; it differs from the ISO convention.

    References
    ----------
    L. E. Blumenson, "A derivation of n-dimensional spherical coordinates,"
    The American Mathematical Monthly, vol. 67, no. 1, pp. 63-66, 1960, doi:10.2307/2308932.

    Examples
    --------
    Spherical coordinates of a 3-lead (x, y, z) vectorcardiogram sample:

    >>> v = [0.8, -0.3, 0.5]
    >>> s = cartesian_spherical_transform(v, "CARTtoSPHR-ISO")  # [r, theta, phi]
    >>> v2 = cartesian_spherical_transform(cartesian_spherical_transform(v, "CARTtoSPHR"), "SPHRtoCART")  # = v
    """
    # A vector is a single point: work on rows and restore the orientation at the end
    x = np.asarray(x, dtype=float)
    vector = x.ndim == 1
    was_column = x.ndim == 2 and x.shape[1] == 1 and x.shape[0] > 1  # MATLAB: a column is one point
    x = x.T if was_column else np.atleast_2d(x)
    y = np.zeros_like(x)
    # 0/0 on the axes gives the documented NaN angles
    with np.errstate(invalid="ignore", divide="ignore"):
        if mode == "SPHRtoCART":
            # Each coordinate is r times the product of the sines of the previous angles and the
            # cosine of its own; the last one ends with a sine
            factor = x[:, 0].copy()
            for k in range(x.shape[1] - 1):
                y[:, k] = factor * np.cos(x[:, k + 1])
                factor = factor * np.sin(x[:, k + 1])
            y[:, -1] = factor
        elif mode == "CARTtoSPHR":
            y[:, 0] = np.sqrt(np.sum(x ** 2, axis=1))
            # phi_k = arccos(x_k / norm of the trailing coordinates x_k..x_n), in [0, pi]
            for k in range(x.shape[1] - 1):
                y[:, k + 1] = np.arccos(x[:, k] / np.sqrt(np.sum(x[:, k:] ** 2, axis=1)))
            y[x[:, -1] < 0, -1] *= -1  # last angle is an azimuth: (-pi, pi]
        elif mode == "CARTtoSPHR-ISO":
            if x.shape[1] != 3:
                raise ValueError("CARTtoSPHR-ISO mode is only available for 3-vectors")
            y[:, 0] = np.sqrt(np.sum(x ** 2, axis=1))
            y[:, 1] = np.arccos(x[:, 2] / y[:, 0])  # theta: polar angle from the z axis
            # phi: azimuth in the x-y plane, +/-pi/2 on the y axis, undefined (NaN) on the z axis
            for m in range(x.shape[0]):
                if x[m, 0] != 0:
                    y[m, 2] = np.arctan2(x[m, 1], x[m, 0])
                else:
                    y[m, 2] = np.pi / 2 if x[m, 1] > 0 else -np.pi / 2 if x[m, 1] < 0 else np.nan
        else:
            raise ValueError("Undefined transformation mode.")
    if was_column:
        return y.T
    return y[0] if vector else y
