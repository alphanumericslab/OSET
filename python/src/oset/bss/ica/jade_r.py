"""
jade_r - Blind separation of real signals with JADE (joint approximate diagonalization of
eigenmatrices).

This function is the OSET entry point of the Python port of J.-F. Cardoso's jadeR, which is kept
with the terms of the JADE package (see third_party/README.md) in the folder oset/_third_party/jade/
of the package, shipped with OSET; the original MATLAB files and the MATLAB port are in third_party/jade/ of the repository.
This module holds no JADE code: it calls oset._third_party.jade.jade_r.

Revision History:
    2026: the JADE port moved to oset/_third_party/jade/ (kept with its own terms); this module
          calls it

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from oset._third_party.jade.jade_r import jade_r as _jade_r


def jade_r(X, m=None):
    """Separating matrix of real-valued signals by JADE.

    Calls oset._third_party.jade.jade_r (the port of J.-F. Cardoso's jadeR, kept with its own
    terms), whose docstring describes the method (whitening, fourth-order cumulant matrices, joint
    diagonalization by Jacobi rotations).

    Parameters
    ----------
    X : array_like
        Real data matrix, shape (n, T): n sensors (channels) by T samples (any amplitude unit, the
        same for all channels).
    m : int, optional
        Number of sources to extract (default n); m must not exceed n.

    Returns
    -------
    B : ndarray
        Separating matrix, shape (m, n; inverse units of X); ``B @ X`` are the estimated sources,
        dimensionless with unit variance,
        sorted by decreasing norm of the columns of the mixing matrix ``pinv(B)``; the first column
        of B is non-negative.

    Raises
    ------
    ValueError
        If ``m > n`` (MATLAB error ``jade_r:sources``).

    References
    ----------
    J.-F. Cardoso and A. Souloumiac, "Blind beamforming for non Gaussian signals," IEE
    Proceedings-F, vol. 140, no. 6, pp. 362-370, 1993, doi:10.1049/ip-f-2.1993.0054.

    J.-F. Cardoso, "High-order contrasts for independent component analysis," Neural
    Computation, vol. 11, no. 1, pp. 157-192, 1999, doi:10.1162/089976699300016863.

    Examples
    --------
    >>> import numpy as np
    >>> rng = np.random.default_rng(1)
    >>> t = np.arange(5000)
    >>> s = np.vstack([np.mod(t, 97) / 97 - 0.5, rng.random(5000) - 0.5])
    >>> x = np.array([[1, 0.5], [0.3, 1]]) @ s
    >>> jade_r(x).shape
    (2, 2)
    """
    return _jade_r(X, m)
