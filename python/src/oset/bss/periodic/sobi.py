"""
sobi - Second-order blind identification (SOBI): blind source separation by joint diagonalization
of lagged covariance matrices.

This function is the OSET entry point of an independent implementation of SOBI, the method of
A. Belouchrani, K. Abed-Meraim, J.-F. Cardoso and E. Moulines, which is kept with its own terms
(see third_party/README.md) in the folder oset/_third_party/sobi/ of the package, shipped with OSET;
the MATLAB implementation is in third_party/sobi/oset-port/ of the repository. This module holds no
SOBI code: it calls oset._third_party.sobi.sobi.

Revision History:
    2026 (v5.1.0): First version.

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from oset._third_party.sobi.sobi import sobi as _sobi


def sobi(x, n_lags=10, max_sweeps=100, tol=1e-10):
    """Blind separation of temporally colored sources by SOBI.

    Calls oset._third_party.sobi.sobi (an independent implementation of the published method,
    kept with its own terms), whose docstring describes the method: whitening, then joint
    diagonalization of the symmetrized covariances at the lags 1..n_lags by Jacobi rotations.
    SOBI separates mutually uncorrelated sources with different autocorrelations, Gaussian
    sources included; it extends amuse, which uses a single lag and fails when two sources have
    the same autocorrelation at that lag.

    Parameters
    ----------
    x : array_like
        Observations (channels x samples; any units, the same for all the channels). The
        channel means are removed.
    n_lags : int, optional
        Number of lags (samples): the lags 1..n_lags are used; 1 <= n_lags < samples.
        Default 10.
    max_sweeps : int, optional
        Maximum number of Jacobi sweeps over all the channel pairs (>= 1). Default 100.
    tol : float, optional
        Rotations whose sine is below tol (unitless) are skipped; the iteration stops after a
        sweep without a rotation. Default 1e-10.

    Returns
    -------
    y : ndarray
        Components (channels x samples; unitless, unit variance), y = W (x - mean(x)), ranked
        by decreasing mean autocorrelation over the lags 1..n_lags (the slowest components
        first).
    W : ndarray
        Separating matrix (channels x channels; inverse units of x), one separating vector per
        row; the entry of largest magnitude of each row is positive.
    A : ndarray
        Mixing matrix (channels x channels; units of x), the inverse of W; its columns are the
        spatial maps of the components.

    Raises
    ------
    ValueError
        If x is not a matrix with at least two samples, n_lags or max_sweeps is out of range,
        or the channels are linearly dependent (reduce the dimension first, e.g. by principal
        component analysis).

    Notes
    -----
    The MATLAB sobi gives the same results.

    References
    ----------
    A. Belouchrani, K. Abed-Meraim, J.-F. Cardoso, and E. Moulines, "A blind source separation
    technique using second-order statistics," IEEE Transactions on Signal Processing, vol. 45,
    no. 2, pp. 434-444, 1997, doi:10.1109/78.554307.

    J.-F. Cardoso and A. Souloumiac, "Jacobi angles for simultaneous diagonalization," SIAM
    Journal on Matrix Analysis and Applications, vol. 17, no. 1, pp. 161-164, 1996,
    doi:10.1137/S0895479893259546.

    Examples
    --------
    Three autoregressive sources mixed on three channels:

    >>> import numpy as np
    >>> from scipy.signal import lfilter
    >>> rng = np.random.default_rng(0)
    >>> s = np.array([lfilter([1], [1, -a], rng.standard_normal(20000)) for a in (0.95, 0.5, -0.6)])
    >>> y, W, A = sobi(rng.standard_normal((3, 3)) @ s)
    >>> y.shape
    (3, 20000)
    """
    return _sobi(x, n_lags, max_sweeps, tol)
