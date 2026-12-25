"""
amuse - Algorithm for Multiple Unknown Signals Extraction (AMUSE): blind source separation at a
fixed lag by generalized eigenvalue decomposition.

Revision History:
    2026: First release

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numbers

import numpy as np

from oset.generic.linear_algebra._gevd import gevd_spd


def amuse(x, tau):
    """AMUSE blind source separation at a fixed lag.

    The observations are modeled as an instantaneous mixture x(t) = A s(t) of mutually uncorrelated
    sources with different autocorrelations. AMUSE finds the separating vectors w that are the
    stationary points of the normalized autocorrelation at a fixed lag tau,

        rho(w) = w' C(tau) w / (w' C w),

    where C(tau) is the (symmetrized) lagged covariance at lag tau and C the zero-lag covariance.
    These are the generalized eigenvectors of the pair (C(tau), C): C whitens the data and C(tau)
    is diagonalized in the whitened space in one step. The components are ranked by descending
    rho, i.e. from the most to the least correlated at lag tau (e.g. slow or narrow-band sources
    first for a small tau). Only second-order statistics are used, so Gaussian sources are
    separable as long as their autocorrelations differ at lag tau.

    Parameters
    ----------
    x : array_like
        Input data (channels x samples). It should be zero-mean (the channel means are not
        removed: the matrices are correlation matrices, as in pica).
    tau : int
        Lag in samples (required; a positive integer smaller than the number of samples). Its
        choice depends on the autocorrelations of the sources (they must differ at this lag), so
        it has no default.

    Returns
    -------
    y : ndarray
        Components ranked by descending normalized autocorrelation at lag tau (channels x
        samples), y = W x, each of unit power (w' C w = 1; y dimensionless, W in inverse units of
        x, A in units of x).
    W : ndarray
        Separation matrix (channels x channels), one separating vector per row.
    A : ndarray
        Mixing matrix (channels x channels), the pseudo-inverse of W; its columns are the spatial
        maps of the components.
    lambda_ : ndarray
        Generalized eigenvalues in descending order (channels,; dimensionless): the normalized autocorrelation
        w' C(tau) w / w' C w of each component at lag tau.

    Raises
    ------
    ValueError
        If tau is not a positive integer smaller than the number of samples.

    Notes
    -----
    Estimators: C(tau) = x[:, :T - tau] @ x[:, tau:].T / (T - tau) (T: number of samples),
    symmetrized, and C = x @ x.T / T, each normalized by its number of products, without
    demeaning.

    The generalized eigenvalue decomposition is gevd_spd: C is regularized only when its smallest
    eigenvalue is <= sqrt(eps) times its largest one (linearly dependent channels), the components
    are sorted by descending eigenvalue, and the signs are deterministic (the entry of largest
    magnitude of each row of W is positive).

    Relation to the original AMUSE (Tong et al. 1990, "Summary of AMUSE", steps I-VII): the
    original whitens the data with the m largest singular values of the covariance Rx after
    subtracting an estimated noise variance sigma^2 (whitening matrix diag(1/sqrt(psi_i)) Us',
    psi_i = lambda_i - sigma^2), then takes the eigenvectors of (Ry(tau) + Ry(tau)')/2,
    Ry(tau) = E[y(t) y(t - tau)'], of the whitened data y. This function is equivalent to AMUSE
    steps I-V for m = n (all channels) with no noise-variance subtraction.

    Identifiability: the sources must have distinct normalized autocorrelations at lag tau, i.e.
    distinct generalized eigenvalues (assumption A5 of Tong et al.); sources with equal
    autocorrelations at tau are not separated (their components are any rotation of them). Trying
    several lags, or a joint diagonalization of several lagged covariances, is the usual remedy.

    Relation to pica: pica uses the same generalized eigenvalue decomposition with a
    phase-matched lag that follows the beats (the lag between samples of equal cardiac phase
    varies from beat to beat); amuse uses a fixed lag tau for all samples.

    The MATLAB amuse gives the same results.

    References
    ----------
    L. Tong, V. C. Soon, Y. F. Huang, and R. Liu, "AMUSE: a new blind identification algorithm," in
    Proc. IEEE International Symposium on Circuits and Systems (ISCAS), New Orleans, LA, 1990,
    pp. 1784-1787, doi:10.1109/ISCAS.1990.111981.

    L. Tong, R.-W. Liu, V. C. Soon, and Y.-F. Huang, "Indeterminacy and identifiability of blind
    identification," IEEE Transactions on Circuits and Systems, vol. 38, no. 5, pp. 499-509, May
    1991, doi:10.1109/31.76486.

    Examples
    --------
    Separate a sinusoid from an AR(1) noise process mixed on two channels; at lag 5 the sinusoid
    (period 100 samples) is the more autocorrelated source and comes first:

    >>> import numpy as np
    >>> from scipy.signal import lfilter
    >>> t = np.arange(10000)
    >>> s = np.vstack([np.sin(2 * np.pi * 0.01 * t), lfilter([1], [1, -0.9], np.random.randn(10000))])
    >>> x = np.array([[1, 0.6], [-0.4, 1]]) @ s
    >>> y, W, A, lambda_ = amuse(x, 5)
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    T = x.shape[1]
    # The lag must leave at least one lagged product in the record
    if isinstance(tau, bool) or not isinstance(tau, (numbers.Integral, numbers.Real)) or np.ndim(tau) \
            or tau != np.round(tau) or not 1 <= tau < T:
        raise ValueError(f"tau must be a positive integer smaller than the number of samples ({T}).")
    tau = int(tau)
    # Lagged covariance at lag tau and zero-lag covariance, each normalized by its number of
    # products (no demeaning: x is assumed zero-mean)
    Ctau = x[:, :T - tau] @ x[:, tau:].T / (T - tau)
    C = x @ x.T / T
    # Symmetric parts: the lagged products of a finite record are not exactly symmetric, and only
    # the symmetric part enters the Rayleigh quotient rho(w)
    Ctau = (Ctau + Ctau.T) / 2
    C = (C + C.T) / 2
    # Generalized eigenvalue decomposition of (C(tau), C): rows of W normalized to W C W' = I,
    # descending eigenvalues, deterministic signs (the entry of largest magnitude of each row of W
    # is positive)
    W, lambda_ = gevd_spd(Ctau, C, True)[:2]
    return W @ x, W, np.linalg.pinv(W), lambda_
