"""
nsca - Nonstationary component analysis (NSCA): extraction of temporal
nonstationarities from multichannel data.

Revision History:
    2014: First release.
    2023: Renamed from deprecated version NSCA.
    2026: Renamed nsca (nonstationary_component_analysis remains as an alias); deterministic
        signs; shared generalized eigenvalue decomposition gevd_spd (C regularized when it is not
        positive definite; results unchanged otherwise); new input legacy (the implementation
        before 2026). As MATLAB nsca.
    2026: Python version rewritten from the MATLAB code (modes, 0-based indexes, eigenvalue
        output).

Authors:
    Reza Sameni, 2014-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.linalg import eigh

from oset.generic.linear_algebra._gevd import gevd_spd


def nsca(x, I, J, mode=None, legacy=False):
    """Nonstationary component analysis (NSCA).

    Finds the linear combinations ``y = W @ x`` of the channels whose energy
    is largest in a time window ``I`` relative to a reference window ``J``.
    The separating vectors w (rows of ``W``) maximize the Rayleigh quotient

        lambda(w) = (w' B w) / (w' C w),

    where B and C are the second-order statistics (covariance or
    correlation, see ``mode``) of ``x`` over the samples ``I`` and ``J``. The
    maximizers are the generalized eigenvectors of the matrix pair (B, C),
    ``B w = lambda C w``, sorted by descending generalized eigenvalue. The
    first components are therefore the most "active" during ``I`` relative to
    ``J`` (e.g. an ocular artefact during the high-power segments of an EEG,
    an evoked response after the stimuli, or a cardiac wave inside a window
    around the R-peaks), and the last ones the least. The components are
    uncorrelated over both windows: ``W C W' = I`` and
    ``W B W' = diag(lambda)``, so ``lambda[k]`` is the ratio of the energy of
    the k-th component over ``I`` to its energy over ``J``. NSCA is used as
    the core of deflation-based subspace denoising (references 1 and 2): the
    first components are attenuated and the data are reconstructed with
    ``A = pinv(W)``.

    Parameters
    ----------
    x : array_like
        Multichannel signal, shape (N, T): N channels by T samples (any amplitude unit, the same
        for all channels).
    I : array_like of int
        0-based sample indexes of the window of interest, used for B.
    J : array_like of int
        0-based sample indexes of the reference window, used for C; often
        ``range(T)``.
    mode : {'COV', 'CORR', 'SYMM-COV'}, optional
        Second-order statistic of each window: 'COV' covariance (the channel
        means are removed); 'CORR' correlation ``x[:, I] @ x[:, I].T / len(I)``
        (the channel means are kept); 'SYMM-COV' covariance of the samples
        mirrored about zero, ``[x[:, I], -x[:, I]]``: the data are
        artificially zero-mean, so this equals the 'CORR' matrix up to the
        factor 2n/(2n - 1), n the number of samples (see reference 3).
        Default None ('COV').
    legacy : bool, optional
        True runs the implementation before 2026: ``scipy.linalg.eigh(B, C)``
        without regularization of C (with the same deterministic signs).
        Default False (None also means False): gevd_spd (see Notes).

    Returns
    -------
    y : ndarray
        Components, shape (N, T), ``y = W @ x``, sorted by descending lambda (dimensionless: unit
        power over window ``J``, since ``W C W' = I``).
    W : ndarray
        Separating matrix, shape (N, N); its rows are the generalized
        eigenvectors, normalized so that ``W C W' = I`` (inverse units of ``x``).
    A : ndarray
        Mixing matrix, shape (N, N), ``A = pinv(W)`` (units of ``x``);
        ``np.outer(A[:, k], y[k])`` is the contribution of the k-th component
        to ``x``.
    B : ndarray
        Statistic of ``x`` over window ``I``, shape (N, N), symmetrized (squared units of ``x``).
    C : ndarray
        Statistic of ``x`` over window ``J``, shape (N, N), symmetrized (squared units of ``x``;
        before the regularization of gevd_spd, if any).
    lambda_ : ndarray
        Generalized eigenvalues, shape (N,), in descending order (dimensionless; ``lambda``
        in MATLAB).

    Raises
    ------
    ValueError
        If ``mode`` is unknown.

    Notes
    -----
    - The generalized eigenvalue decomposition of (B, C) is gevd_spd: when
      the smallest eigenvalue of C is <= sqrt(eps) * lmax (lmax: its largest
      eigenvalue), e.g. with fewer samples in ``J`` than channels, those
      eigenvalues are raised to sqrt(eps) * lmax; otherwise the result is
      identical to the plain Cholesky-based GEVD and to ``legacy=True``.
      With ``legacy=True`` and a C that is not positive definite, ``eigh``
      raises ``numpy.linalg.LinAlgError``, whereas MATLAB's
      ``eig(B, C, 'chol')`` silently falls back to the QZ algorithm.
    - With linearly dependent channels, the components in the common null
      space of B and C are undefined (0/0).
    - The signs are deterministic: the entry of largest magnitude of each
      row of W is positive (as in MATLAB).
    - ``I`` and ``J`` are integer index arrays; boolean masks are not
      supported (they are cast to the indexes 0 and 1).
    - nonstationary_component_analysis is an alias of nsca.

    References
    ----------
    1. R. Sameni, C. Jutten, and M. B. Shamsollahi, "A deflation procedure
       for subspace decomposition," IEEE Transactions on Signal Processing,
       vol. 58, no. 4, pp. 2363-2374, 2010. doi: 10.1109/tsp.2009.2037353
    2. R. Sameni and C. Gouy-Pailler, "An iterative subspace denoising
       algorithm for removing electroencephalogram ocular artifacts,"
       Journal of Neuroscience Methods, vol. 225, pp. 97-105, 2014.
       doi: 10.1016/j.jneumeth.2014.01.024
    3. R. Sameni, C. Jutten, and M. B. Shamsollahi, "What ICA provides for
       ECG processing: Application to noninvasive fetal ECG extraction,"
       Proc. IEEE International Symposium on Signal Processing and
       Information Technology (ISSPIT), pp. 656-661, 2006, doi:10.1109/ISSPIT.2006.270882.

    Examples
    --------
    A transient source active only in samples 2000-2499, mixed into three
    channels with a sinusoidal background and noise; it is extracted as the
    first component.

    >>> import numpy as np
    >>> rng = np.random.default_rng(1)
    >>> fs, T = 500.0, 5000
    >>> t = np.arange(T) / fs
    >>> s = np.vstack([np.sin(2 * np.pi * 1.2 * t), np.zeros(T)])
    >>> s[1, 2000:2500] = rng.standard_normal(500)
    >>> x = np.array([[1, 0.5], [0.8, -1], [0.3, 0.7]]) @ s + 0.05 * rng.standard_normal((3, T))
    >>> y, W, A, B, C, lambda_ = nsca(x, np.arange(2000, 2500), np.arange(T))
    >>> bool(abs(np.corrcoef(y[0], s[1])[0, 1]) > 0.95)
    True
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    I = np.asarray(I, dtype=int)
    J = np.asarray(J, dtype=int)
    mode = mode or "COV"

    # Second-order statistics of the window of interest (B) and of the reference
    # window (C)
    if mode == "COV":  # covariance
        B = np.cov(x[:, I])
        C = np.cov(x[:, J])
    elif mode == "SYMM-COV":  # artificially symmetrized covariance
        B = np.cov(np.hstack((x[:, I], -x[:, I])))
        C = np.cov(np.hstack((x[:, J], -x[:, J])))
    elif mode == "CORR":  # correlation
        B = x[:, I] @ x[:, I].T / I.size
        C = x[:, J] @ x[:, J].T / J.size
    else:
        raise ValueError("Undefined mode")

    # Symmetrize against rounding, as required by the symmetric GEVD
    C = np.atleast_2d((C + C.T) / 2)
    B = np.atleast_2d((B + B.T) / 2)

    if legacy:  # implementation before 2026
        # Cholesky-based GEVD of (B, C), without regularization of C
        D, V = eigh(B, C)
        # Eigenvalues in descending order (stable for ties, as MATLAB sort)
        II = np.argsort(-D, kind="stable")
        lambda_ = D[II]
        # Separating vectors as rows of W
        W = V[:, II].T
        # Deterministic signs (eigenvectors are defined up to a sign): the entry of largest
        # magnitude of each row of W is positive
        imax = np.argmax(np.abs(W), axis=1)
        W = W * np.sign(W[np.arange(W.shape[0]), imax])[:, None]
        A = np.linalg.pinv(W)
        # Components; real() as in MATLAB (guard against a complex QZ fallback of eig)
        y = np.real(W @ x)
        return y, W, A, B, C, lambda_

    # Generalized eigenvalue decomposition of (B, C), C regularized if it is not
    # positive definite, descending eigenvalues, deterministic signs (the entry of
    # largest magnitude of each row of W is positive)
    W, lambda_ = gevd_spd(B, C, True)[:2]
    A = np.linalg.pinv(W)

    # Components
    y = W @ x
    return y, W, A, B, C, lambda_
