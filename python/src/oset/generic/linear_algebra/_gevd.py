"""
_gevd - Private helper: generalized eigenvalue decomposition (GEVD) of a symmetric-definite matrix pair,
in descending order; the shared GEVD step of the OSET source separation methods. MATLAB counterpart:
matlab/tools/generic/linear_algebra/gevd_spd.m (a public MATLAB function because MATLAB private/ folders
cannot be shared across folders).

Revision History:
    2026: First release (shared GEVD step of the OSET source separation functions).

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.linalg import eigh


def gevd_spd(M1, M2, fix_signs=False, rel_floor=None):
    """GEVD of a symmetric-definite matrix pair (M1, M2), in descending order (MATLAB gevd_spd).

    Solves M1 w = lambda M2 w for a symmetric M1 and a symmetric positive
    definite M2 and returns the generalized eigenvectors as the rows of a
    separating matrix W, sorted by descending eigenvalue. The eigenvectors are
    the stationary points of the Rayleigh quotient w' M1 w / w' M2 w (the
    first row maximizes it), i.e. of the ratio of a "desired" second-order
    statistic (lagged, band-limited, periodic or nonstationary covariance) to
    the total covariance; y = W @ x then gives components ranked by that
    ratio. This is the shared GEVD step of the OSET source separation methods
    (pica, amuse, nsca, sca_bp, sca_dft, sca_ma, sca_nsca,
    deflation_pica_den_kf, deflation_pica_den_wden, notch_filter_sca), with a
    common regularization of ill-conditioned covariance matrices so that
    MATLAB and Python give the same components.

    Parameters
    ----------
    M1 : array_like
        First (numerator) matrix (N x N), e.g. a lagged or band-limited
        covariance matrix.
    M2 : array_like
        Second (denominator) matrix (N x N), e.g. a covariance matrix. It
        should be positive definite; a positive semidefinite (rank-deficient)
        or indefinite M2 is regularized (see Notes).
    fix_signs : bool, optional
        True for deterministic signs: the entry of largest magnitude of each
        row of W is made positive (generalized eigenvectors are defined up to
        a sign). Default False (the signs returned by the solver).
    rel_floor : float, optional
        Relative eigenvalue floor of M2, a scalar in (0, 1): the eigenvalues
        of M2 below rel_floor * lmax (lmax: its largest eigenvalue) are raised
        to it. Default (None): sqrt(eps) (about 1.5e-8,
        np.sqrt(np.finfo(float).eps), as MATLAB sqrt(eps)).

    Returns
    -------
    W : ndarray
        Separating matrix (N x N): the generalized eigenvectors as rows,
        sorted by descending eigenvalue, normalized to W @ M2 @ W.T = I (M2
        after the symmetrization and the regularization).
    lambda_ : ndarray
        Generalized eigenvalues in descending order (N,).
    regularized : bool
        True if M2 was regularized (step 2 below).

    Raises
    ------
    ValueError
        rel_floor outside (0, 1), M2 without a positive eigenvalue, or a
        failed Cholesky factorization of M2.

    Notes
    -----
    1. Both matrices are symmetrized, M <- (M + M.T)/2 (estimated lagged
       covariances are not exactly symmetric).
    2. If the smallest eigenvalue of M2 is <= floor = rel_floor * lmax (lmax:
       the largest eigenvalue of M2), the eigenvalues <= floor are raised to
       it and M2 is rebuilt, U @ diag(l) @ U.T, then symmetrized; otherwise
       M2 is not touched (results identical to the plain Cholesky-based
       GEVD). The default relative floor sqrt(eps) keeps the rounding errors
       of the rebuilt matrix (about eps * lmax, times the matrix size) far
       below the floor, so the regularized directions have a well-defined
       denominator, the condition number of M2 is at most 1/sqrt(eps) (about
       6.7e7) and the results are reproducible across platforms and languages
       (with a floor of the order of eps * lmax the rebuilt matrix is
       dominated by rounding and the components become platform dependent).
       The regularized directions of an indefinite M2 get eigenvalues of the
       order of w' M1 w / floor (they rank first, or last if w' M1 w < 0).
       With linearly dependent channels the components in the common null
       space of M1 and M2 are undefined (0/0): their eigenvalues and
       separating vectors are arbitrary and may differ between platforms;
       this is not a supported use case.
    3. scipy.linalg.eigh(M1, M2) (Cholesky-based, as MATLAB
       eig(M1, M2, 'chol')); a ValueError is raised if the Cholesky
       factorization of M2 fails.
    4. Descending order (stable for ties, as MATLAB sort(..., 'descend')).
    5. Optionally, deterministic signs (fix_signs).

    References
    ----------
    L. Parra and P. Sajda, "Blind source separation via generalized eigenvalue
    decomposition," Journal of Machine Learning Research, vol. 4,
    pp. 1261-1269, 2003.

    G. H. Golub and C. F. Van Loan, Matrix Computations, 3rd ed. Baltimore,
    MD: Johns Hopkins University Press, 1996, Section 8.7 (the
    symmetric-definite generalized eigenproblem).

    Examples
    --------
    AMUSE-type separation, lag-1 covariance against the zero-lag covariance:

    >>> x = np.random.default_rng(0).standard_normal((3, 1000))
    >>> W, lam, _ = gevd_spd(x[:, 1:] @ x[:, :-1].T, x @ x.T, fix_signs=True)
    >>> y = W @ x  # components ranked by their lag-1 autocorrelation
    """
    if rel_floor is None:
        rel_floor = np.sqrt(np.finfo(float).eps)
    elif not (np.isscalar(rel_floor) and 0 < rel_floor < 1):
        raise ValueError("rel_floor must be a scalar in (0, 1).")
    M1 = np.atleast_2d(np.asarray(M1, dtype=float))
    M2 = np.atleast_2d(np.asarray(M2, dtype=float))
    # 1. Symmetrization (no change for exactly symmetric matrices)
    M1 = (M1 + M1.T) / 2
    M2 = (M2 + M2.T) / 2
    # 2. Regularization of the second matrix, only when its smallest eigenvalue is not above the
    # floor rel_floor * lmax
    l, U = np.linalg.eigh(M2)
    lmax = np.max(l)
    if not lmax > 0:
        raise ValueError("the second matrix has no positive eigenvalue")
    threshold = rel_floor * lmax
    regularized = bool(np.min(l) <= threshold)
    if regularized:
        l = np.where(l <= threshold, threshold, l)
        M2 = U @ np.diag(l) @ U.T
        M2 = (M2 + M2.T) / 2
    # 3. Cholesky-based generalized eigenvalue decomposition (fails, rather than falling back, if
    # M2 is not positive definite)
    try:
        d, V = eigh(M1, M2)
    except np.linalg.LinAlgError as err:
        raise ValueError("the Cholesky factorization of the second matrix failed") from err
    # 4. Descending order
    order = np.argsort(-d, kind="stable")
    W = V[:, order].T
    # 5. Deterministic signs: the entry of largest magnitude of each row of W is positive
    if fix_signs:
        imax = np.argmax(np.abs(W), axis=1)
        W = W * np.sign(W[np.arange(W.shape[0]), imax])[:, None]
    return W, d[order], regularized
