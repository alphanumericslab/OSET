"""
sca_nsca - Components ranked by in-band (spectral) energy versus energy over
selected samples (nonstationary).

Revision History:
    2009: First release (MATLAB).
    2023: Renamed from deprecated version SCA_NSCA.
    2026: Python port (0-based indexes); renamed sca_nsca (was sca_nsca_component_analysis; no
        alias); shared generalized eigenvalue decomposition gevd_spd (the second matrix
        regularized when it is not positive definite; results unchanged otherwise).
    2026: Deterministic signs of the components (the entry of largest magnitude of each row of W
        is positive), so that MATLAB and Python give identical results.
    2026 (v5.1.0): Help and comments only (code unchanged): references to internal review records
        removed; the text states each change.

Authors:
    Reza Sameni, 2009-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.bss._gevd import sym
from oset.generic.filters.bp_filter_dft import bp_filter_dft
from oset.generic.linear_algebra._gevd import gevd_spd


def sca_nsca(x, f1, f2, I, order):
    """Spectral versus nonstationary component analysis.

    Combines spectral component analysis (SCA) and nonstationary component
    analysis (NSCA) in a single generalized eigenvalue decomposition. Two
    second-order matrices of the channels are formed:

    - ``B = xx @ xx.T / T``, the power of ``x`` within the normalized
      frequency band [f1, f2], where ``xx`` is ``x`` band-pass filtered by DFT
      masking (bp_filter_dft) over the whole record;
    - ``C = x[:, I] @ x[:, I].T / len(I)``, the (non-centered) correlation of
      ``x`` over the samples ``I``, e.g. the segments where a transient or
      artifact is active.

    The separating vectors w are the generalized eigenvectors of the pair,
    sorted by descending generalized eigenvalue: with ``'forward'``,
    ``B w = lambda C w`` and the first components have the largest in-band
    energy relative to their energy over ``I`` (spectrally desired, quiet
    during ``I``); with ``'backward'``, ``C w = lambda B w`` and the first
    components have the largest energy over ``I`` relative to their in-band
    energy (nonstationary, out of band). This ranking is the building block
    of the deflation subspace decomposition of the reference, where the first
    or last components are kept or removed before back-projection with ``A``.

    Parameters
    ----------
    x : array_like
        Multichannel signal, shape (N, T): N channels by T samples (any amplitude unit, the same
        for all channels).
    f1, f2 : float
        Lower and upper edges of the frequency band of interest, normalized
        by the sampling frequency (0 <= f1 <= f2 <= 0.5), e.g. ``8 / fs`` and
        ``12 / fs`` for the alpha band of an EEG sampled at fs.
    I : array_like of int
        0-based sample indexes of the nonstationary segment, used for C.
    order : {'forward', 'backward'}
        Ranking direction: in-band over nonstationary energy ('forward') or
        the reverse ('backward').

    Returns
    -------
    y : ndarray
        Ranked components, shape (N, T), ``y = W @ x`` (dimensionless: W is normalized by the
        second matrix of the pair, see gevd_spd).
    W : ndarray
        Separating (extraction) matrix, shape (N, N); its rows are the
        generalized eigenvectors, sorted by descending generalized
        eigenvalue (inverse units of ``x``).
    A : ndarray
        Mixing matrix, shape (N, N), ``A = pinv(W)`` (units of ``x``).

    Raises
    ------
    ValueError
        If ``order`` is not 'forward' or 'backward' (MATLAB error
        ``sca_nsca:order``).

    Notes
    -----
    - The generalized eigenvalue decomposition is gevd_spd: the second matrix
      (C for 'forward', B for 'backward') is regularized when its smallest
      eigenvalue is <= sqrt(eps) times its largest one (e.g. fewer samples in
      ``I`` than channels, or a band so narrow that B is rank deficient);
      otherwise the result is identical to the plain Cholesky-based GEVD.
    - The signs are deterministic (generalized eigenvectors are defined up to
      a sign): the entry of largest magnitude of each row of ``W`` is positive
      (gevd_spd with ``fix_signs=True``), so that MATLAB and Python give
      identical ``y``, ``W`` and ``A``.

    References
    ----------
    R. Sameni, C. Jutten, and M. B. Shamsollahi, "A deflation procedure for
    subspace decomposition," IEEE Transactions on Signal Processing, vol. 58,
    no. 4, pp. 2363-2374, 2010. doi: 10.1109/tsp.2009.2037353

    Examples
    --------
    Rank the components of EEG-like channels (fs = 250 Hz) by alpha-band
    (8-12 Hz) energy relative to their energy during samples 1000-1499.

    >>> import numpy as np
    >>> rng = np.random.default_rng(0)
    >>> fs = 250.0
    >>> x = rng.standard_normal((4, 5000))
    >>> y, W, A = sca_nsca(x, 8 / fs, 12 / fs, np.arange(1000, 1500), "forward")
    >>> y.shape, W.shape
    ((4, 5000), (4, 4))
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    I = np.asarray(I, dtype=int)
    # In-band power matrix (DFT band-pass over the whole record) and non-centred
    # correlation over the nonstationary samples, both symmetrized
    xx = np.atleast_2d(bp_filter_dft(x, f1, f2))
    B = sym(xx @ xx.T / xx.shape[1])
    C = sym(x[:, I] @ x[:, I].T / len(I))
    # GEVD in descending order, deterministic signs; 'forward' ranks in-band over nonstationary
    # energy
    if order == "forward":
        W = gevd_spd(B, C, True)[0]
    elif order == "backward":
        W = gevd_spd(C, B, True)[0]
    else:
        raise ValueError("order must be 'forward' or 'backward'")
    return W @ x, W, np.linalg.pinv(W)
