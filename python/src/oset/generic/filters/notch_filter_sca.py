"""
notch_filter_sca - Multichannel power-line removal by spectral component analysis (SCA) with
notch filters.

Revision History:
    2019: First release
    2023: Removed the channel loop (matrix form); renamed from deprecated version
        MultichannelNotchFilter
    2026: Python implementation (fewer Q values than notch frequencies raise ValueError)
    2026: Renamed notch_filter_sca and moved to oset.generic.filters (was
        oset.bss.spectral.sca_notch_filter; no alias). Shared generalized eigenvalue decomposition
        gevd_spd (C regularized when it is not positive definite; results unchanged otherwise).
    2026: Deterministic signs of the components (the entry of largest magnitude of each row of W
        is positive), so that MATLAB and Python give identical results.
    2026 (v5.1.0): Help and comments only (code unchanged): references to internal review records
        removed; the text states each change.

Authors:
    Reza Sameni, 2019-2026

References:
    R. Sameni, C. Jutten and M. B. Shamsollahi, "A deflation procedure for subspace
    decomposition", IEEE Transactions on Signal Processing, vol. 58, no. 4, pp. 2363-2374, 2010,
    doi:10.1109/TSP.2009.2037353.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import filtfilt, iirnotch
from oset.bss._gevd import sym
from oset.generic.linear_algebra._gevd import gevd_spd


def notch_filter_sca(x, fc, Q, fs):
    """Multichannel power-line removal by spectral component analysis (SCA) with notch filters.

    Spatial (multichannel) separation of the power-line interference and its harmonics. The
    channels are first notch filtered (second-order IIR notches at each frequency fc[k], applied
    forward and backward), which gives the covariance B of the signal without the interference;
    C is the covariance of the input. The generalized eigenvalue decomposition of the pair
    (B, C) finds the spatial filters W (rows) that maximize the ratio w' B w / w' C w, the
    fraction of each component's power that survives the notches. Sorted in descending order,
    the first components s = W x are nearly free of interference and the last ones concentrate
    it. Unlike channel-wise notching, the components are not filtered: removing the last
    components and back-projecting with A (x_clean = A[:, :m] @ s[:m]) suppresses the
    interference while leaving the spectrum of the other components intact at the notch
    frequencies. The generalized-eigenvalue subspace decomposition follows Sameni et al. (2010),
    here with a notch-filtered covariance.

    Parameters
    ----------
    x : array_like
        Multichannel input signal, channels x samples. Any amplitude unit.
    fc : array_like
        Notch frequencies (Hz), e.g. [50, 100, 150].
    Q : array_like
        Quality factors of the notches, one per frequency (fc[k]/Q[k] is the -3 dB bandwidth of
        a single pass; the forward-backward filter is somewhat narrower).
    fs : float
        Sampling frequency (Hz).

    Returns
    -------
    s : ndarray
        Separated components s = W x, channels x samples, sorted by decreasing ratio of
        notch-filtered to total power (the last ones carry the interference); dimensionless, with
        unit variance.
    W : ndarray
        Separating (unmixing) matrix, channels x channels, normalized to W C W' = I (inverse units of
        x).
    A : ndarray
        Mixing matrix, the pseudo-inverse of W (x = A s; units of x).
    B, C : ndarray
        Covariances of the notch-filtered and of the input signals (units of x^2).

    Raises
    ------
    ValueError
        If Q has fewer values than fc.

    Notes
    -----
    The generalized eigenvectors are defined up to a sign; the signs are made deterministic (the
    entry of largest magnitude of each row of W is positive; gevd_spd with fix_signs=True), so
    that MATLAB and Python give identical s, W and A. C is regularized by gevd_spd when it is not
    positive definite (e.g. linearly dependent channels); the result is otherwise that of
    MATLAB's eig(B, C, 'chol').

    References
    ----------
    R. Sameni, C. Jutten and M. B. Shamsollahi, "A deflation procedure for subspace
    decomposition", IEEE Transactions on Signal Processing, vol. 58, no. 4, pp. 2363-2374, 2010.

    Examples
    --------
    12-lead ECG at fs = 500 Hz; drop the component with the most 50 Hz:

    >>> s, W, A, B, C = notch_filter_sca(ecg12, [50, 100], [30, 30], 500)  # doctest: +SKIP
    >>> ecg_clean = A[:, :-1] @ s[:-1]  # doctest: +SKIP
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    # Cascade of zero-phase notches: y is x without the interference.
    y = x
    fc, Q = np.atleast_1d(fc), np.atleast_1d(Q)
    if len(Q) < len(fc):
        raise ValueError("Q must have one value per notch frequency")
    for f, q in zip(fc, Q):
        wc = f / (fs / 2)  # normalized to Nyquist; single-pass -3 dB bandwidth wc / q
        b, a = iirnotch(wc, wc / q)
        y = filtfilt(b, a, y, axis=1)
    # Spatial covariances of the notch-filtered and input signals; spatial filters maximizing
    # their power ratio (generalized eigenvectors, descending, deterministic signs).
    B, C = sym(np.atleast_2d(np.cov(y))), sym(np.atleast_2d(np.cov(x)))
    W = gevd_spd(B, C, True)[0]  # C regularized if it is not positive definite
    A = np.linalg.pinv(W)
    return W @ x, W, A, B, C
