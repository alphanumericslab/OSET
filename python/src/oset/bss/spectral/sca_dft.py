"""
sca_dft - Spectral component analysis (SCA) in the Fourier domain: mixtures ranked by their energy in a frequency band.

Revision History:
    2009: First release
    2023: Renamed from deprecated version SCA; corrected a frequency binning bug
    2026: Python implementation
    2026: The band is the DFT bins round(L*fl) ... round(L*fu) (they were used as 1-based
        indexes, one bin low), limited to DC ... Nyquist (with fu > 0.5 the negative half was
        counted twice); DC and the Nyquist bin are counted once, not twice.
        Renamed sca_dft (spectral_component_analysis_dft remains as an alias). Generalized
        eigenvalue decomposition by the shared gevd_spd (C regularized when it is not positive
        definite; results unchanged otherwise); new input legacy (the
        previous eig(B, C, 'chol')).
    2026: Deterministic signs of the components (the entry of largest magnitude of each row of W
        is positive, also with legacy=True), so that MATLAB and Python give identical results.
    2026 (v5.1.0): Help and comments only (code unchanged): references to internal review records
        removed; the text states each change.

Authors:
    Reza Sameni, 2009-2026

References:
    Sameni, R., Jutten, C., and Shamsollahi, M. B. (2010). A deflation procedure for subspace
    decomposition. IEEE Transactions on Signal Processing, 58(4), 2363-2374,
    doi:10.1109/TSP.2009.2037353.
    Parra, L., and Sajda, P. (2003). Blind source separation via generalized eigenvalue
    decomposition. Journal of Machine Learning Research, 4, 1261-1269.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mround
from oset.bss._gevd import gevd_desc, sym
from oset.generic.linear_algebra._gevd import gevd_spd


def sca_dft(x, fl, fu, legacy=False):
    """Spectral component analysis (SCA) in the Fourier domain.

    Extracts and ranks the linear mixtures of multichannel data that have the largest fraction of
    their energy in a given frequency band.

    Method: SCA looks for the spatial filters w that maximize the Rayleigh quotient
    (w' B w) / (w' C w), the ratio of the in-band energy to the total energy of the component
    w' x. Here the in-band matrix B is computed directly from the DFT X of the channels: the sum of
    the outer products X[:, k] X[:, k]^H over the bins k of the band, taken on the positive half of
    the spectrum and doubled for the mirrored negative frequencies (real part; DC and Nyquist
    counted once). C = x x' is the covariance of the raw data. By Parseval's relation, B / L is the
    energy of the data restricted to the band (L: number of samples), so the generalized
    eigenvalues of (B, C) are L times the in-band energy fractions. The rows of W are the
    generalized eigenvectors, sorted by decreasing eigenvalue (most band-concentrated component
    first). The components y = W x are mutually uncorrelated with unit energy (W C W' = I, i.e. the
    sum of squares of each row of y is 1), and A maps them back to the channels (x = A y). Keeping
    the first rows of y and A gives a band-specific subspace, e.g. to extract a rhythm such as the
    EEG alpha band or to isolate (and remove) narrow-band interference from multichannel
    recordings. The data are used as given (no mean removal). sca_bp and sca_ma compute B from
    time-domain bandpass filtered data instead.

    Parameters
    ----------
    x : array_like
        Input data (channels x samples; any amplitude unit, the same for all channels).
    fl : float
        Lower edge of the band, normalized by the sampling frequency (f/fs).
    fu : float
        Upper edge of the band, normalized by the sampling frequency (f/fs). The band covers the
        DFT bins round(L*fl) ... round(L*fu) (L: number of samples, MATLAB rounding), limited to
        0 ... floor(L/2) (DC to Nyquist); the bins are counted twice (positive and negative
        frequencies), except DC and the Nyquist bin, which are counted once.
    legacy : bool, optional
        True to solve the generalized eigenvalue problem with the plain Cholesky-based GEVD
        (MATLAB eig(B, C, 'chol')) without regularization, as before 2026, with the same
        deterministic signs (the band bins are the corrected ones in both cases). Default False
        (None also means False): gevd_spd (see Notes).

    Returns
    -------
    y : ndarray
        Spectral components (channels x samples), ranked by decreasing fraction of their energy in
        the band (dimensionless: unit energy).
    W : ndarray
        Extraction (separation) matrix (channels x channels), y = W @ x (inverse units of x).
    A : ndarray
        Mixing matrix (channels x channels), pinv(W) (units of x).

    Notes
    -----
    The generalized eigenvalue decomposition of (B, C) is gevd_spd: when the smallest eigenvalue
    of C is <= sqrt(eps) * lmax (lmax: its largest eigenvalue), those eigenvalues are raised to
    sqrt(eps) * lmax; otherwise the result is identical to the plain Cholesky-based GEVD (and to
    legacy=True). With linearly dependent channels, the components in the common null space of B
    and C are undefined (0/0).

    The signs are deterministic (eigenvectors are defined up to a sign): the entry of largest
    magnitude of each row of W is positive (gevd_spd with fix_signs=True; the same rule with
    legacy=True), so that MATLAB and Python give identical y, W and A.

    spectral_component_analysis_dft is an alias of sca_dft (same arguments).

    References
    ----------
    Sameni, R., Jutten, C., and Shamsollahi, M. B. (2010). A deflation procedure for subspace
    decomposition. IEEE Transactions on Signal Processing, 58(4), 2363-2374.

    Parra, L., and Sajda, P. (2003). Blind source separation via generalized eigenvalue
    decomposition. Journal of Machine Learning Research, 4, 1261-1269.

    Examples
    --------
    A 10 Hz (alpha-like) rhythm mixed with noise and a slow drift in 4 channels:

    >>> import numpy as np
    >>> rng = np.random.default_rng(0)
    >>> fs = 250.0
    >>> t = np.arange(int(10 * fs)) / fs
    >>> s = np.vstack([np.sin(2 * np.pi * 10 * t), rng.standard_normal(t.size),
    ...                np.cumsum(rng.standard_normal(t.size)) / 50])
    >>> x = rng.standard_normal((4, 3)) @ s + 0.1 * rng.standard_normal((4, t.size))
    >>> y, W, A = sca_dft(x, 8 / fs, 12 / fs)
    >>> bool(abs(np.corrcoef(y[0], s[0])[0, 1]) > 0.95)  # first component: the 10 Hz rhythm
    True
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    L = x.shape[1]
    # 0-based DFT bins of the band, limited to the positive half (DC to Nyquist)
    idx = np.arange(max(mround(L * fl), 0), min(mround(L * fu), L // 2) + 1)
    # Weight 2 compensates for counting only the positive half of the spectrum; DC and the Nyquist
    # bin (even L) have no mirror bin and are counted once
    w = np.where((idx == 0) | (2 * idx == L), 1.0, 2.0)
    # In-band energy matrix: weighted sum of X[:, k] X[:, k]^H over the band bins; the imaginary
    # parts cancel with the mirrored bins, so only the real part is kept
    X = np.fft.fft(x, L, axis=1)
    B = sym(np.real((X[:, idx] * w) @ X[:, idx].conj().T))
    # Total energy matrix C = x x' (covariance of the raw data), symmetrized in the calls below
    if legacy:  # plain Cholesky-based GEVD without regularization, as before 2026
        W = gevd_desc(B, sym(x @ x.T))[0]
        # Deterministic signs: the entry of largest magnitude of each row of W is positive
        W = W * np.sign(W[np.arange(W.shape[0]), np.argmax(np.abs(W), axis=1)])[:, None]
        return np.real(W @ x), W, np.linalg.pinv(W)
    # Generalized eigenvectors of (B, C) as rows, by descending eigenvalue (proportional to the
    # in-band energy fraction); C is floored at sqrt(eps) * lmax if it is not positive definite
    W = gevd_spd(B, sym(x @ x.T), True)[0]  # deterministic signs
    return W @ x, W, np.linalg.pinv(W)
