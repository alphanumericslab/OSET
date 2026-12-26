"""
sca_bp - Spectral component analysis (SCA) with time-domain bandpass filtering.

Revision History:
    2009: First release
    2023: Renamed from deprecated version SCAmodified; corrected a frequency binning bug
    2026: Python implementation ('DFT_FILTER' only)
    2026: Renamed sca_bp (spectral_component_analysis_bp remains as an alias). Generalized
        eigenvalue decomposition by the shared gevd_spd (C regularized when it is not positive
        definite; results unchanged otherwise); new input legacy (the
        previous eig(B, C, 'chol')).
    2026: Deterministic signs of the components (the entry of largest magnitude of each row of W
        is positive, also with legacy=True), so that MATLAB and Python give identical results.
    2026: The 'DESIGN_FILTER' error message names the Signal Processing Toolbox (was DSP System
        Toolbox)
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

from oset.bss._gevd import gevd_desc, sym
from oset.generic.filters.bp_filter_dft import bp_filter_dft
from oset.generic.linear_algebra._gevd import gevd_spd


def sca_bp(x, fl, fu, method=None, legacy=False):
    """Spectral component analysis (SCA) with time-domain bandpass filtering.

    Extracts and ranks the linear mixtures of multichannel data that have the largest fraction of
    their energy in a given frequency band.

    Method: SCA looks for the spatial filters w that maximize the Rayleigh quotient
    (w' B w) / (w' C w), the ratio of the in-band energy to the total energy of the component
    w' x. B = xf xf' is the covariance of the data band-pass filtered to [fl, fu] (xf) and
    C = x x' the covariance of the raw data. The maximizers are the generalized eigenvectors of the
    pair (B, C): the rows of W, sorted by decreasing generalized eigenvalue, so the first component
    is the most band-concentrated and the last the least. The components y = W x are mutually
    uncorrelated with unit energy (W C W' = I, i.e. the sum of squares of each row of y is 1), and
    A maps them back to the channels (x = A y). Keeping the first rows of y and A gives a
    band-specific subspace, e.g. to extract a rhythm such as the EEG alpha band or to isolate (and
    remove) narrow-band interference from multichannel recordings. The data are used as given (no
    mean removal): remove the mean or the baseline beforehand if needed. sca_dft computes B
    directly from the DFT bins of the band and sca_ma with a multi-stage moving-average bandpass
    filter.

    Parameters
    ----------
    x : array_like
        Input data (channels x samples; any amplitude unit, the same for all channels).
    fl : float
        Lower edge of the band, normalized by the sampling frequency (f/fs, between 0 and 0.5).
    fu : float
        Upper edge of the band, normalized by the sampling frequency (fl <= fu <= 0.5).
    method : {'DFT_FILTER', 'DESIGN_FILTER'}, optional
        Bandpass filter. 'DFT_FILTER' (default; None or empty also select it): ideal (zero-phase)
        DFT-domain filter bp_filter_dft. 'DESIGN_FILTER' (MATLAB only) designs an 80th-order filter
        with MATLAB's fdesign.bandpass (Signal Processing Toolbox); Python raises
        NotImplementedError for it.
    legacy : bool, optional
        True to solve the generalized eigenvalue problem with the plain Cholesky-based GEVD
        (MATLAB eig(B, C, 'chol')) without regularization, as before 2026, with the same
        deterministic signs. Default False (None also means False): gevd_spd (see Notes).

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

    spectral_component_analysis_bp is an alias of sca_bp (same arguments).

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
    >>> y, W, A = sca_bp(x, 8 / fs, 12 / fs)
    >>> bool(abs(np.corrcoef(y[0], s[0])[0, 1]) > 0.95)  # first component: the 10 Hz rhythm
    True
    """
    if method is None or (not isinstance(method, str) and np.size(method) == 0) or method == "":
        method = "DFT_FILTER"  # None or empty: default (as MATLAB [])
    x = np.atleast_2d(np.asarray(x, dtype=float))
    # In-band part of every channel (same filter for all channels, so the spatial structure of the
    # band is preserved)
    if method == "DFT_FILTER":
        xf = np.atleast_2d(bp_filter_dft(x, fl, fu))  # ideal (zero-phase) DFT-domain bandpass
    elif method == "DESIGN_FILTER":
        raise NotImplementedError("'DESIGN_FILTER' relies on MATLAB's fdesign (Signal "
                                  "Processing Toolbox); use 'DFT_FILTER'")
    else:
        raise ValueError("Undefined filtering method")
    # In-band (B = xf xf') and total (C = x x') energy matrices, symmetrized; the generalized
    # Rayleigh quotient w' B w / w' C w is the in-band energy fraction of w' x
    if legacy:  # plain Cholesky-based GEVD without regularization, as before 2026
        W = gevd_desc(sym(xf @ xf.T), sym(x @ x.T))[0]
        # Deterministic signs: the entry of largest magnitude of each row of W is positive
        W = W * np.sign(W[np.arange(W.shape[0]), np.argmax(np.abs(W), axis=1)])[:, None]
        return np.real(W @ x), W, np.linalg.pinv(W)
    # Generalized eigenvectors of (B, C) as rows, by descending eigenvalue (in-band energy
    # fraction); C is floored at sqrt(eps) * lmax if it is not positive definite
    W = gevd_spd(sym(xf @ xf.T), sym(x @ x.T), True)[0]  # deterministic signs
    return W @ x, W, np.linalg.pinv(W)
