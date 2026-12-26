"""
pica - Pseudo-periodic component analysis (PiCA): linear decomposition of multichannel data into
components ranked by their beat-to-beat periodicity.

Revision History:
    2008: First release
    2023: Renamed from deprecated version PiCA
    2026: Single-peak, two-peak and blending modes. Renamed pica (periodic_component_analysis
        remains as an alias). Deterministic signs of the components, as in MATLAB. Shared
        generalized eigenvalue decomposition gevd_spd (regularized second matrix): mode 2 gives
        real eigenvalues sorted in descending order and components with w' B w = 1; modes 0 and
        1 unchanged. New input legacy (the implementation before 2026).
    2026: A1 and B are averages over the NN1 reference samples of peaks1 and A2 over the NN2
        samples of peaks2 (they were the sums over different sample counts): mode 1 compares the
        averaged periodicities, modes 0 and 2 give the same components scaled to unit mean power;
        legacy = true keeps the sums
    2026: Python version rewritten from the MATLAB code.
    2026 (v5.1.0): Help and comments only (code unchanged): references to internal review records
        removed; the text states each change.

Authors:
    Reza Sameni, 2008-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.linalg import eig, eigh

from oset.ecg.phase.synchronous_phase_samples import synchronous_phase_samples
from oset.generic.linear_algebra._gevd import gevd_spd


def _lagged(x, peaks):
    """Symmetrized lagged covariance of one rhythm (a sum) and its reference samples.

    The phase-matched pairs (T0, T1) of synchronous_phase_samples (R-peaks only: beat k linearly
    time-scaled onto beat k+1) give the lagged covariance x[:, T0] @ x[:, T1].T, returned
    symmetrized (not divided by len(T0)) with the 0-based reference samples T0 (on which pica also
    builds the covariance).
    """
    T0, T1 = synchronous_phase_samples(peaks)
    A = x[:, T0] @ x[:, T1].T
    # Symmetric part: only it enters the Rayleigh quotients
    return (A + A.T) / 2, T0


def pica(x, peaks1, peaks2=None, mode=None, legacy=False):
    """Pseudo-periodic component analysis (PiCA).

    Samples of equal cardiac phase in consecutive beats of a pseudo-periodic source such as the
    ECG are similar. PiCA pairs every sample t with the sample t + tau_t of the same phase in the
    next beat (a time-varying lag that follows the RR intervals) and looks for the linear
    combinations y = w' x that are most periodic in this sense. The periodicity of a component is
    measured by the Rayleigh quotient

        p(w) = w' A1 w / (w' B w),

    with A1 the symmetrized lagged covariance, the average of x(t) x(t + tau_t)' over the reference
    samples t, and B the covariance, the average of x(t) x(t)' over the same samples; minimizing the
    normalized beat-to-beat difference
    E{[y(t + tau_t) - y(t)]^2} / E{y(t)^2} is equivalent to maximizing p(w) when y has the same
    power at t and at t + tau_t. The stationary points of p are the generalized eigenvectors of
    (A1, B), so PiCA reduces to a generalized eigenvalue decomposition, and the components are
    ranked by descending generalized eigenvalue: from the most to the least periodic. With a second
    R-peak train (e.g. fetal and maternal R-peaks of an abdominal recording), the lagged covariance
    A2 of the second rhythm ranks the components by their periodicity at the first rhythm relative
    to the second one (modes 1 and 2).

    Parameters
    ----------
    x : array_like
        Input data (channels x samples). It should be zero-mean (e.g. baseline-removed ECG); the
        channel means are not removed.
    peaks1 : array_like
        R-peak impulse train of the first (desired) rhythm (as long as the signal, nonzero at the
        R-peaks), with at least three peaks.
    peaks2 : array_like, optional
        R-peak impulse train of the second rhythm (same format). Default None (or empty): none.
    mode : int, optional
        Matrix pair of the generalized eigenvalue decomposition and ranking of the components:

        - 0: (A1, B), ranked by periodicity at the peaks1 rhythm. Default when peaks2 is not
          given.
        - 1: (A1 - A2, B), ranked by the difference of the periodicities at the peaks1 and peaks2
          rhythms. Default when peaks2 is given.
        - 2: (A1, A2), ranked by the ratio of the periodicities at the peaks1 and peaks2 rhythms,
          blending from similarity with peaks1 to similarity with peaks2 (see Notes).

        Modes 1 and 2 require peaks2. None (or empty) selects the default.
    legacy : bool, optional
        True to run the implementation before 2026 (sums instead of averages, eigh without
        regularization; see Notes). Default False (None also means False).

    Returns
    -------
    y : ndarray
        Components (channels x samples), y = W x, ranked from the most to the least similar to
        the peaks1 rhythm (relative to the peaks2 rhythm in modes 1 and 2); each with w' B w = 1,
        i.e. unit mean power over the reference samples of peaks1 (y dimensionless, W in inverse
        units of x).
    W : ndarray
        Separation matrix (channels x channels), one separating vector per row.
    A : ndarray
        Mixing matrix (channels x channels), the pseudo-inverse of W; its columns are the spatial
        maps of the components.

    Raises
    ------
    ValueError
        If mode is not 0, 1 or 2, or if mode 1 or 2 is requested without peaks2.

    Notes
    -----
    Phase-matched lags: T0, T1 = synchronous_phase_samples(peaks) (R-peaks only): a sample t
    between the R-peaks R(k) and R(k+1) is mapped to T1 = R(k+1) + round((t - R(k)) RR(k+1)/RR(k)),
    i.e. beat k is linearly time-scaled onto beat k+1. T0 runs from the first to the
    second-to-last R-peak.

    Matrices: A1 = x[:, T0] @ x[:, T1].T / NN1 for peaks1, A2 the same for peaks2 divided by its
    own number of reference samples NN2, and B = x[:, T0] @ x[:, T0].T / NN1 on the T0 samples of
    peaks1, all symmetrized (NN1, NN2: the numbers of T0 samples of the two rhythms; squared units
    of x). As sample averages they estimate the expectations of the PiCA definition, so that
    A1 - A2 (mode 1) compares the averaged periodicities of the two rhythms; the components have
    unit mean power (w' B w = 1) whatever the record length.

    The generalized eigenvalue decomposition is gevd_spd, with the components sorted by
    descending eigenvalue and normalized to W M2 W' = I (M2: the second matrix of the pair).
    gevd_spd regularizes the second matrix when its smallest eigenvalue is <= sqrt(eps) * lmax
    (lmax: its largest eigenvalue): those eigenvalues are raised to sqrt(eps) * lmax. B is positive
    definite in practice, so modes 0 and 1 are not affected; A2 (mode 2) is in general indefinite
    (a lagged covariance), and its directions below the floor are raised to it. With linearly
    dependent channels, the components in the common null space of the two matrices are undefined
    (0/0).

    Mode 2 ranking: the eigenvalues are the ratios w' A1 w / w' A2 w of the peaks1 and peaks2
    periodicities. The components with no positive periodicity at the peaks2 rhythm (the
    regularized directions of A2, where w' A2 w = sqrt(eps) * lmax) come first, ordered by their
    peaks1 periodicity (their eigenvalues are of the order of w' A1 w / (sqrt(eps) * lmax)); then
    the rest, by the ratio (those with a negative peaks1 periodicity in the regularized directions
    come last). Each component is then rescaled to w' B w = 1 (as in modes 0 and 1), so the
    regularized directions do not get large amplitudes.

    Signs are deterministic: the entry of largest magnitude of each row of W is positive.

    legacy=True runs the implementation before 2026: the matrices are the sums over the reference
    samples (A1 and B NN1 times, A2 NN2 times larger), followed by scipy.linalg.eigh (as MATLAB
    eig(..., 'chol')) without regularization, followed by the same sign rule; in mode 2, when A2
    is not positive definite, the general solver scipy.linalg.eig with MATLAB's QZ conventions
    (eigenvalues of both signs or complex, sorted by value or by magnitude then phase angle, W
    possibly complex with its rows multiplied by the phase of their largest entry, y = real(W x)),
    and the components are not rescaled. Mode 0 (when B is positive definite) gives the same
    components up to the scale: y and W are sqrt(NN1) times smaller with legacy, the mixing matrix
    sqrt(NN1) times larger. Mode 1 with legacy weights the two rhythms by NN1 and NN2
    (A1 - A2 NN1/NN2 relative to the averages), so its components change slightly when
    NN1 != NN2.

    periodic_component_analysis is an alias of pica (same arguments). The MATLAB pica gives the
    same results.

    References
    ----------
    R. Sameni, C. Jutten, and M. B. Shamsollahi, "Multichannel electrocardiogram decomposition
    using periodic component analysis," IEEE Transactions on Biomedical Engineering, vol. 55,
    no. 8, pp. 1935-1940, Aug. 2008, doi:10.1109/TBME.2008.919714.

    Examples
    --------
    Rank the components of a multichannel ECG x (channels x samples, baseline removed) by their
    periodicity at the R-peaks detected on one channel (fs: sampling frequency in Hz; expected
    heart rate about 1.2 Hz):

    >>> from oset.ecg import peak_det_local_search
    >>> peaks, _ = peak_det_local_search(x[0], 1.2 / fs)  # doctest: +SKIP
    >>> y, W, A = pica(x, peaks)  # doctest: +SKIP
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))

    # Default mode from the number of peak trains; an explicit mode overrides it
    if peaks2 is not None and np.size(peaks2) > 0:
        flag = 1  # two-peak case
    else:
        peaks2 = None
        flag = 0  # single-peak case
    if mode is not None and np.size(mode) > 0:
        flag = mode
    if flag not in (0, 1, 2):
        raise ValueError("Undefined mode (0, 1 or 2).")
    if flag > 0 and peaks2 is None:
        raise ValueError("modes 1 and 2 require peaks2.")

    # Lagged covariance of the first rhythm (phase-matched sample pairs: beat k time-scaled onto
    # beat k+1) and covariance on the same samples, both symmetrized
    A, T0 = _lagged(x, peaks1)
    B = x[:, T0] @ x[:, T0].T
    NN1 = T0.size  # reference samples of the first rhythm
    B = (B + B.T) / 2

    # Lagged covariance of the second rhythm (modes 1 and 2)
    AA = None
    if flag > 0:
        AA, T0 = _lagged(x, peaks2)
        NN2 = T0.size  # reference samples of the second rhythm

    # Implementation before 2026: sums over the reference samples, eig without regularization
    # (QZ in mode 2 when AA is not positive definite)
    if legacy:
        return _pica_legacy(x, A, B, AA, flag)

    # Sample averages over the reference samples of each rhythm (estimates of the expectations of
    # the PiCA definition)
    A = A / max(NN1, 1)
    B = B / max(NN1, 1)
    if flag > 0:
        AA = AA / max(NN2, 1)

    # Generalized eigenvalue decomposition (descending eigenvalues, deterministic signs: the entry
    # of largest magnitude of each row of W is positive); the rows of W are normalized to
    # W M2 W' = I for the second matrix M2 of the pair
    if flag == 0:  # single peaks case
        W = gevd_spd(A, B, True)[0]
    elif flag == 1:  # two peak sets case
        W = gevd_spd(A - AA, B, True)[0]
    else:  # two peak sets, blending from similarity with the first to the second set
        W = gevd_spd(A, AA, True)[0]
        # Rescale to w' B w = 1, as in modes 0 and 1 (W AA W' = I would give large amplitudes in
        # the directions where AA was raised to the floor)
        W = W / np.sqrt(np.sum((W @ B) * W, axis=1))[:, None]

    A = np.linalg.pinv(W)  # mixing matrix (pseudo-inverse of the extraction matrix)
    y = W @ x  # components
    return y, W, A


def _pica_legacy(x, A, B, AA, flag):
    """PiCA implementation before 2026 (legacy=True), on the matrices built by pica.

    Plain generalized eigenvalue decomposition without regularization: eigh (as MATLAB
    eig(..., 'chol')) of (A, B), (A - AA, B) or (A, AA) for flag 0, 1 or 2, descending order and
    deterministic signs. In mode 2, when AA is not positive definite, eigh raises and the QZ
    fallback of MATLAB eig is reproduced with scipy.linalg.eig and MATLAB's conventions (see
    pica, Notes). Returns y, W, A as pica.
    """
    if flag == 0:  # single peaks case
        D, V = eigh(A, B)
    elif flag == 1:  # two peak sets case
        D, V = eigh(A - AA, B)
    else:  # blending; MATLAB eig(A, AA, 'chol') uses the QZ algorithm if AA is not positive definite
        try:
            D, V = eigh(A, AA)
        except np.linalg.LinAlgError:
            D, V = eig(A, AA)
            # LAPACK/MATLAB normalization of the QZ eigenvectors (largest |re| + |im| equal to 1)
            V = V / np.max(np.abs(V.real) + np.abs(V.imag), axis=0)
            if np.all(D.imag == 0):
                # MATLAB sort(..., 'descend') of real values: by value, stable for ties
                D, V = D.real, V.real
                I = np.argsort(-D, kind="stable")
            else:
                # Complex values: by magnitude, then by phase angle
                I = np.lexsort((-np.angle(D), -np.abs(D)))
            # W = V(:, I)' is the conjugate transpose in MATLAB; sign() of a complex entry is its
            # phase, so each row is multiplied by the phase of its largest entry
            W = V[:, I].conj().T
            imax = np.argmax(np.abs(W), axis=1)
            s = W[np.arange(W.shape[0]), imax]
            W = W * (s / np.abs(s))[:, None]
            return np.real(W @ x), W, np.linalg.pinv(W)
    I = np.argsort(-D, kind="stable")  # descending eigenvalues (stable for ties, as MATLAB sort)
    W = V[:, I].T  # extraction matrix
    # Deterministic signs (eigenvectors are defined up to a sign): the entry of largest magnitude
    # of each row of W is positive
    imax = np.argmax(np.abs(W), axis=1)
    W = W * np.sign(W[np.arange(W.shape[0]), imax])[:, None]
    A = np.linalg.pinv(W)  # mixing matrix
    y = np.real(W @ x)  # components
    return y, W, A
