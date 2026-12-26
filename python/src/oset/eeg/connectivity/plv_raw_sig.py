"""
plv_raw_sig - Phase locking value (PLV) of multichannel signals (or of two signals) at one
frequency, from the raw signals.

Source:
    Adapted from the Cerebral Signal Phase Analysis toolbox (Esmaeil Seraj and Reza Sameni,
    2012-2017; user guide: E. Seraj, arXiv:1610.02249), where it was named PLV_RawSig. Migrated
    into OSET in 2026 with these changes: snake_case name (PLV_RawSig remains as a deprecated
    MATLAB wrapper), Python implementation; calls phase_est_trad and phase_est_zppp; a
    single-channel sig1 is an error with the optional inputs too (it returned PLV = 1). Details
    under Revision History.

Revision History:
    2012: First release (PLV_RawSig)
    2026: Renamed from PLV_RawSig; Python implementation
    2026: MATLAB fixed to reject a single-channel sig1 with the optional inputs too, as here;
        results unchanged here
    2026 (v5.1.0): A vector sig1 of any orientation is one channel (a column was taken as
        one-sample channels and rejected with sig2)

Authors:
    Esmaeil Seraj, Reza Sameni, 2012-2017
    Reza Sameni, 2026: Python port

References:
    [1] E. Seraj and R. Sameni, "Robust electroencephalogram phase estimation with applications
        in brain-computer interface systems," Physiological Measurement, vol. 38, no. 3,
        pp. 501-523, 2017. https://doi.org/10.1088/1361-6579/aa5bba
    [2] R. Sameni and E. Seraj, "A robust statistical framework for instantaneous
        electroencephalogram phase and frequency estimation and analysis," Physiological
        Measurement, vol. 38, no. 12, pp. 2141-2163, 2017. https://doi.org/10.1088/1361-6579/aa93a1
    [3] J. P. Lachaux, E. Rodriguez, J. Martinerie and F. J. Varela, "Measuring phase synchrony
        in brain signals," Human Brain Mapping, vol. 8, no. 4, pp. 194-208, 1999,
        doi:10.1002/(SICI)1097-0193(1999)8:4<194::AID-HBM4>3.0.CO;2-C.
    [4] E. Seraj, "Cerebral Signal Instantaneous Parameters Estimation MATLAB Toolbox - User Guide
        Version 2.3," arXiv:1610.02249, 2016. https://arxiv.org/abs/1610.02249

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.eeg.phase.phase_features_single_ch import _estimate


def plv_raw_sig(meth, sig1, fs, f0, WS=None, ndft=None, pertnum=None, sig2=None):
    """Phase locking value (PLV) of multichannel signals (or of two signals) at f0 Hz.

    The instantaneous phase of every channel in the narrow band f0 +/- WS/2 Hz is estimated by
    the conventional analytic-signal method (phase_est_trad, 'Trad') or by the robust zero-pole
    perturbation method (phase_est_zppp, 'ZPPP'), which averages the phase over pertnum randomly
    perturbed filters and is less sensitive to the phase jumps of low envelope segments [1, 2].
    The PLV of each channel pair is the modulus of the mean phasor of their phase difference
    over the whole record::

        PLV[i, j] = |(1/L) sum_n exp(1j (phi_i[n] - phi_j[n]))|

    1 for a constant phase lag, near 0 for unrelated phases (see plv_phase_seq, which computes
    the PLV of given phase sequences). Typical use: phase synchrony of an EEG rhythm (e.g.
    alpha at 10 Hz) between electrodes [3].

    Parameters
    ----------
    meth : {'Trad', 'ZPPP'}
        Phase estimation method: phase_est_trad or phase_est_zppp.
    sig1 : array_like
        Multichannel signal, channels x samples (at least two channels); or a single channel
        when sig2 is given. A vector (any orientation) is one channel. Any amplitude unit (only
        the phase is used).
    fs : float
        Sampling frequency (Hz).
    f0 : int
        Frequency of interest (Hz, positive integer; f0 + WS must be below fs/2).
    WS : float, optional
        Stopband edge (Hz) of the lowpass prototype of the phase estimators; the band is
        f0 +/- WS/2 Hz. Default 1.
    ndft : int, optional
        Ignored, kept for compatibility (both methods estimate the phase at exactly f0 Hz).
    pertnum : int, optional
        Number of perturbed filters ('ZPPP'). Default 100.
    sig2 : array_like, optional
        Second single-channel signal, a vector of the length of sig1 (any amplitude unit).

    Returns
    -------
    PLV : ndarray or float
        PLV matrix (dimensionless, 0 to 1), channels x channels (symmetric, ones on the diagonal); for two channels (or
        sig1 and sig2), their PLV (a scalar).

    Raises
    ------
    ValueError
        For a single channel without sig2, a multichannel sig1 with sig2, signals of different
        lengths or an unknown method.

    Notes
    -----
    The PLV is computed over the whole record, including the filter transients of the phase
    estimators at both ends (about 2.7/WS seconds, see phase_est_trad); for long-term PLVs these
    are negligible, otherwise crop the signals or use plv_phase_seq on the cropped phases.
    'ZPPP' uses the random numbers of phase_est_zppp (oset._compat.rand), channel by
    channel.

    Examples
    --------
    Alpha (10 Hz) phase locking of two channels with a constant lag:

    >>> import numpy as np
    >>> fs = 250
    >>> t = np.arange(20 * fs) / fs
    >>> rng = np.random.default_rng(1)
    >>> x = np.vstack([np.cos(2 * np.pi * 10 * t), np.cos(2 * np.pi * 10 * t - np.pi / 3)])
    >>> x = x + 0.5 * rng.standard_normal(x.shape)
    >>> plv = plv_raw_sig("Trad", x, fs, 10)  # close to 1
    """
    # two single-channel signals are stacked as two channels
    sig = np.atleast_2d(np.asarray(sig1, dtype=float))
    if 1 in sig.shape:
        sig = sig.reshape(1, -1)  # a vector of any orientation is one channel
    if sig2 is not None:
        s2 = np.atleast_2d(np.asarray(sig2, dtype=float).ravel())
        if sig.shape[0] != 1:
            raise ValueError("***In Multi-signal Case, Signals Must Contain Only One Channel of Information***")
        if sig.shape != s2.shape:
            raise ValueError("***Input Signals Dimension Mismatch***")
        sig = np.vstack([sig, s2])
    elif sig.shape[0] == 1:
        raise ValueError("***In Multi-channel Case, Input Signal Must Contain at Least TWO Channels of Information***")
    m, L = sig.shape
    # instantaneous phase of every channel at f0 Hz (row f0 - 1 of the 1-Hz-spaced estimates)
    phases = np.vstack([_estimate(meth, s, fs, f0, WS, ndft, pertnum)[0][0][f0 - 1] for s in sig])
    # modulus of the mean phasor of the phase difference of every pair
    PLV = np.abs(np.exp(1j * (phases[:, None, :] - phases[None, :, :])).sum(axis=2)) / L
    return PLV[0, 1] if m == 2 else PLV
