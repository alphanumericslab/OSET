"""
phase_features_multi_ch - Phase difference features of two signals at one frequency: phase
resetting, phase shift and phase locking events, phase difference and its variation.

Source:
    Adapted from the Cerebral Signal Phase Analysis toolbox (Esmaeil Seraj and Reza Sameni,
    2012-2017; user guide: E. Seraj, arXiv:1610.02249), where it was named
    Phase_Features_MultiCh. Migrated into OSET in 2026 with these changes: snake_case name
    (Phase_Features_MultiCh remains as a deprecated MATLAB wrapper), Python port; calls
    phase_est_trad and phase_est_zppp; optional event threshold Th. Details under Revision
    History.

Revision History:
    2012: First release (MATLAB, Phase_Features_MultiCh)
    2026: Renamed from Phase_Features_MultiCh; Python port
    2026: Optional input Th (phase shift event threshold, rad per sample) after pertnum; None
        keeps the method defaults (0.2 rad 'Trad', 0.02 rad 'ZPPP').

Authors:
    Esmaeil Seraj and Reza Sameni, 2012-2017
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.eeg.phase._common import events
from oset.eeg.phase.phase_features_single_ch import _estimate


def phase_features_multi_ch(meth, sig1, sig2, fs, f0, WS=None, ndft=None, pertnum=None, Th=None):
    """Phase difference and phase shift, locking and resetting events of two signals at f0 Hz.

    The instantaneous phases of sig1 and sig2 in the band f0 +/- WS/2 Hz are estimated by the
    conventional method (phase_est_trad, 'Trad') or by the zero-pole perturbation method
    (phase_est_zppp, 'ZPPP'), and the features of their difference are computed as in
    phase_features for two sequences: the first difference of the phase difference marks a phase
    shift event where its magnitude reaches the threshold Th (rad per sample; by default 0.2 rad
    for 'Trad', 0.02 rad for 'ZPPP', empirical values of the original toolbox) and phase locking
    elsewhere. Typical use: phase synchrony between two EEG channels in one rhythm [1, 2].

    Parameters
    ----------
    meth : {'Trad', 'ZPPP'}
        Phase estimator: phase_est_trad or phase_est_zppp.
    sig1, sig2 : array_like
        Single-channel signals of equal length N, vectors (any orientation; flattened; any amplitude
        unit: only the phase is used).
    fs : float
        Sampling frequency (Hz).
    f0 : int
        Frequency of interest (Hz, positive integer; f0 + WS must be below fs/2).
    WS : float, optional
        Stopband edge (Hz) of the lowpass prototype of the phase estimator; each band is
        k +/- WS/2 Hz. Default 1.
    ndft : int, optional
        Ignored by the phase estimators (kept for compatibility).
    pertnum : int, optional
        Number of perturbed filters ('ZPPP' only). Default 100.
    Th : float, optional
        Phase shift event threshold (rad per sample) on the magnitude of PDV. It depends on fs and
        on the estimator bandwidth WS. Default (None): 0.2 rad/sample for 'Trad', 0.02 rad/sample for
        'ZPPP'
        (empirical values of the original toolbox).

    Any optional input given as None (or empty) takes its default.

    Returns
    -------
    PR : ndarray, shape (N,)
        Phase resetting indicator of the phase difference, +/-(1 + Th/100) (dimensionless; Th: the
        event threshold, its value in rad per sample, used only as a display offset).
    PS : ndarray, shape (N,)
        Phase shift events (dimensionless), 1 + Th/100 where |PDV| >= Th, else 0.
    PL : ndarray, shape (N,)
        Phase locking indicator (dimensionless; 1 where PS is 0, else 0), offset by Th/100.
    PDV : ndarray, shape (N,)
        Phase difference variation (rad per sample; first difference of PD, last sample 0).
    PD : ndarray, shape (N,)
        Phase difference (rad), phase of sig1 minus phase of sig2 at f0.

    See phase_features for the definitions.

    References
    ----------
    [1] E. Seraj and R. Sameni, "Robust electroencephalogram phase estimation with applications in
        brain-computer interface systems," Physiological Measurement, vol. 38, no. 3,
        pp. 501-523, 2017. doi:10.1088/1361-6579/aa5bba
    [2] R. Sameni and E. Seraj, "A robust statistical framework for instantaneous
        electroencephalogram phase and frequency estimation and analysis," Physiological
        Measurement, vol. 38, no. 12, pp. 2141-2163, 2017. doi:10.1088/1361-6579/aa93a1
    [3] E. Seraj, "Cerebral Signal Instantaneous Parameters Estimation MATLAB Toolbox - User Guide
        Version 2.3," arXiv:1610.02249, 2016. https://arxiv.org/abs/1610.02249

    Examples
    --------
    Phase locking of two 10 Hz signals that lose synchrony at 10 s (fs = 250 Hz):

    >>> import numpy as np
    >>> from oset.eeg.phase import phase_features_multi_ch
    >>> fs = 250
    >>> t = np.arange(20 * fs) / fs
    >>> rng = np.random.default_rng(0)
    >>> x1 = np.cos(2 * np.pi * 10 * t) + 0.3 * rng.standard_normal(t.size)
    >>> drift = 2 * np.pi * 0.5 * (t - 10) * (t >= 10)
    >>> x2 = np.cos(2 * np.pi * 10 * t + 0.5 + drift) + 0.3 * rng.standard_normal(t.size)
    >>> PR, PS, PL, PDV, PD = phase_features_multi_ch('Trad', x1, x2, fs, 10)
    >>> PD.shape
    (5000,)
    """
    sig1 = np.asarray(sig1, dtype=float).ravel()
    sig2 = np.asarray(sig2, dtype=float).ravel()
    if len(sig1) != len(sig2):
        raise ValueError("***Input Signals Dimension Mismatch***")
    # Phases of the two signals in the band at f0 Hz (row f0 - 1 of the estimator outputs)
    (p1, _, _), th = _estimate(meth, sig1, fs, f0, WS, ndft, pertnum)
    (p2, _, _), _ = _estimate(meth, sig2, fs, f0, WS, ndft, pertnum)
    if Th is not None and np.size(Th) > 0:
        th = float(Th)  # user-given event threshold (rad per sample)
    # Phase difference, its variation, and the events where |PDV| >= th
    PD = p1[f0 - 1] - p2[f0 - 1]
    PDV = np.concatenate([np.diff(PD), [0.0]])
    PR, PS, PL = events(PDV, th, len(sig1))
    return PR, PS, PL, PDV, PD
