"""
phase_features_single_ch - Phase features of a signal at one frequency: instantaneous frequency and
phase resetting, phase shift and phase locking events.

Source:
    Adapted from the Cerebral Signal Phase Analysis toolbox (Esmaeil Seraj and Reza Sameni,
    2012-2017; user guide: E. Seraj, arXiv:1610.02249), where it was named
    Phase_Features_SingleCh. Migrated into OSET in 2026 with these changes: snake_case name
    (Phase_Features_SingleCh remains as a deprecated MATLAB wrapper), Python port; calls
    phase_est_trad and phase_est_zppp; the first difference of the phase is padded with its last
    value (the 0 pad gave a spurious phase shift event at the end); optional event threshold Th.
    Details under Revision History.

Revision History:
    2012: First release (MATLAB, Phase_Features_SingleCh)
    2026: Renamed from Phase_Features_SingleCh; Python port
    2026: The first difference of the phase is padded with its last value instead of 0 (the 0 pad
        gave a spurious phase shift event at sample N-1 whenever 2*pi*f0/fs >= the event
        threshold).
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
from oset.eeg.phase.phase_est_trad import phase_est_trad
from oset.eeg.phase.phase_est_zppp import phase_est_zppp


def _estimate(meth, sig, fs, f0, WS, ndft, pertnum):
    """Phase estimates of sig at 1, ..., f0 Hz and the phase shift event threshold of the method.

    Shared by phase_features_single_ch and phase_features_multi_ch. 'Trad' calls phase_est_trad
    and uses the default threshold 0.2 rad, 'ZPPP' calls phase_est_zppp and uses 0.02 rad
    (empirical values of the original toolbox, inline in the MATLAB functions; the callers
    replace it by a user-given Th). Returns
    ((phase, inst_freq, amp), threshold); any other method raises ValueError.
    """
    if meth == "Trad":
        return phase_est_trad(sig, fs, WS, f0, ndft), 0.2
    if meth == "ZPPP":
        return phase_est_zppp(sig, fs, WS, f0, ndft, pertnum), 0.02
    raise ValueError('***Please Enter the Name of the Phase Estimation Method Correctly (Available methods are '
                     '"ZPPP" and "Trad")***')


def phase_features_single_ch(meth, sig, fs, f0, WS=None, ndft=None, pertnum=None, Th=None):
    """Instantaneous frequency and phase shift, locking and resetting events of a signal at f0 Hz.

    The instantaneous phase of sig in the band f0 +/- WS/2 Hz is estimated by the conventional
    method (phase_est_trad, 'Trad') or by the zero-pole perturbation method (phase_est_zppp,
    'ZPPP'), and its features are computed as in phase_features for one sequence: the phase
    increment gives the instantaneous frequency, and the second difference of the phase marks a
    phase shift event where its magnitude reaches the threshold Th (rad per sample; by default
    0.2 rad for 'Trad', 0.02 rad for 'ZPPP', empirical values of the original toolbox). Typical
    use: phase resetting and phase locking analysis of an EEG rhythm (e.g. alpha at 10 Hz) [1, 2].

    Parameters
    ----------
    meth : {'Trad', 'ZPPP'}
        Phase estimator: phase_est_trad or phase_est_zppp.
    sig : array_like
        Single-channel signal, a vector (any orientation; flattened), N samples (any amplitude unit:
        only the phase is used).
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
        Phase shift event threshold (rad per sample) on the magnitude of the second difference of
        the phase. It depends on fs and on the estimator bandwidth WS. Default (None): 0.2 rad/sample
        for 'Trad', 0.02 rad/sample for 'ZPPP' (empirical values of the original toolbox).

    Any optional input given as None (or empty) takes its default.

    Returns
    -------
    IF : ndarray, shape (N,)
        Instantaneous frequency (Hz) at f0, from the phase estimator (last sample 0).
    PR : ndarray, shape (N,)
        Phase resetting indicator, +/-(1 + Th/100), changing sign at each run of phase shift
        events (dimensionless; Th: the event threshold, its value in rad per sample, used only as
        a display offset).
    PS : ndarray, shape (N,)
        Phase shift events (dimensionless), 1 + Th/100 where |second difference of the phase| >= Th, else 0.
    PL : ndarray, shape (N,)
        Phase locking indicator (dimensionless; 1 where PS is 0, else 0), offset by Th/100.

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
    Phase events of the 10 Hz component of an EEG-like signal (fs = 250 Hz):

    >>> import numpy as np
    >>> from oset.eeg.phase import phase_features_single_ch
    >>> fs = 250
    >>> t = np.arange(20 * fs) / fs
    >>> noise = 0.3 * np.random.default_rng(0).standard_normal(t.size)
    >>> x = np.cos(2 * np.pi * 10 * t + np.pi * (t >= 10)) + noise
    >>> IF, PR, PS, PL = phase_features_single_ch('Trad', x, fs, 10)
    >>> IF.shape
    (5000,)
    """
    sig = np.asarray(sig, dtype=float).ravel()
    # Phase and instantaneous frequency of the band at f0 Hz (row f0 - 1 of the estimator output)
    (phase, IF, _), th = _estimate(meth, sig, fs, f0, WS, ndft, pertnum)
    if Th is not None and np.size(Th) > 0:
        th = float(Th)  # user-given event threshold (rad per sample)
    phase, IF = phase[f0 - 1], IF[f0 - 1]
    # Phase increment and its variation (second difference of the phase)
    PD = np.concatenate([np.diff(phase), [0.0]])
    if len(PD) > 1:
        PD[-1] = PD[-2]  # pad with the last increment: a 0 pad would create a spurious event at N-1
    PDV = np.concatenate([np.diff(PD), [0.0]])
    # Phase shift events where |PDV| >= th; phase locking and resetting indicators
    PR, PS, PL = events(PDV, th, len(sig))
    return IF, PR, PS, PL
