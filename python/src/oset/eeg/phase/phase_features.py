"""
phase_features - Phase features of one or two phase sequences: instantaneous frequency and phase
resetting, phase shift and phase locking events.

Source:
    Adapted from the Cerebral Signal Phase Analysis toolbox (Esmaeil Seraj and Reza Sameni,
    2012-2017; user guide: E. Seraj, arXiv:1610.02249), where it was named Phase_Features.
    Migrated into OSET in 2026 with these changes: snake_case name (Phase_Features remains as a
    deprecated MATLAB wrapper), Python port; a 2 x N input gives the same outputs as two
    sequences; for one sequence the first difference of the phase is padded with its last value
    (the 0 pad gave a spurious phase shift event at the end). Details under Revision History.

Revision History:
    2012: First release (MATLAB, Phase_Features)
    2026: Renamed from Phase_Features; Python port
    2026: One sequence: the first difference of the phase is padded with its last value instead
        of 0. The 0 pad gave a spurious phase shift event at sample N-1 whenever 2*pi*f/fs >= Th,
        and IF[N-1] = 0.
    2026 (v5.1.0): A phase sequence given as a column, shape (N, 1), is one sequence (it was
        rejected as a matrix of more than two channels)

Authors:
    Esmaeil Seraj and Reza Sameni, 2012-2017
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.eeg.phase._common import events


def phase_features(phase_sig1, fs, Th, phase_sig2=None):
    """Phase features of one phase sequence, or of the difference of two sequences.

    Event features of instantaneous phase sequences, as used for EEG phase dynamics and BCI
    features [1, 2]:

    - one sequence phi: the phase increment PD[n] = phi[n+1] - phi[n] gives the instantaneous
      frequency IF = fs*PD/(2*pi); its variation PDV[n] = PD[n+1] - PD[n] (the second difference
      of the phase) marks a phase shift event wherever |PDV| >= Th, i.e. where the phase departs
      from a locally constant frequency;
    - two sequences: the phase difference PD = phi1 - phi2 and its variation PDV (first
      difference) give the same events for the relative phase: phase shifts where |PDV| >= Th,
      phase locking elsewhere.

    Phase locking (PL) is the complement of the phase shift events (PS). The phase resetting
    indicator (PR) is +/-1 and changes sign at the first sample of each run of phase shift events
    that follows a phase-locked sample, so each segment of constant sign is an interval between
    two phase resets. The indicators are offset by Th/100 so that they do not overlap when
    plotted together.

    Parameters
    ----------
    phase_sig1 : array_like
        Unwrapped phase sequence (rad), a vector of N samples in any orientation ((N,), (1, N) or
        (N, 1)); or two sequences as the rows of a (2, N) array.
    fs : float
        Sampling frequency (Hz).
    Th : float
        Threshold (rad per sample) of the phase variation that marks a phase shift event.
    phase_sig2 : array_like, optional
        Second unwrapped phase sequence (rad), a vector of N samples in any orientation.

    Returns
    -------
    One sequence: (IF, PR, PS, PL), each of shape (N,):
        IF: instantaneous frequency (Hz), fs/(2*pi) times the first difference of the phase (the
        last sample repeats the last difference); PR: phase resetting indicator
        (dimensionless), +/-(1 + Th/100), changing sign at each run of phase shift events (the
        Th/100 offset, Th in rad per sample, only separates the curves on a plot); PS: phase shift
        events (dimensionless), 1 + Th/100 where |PDV| >= Th, else 0 (the last sample is always 0);
        PL: phase locking indicator (dimensionless; 1 where PS is 0, else 0), offset by Th/100.
    Two sequences: (PR, PS, PL, PDV, PD), each of shape (N,):
        PR, PS, PL as above for the phase difference; PDV: phase difference variation (rad per
        sample; first difference of PD, last sample 0); PD: phase difference
        phase_sig1 - phase_sig2 (rad).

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
    Phase of a 10 Hz rhythm with a phase jump of pi rad at 5 s (fs = 250 Hz); for a recorded
    signal the phase is a row of phase_est_trad or phase_est_zppp:

    >>> import numpy as np
    >>> from oset.eeg.phase import phase_features
    >>> fs = 250
    >>> t = np.arange(10 * fs) / fs
    >>> ph = 2 * np.pi * 10 * t + np.pi * (t >= 5)
    >>> IF, PR, PS, PL = phase_features(ph, fs, 0.2)
    >>> np.flatnonzero(PS > 0)
    array([1248, 1249])
    """
    # Inputs: two (1, N) sequences of the same length, or one sequence ((N,), (1, N) or (2, N))
    p1 = np.atleast_2d(np.asarray(phase_sig1, dtype=float))
    if 1 in p1.shape:
        p1 = p1.reshape(1, -1)  # a vector of any orientation is one sequence
    if phase_sig2 is not None:
        p2 = np.atleast_2d(np.asarray(phase_sig2, dtype=float))
        if 1 in p2.shape:
            p2 = p2.reshape(1, -1)
        if p1.shape[0] != 1 or p2.shape[0] != 1:
            raise ValueError("***Phase Sequences Must Contain Only One Channel of Information***")
        if p1.shape != p2.shape:
            raise ValueError("***In Multi-signal Case, Phase Sequences Have to Be in Same Length***")
    elif p1.shape[0] == 2:
        p1, p2 = p1[:1], p1[1:]  # the two rows are the two sequences
    elif p1.shape[0] > 2:
        raise ValueError("***Input Phase Matrix Must Contain at Most TWO Channels***")
    else:
        p2 = None
    n = p1.shape[1]
    if p2 is None:
        # Phase increment (instantaneous frequency) and its variation (second difference of phase)
        PD = np.concatenate([np.diff(p1[0]), [0.0]])
        if n > 1:
            PD[-1] = PD[-2]  # last increment repeated: a 0 pad gives a spurious event
        IF = fs * PD / 2 / np.pi
        PDV = np.concatenate([np.diff(PD), [0.0]])
        PR, PS, PL = events(PDV, Th, n)
        return IF, PR, PS, PL
    # Phase difference and its variation; |PDV| >= Th is a phase shift event
    PD = p1[0] - p2[0]
    PDV = np.concatenate([np.diff(PD), [0.0]])
    PR, PS, PL = events(PDV, Th, n)
    return PR, PS, PL, PDV, PD
