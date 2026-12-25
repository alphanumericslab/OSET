"""
synchronous_phase_samples - Synchronous time instants from beat to beat given a
set of R-peaks, as required by periodic component analysis (PiCA).

Revision History:
    2009: First release
    2023: Combined deprecated versions SynchPhaseTimes and SynchPhaseTimes2
    2026: Phase mode: T1 is counted from the actual start of the search window and limited to
        the signal length (it was limited to the length of T1, so the last beat mapped to one
        sample), and the phase difference is circular (phases near +pi and -pi were treated as
        2*pi apart). The R-peaks-only mode is unchanged.
    2026: Phase mode: NN < 0 gives empty outputs, as MATLAB (it raised ValueError).
    2026: Phase mode delegates to find_in_phase_samples (search window t + min(RR) ... t + max(RR),
        was t + prd - w ... t + prd + w, which contained t itself or the previous beats when
        w >= prd, e.g. one missed or false R-peak, so that T1 could equal t)
    2026: Phase mode: lags restricted to the next phase cycle by find_in_phase_samples: when max(RR)
        >= 2*min(RR) (e.g. a missed R-peak) the window also held the beat after next, whose sample
        was paired whenever its phase was closer.
    2026: Python version rewritten from the MATLAB code (0-based indexes, both modes).

Authors:
    Reza Sameni, 2008-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mround
from oset.ecg.phase.find_in_phase_samples import find_in_phase_samples


def synchronous_phase_samples(peaks, phase=None):
    """Synchronous time instants from beat to beat, as required by periodic component analysis.

    Pairs each sample t0 with the sample t1 at the same point of the cardiac cycle in the
    next beat. Periodic component analysis (PiCA) uses these pairs to form the beat-lagged
    covariance ``x[:, T0] @ x[:, T1].T``, whose generalized eigenvectors with the covariance
    of x give the components most periodic with the ECG (Sameni et al., 2008). Two modes:

    - R-peaks only (default): within beat k (R_k <= t < R_k+1, RR_k = R_k+1 - R_k), the beat
      is linearly time-scaled onto the next one:
      T1 = R_k+1 + round((t - R_k) * RR_k+1 / RR_k). T0 runs from the first to the
      second-to-last R-peak, and each R-peak maps to the next.
    - Phase matching (when phase is given): the pairs of ``find_in_phase_samples``: T1[t] is
      the sample of the closest phase to phase[t] in the window t + min(RR) ... t + max(RR) (RR
      in samples), phases compared circularly (the difference wrapped to (-pi, pi], so that
      phases close to +pi and -pi match). The window always contains the sample of equal phase
      of the next beat and never t itself or the previous beats (see ``find_in_phase_samples``
      for the choice).

    Parameters
    ----------
    peaks : array_like
        R-peak impulse train (vector of length L, nonzero at the R-peaks).
    phase : array_like, optional
        ECG phase (rad, length L), e.g. from ``phase_calculator``. None or empty selects the
        R-peaks-only mode.

    Returns
    -------
    T0 : ndarray of int
        Reference sample indexes (0-based).
    T1 : ndarray of int
        Sample indexes (0-based) with phases synchronous to T0 (same length as T0).

    Notes
    -----
    - R-peaks-only mode: fewer than three R-peaks give empty outputs.
    - Phase mode: T0 = 0 .. NN-1 with NN = L - prd - w (prd: rounded mean RR interval,
      w = max(RR) - min(RR), in samples); T1 - T0 is between min(RR) and max(RR). NN <= 0 gives
      empty outputs.

    References
    ----------
    R. Sameni, C. Jutten, and M. B. Shamsollahi. Multichannel electrocardiogram
    decomposition using periodic component analysis. IEEE Transactions on Biomedical
    Engineering, 55(8):1935-1940, Aug. 2008, doi:10.1109/TBME.2008.919714.

    Examples
    --------
    Beat-lagged covariance of a multichannel ECG ``x`` (channels x samples) for PiCA:

    >>> T0, T1 = synchronous_phase_samples(peaks)              # doctest: +SKIP
    >>> C1 = x[:, T0] @ x[:, T1].T / len(T0)                    # doctest: +SKIP
    """
    peaks = np.asarray(peaks).ravel()
    I_peaks = np.flatnonzero(peaks)
    D = np.diff(I_peaks)
    if phase is not None and np.size(phase) > 0:  # pre-calculated ECG phase: phase-matching mode
        # Shared phase-matched lag search of the PiCA functions
        return find_in_phase_samples(peaks, phase)

    # R-peaks-only mode (formerly SynchPhaseTimes2)
    if I_peaks.size < 3:
        return np.array([], dtype=int), np.array([], dtype=int)
    start = I_peaks[0]
    stop = I_peaks[-2]

    # Map each sample of beat k linearly onto beat k + 1 (RR-ratio time scaling)
    T1 = np.zeros(stop - start + 1, dtype=int)
    k = 0
    for t in range(start, stop + 1):
        T1[t - start] = I_peaks[k + 1] + mround((t - I_peaks[k]) * D[k + 1] / D[k])
        # Move to the next beat at its R-peak (both beats give the same T1 there)
        if t >= I_peaks[k + 1]:
            k += 1
    T0 = np.arange(start, stop + 1)
    return T0, T1
