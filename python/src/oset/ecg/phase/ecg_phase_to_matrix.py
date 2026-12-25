"""
ecg_phase_to_matrix - Binary (phase bin x time) matrix of an ECG phase signal.

Revision History:
    2021: First release (MATLAB ECGPhaseToMatrix)
    2026: Renamed to ecg_phase_to_matrix; Python port

Authors:
    Reza Sameni, 2021-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mround


def ecg_phase_to_matrix(phase, N):
    """Binary (phase bin x time) matrix of an ECG phase signal.

    Represents the cardiac phase of each sample as a one-hot column over N phase bins,
    giving an N x T binary image of the cardiac cycle. Multiplying a signal by this matrix
    (or by its row-normalized version) groups the samples of all beats by phase, which is
    how phase-domain beat averages and covariances are formed, e.g. in
    ``ecg_den_phase_domain_gp``.

    The phase is mapped linearly from [min(phase), max(phase)] onto the bin numbers
    0..N-1 and rounded to the nearest bin. For a phase from ``phase_calculator`` (range
    close to (-pi, pi]) the bin centres are thus about 2*pi/(N-1) apart from -pi to pi, the
    two end bins being half width; phases near -pi and +pi fall in separate bins (the bins
    are not circular). The end of each beat is detected as a phase jump larger than pi
    between consecutive samples (the wrap from +pi to -pi).

    Parameters
    ----------
    phase : array_like
        Cardiac phase in radians, vector of length T (any orientation), e.g. from
        ``phase_calculator``.
    N : int
        Number of phase bins (positive integer).

    Returns
    -------
    M : ndarray
        N x T binary matrix with a single one per column: ``M[k, t] = 1`` when sample t
        falls in phase bin k.
    end_of_beat_indexes : ndarray of int
        0-based indexes of the last sample of each complete beat (the sample before each
        phase wrap). The last, possibly incomplete beat of the record is not included.

    Notes
    -----
    The bins are scaled to the observed phase range; a constant phase (zero range) gives
    NaN bin numbers and an error.

    Examples
    --------
    Phase-domain image of a 10 s ECG sampled at 500 Hz (R-peak impulse train ``peaks``):

    >>> phase, _ = phase_calculator(peaks)                     # doctest: +SKIP
    >>> M, beat_ends = ecg_phase_to_matrix(phase, 250)         # doctest: +SKIP
    >>> avg_beat = (M @ ecg) / M.sum(axis=1)                   # doctest: +SKIP
    """
    phase = np.asarray(phase, dtype=float).ravel()
    T = len(phase)
    M = np.zeros((N, T))
    # Map the phase range linearly onto the bins 0..N-1 (nearest bin)
    loc = mround((N - 1) * (phase - phase.min()) / (phase.max() - phase.min())).astype(int)
    M[loc, np.arange(T)] = 1
    # A jump larger than pi between consecutive samples is the +pi -> -pi wrap at the end of a beat
    return M, np.flatnonzero(np.abs(np.diff(phase)) > np.pi)
