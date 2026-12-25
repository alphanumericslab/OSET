"""
ecg_waves_soi_crr - Approximate onsets, peaks and offsets of the P, Q, R, S and T
waves of every beat from the RR intervals, with the Q wave bounded by its zero crossings
(segments of interest for the Gaussian wave fits).

Revision History:
    2021: First release (MATLAB ecgWavesSoI_cRR)
    2026: Renamed to ecg_waves_soi_crr; Python implementation

Authors:
    Davood Fattahi, 2021
    Reza Sameni, 2026: Python port

Reference:
    Fattahi, Davood, and Reza Sameni. "Cramer-Rao Lower Bounds of Model-Based
    Electrocardiogram Parameter Estimation." IEEE Transactions on Signal Processing 70
    (2022): 3181-3192, doi:10.1109/TSP.2022.3182113.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.delineation._waves_soi import DOC, finish, prepare, seg


def ecg_waves_soi_crr(ecg, rpeaks, r_referenced):
    """Approximate P, Q, R, S and T wave boundaries of every beat.

    'Corrected RR-interval based' variant of ecg_waves_soi_rr. Each wave is searched in a
    fixed fraction of the local RR interval (the interval before the beat for P and Q, the
    interval after it for S and T), which scales the windows with the heart rate. The Q wave
    is refined with the signal itself: its peak is the minimum of [R - 0.1 RR, R], and its
    onset and offset are the samples closest to zero (the baseline crossings) before and
    after that minimum. For the other waves the peak is the extremum of the segment (P:
    largest absolute value, since the P wave may be inverted or biphasic; S: minimum; T:
    maximum) and the bounds are the segment ends:

        P: [R - 0.4 RR, R - 0.1 RR]       S: [R + 0.02 RR, R + 0.15 RR]
        T: [R + 0.15 RR, R + 0.6 RR]      R: [Q offset, R-peak, S onset]

    The first and last beats use the median RR interval on their open side. The points are
    coarse initial segments of interest (e.g. for the Gaussian wave fits of Fattahi and
    Sameni, 2022), not a delineation. The ECG is assumed baseline-corrected (any vector
    orientation), since the Q bounds are zero crossings.
    """
    # Indexes are 1-based inside (as in MATLAB) and converted to 0-based by finish().
    x, r, RR, (P, Q, R, S, T) = prepare(ecg, rpeaks)
    n = len(x)
    for i, ri in enumerate(r):
        a, b = RR[i], RR[i + 1]  # RR interval before and after the beat
        # P wave: window in the preceding RR interval; skipped if it starts before the record
        P[i, [0, 2]] = ri - np.floor(0.4 * a), ri - np.floor(0.1 * a)
        if P[i, 0] > 0:
            P[i, 1] = np.argmax(np.abs(seg(x, P[i, 0], P[i, 2]))) + P[i, 0]
        # Q wave: minimum before the R-peak, bounded by the samples closest to zero
        q_start = ri - np.floor(0.1 * a)
        if q_start > 0:
            Q[i, 1] = np.argmin(seg(x, q_start, ri)) + q_start
            Q[i, 2] = np.argmin(np.abs(seg(x, Q[i, 1], ri))) + Q[i, 1]
            Q[i, 0] = np.argmin(np.abs(seg(x, q_start, Q[i, 1]))) + q_start
        # S wave: minimum shortly after the R-peak; skipped if the window ends after the record
        S[i, [0, 2]] = ri + np.floor(0.02 * b), ri + np.floor(0.15 * b)
        if S[i, 2] <= n:
            S[i, 1] = np.argmin(seg(x, S[i, 0], S[i, 2])) + S[i, 0]
        # R wave: from the Q offset to the S onset
        R[i] = Q[i, 2], ri, S[i, 0]
        # T wave: maximum in the following RR interval (upright T assumed)
        T[i, [0, 2]] = ri + np.floor(0.15 * b), ri + np.floor(0.6 * b)
        if T[i, 2] <= n:
            T[i, 1] = np.argmax(seg(x, T[i, 0], T[i, 2])) + T[i, 0]
    # Window bounds outside the record are NaN (their peaks were not searched)
    return finish((P, Q, R, S, T), r, n, r_referenced)


ecg_waves_soi_crr.__doc__ += DOC.format(extra='')
