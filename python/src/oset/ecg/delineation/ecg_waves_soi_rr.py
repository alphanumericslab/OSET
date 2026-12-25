"""
ecg_waves_soi_rr - Approximate onsets, peaks and offsets of the P, Q, R, S and T
waves of every beat from the RR intervals (segments of interest for the Gaussian wave fits).

Example (an ECG sampled at fs with known 0-based R-peaks; points relative to each R-peak)::

    P, Q, R, S, T = ecg_waves_soi_rr(ecg, rpeaks, True)
    qt_window = np.column_stack([Q[:, 0], T[:, 2]]) / fs   # rough QT search window per beat (s from R)

Revision History:
    2021: First release (MATLAB ecgWavesSoI_RR)
    2026: Renamed to ecg_waves_soi_rr; Python port

Authors:
    Davood Fattahi, 2021
    Reza Sameni, 2026: update and Python port

References:
    Fattahi D, Sameni R. Cramer-Rao lower bounds of model-based electrocardiogram parameter estimation. IEEE
    Transactions on Signal Processing 2022;70:3181-3192, doi:10.1109/TSP.2022.3182113.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.delineation._waves_soi import DOC, finish, prepare, seg


def ecg_waves_soi_rr(ecg, rpeaks, r_referenced):
    """Approximate P, Q, R, S and T wave boundaries of every beat from the RR intervals.

    'RR-interval based' segments of interest: a coarse, model-free first guess of where each wave lies, used to
    initialise and bound the Gaussian wave fits of the model-based ECG parameter estimation (Fattahi and Sameni
    2022). Every wave segment is a fixed fraction of the RR interval before (P, Q) or after (S, T) the R-peak, so the
    segments stretch and shrink with the heart rate:

        P: [R - 0.4 RR, R - 0.1 RR]       Q: [R - 0.1 RR, R - 0.025 RR]
        S: [R + 0.04 RR, R + 0.15 RR]     T: [R + 0.15 RR, R + 0.6 RR]
        R: [Q offset, R-peak, S onset]

    The preceding RR sets the P and Q segments and the following RR the S and T segments; the first and last beats
    use the median RR on their open side. The offsets from the R-peak are rounded down to whole samples. The peak of
    a wave is the segment extremum: the largest absolute value for P and T (either polarity), the minimum for Q and S
    (negative deflections). An index vector that happens to have the length of the ECG is read as a binary vector;
    with a single R-peak there is no RR interval, and every point except the R-peak itself is NaN.
    """
    # The R-peaks are handled 1-based inside (as in the MATLAB original); RR[i] precedes beat i, RR[i + 1] follows it.
    x, r, RR, (P, Q, R, S, T) = prepare(ecg, rpeaks)
    n = len(x)
    for i, ri in enumerate(r):
        a, b = RR[i], RR[i + 1]
        # P wave: 0.4 to 0.1 of the preceding RR before R; peak of either polarity (largest |ecg|).
        P[i, [0, 2]] = ri - np.floor(0.4 * a), ri - np.floor(0.1 * a)
        if P[i, 0] > 0:  # the segment must start inside the record
            P[i, 1] = np.argmax(np.abs(seg(x, P[i, 0], P[i, 2]))) + P[i, 0]
        # Q wave: the short segment just before R; its peak is the most negative sample.
        Q[i, [0, 2]] = ri - np.floor(0.1 * a), ri - np.floor(0.025 * a)
        if Q[i, 0] > 0:
            Q[i, 1] = np.argmin(seg(x, Q[i, 0], Q[i, 2])) + Q[i, 0]
        # S wave: just after R, scaled by the following RR; its peak is the most negative sample.
        S[i, [0, 2]] = ri + np.floor(0.04 * b), ri + np.floor(0.15 * b)
        if S[i, 2] <= n:  # the segment must end inside the record
            S[i, 1] = np.argmin(seg(x, S[i, 0], S[i, 2])) + S[i, 0]
        # R wave: from the Q offset to the S onset around the given R-peak.
        R[i] = Q[i, 2], ri, S[i, 0]
        # T wave: 0.15 to 0.6 of the following RR after R; peak of either polarity.
        T[i, [0, 2]] = ri + np.floor(0.15 * b), ri + np.floor(0.6 * b)
        if T[i, 2] <= n:
            T[i, 1] = np.argmax(np.abs(seg(x, T[i, 0], T[i, 2]))) + T[i, 0]
    return finish((P, Q, R, S, T), r, n, r_referenced)


ecg_waves_soi_rr.__doc__ += DOC.format(extra='')
