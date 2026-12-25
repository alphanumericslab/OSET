"""
ecg_waves_soi_rrt - Approximate onsets, peaks and offsets of the P, Q, R, S and T
waves of every beat from the RR intervals and fixed durations (segments of interest for the
Gaussian wave fits).

Revision History:
    2021: First release (MATLAB ecgWavesSoI_RRT)
    2026: Renamed to ecg_waves_soi_rrt; Python implementation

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


def ecg_waves_soi_rrt(ecg, rpeaks, fs, r_referenced):
    """Approximate P, Q, R, S and T wave boundaries of every beat.

    'RR-interval and time based' version of ecg_waves_soi_rr: the Q segment and the T-segment
    onset are fixed durations; the other limits are fractions of the RR interval (the one
    before the beat for the P wave, the one after it for the S and T waves; the median RR
    interval at the record ends). The peak is the segment extremum (P: largest absolute value;
    Q, S: minimum; T: maximum). The segments are coarse windows that initialise and bound the
    Gaussian fits of the waves (e.g. qt_params_gaus_fit_cl), not a delineation.

        P: [R - 0.4 RR, R - 0.1 RR]       Q: [R - 80 ms, R - 20 ms]
        S: [R + 0.04 RR, R + 0.15 RR]     T: [R + 100 ms, R + 0.6 RR]
        R: [Q offset, R-peak, S onset]
    """
    # The limits are computed on 1-based sample numbers (as in MATLAB); finish() maps them back
    # to 0-based indexes or to R-peak offsets.
    x, r, RR, (P, Q, R, S, T) = prepare(ecg, rpeaks)
    n = len(x)
    for i, ri in enumerate(r):
        a, b = RR[i], RR[i + 1]  # RR intervals before and after the beat
        # Each extremum is searched only when its segment lies inside the record; otherwise the
        # peak stays NaN.
        # P wave: [R - 0.4 RR, R - 0.1 RR] of the preceding RR interval, peak of either polarity
        P[i, [0, 2]] = ri - np.floor(0.4 * a), ri - np.floor(0.1 * a)
        if P[i, 0] > 0:
            P[i, 1] = np.argmax(np.abs(seg(x, P[i, 0], P[i, 2]))) + P[i, 0]
        # Q wave: fixed 80 to 20 ms before the R-peak, the minimum
        Q[i, [0, 2]] = ri - np.floor(0.08 * fs), ri - np.floor(0.02 * fs)
        if Q[i, 0] > 0:
            Q[i, 1] = np.argmin(seg(x, Q[i, 0], Q[i, 2])) + Q[i, 0]
        # S wave: [R + 0.04 RR, R + 0.15 RR] of the following RR interval, the minimum
        S[i, [0, 2]] = ri + np.floor(0.04 * b), ri + np.floor(0.15 * b)
        if S[i, 2] <= n:
            S[i, 1] = np.argmin(seg(x, S[i, 0], S[i, 2])) + S[i, 0]
        # R wave: from the Q offset to the S onset
        R[i] = Q[i, 2], ri, S[i, 0]
        # T wave: from 100 ms after the R-peak to 0.6 RR, the maximum (an upright T wave is assumed)
        T[i, [0, 2]] = ri + np.floor(0.1 * fs), ri + np.floor(0.6 * b)
        if T[i, 2] <= n:
            T[i, 1] = np.argmax(seg(x, T[i, 0], T[i, 2])) + T[i, 0]
    return finish((P, Q, R, S, T), r, n, r_referenced)


ecg_waves_soi_rrt.__doc__ += DOC.format(extra='\n    fs : float\n        Sampling frequency (Hz).')
