"""
ecg_waves_soi_k - Approximate P, Q, R, S and T wave onsets, peaks and offsets of every beat
from ECG knots (segments of interest for the Gaussian wave fits).

Revision History:
    2021: First release (MATLAB ecgWavesSoI_k)
    2026: Renamed to ecg_waves_soi_k; Python port. The knots are ECG sample indexes (they were
        one sample late); segments outside the record or shorter than three samples give NaN.
        The S offset and the T onset and offset use the RR interval after the beat, as their
        search segments and the other ecg_waves_soi_* functions do (they used the RR interval
        before the beat); results change for irregular rhythms.
    2026 (v5.1.0): with a single R-peak (no RR interval) every point except the R-peak is NaN (the Q, S and T
        peaks were knots of the whole record)

Authors:
    Davood Fattahi, 2021
    Reza Sameni, 2026: Python port and update

Reference:
    Fattahi D, Sameni R. Cramer-Rao lower bounds of model-based electrocardiogram parameter
    estimation. IEEE Transactions on Signal Processing 2022;70:3181-3192,
    doi:10.1109/TSP.2022.3182113.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.delineation._waves_soi import DOC, finish, prepare, seg
from oset.ecg.modeling.findknots import findknots


def ecg_waves_soi_k(ecg, rpeaks, r_referenced):
    """Approximate P, Q, R, S and T wave onsets, peaks and offsets of every beat from ECG knots.

    Gives rough wave boundaries of each beat, used as the segments of interest (initial values
    and search windows) of the Gaussian wave fits of the QT analysis (Fattahi and Sameni 2022).
    This is the 'knot based' variant of the ecg_waves_soi_* family: in each search segment,
    three knots are found with findknots (value distance), namely the two end points and the
    sample farthest (in amplitude) from the line joining them. The middle knot is taken as the
    wave peak, since a wave is the largest excursion from the straight line across its
    segment. Per beat, with R the R-peak:

        Q: peak = middle knot of [R - 0.4 RR, R]; onset = peak - 0.05 RR; offset = sample
           between the peak and the R-peak closest to the onset (isoelectric) level
        P: the three knots of [R - 0.4 RR, Q onset]
        S: peak = middle knot of [R, R + 0.15 RR]; offset = peak + 0.05 RR; onset = sample
           between the R-peak and the peak closest to the offset (ST) level
        T: peak = middle knot of [R + 0.1 RR, R + 0.6 RR]; onset = peak - 0.2 RR;
           offset = peak + 0.25 RR
        R: [Q offset, R-peak, S onset]

    RR is the RR interval before the beat for the P and Q waves, and after the beat for the S
    and T waves (the median RR interval for the first and last beats). The fractions of RR are
    fixed heuristics of the method. Points outside the record, of beats too close to its ends,
    or of segments with fewer than three samples, are NaN. With a single R-peak there is no RR
    interval, and every point except the R-peak itself is NaN.
    """
    # Internally the indexes are 1-based, as in MATLAB, so the two implementations match
    # step by step; finish() converts them back to 0-based indexes or R-peak offsets.
    x, r, RR, (P, Q, R, S, T) = prepare(ecg, rpeaks)
    n = len(x)
    def knots(s, e):
        # Three knots of x(s : e) as 1-based ECG indexes (findknots is 0-based within the
        # segment, hence + s). The segment is clipped to the record (fmax/fmin ignore NaN, as
        # MATLAB max/min); [] when fewer than three samples remain, leaving the wave NaN.
        # A NaN limit (no RR interval: a single R-peak) is no segment; the clipping would make it the record's end.
        if not (np.isfinite(s) and np.isfinite(e)):
            return []
        s, e = np.fmax(1, s), np.fmin(n, e)
        return [] if not e - s + 1 >= 3 else findknots(seg(x, s, e), 3, "Value") + s

    for i, ri in enumerate(r):
        a, b = RR[i], RR[i + 1]  # RR before and after the beat
        # Q wave: largest excursion in the 0.4 RR before the R-peak; the offset is where the
        # upstroke returns to the onset level.
        k = knots(ri - np.floor(0.4 * a), ri)
        if len(k) == 3:
            Q[i, 1] = k[1]
            Q[i, 0] = Q[i, 1] - np.ceil(0.050 * a)
            if Q[i, 0] >= 1:  # closest to the isoelectric level
                Q[i, 2] = Q[i, 1] + np.argmin(np.abs(seg(x, Q[i, 1], ri) - x[int(Q[i, 0]) - 1]))
        # P wave: searched between the start of the window and the Q onset.
        if not np.isnan(Q[i, 0]):
            k = knots(ri - np.floor(0.4 * a), Q[i, 0])
            if len(k) == 3:
                P[i] = k
        # S wave: largest excursion in the 0.15 RR after the R-peak; the onset is where the R
        # downstroke reaches the offset (ST) level.
        k = knots(ri, ri + np.ceil(0.15 * b))
        if len(k) == 3:
            S[i, 1] = k[1]
            S[i, 2] = S[i, 1] + np.ceil(0.050 * b)  # RR after the beat, as the S segment
            if S[i, 2] <= n:  # closest to the ST level
                S[i, 0] = ri + np.argmin(np.abs(seg(x, ri, S[i, 1]) - x[int(S[i, 2]) - 1]))
        # R wave: bounded by the Q offset and the S onset.
        R[i] = Q[i, 2], ri, S[i, 0]
        # T wave: largest excursion between 0.1 and 0.6 RR after the R-peak; its boundaries are
        # fixed fractions of RR around the peak.
        k = knots(ri + np.floor(0.1 * b), ri + np.floor(0.6 * b))
        if len(k) == 3:
            T[i, 1] = k[1]
            T[i, 2] = T[i, 1] + np.floor(0.25 * b)  # RR after the beat, as the T segment
            T[i, 0] = T[i, 1] - np.floor(0.20 * b)
    return finish((P, Q, R, S, T), r, n, r_referenced)


ecg_waves_soi_k.__doc__ += DOC.format(extra='')
