"""
_waves_soi - Shared input and output handling of the ecg_waves_soi_* functions (private).

The segment-of-interest functions are ports of MATLAB originals that work on 1-based sample numbers. To keep their
arithmetic (and their NaN rules at the record ends) identical to MATLAB, the R-peaks are converted to 1-based numbers
on input (`prepare`), the segments are cut with 1-based inclusive limits (`seg`), and the results are converted back
to 0-based indexes, or to offsets from the R-peaks, on output (`finish`). DOC holds the Parameters and Returns
sections shared by the docstrings of the public functions.

Revision History:
    2026: First release (Python port of the ecgWavesSoI_* family)

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

DOC = """
    Parameters
    ----------
    ecg : array_like
        Single-channel ECG (vector, any orientation; any unit).
    rpeaks : array_like
        R-peak sample indexes (0-based), or a binary vector of the ECG length with ones at
        the R-peaks.{extra}
    r_referenced : bool
        If True, the outputs are sample offsets relative to the R-peak of each beat; if
        False, sample indexes (0-based) of the ECG.

    Returns
    -------
    P, Q, R, S, T : ndarray
        N x 3 arrays (N R-peaks, samples): the onset (column 0), peak (column 1) and offset (column 2)
        of the P, Q, R, S and T waves of each beat. Points outside the record, or of beats
        too close to its ends, are NaN.
"""


def prepare(ecg, rpeaks):
    """Common input stage of the ecg_waves_soi_* functions.

    Returns (x, r, RR, waves): the ECG as a flat float vector; the R-peaks as 1-based sample numbers (from 0-based
    indexes, or from the ones of a binary vector of the ECG length); the RR intervals (samples) with the median RR
    prepended and appended, so that RR[i] precedes beat i and RR[i + 1] follows it; and five N x 3 NaN arrays for
    the P, Q, R, S and T waves. With fewer than two R-peaks the median, hence every RR, is NaN.
    """
    x = np.asarray(ecg, dtype=float).ravel()
    r = np.asarray(rpeaks).ravel()
    r = np.flatnonzero(r) + 1 if len(r) == len(x) else r.astype(int) + 1
    rr = np.diff(r).astype(float)
    med = np.median(rr) if len(rr) else np.nan
    RR = np.concatenate([[med], rr, [med]])
    return x, r, RR, [np.full((len(r), 3), np.nan) for _ in range(5)]


def finish(waves, r, n, r_referenced):
    """Common output stage: points outside the record (1-based samples 1..n) become NaN, then each N x 3 array is
    returned as offsets from its beat's R-peak (`r_referenced` true) or as 0-based sample indexes."""
    out = []
    for w in waves:
        w[(w < 1) | (w > n)] = np.nan
        out.append(w - r[:, None] if r_referenced else w - 1)
    return tuple(out)


def seg(x, a, b):
    """The MATLAB excerpt x(a : b): `a` and `b` are 1-based inclusive sample numbers (integral floats allowed)."""
    return x[int(a) - 1:int(b)]
