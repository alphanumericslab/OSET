"""
_ecg_strip - Helpers shared by the ECG strip viewers (R-peaks and average beats of a reference
lead, sample ranges of time windows).

Python-only module: the MATLAB viewers carry the same steps inline.

Revision History:
    2026: First release

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mround
from oset.ecg.peak_detection.peak_det_likelihood import peak_det_likelihood
from oset.generic.events.event_stacker import event_stacker
from oset.generic.events.robust_weighted_average import robust_weighted_average


def reference_beats(x, fs, width_factor):
    """R-peaks and the stacked beats of one lead with their robust mean and median.

    The R-peaks are detected with ``peak_det_likelihood`` (default parameters). Each beat is cut
    out around its R-peak (``event_stacker``, zero-padded at the signal edges) with a window of
    ``width_factor`` times the median RR interval, made odd so that the R-peak is the centre
    sample; the ensemble is averaged with ``robust_weighted_average`` (weights inversely
    proportional to each beat's residual variance about the mean, or about the sample-wise
    median for the robust weighted median).

    Parameters
    ----------
    x : ndarray
        One ECG lead (1-D).
    fs : float
        Sampling frequency (Hz).
    width_factor : float
        Beat window as a multiple of the median RR interval (1.05 in the multichannel viewer).

    Returns
    -------
    peak_indexes : ndarray of int
        0-based R-peak sample indexes.
    stacked : ndarray
        Beats x window samples.
    mean, median : ndarray
        Robust weighted mean and robust weighted median beat (window samples).
    """
    peak_indexes = np.asarray(peak_det_likelihood(x, fs)[1], dtype=int)
    # RR intervals with the signal edges counted as events, in 1-based sample numbers so that the
    # (rounded) window is that of MATLAB
    gaps = np.diff(np.concatenate([[1], peak_indexes + 1, [len(x)]]))
    width = int(mround(width_factor * np.median(gaps)))
    if width % 2 == 0:  # odd, so that the R-peak is the centre sample
        width += 1
    stacked, _ = event_stacker(x, peak_indexes, width)
    rwa = robust_weighted_average(stacked)
    return peak_indexes, stacked, rwa[0], rwa[2]


def time_window(t, t1, t2):
    """0-based first sample with t >= t1 and last sample with t <= t2 (inclusive range).

    Raises IndexError when no sample satisfies a bound (window outside the signal).
    """
    return int(np.flatnonzero(t >= t1)[0]), int(np.flatnonzero(t <= t2)[-1])


def peaks_within(peak_indexes, n1, n2):
    """The (sorted) peak indexes within [n1, n2]; empty when there is none."""
    return peak_indexes[(peak_indexes >= n1) & (peak_indexes <= n2)]
