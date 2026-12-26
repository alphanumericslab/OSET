"""
sqi_matched_filter_rr_regularity - Signal quality index: regularity of the RR intervals of the
peaks of fixed-template matched filters.

Revision History:
    2010: First release
    2026: Renamed from ChannelIndex10; peaks is a 1-D impulse train. A filter output with fewer
          than two RR intervals left after excluding the first and last two scores NaN (with
          exactly one, the STD was 0, the best possible score)
    2026: Python port (Reza Sameni; 0-based channel)
    2026: The matched-filter outputs are shifted back by the full filter delay, so the peaks fall
          on the QRS centers (they were one sample late)

Authors:
    Reza Sameni, 2010

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal import lfilter

from oset._compat import colon, empty
from oset.ecg.peak_detection.peak_det_local_search import peak_det_local_search


def _std(v):
    """Sample standard deviation of the RR intervals v; NaN for fewer than two values, whose
    spread is undefined (a single interval would otherwise score 0, the best possible value)."""
    return float(np.std(v, ddof=1)) if len(v) > 1 else np.nan


def sqi_matched_filter_rr_regularity(x, f, fs, num_peak_det_itr=None):
    """Regularity of the RR intervals of the peaks of fixed-template matched filters.

    Each channel is correlated with three fixed QRS-like templates over +/-20 ms (a Gaussian of
    7 ms width parameter, its derivative, and a Mexican-hat-like shape: a 5-ms Gaussian with two
    negative side lobes at +/-7 ms), each normalized to unit energy, and with their negatives, so
    that QRS complexes of either polarity and of monophasic or biphasic shape are matched. Peaks
    are detected in each of the six outputs (peak_det_local_search with the expected rate ``f``)
    and the standard deviation of their RR intervals is computed, the first and last two intervals
    excluded (edge effects of the filters and of the peak search). The index of a channel is the
    smallest of its six values: a channel with a clean, regular ECG gives a nearly constant RR
    interval for at least one template. Smaller values indicate better channels; the index
    assumes a regular rhythm over the segment. A filter output with fewer than two RR intervals
    left (fewer than seven peaks) gives NaN, which is ignored by the minimum; a channel whose six
    values are all NaN has the index NaN.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples; any amplitude unit: the index does not depend on
        it); a 1-D array is one channel.
    f : float
        Expected heart rate (Hz).
    fs : float
        Sampling frequency (Hz).
    num_peak_det_itr : int, optional
        Iterations of peak_det_local_search. Default 1.

    Returns
    -------
    ind : ndarray
        Index of each channel: the RR-interval standard deviation (samples).
    peaks : ndarray
        Peak impulse train of the best template of the best channel (samples,).
    ch : int
        Best channel, the one with the smallest index (0-based).
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    num_peak_det_itr = 1 if empty(num_peak_det_itr) else num_peak_det_itr
    # QRS-like templates over +/-20 ms: a Gaussian, its derivative and a Mexican-hat-like shape
    t1 = colon(-0.02, 1 / fs, 0.02)
    t2 = colon(-0.02, 1 / fs, 0.02 + 1 / fs)
    templates = [np.exp(-t1 ** 2 / 0.007 ** 2), np.diff(np.exp(-t2 ** 2 / 0.007 ** 2)),
                 -0.2 * np.exp(-(t1 + 0.007) ** 2 / 0.005 ** 2) + np.exp(-t1 ** 2 / 0.005 ** 2)
                 - 0.2 * np.exp(-(t1 - 0.007) ** 2 / 0.005 ** 2)]
    L, N = x.shape
    score = np.zeros((6, L))
    ppeaks = np.zeros((6, L, N))
    for i in range(L):
        # Matched filtering: the time-reversed template normalized to unit energy, the output shifted
        # back by half the template length (the filter delay of a template of 2w+1 samples centered on
        # its middle sample), so that a peak falls on the QRS center; rows 2m and 2m+1 hold a template
        # and its negative
        r = np.zeros((6, N))
        for m, tpl in enumerate(templates):
            h = tpl[::-1]
            w = len(h) // 2
            rm = lfilter(h, np.sqrt(np.sum(h ** 2)), np.concatenate([x[i], np.zeros(w)]))
            r[2 * m] = rm[w:N + w]
            r[2 * m + 1] = -r[2 * m]
        # RR-interval regularity of the peaks of each of the six outputs
        for kk in range(6):
            ppeaks[kk, i] = np.ravel(peak_det_local_search(r[kk], f / fs, 1, num_peak_det_itr)[0])
            d = np.diff(np.flatnonzero(ppeaks[kk, i]))
            score[kk, i] = _std(d[2:len(d) - 2])
    # Best template of each channel, then the best channel
    best = np.argmin(np.where(np.isnan(score), np.inf, score), axis=0)  # MATLAB min ignores NaN
    ind = score[best, np.arange(L)]
    ch = int(np.argmin(np.where(np.isnan(ind), np.inf, ind)))
    return ind, ppeaks[best[ch], ch], ch
