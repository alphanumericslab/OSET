"""
baseline_sliding_window - Baseline wander extraction with a single sliding median or moving-average window.

Revision History:
    2006: First release.
    2023: Renamed from deprecated version BaseLine1().
    2026: An unknown approach is an error (it returned zeros).
    2026: Python version rewritten from the MATLAB code.

Authors:
    Reza Sameni, 2006-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def baseline_sliding_window(x, L, approach):
    """Baseline wander extraction with a single sliding median or moving-average window.

    Estimates the slowly varying baseline of each channel by replacing every sample with the
    median ('md') or the mean ('mn') of the samples in a centered window of 2*floor(L/2) + 1
    samples. The window is truncated at the edges of the record (no padding), so the first and
    last floor(L/2) samples use shorter, one-sided windows. The median is robust to the short,
    large deflections of the signal (e.g. the QRS complexes of an ECG) and follows the baseline
    wander under them when L is long compared with those deflections; the moving average is a
    linear lowpass filter with its first spectral zero at fs/(2*floor(L/2) + 1). The
    baseline-corrected signal is ``x - b``.

    Parameters
    ----------
    x : array_like
        Noisy data, 1-D (one channel) or 2-D (channels x samples); any amplitude unit. A 2-D column (N, 1) is taken as
        N one-sample channels (b = x), as in MATLAB.
    L : int
        Window length (samples); an even L is rounded up to the odd length 2*floor(L/2) + 1.
    approach : {'md', 'mn'}
        ``'md'`` for median filtering, ``'mn'`` for moving average. Any other value raises
        ValueError.

    Returns
    -------
    b : ndarray
        Baseline wander, same shape and units as ``x``.

    Examples
    --------
    ECG baseline wander with a 0.6 s median window (fs: sampling frequency):

    >>> bl = baseline_sliding_window(ecg, round(0.6 * fs), "md")  # doctest: +SKIP
    >>> ecg_corrected = ecg - bl  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float)
    xm = np.atleast_2d(x)  # channels x samples (a 1-D input is one channel)
    N = xm.shape[1]
    b = np.zeros(xm.shape)
    flen = int(np.floor(L / 2))  # half window: the window spans j - flen ... j + flen

    if approach == "mn":
        # Moving average over the centered window, truncated at the record edges
        for j in range(N):
            index = slice(max(j - flen, 0), min(j + flen, N - 1) + 1)
            b[:, j] = np.mean(xm[:, index], axis=1)
    elif approach == "md":
        # Running median over the same window (robust to sharp deflections such as the QRS)
        for j in range(N):
            index = slice(max(j - flen, 0), min(j + flen, N - 1) + 1)
            b[:, j] = np.median(xm[:, index], axis=1)
    else:
        raise ValueError("Undefined approach")
    return b.reshape(x.shape)
