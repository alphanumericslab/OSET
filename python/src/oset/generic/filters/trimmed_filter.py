"""
trimmed_filter - Sliding-window mean, median, trimmed-mean, weighted-median (L-filter), max and
min filtering (Python version of the C++ trimmed_filter in cpp/trimmed-mean-filter).

Revision History:
    2008: First release (C++).
    2023: Renamed from deprecated version TrimmedFilter.cpp.
    2026: Python port; errors for 'wmedian' without weights and for alpha >= wlen/2.
    2026-12-24: 'trmean' and 'wmedian' reject an alpha that is not a non-negative integer (a
        negative alpha rescaled the output silently; a fractional one was truncated).
    2026 (v5.1.0): NaN handling documented (NaN sorts last; the C++ filter now does the same).

Authors:
    Reza Sameni, 2008-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

_MODES = ("mean", "median", "trmean", "wmedian", "max", "min")


def _seqsum(v):
    """Sum of v accumulated sequentially, left to right (the rounding of the C++ loop, not
    numpy's pairwise summation)."""
    t = 0.0
    for e in v:
        t += e
    return t


def trimmed_filter(x, mode, wlen, alpha=0, weights=None):
    """Sliding-window mean, median, trimmed-mean, weighted-median (L-filter), max and min filter.

    Order-statistics filters over a sliding window of wlen samples. Except for the mean, each
    output sample is computed from the sorted window s[0] <= ... <= s[wlen-1]:

    - 'median': the middle sample (the mean of the two middle samples for even wlen): rejects
      impulsive outliers and keeps edges;
    - 'trmean': the alpha-trimmed mean, the mean of s[alpha:wlen-alpha]: discards the alpha
      smallest and largest samples, between the mean (alpha = 0) and the median
      (alpha = (wlen-1)/2);
    - 'wmedian': the weighted sum of the order statistics sum_k weights[k] s[k],
      k = alpha, ..., wlen-alpha-1 (an L-filter; with weights summing to one it is a weighted
      average of the sorted samples, not the weighted median defined by sample repetition);
    - 'max', 'min': the local maximum and minimum (morphological dilation and erosion with a flat
      window).

    Typical uses on biosignals are robust baseline wander estimation and impulsive-noise removal
    (e.g. a median or trimmed mean over a window longer than the QRS complex for the ECG
    baseline).

    Parameters
    ----------
    x : array_like
        Input signal (vector, any orientation; any amplitude unit).
    mode : {'mean', 'median', 'trmean', 'wmedian', 'max', 'min'}
        Filter type.
    wlen : int
        Window length (samples, 1 <= wlen <= len(x)).
    alpha : int, optional
        Number of sorted samples (a count) excluded at each end of the window in 'trmean' and 'wmedian'
        modes. Default 0; a non-negative integer with 2*alpha < wlen (an error otherwise).
    weights : array_like, optional
        Weights of the sorted window samples ('wmedian'; wlen values, required in that mode;
        weights[alpha:wlen-alpha] are used).

    Returns
    -------
    y : ndarray
        Filtered signal, same shape and units as x.

    Notes
    -----
    'mean' averages x over a window of wlen samples (shrinking at the borders). The other modes
    sort the last wlen samples of the stream [x[0]] * wlen + x + [x[-1]] * h, h = (wlen - 1) // 2,
    at sample n + h: the window is centered for odd wlen (one sample earlier for even wlen) and
    padded with the first/last samples. Sums are accumulated sequentially in sorted order, as in
    the C++ code. The C++ 'max_index' and 'min_index' modes are not provided.

    NaN samples sort last (after every number, the order of numpy.sort): for a window that holds a
    NaN, 'max' is NaN, 'min' is the smallest number, 'median' is taken on the sorted window with
    the NaN at its upper end, 'trmean' and 'wmedian' are NaN unless alpha trims the NaN away, and
    'mean' is NaN. The MATLAB and C++ versions give the same values.

    References
    ----------
    G. R. Arce, Nonlinear Signal Processing: A Statistical Approach, John Wiley & Sons, 2004.

    Examples
    --------
    >>> y = trimmed_filter([5.7, 7.5, 8, 8, 9, 17, -1, 22, 32, 1.5, 2, 9, -18, 7], "trmean", 5, 2)

    ECG baseline (fs in Hz): trimmed mean over 0.6 s, discarding 20% of the samples at each end:

    >>> wlen = round(0.6 * fs); bl = trimmed_filter(ecg, "trmean", wlen, round(0.2 * wlen))  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float)
    shape = x.shape
    v = x.ravel()
    n, w = len(v), int(wlen)
    if w < 1:
        raise ValueError("Window length must be greater than 0.")
    if w > n:
        raise ValueError("Window length exceeds the input vector length.")
    if mode not in _MODES:
        raise ValueError(f"Invalid mode. Available modes: {', '.join(_MODES)}")
    y = np.zeros(n)
    if mode == "mean":
        # Centered window of wlen samples (one more sample before i for even wlen), shrinking at the
        # borders
        for i in range(n):
            if i < w // 2:
                n1, n2 = 0, (i + (w + 1) // 2 if i < n - w // 2 else n)
            elif i < n - w // 2:
                n1, n2 = i - w // 2, i + (w + 1) // 2
            else:
                n1, n2 = i - w // 2, n
            y[i] = _seqsum(v[n1:n2]) / (n2 - n1)
        return y.reshape(shape)
    # Order-statistics modes: the window ending h samples ahead (centered for odd wlen) on the
    # stream padded with wlen copies of the first sample and h copies of the last one
    h = (w - 1) // 2
    stream = np.concatenate([np.full(w, v[0]), v, np.full(h, v[-1])])
    if mode in ("trmean", "wmedian"):
        # alpha is a count: validated before the integer conversion
        al = np.asarray(alpha, dtype=float).ravel()
        if al.size != 1 or not np.isfinite(al[0]) or al[0] < 0 or al[0] != np.floor(al[0]):
            raise ValueError("alpha must be a non-negative integer (a count of samples).")
        a = int(al[0])
        if 2 * a >= w:
            raise ValueError("alpha must be smaller than half the window length.")
    else:
        a = 0  # unused by the other modes
    wt = np.zeros(0) if weights is None else np.asarray(weights, dtype=float).ravel()
    if mode == "wmedian" and len(wt) < w - a:
        raise ValueError("The wmedian mode needs the weights of the sorted window samples (wlen values).")
    for i in range(n):
        s = np.sort(stream[i + h + 1:i + h + 1 + w])  # order statistics of the window
        if mode == "median":
            y[i] = (s[w // 2] + s[w // 2 - 1]) / 2 if w % 2 == 0 else s[w // 2]
        elif mode == "trmean":
            y[i] = _seqsum(s[a:w - a]) / (w - 2 * a)
        elif mode == "wmedian":
            y[i] = _seqsum(wt[a:w - a] * s[a:w - a])
        elif mode == "max":
            y[i] = s[-1]
        else:
            y[i] = s[0]
    return y.reshape(shape)
