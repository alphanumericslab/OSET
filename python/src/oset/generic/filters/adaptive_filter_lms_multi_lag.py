"""
adaptive_filter_lms_multi_lag - Adaptive noise canceller / line enhancer with
multiple reference delays (LMS); at each sample the delay with the smallest
residual updates all filters.

Revision History:
    2007: First release
    2018: Updated
    2023: Renamed from deprecated version AdaptiveFilterMultipleDelay()
    2026: Python implementation
    2026: Renamed from adaptive_filter_multi_lag (purpose-based names; the MATLAB name
        adaptive_filter_multi_lag remains as a deprecated wrapper)
    2026: Fixed the reference indexing: tap k of delay d now sees x[i - d - k]; it saw
        x[i - d - taps + 1 - k], an effective delay of d + taps - 1

Authors:
    Reza Sameni, 2020-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def adaptive_filter_lms_multi_lag(x, mindelay, maxdelay, taps, mu):
    """Multi-lag LMS adaptive noise canceller / line enhancer.

    Runs a bank of LMS adaptive filters on the same signal, one per reference delay
    d = mindelay, ..., maxdelay. Each filter predicts x[i] from a delayed copy of the signal
    itself (the reference), n_d[i] = sum_k w_d[k] x[i - d - k], and outputs the prediction error
    e_d[i] = x[i] - n_d[i]. Components that stay correlated over the delay (periodic interference
    such as powerline noise, or a periodic signal) are predictable and appear in n; broadband
    components decorrelate over the delay and remain in e. At each sample, the delay whose
    residual |e_d[i]| is smallest is selected, and its residual drives the LMS update of all the
    filters::

        w_d <- w_d + 2*mu*e_best[i]*[x[i - d], x[i - d - 1], ..., x[i - d - taps + 1]]

    Modes of operation:

    - Noise canceller (signal in periodic noise): e = output, n = noise.
    - Adaptive line enhancer (periodic signal in noise): e = noise, n = output.

    Parameters
    ----------
    x : array_like
        Input signal (vector, any orientation; any amplitude unit).
    mindelay, maxdelay : int
        Range of reference delays in samples (0 <= mindelay <= maxdelay).
    taps : int
        Number of filter taps L.
    mu : float
        Step size or adaptation rate (small positive value, in units of 1/x^2; for this LMS update a
        common stability guideline is mu < 1/(L * mean(x**2))).

    Returns
    -------
    e : ndarray, shape (T, D)
        Residual signals (enhanced or residual signal; units of x); T = len(x), D = maxdelay - mindelay + 1,
        column j is the filter of delay mindelay + j.
    n : ndarray, shape (T, D)
        Filtered reference signals (noise or enhanced signal; units of x).

    Notes
    -----
    Reference samples seen by the taps (0-based sample index i): tap k (k = 0, ..., taps-1) of the
    filter of delay d multiplies x[i - d - k], i.e. the same reference samples as
    adaptive_filter_lms(x, d, taps, mu). Samples before the start of the record (index < 0) are
    zero. All weights start at ones. With mindelay = maxdelay = d the output equals that of
    adaptive_filter_lms(x, d, taps, mu), as a column, to rounding.

    References
    ----------
    Widrow B, Glover JR, McCool JM, Kaunitz J, Williams CS, Hearn RH, Zeidler JR, Dong E,
    Goodlin RC. Adaptive noise cancelling: Principles and applications. Proceedings of the IEEE,
    63(12):1692-1716, 1975, doi:10.1109/PROC.1975.10036.
    """
    x = np.asarray(x, dtype=float).ravel()
    T = len(x)
    delays = np.arange(mindelay, maxdelay + 1)
    D = len(delays)
    # Delayed reference of each delay value, front-padded with taps - 1 extra zeros so that the tap
    # window of the first samples needs no special case: xref[j, m] = x[m - d_j - taps + 1]
    xref = np.zeros((D, T + taps - 1))
    for i, d in enumerate(delays):
        xref[i] = np.concatenate([np.zeros(d + taps - 1), x[:max(T - d, 0)]])
    w = np.ones((D, taps))
    n = np.zeros((D, T))
    e = np.zeros((D, T))
    # Sample-by-sample LMS: predict every delay, select the best one, update all the filters
    for i in range(T):
        xr = xref[:, i:i + taps][:, ::-1]  # row j: [x[i-d_j], x[i-d_j-1], ..., x[i-d_j-taps+1]]
        n[:, i] = np.sum(w * xr, axis=1)
        e[:, i] = x[i] - n[:, i]
        # The delay with the smallest residual magnitude drives the common LMS update
        best = int(np.argmin(np.abs(e[:, i])))
        w = w + 2 * mu * e[best, i] * xr
    return e.T, n.T
