"""
baseline_knot_lines - Baseline removal by straight lines between knots (e.g. successive QRS onsets).

Revision History:
    2026: First release (ecg-diagnosis migration); the level window is a parameter, since the
        MEANS manual does not print its length.
    2026: NaN or non-integer knots raise ValueError (they were truncated to int); integral floats
        are accepted. Help and comments completed.

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def baseline_knot_lines(x, knots, window=1):
    """Baseline removal by straight lines between knots (e.g. successive QRS onsets).

    The level of the signal at each knot (for an ECG, the onset of every QRS complex, where the
    signal is near its isoelectric level) is joined to the next by a straight line, and the
    signal is taken with respect to these line segments. This is the baseline correction of the
    MEANS ECG interpretation program: "Baseline shift is corrected by simply connecting the
    onsets of successive QRS complexes by straight lines and determining the signal amplitudes
    with respect to these line segments" (MEANS Physicians' Manual, p. 4; Pediatric MEANS
    Physicians' Manual, p. 6). Piecewise-linear interpolation between beats removes baseline
    wander slower than the heart rate without filtering the waveform itself, so the ST level and
    the low-frequency content of the beats are preserved.

    The level at a knot is the mean of the signal over a short window ending at the knot
    (``window`` samples; MEANS determines its zero level "in an interval preceding the onset of
    the QRS complex", MEANS Physicians' Manual, p. 5, whose length is not printed, so the window
    is a parameter). Before the first knot and after the last one the first and the last segment
    are extended with their own slopes (a constant level when there is a single knot).

    Parameters
    ----------
    x : array_like
        Signal, 1-D (one channel) or 2-D (channels x samples); any amplitude unit.
    knots : array_like of int
        0-based knot samples (e.g. the QRS onsets of successive beats), any order; duplicates
        are merged and knots outside the signal are ignored. Integral floats (e.g. 12.0) are
        accepted; a NaN or a non-integer knot raises ValueError.
    window : int, optional
        Number of samples, ending at the knot (inclusive), whose mean is the level at the knot
        (cut at the start of the signal). Default 1 (the sample at the knot).

    Returns
    -------
    y : ndarray
        Corrected signal ``x - baseline``, same shape and units as ``x``.
    baseline : ndarray
        The baseline that was removed, same shape and units as ``x`` (zero when no knot lies inside the
        signal).

    Notes
    -----
    The extrapolated end segments follow the slope of the first and last beat-to-beat segment,
    so a long stretch before the first or after the last knot can drift away from the true
    baseline; place knots near both ends of the record when possible.

    References
    ----------
    Welch Allyn, MEANS ECG Physicians' Manual for Welch Allyn CP Series Electrocardiographs,
    DIR 80011564 Ver F, 2016, Signal conditioning and Pattern recognition, pp. 4-5.

    Welch Allyn, Pediatric MEANS (PEDMEANS) ECG Physicians' Manual for Welch Allyn CP Series
    Electrocardiographs, DIR 80012278 Ver D, 2016, pp. 6-7.

    Examples
    --------
    Remove the baseline wander of a 12-lead ECG (leads x samples) from its QRS onsets, with the
    level averaged over 20 ms before each onset at the sampling frequency fs:

    >>> y, bl = baseline_knot_lines(ecg, qrs_onsets, window=round(0.02 * fs))  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float)
    vec = x.ndim == 1
    x2 = np.atleast_2d(x)
    n = x2.shape[1]
    # Knots must be whole sample indices (integral floats accepted): a NaN or a fraction raises an error.
    kf = np.asarray(knots, dtype=float).ravel()
    if not np.all(np.isfinite(kf)) or not np.all(kf == np.round(kf)):
        raise ValueError("baseline_knot_lines: knots must be integer sample indexes (no NaN, no fraction)")
    # Sorted, unique knots inside the signal.
    k = np.unique(kf.astype(int))
    k = k[(k >= 0) & (k < n)]
    # No knot inside the signal: nothing is removed (a zero baseline).
    if k.size == 0:
        base = np.zeros_like(x2)
        return (x.copy(), base[0]) if vec else (x2.copy(), base)
    # Level at each knot: the mean of the `window` samples ending at it (cut at the signal's start).
    w = max(1, int(window))
    lev = np.stack([np.mean(x2[:, max(0, q - w + 1):q + 1], axis=1) for q in k], axis=1)   # channels x knots
    t = np.arange(n)
    base = np.empty_like(x2)
    for c in range(x2.shape[0]):
        # A single knot: a constant level.
        if k.size == 1:
            base[c] = lev[c, 0]
            continue
        # Straight lines between successive knots; np.interp would hold the end levels flat, so the first and the
        # last segment are extended with their own slopes instead.
        b = np.interp(t, k, lev[c])
        s0 = (lev[c, 1] - lev[c, 0]) / (k[1] - k[0])
        s1 = (lev[c, -1] - lev[c, -2]) / (k[-1] - k[-2])
        pre, post = t < k[0], t > k[-1]
        b[pre] = lev[c, 0] + s0 * (t[pre] - k[0])
        b[post] = lev[c, -1] + s1 * (t[post] - k[-1])
        base[c] = b
    y = x2 - base
    return (y[0], base[0]) if vec else (y, base)
