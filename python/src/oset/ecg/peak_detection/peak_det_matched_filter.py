"""
peak_det_matched_filter - R-peak detection by template matched filtering and
local-maximum search.

Revision History:
    2008: First release
    2023: Renamed from deprecated version PeakDetection3()
    2026: The stored beat segments have the template length (they had L+1 samples for odd L,
          and mn failed); mn averages the detected beats only (the zero rows of the
          above-threshold samples that are not peaks biased the mean and made the weights about
          1/(beat power)); edge-cut beats left out when a complete beat exists; guards for zero,
          one and identical beats
    2026: Even template length: the beat segments of mn started one sample after the template
          alignment (mn was one sample late); now aligned.
    2026: Python version rewritten from the MATLAB code (0-based indexes).

Authors:
    Reza Sameni, 2008-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np
from scipy.signal import lfilter

from oset._compat import mround, var


def peak_det_matched_filter(x, fs, h, th, fmax):
    """R-peak detection by template matched filtering and local-maximum search.

    The signal is filtered by the time-reversed template ``h``, i.e.
    correlated with ``h``, which is the matched filter of ``h`` in white noise:
    its output ``r`` peaks where a segment of ``x`` resembles the template,
    with the largest signal-to-noise ratio for a known waveform in white
    noise. The output is advanced by ``w - 1`` samples, ``w = round(L/2)``
    with ``L = len(h)``, so that ``r[n]`` matches the template placed with its
    middle sample at ``n`` (sample ``w`` of ``h``, 1-based, for odd L; sample
    ``w + 1`` for even L). Values of ``r`` below ``th`` times its maximum are
    set to zero, and every remaining sample that is the maximum of ``r``
    within +/- ``round(fs/fmax)`` samples is marked as an R-peak. The detected
    beats are also averaged into a template-length average beat ``mn`` (see
    Returns), which can serve as a refined template for a second pass.

    Parameters
    ----------
    x : array_like
        ECG signal, 1-D of length N, baseline wander removed (any amplitude unit: the threshold is
        relative).
    fs : float
        Sampling frequency in Hz.
    h : array_like
        Template waveform of L samples (e.g. a typical QRS complex or average
        beat, with its R-peak near the middle; any unit, usually that of x).
    th : float
        Detection threshold, a fraction of the maximum of the matched filter
        output (e.g. 0.3).
    fmax : float
        Maximum expected heart rate in Hz; two peaks are at least about
        ``fs/fmax`` samples apart.

    Returns
    -------
    peaks : ndarray
        Binary impulse train of the detected R-peaks, length N.
    mn : ndarray
        Average beat (length L = len(h); units of h): the inverse-residual-variance
        weighted average of the segments of the detected beats (the L samples
        starting L - w samples before each detected peak, i.e. aligned with
        the template as in r), scaled to the energy of the template h. Each
        beat's weight is 1/var(beat - plain mean of the beats), normalized to
        sum to 1, so noisy beats count less. Beats whose segment is cut by
        the record edges are left out when at least one complete beat exists;
        otherwise they are used, padded with zeros where they were cut. One
        beat: that beat. Beats with a zero residual variance (e.g. identical
        beats): their plain mean. No beat detected: NaN, with a UserWarning ("No beat detected:
        mn is NaN.", MATLAB id peak_det_matched_filter:noBeats).
    r : ndarray
        Matched filter output after thresholding, length N (zero below
        ``th * max(r)``; units of x times units of h).

    Notes
    -----
    The threshold is relative to the largest matched filter output over the
    whole record, so a single large artefact can mask smaller beats. A flat
    top of ``r`` (equal neighbouring values) gives several adjacent peaks.
    Unlike MATLAB, which computes ``mn`` only when it is requested, ``mn`` is
    always computed (and the no-beat warning always issued).

    References
    ----------
    Turin, G. L. (1960). An introduction to matched filters. IRE Transactions
    on Information Theory, 6(3), 311-329, doi:10.1109/TIT.1960.1057571.

    Examples
    --------
    R-peaks of an ECG sampled at 500 Hz with a QRS template, heart rate below
    3 Hz (180 bpm); ``mn`` is the refined average beat:

    >>> peaks, mn, _ = peak_det_matched_filter(ecg, 500, qrs_template, 0.3, 3)  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float).ravel()
    h = np.asarray(h, dtype=float).ravel()
    N = x.size
    L = h.size

    h = h[::-1]  # reverse the template waveform

    w = mround(L / 2)

    # Matched filtering: correlation with the template, advanced by w - 1 samples (zeros
    # appended so that the end of x is filtered too)
    r = lfilter(h, 1, np.concatenate([x, np.zeros(w - 1)]))
    r = r[w - 1:N + w - 1]
    r[r < th * np.max(r)] = 0  # thresholding: values below th*max(r) set to 0

    peaks = np.zeros(N)

    # R-peaks: above-threshold samples that are the maximum of r within +/- round(fs/fmax)
    # samples
    wlen2 = mround(fs / fmax)
    I = np.flatnonzero(r > 0)
    for i in I:
        ind = slice(max(0, i - wlen2), min(N - 1, i + wlen2) + 1)
        if np.max(r[ind]) == r[i]:
            peaks[i] = 1

    # Segments of the detected beats only: L samples starting L - w samples before each peak
    # (the template alignment of r, for odd and even L)
    J = np.flatnonzero(peaks)
    if J.size == 0:
        warnings.warn("No beat detected: mn is NaN.", UserWarning, stacklevel=2)
        mn = np.full(L, np.nan)
        return peaks, mn, r
    first = J + w - L  # first sample of each segment (0-based)
    complete = (first >= 0) & (first + L - 1 <= N - 1)
    if np.any(complete):  # leave out the beats cut by the record edges
        first = first[complete]
    seg = np.zeros((first.size, L))
    for i in range(first.size):
        k = np.arange(first[i], first[i] + L)
        inside = (k >= 0) & (k <= N - 1)  # zeros where an edge beat is cut (aligned)
        seg[i, inside] = x[k[inside]]

    if seg.shape[0] == 1:
        mn = seg[0]
    else:
        # Robust weighted averaging: weights are inverse residual variances
        mn0 = np.mean(seg, axis=0)
        noise = seg - mn0
        vr = var(noise, axis=1)
        if np.any(vr == 0):  # beats equal to the mean: their plain mean
            mn = np.mean(seg[vr == 0, :], axis=0)
        else:
            sm = np.sum(1 / vr)
            weight = 1 / (vr * sm)
            mn = weight @ seg

    mn = np.sqrt(np.sum(h**2)) * mn / np.sqrt(np.sum(mn**2))
    return peaks, mn, r
