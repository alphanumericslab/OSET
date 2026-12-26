"""
avg_beat_trimmed_multilead - Trimmed-mean beat of every lead on one common time axis,
aligned on the R-peaks.

Revision History:
    2026: First release (ecg-diagnosis project, R90), derived from avg_beat_calculator via
        avg_beat_multilead
    2026: NaN-aware per lead and per sample (the count of lead 0 was used for every lead); n_beats is
        the minimum over the leads of the finite-beat count of each sample (was lead 0's count)
    2026 (v5.1.0): Infinite samples are left out like NaN samples (the count left them out but a
        -Inf sorted first and entered the average).
    2026 (v5.1.0): Help and comments only (code unchanged): references to internal review records
        removed; the text states each change.

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def avg_beat_trimmed_multilead(x, peaks, pre, post, trim=0.25, min_beats=1):
    """Trimmed-mean beat of every lead on one common time axis, aligned on the R-peaks.

    At each sample of the beat window, the values of the beats are sorted, a
    fraction ``trim`` of them is cut from each end and the rest is averaged. The
    trimmed mean lies between the mean (trim 0) and the median (trim -> 0.5): it
    averages out the noise like the mean while rejecting the extreme values of a
    few ectopic or noisy beats like the median. This is "a combination of both
    averaging and median techniques", the words with which the Mortara VERITAS
    manual describes its "median" beat ("although the term 'median' is used, the
    median beat is not a statistical median in the formal mathematical sense",
    VERITAS Physician's Guide, pp. 12-13). The manual does not give the
    combination; the default trim 0.25 (the interquartile mean) is not from the
    manual and is a parameter. The window and coverage rules are those of
    :func:`avg_beat_multilead`: all leads are cut at the same samples, and a beat
    whose window leaves the record contributes only its samples inside it. NaN
    or infinite samples are left out lead by lead and sample by sample: the trim is applied
    to the finite values of each lead at each sample.

    Parameters
    ----------
    x : array_like
        ECG, channels x samples (a 1-D vector is one channel), any unit; the
        average has the same unit.
    peaks : array_like of int
        0-based alignment samples (R-peaks) of the beats to average.
    pre, post : int
        Samples before and after the alignment sample; the beat has
        ``pre + post + 1`` samples and its alignment sample is index ``pre``.
    trim : float, optional
        Fraction of the beats cut from each end of the sorted values at every
        sample, 0 <= trim < 0.5 (0: the mean); ``floor(trim*k)`` values are cut
        from each end of k finite values, and at least one value is always kept.
        Default 0.25.
    min_beats : int, optional
        A sample of a lead covered by fewer finite beat values is NaN in that
        lead. Default 1.

    Returns
    -------
    avg : ndarray
        Channels x (pre + post + 1) average beats; NaN where a lead has fewer
        than ``min_beats`` finite values.
    n_beats : ndarray of int
        Shape ``(pre + post + 1,)``: per sample, the minimum over the leads of the
        number of beats with a finite value there (all zeros when ``x`` has no
        lead).

    References
    ----------
    Welch Allyn / Baxter. Physician's Guide: VERITAS with Adult and Pediatric
    Resting ECG Interpretation, Software V7.3.0, 7.3.1, 7.4.0, 9515-001-53-ENG
    Rev E (2025), Median Beat Formation, pp. 12-13.

    Kligfield, P., et al. (2007). Recommendations for the standardization and
    interpretation of the electrocardiogram, Part I. Circulation, 115(10),
    1306-1324. doi:10.1161/CIRCULATIONAHA.106.180200 (the representative
    complex, pp. 4-5).

    Page numbers are PDF page indices.

    Examples
    --------
    Interquartile-mean beat of a 12-lead ECG (12 x N, sampled at ``fs``), 300 ms
    before and 500 ms after the R-peaks:

    >>> _, r = peak_det_local_search(ecg[1], 1.2 / fs)  # doctest: +SKIP
    >>> beat, n = avg_beat_trimmed_multilead(ecg, r, round(0.3 * fs), round(0.5 * fs), trim=0.25)  # doctest: +SKIP
    """
    if not 0.0 <= float(trim) < 0.5:
        raise ValueError("trim must lie in [0, 0.5)")
    x = np.atleast_2d(np.asarray(x, dtype=float))
    nch, n = x.shape
    peaks = np.asarray(peaks, dtype=int).ravel()
    w = int(pre) + int(post) + 1
    # Beats x leads x samples; the part of a window outside the record stays NaN
    stack = np.full((peaks.size, nch, w), np.nan)
    for i, p in enumerate(peaks):
        lo, hi = p - int(pre), p + int(post) + 1  # hi exclusive: the window ends at p + post
        a, b = max(0, lo), min(n, hi)
        if b > a:
            stack[i, :, a - lo:b - lo] = x[:, a:b]  # offsets inside the window
    stack[~np.isfinite(stack)] = np.nan             # infinite samples are missing, like NaN
    count = np.sum(np.isfinite(stack), axis=0)      # leads x samples: finite beat values
    srt = np.sort(stack, axis=0)            # NaNs sort to the end
    avg = np.full((nch, w), np.nan)
    # Trimmed mean per lead and per sample. Samples of a lead with the same number k of finite
    # values share one cut: the finite values are the first k of the sorted column.
    for c in range(nch):
        for k in np.unique(count[c]):
            k = int(k)
            if k == 0:
                continue
            cols = count[c] == k
            cut = int(np.floor(trim * k))
            # Guard: at least one value is kept (the middle one or two); trim < 0.5 already ensures it
            if k - 2 * cut < 1:
                cut = (k - 1) // 2
            avg[c, cols] = np.mean(srt[cut:k - cut, c][:, cols], axis=0)
    # Samples covered by too few beats in a lead are NaN in that lead; the coverage of a sample is
    # that of its least covered lead
    avg[count < max(1, int(min_beats))] = np.nan
    cover = count.min(axis=0) if nch else np.zeros(w, dtype=int)  # min over zero leads would raise
    return avg, cover
