"""
avg_beat_multilead - Median (or mean) beat of every lead on one common time axis,
aligned on the R-peaks.

Revision History:
    2026: First release (ecg-diagnosis project), derived from avg_beat_calculator
    2026: Robust weighted averages and the best recorded beat as representative beats (ecg-diagnosis
        project, R98 benchmark of the representative beat)
    2026: n_beats is the minimum over the leads of the finite-beat count of each sample (was lead 0's
        count); min_beats is applied per lead
    2026 (v5.1.0): Infinite samples are left out like NaN samples (the count left them out but the
        mean and median kept them, so the average was Inf). "best_beat": among beats equally close
        to the median beat (always the case with two whole beats) the earliest is returned (the
        choice depended on round-off and differed between MATLAB and Python). Help: the robust and
        best-beat methods use the beats without a missing sample in any lead.
    2026 (v5.1.0): Help and comments only (code unchanged): references to internal review records
        removed; the text states each change.

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

#: relative tolerance within which two beats are equally close to the median beat ("best_beat"); far above the
#: round-off of the sums of squares (about 1e-13 for a few thousand terms), far below any real difference
_TIE_TOL = 1e-9


def avg_beat_multilead(x, peaks, pre, post, method="median", min_beats=1):
    """Median (or mean) beat of every lead on one common time axis, aligned on the R-peaks.

    All leads are cut at the same samples (R-peak minus ``pre`` to R-peak plus
    ``post``), so sample k of the average beat is the same instant in every lead,
    as required for the global (all-lead) wave boundaries of the 12-lead ECG. The
    beats are stacked as beats x leads x samples and averaged over the beats at
    every sample, lead by lead. Beats whose window leaves the record contribute
    only their samples inside it (NaN outside; the median or mean ignores them),
    and NaN or infinite values of the signal are left out per lead and per sample. The
    default is the median beat, the representative complex of the diagnostic
    programs (GE 12SL: "A median is better than an average"), which is
    insensitive to a few ectopic or noisy beats. Each beat keeps its level as
    recorded (no per-beat offset): amplitudes are later measured against the
    reference level (e.g. the PR or QRS-onset level) of the beat itself. Unlike
    :func:`avg_beat_calculator` (single channel, mean of an impulse-train window,
    optional offset), this function is multilead and offers the median, two
    robust weighted averages and the best recorded beat.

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
    method : {"median", "mean", "robust_median", "robust_mean", "best_beat"}, optional
        Default "median".
        "robust_median" / "robust_mean": the robust weighted average of Leski,
        lead by lead (``robust_weighted_average``: each beat weighted by the
        inverse of its residual variance about the median / the mean beat, so
        outlying beats are down-weighted).
        "best_beat": one recorded beat, the beat closest to the median beat
        (least squared deviation summed over all leads, so all leads come from
        the same beat), which carries no averaging artifacts. Among beats
        equally close (within a relative 1e-9; always the case with exactly two
        whole beats, whose median is their mean) the earliest is returned.
        The robust and best-beat methods use only the whole beats: the beats
        whose window lies wholly inside the record and has no NaN or infinite
        sample in any lead (one missing sample in one lead leaves the beat out
        of all leads). With fewer than two whole beats the median of all beats
        is returned. ``n_beats`` is the coverage of all beats, not of the whole
        beats.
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
    Kligfield, P., et al. (2007). Recommendations for the standardization and
    interpretation of the electrocardiogram, Part I. Circulation, 115(10),
    1306-1324. doi:10.1161/CIRCULATIONAHA.106.180200 (the representative
    complex, pp. 4-5).

    GE Healthcare. Marquette 12SL ECG Analysis Program, Physician's Guide,
    2056246-002C (12SL v23, Rev C, 2019), Median Formation, pp. 24-26.

    Leski, J. M. (2002). Robust weighted averaging of biomedical signals. IEEE
    Transactions on Biomedical Engineering, 49(8), 796-804, doi:10.1109/TBME.2002.800757.

    Page numbers are PDF page indices.

    Examples
    --------
    Median beat of a 12-lead ECG (12 x N, sampled at ``fs``), 300 ms before and
    500 ms after the R-peaks, with at least 3 beats per sample:

    >>> _, r = peak_det_local_search(ecg[1], 1.2 / fs)  # doctest: +SKIP
    >>> beat, n = avg_beat_multilead(ecg, r, round(0.3 * fs), round(0.5 * fs), min_beats=3)  # doctest: +SKIP
    """
    if method not in ("median", "mean", "robust_median", "robust_mean", "best_beat"):
        raise ValueError("unknown method " + repr(method))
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
    # The coverage of a sample is that of its least covered lead
    cover = count.min(axis=0) if nch else np.zeros(w, dtype=int)  # min over zero leads would raise
    # Sample-by-sample average over the finite values; a sample with no finite value gives NaN
    # (its warning silenced)
    with np.errstate(all="ignore"):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            avg = np.nanmean(stack, axis=0) if method == "mean" else np.nanmedian(stack, axis=0)
    # The robust and best-beat methods need whole beats: only the beats whose window lies wholly
    # inside the record and has no missing sample in any lead. With fewer than two such beats the
    # median above is kept.
    full = np.all(np.isfinite(stack.reshape(peaks.size, -1)), axis=1) if peaks.size else np.zeros(0, bool)
    if method in ("robust_median", "robust_mean", "best_beat") and full.sum() >= 2:
        from oset.generic.events.robust_weighted_average import robust_weighted_average
        s = stack[full]
        if method == "best_beat":
            # The recorded beat with the least squared deviation from the median beat, summed over
            # leads and samples; among beats equally close (up to round-off: e.g. two whole beats,
            # whose median is their mean) the earliest
            md0 = np.median(s, axis=0)
            dev = np.sum((s - md0) ** 2, axis=(1, 2))
            avg = s[int(np.flatnonzero(dev <= dev.min() * (1.0 + _TIE_TOL))[0])].copy()
        else:
            # Leski's robust weighted average, lead by lead
            for c in range(nch):
                mn, _, md, _, _, _, _ = robust_weighted_average(s[:, c, :])
                avg[c] = md if method == "robust_median" else mn
    # Samples covered by too few beats in a lead are NaN in that lead (at least one beat always required)
    avg[count < max(1, int(min_beats))] = np.nan
    return avg, cover
