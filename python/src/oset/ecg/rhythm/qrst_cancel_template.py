"""
qrst_cancel_template - Cancel the QRS-T complexes of a multilead ECG by subtracting
the average beat of each beat's shape cluster (average beat subtraction), leaving
the atrial activity (P waves, flutter or fibrillatory waves) in the residual.

For every shape cluster the median beat of its members is computed over a window
that starts `guard_ms` before the cluster's median QRS onset (so that the P wave of
a conducted beat is not part of the template) and ends `t_margin_ms` after its
median T offset. The template minus the straight line joining its first and last
samples is scaled per lead by least squares (factor limited to `scale_range`) and
subtracted from every member beat with a raised-cosine taper of `taper_ms` at both
ends (the QRS part at the beat's alignment, the T part, after the QRS offset +
`mask_post_ms`, at the lag of its best multilead correlation within `t_lag_ms`,
since the QT interval follows the RR interval); each beat's window is cut short so
that it never reaches into the next beat's QRS complex or the next beat's P onset,
when one is given. The QRS interval of every beat (QRS onset - `guard_ms` to QRS
offset + `mask_post_ms`, extended over the junction of the two parts), where the
residual is not reliable, is returned as a mask.

Sample indices are 0-based; durations are in ms and are converted to samples at `fs`
(Hz). Missing points are None or NaN. A cluster without a member window inside the
record is left uncanceled, as is a beat whose window is shorter than 4 samples; an
uncanceled beat is masked too (its QRS interval), since its whole QRS-T is still in
the residual.

Revision History:
    2026: First release (ecg-diagnosis project); comments and help text
    2026: A single lead given as an n x 1 column was read as n channels of one sample (nothing
        canceled); it is now one lead, as in MATLAB.
    2026 (v5.1.0): A beat that is not canceled (its cluster has no member window inside the
        record, or its own window is shorter than 4 samples) is masked over its QRS interval
        (it was left out of the mask although its QRS-T is still in the residual)

Authors:
    Reza Sameni, 2026

References:
    Slocum J, Sahakian A, Swiryn S. Diagnosis of atrial fibrillation from surface
    electrocardiograms based on computer-detected atrial activity. J Electrocardiol
    1992;25(1):1-8, doi:10.1016/0022-0736(92)90123-H (average beat subtraction).
    Bollmann A, Husser D, Mainardi L, et al. Analysis of surface electrocardiograms in
    atrial fibrillation: techniques, research, and clinical applications. Europace
    2006;8(11):911-926. doi:10.1093/europace/eul113 (review of QRST cancellation).
    The window margins, the scaling limits, the T lag and the taper are chosen here,
    not taken from a published source (parameters).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

#: count: a window (or a T part) shorter than this many samples is not canceled
MIN_WINDOW_SAMPLES = 4


def _taper(n, m):
    """Window of n samples with raised-cosine ramps of m samples (at most n // 2) at both ends.

    The ramps are sampled at mid-sample points, so no tapered sample is exactly 0 or 1; the taper lets the
    subtracted template fade in and out instead of leaving a step in the residual at the window ends."""
    w = np.ones(n)
    m = int(min(m, n // 2))  # the two tapers do not overlap
    if m > 0:
        r = 0.5 - 0.5 * np.cos(np.pi * (np.arange(m) + 0.5) / m)  # mid-sample points: strictly between 0 and 1
        w[:m] = r
        w[n - m:] = r[::-1]
    return w


def _ncc(a, b):
    """Normalized multilead correlation of two channels x samples segments, each channel's mean removed; -1 when either
    segment is flat."""
    a = a - a.mean(axis=1, keepdims=True)
    b = b - b.mean(axis=1, keepdims=True)
    da, db = np.sqrt(np.sum(a * a)), np.sqrt(np.sum(b * b))
    if da == 0 or db == 0:
        return -1.0  # a flat segment: the lowest correlation
    return float(np.sum(a * b) / (da * db))


def _sub(res, x, tpl, s, lo, hi, scale_range, tw, base=None):
    """res[:, lo:hi] = base - taper * scale * template (minus its chord), the template starting at sample s; the
    scale per lead is the least-squares fit to x (minus its chord) within limits."""
    t = tpl[:, lo - s:hi - s]
    hi = lo + t.shape[1]
    # The template may end before hi; a part shorter than MIN_WINDOW_SAMPLES is left as it is.
    m = hi - lo
    if m < MIN_WINDOW_SAMPLES:
        return
    # Remove from the beat and the template the chord joining their first and last samples, so that the baseline
    # offset and drift of the window enter neither the fit nor the subtraction.
    ramp = np.arange(m)[None, :] / max(m - 1, 1)  # guards m - 1 = 0 if MIN_WINDOW_SAMPLES drops below 2
    seg = x[:, lo:hi]
    segc = seg - (seg[:, :1] + (seg[:, -1:] - seg[:, :1]) * ramp)
    tc = t - (t[:, :1] + (t[:, -1:] - t[:, :1]) * ramp)
    # Least-squares scale per lead (1 for a flat template lead), clipped to scale_range.
    den = np.sum(tc * tc, axis=1)
    sc = np.where(den > 0, np.sum(segc * tc, axis=1) / np.where(den > 0, den, 1.0), 1.0)
    sc = np.clip(sc, scale_range[0], scale_range[1])
    # Subtract from x, or from `base` when a part is subtracted from an already partly canceled residual.
    src = x if base is None else base
    res[:, lo:hi] = src[:, lo:hi] - _taper(m, tw)[None, :] * sc[:, None] * tc


def qrst_cancel_template(x, fs, positions, labels=None, qrs_onsets=None, qrs_offsets=None, t_offsets=None,
                         next_p_onsets=None, guard_ms=10.0, t_margin_ms=20.0, taper_ms=15.0, mask_post_ms=20.0,
                         scale_range=(0.7, 1.3), default_qrs_ms=(50.0, 60.0), default_t_end_ms=400.0,
                         t_lag_ms=40.0):
    """QRS-T cancellation by cluster template subtraction.

    Parameters
    ----------
    x : array_like
        ECG (channels x samples).
    fs : float
        Sampling frequency (Hz).
    positions : array_like of int
        0-based alignment sample (R peak) of every beat, increasing.
    labels : array_like of int, optional
        Shape cluster of every beat (default: one cluster).
    qrs_onsets, qrs_offsets, t_offsets : array_like, optional
        Per beat sample index (or None / NaN when not delineated). The cluster's median
        offsets from the alignment sample define its template window; missing values
        fall back to `default_qrs_ms` (before, after the R peak) and `default_t_end_ms`.
    next_p_onsets : array_like, optional
        Per beat, the P onset of the following beat (or None): the window of the beat
        ends before it.
    guard_ms : float, optional
        Template start before the QRS onset, and mask start (ms). Default 10.
    t_margin_ms : float, optional
        Template end after the T offset (ms). Default 20.
    taper_ms : float, optional
        Raised-cosine taper at both ends of each subtracted part (ms). Default 15.
    mask_post_ms : float, optional
        Mask end after the QRS offset (and junction of the QRS and T parts) (ms). Default 20.
    scale_range : tuple of float, optional
        Limits of the per-lead least-squares scale factor of the template (unitless). Default (0.7, 1.3).
    default_qrs_ms : tuple of float, optional
        QRS onset before / offset after the R peak when not given (ms). Default (50, 60).
    default_t_end_ms : float, optional
        T offset after the R peak when not given (ms). Default 400.
    t_lag_ms : float, optional
        Lag range of the T part (best multilead correlation with the beat) (ms, either
        way). 0: one lag for the whole window. Default 40.

    Returns
    -------
    residual : ndarray
        Channels x samples, the ECG with the QRS-T complexes subtracted.
    mask : ndarray of bool
        Samples where the residual is not reliable (the QRS intervals of all beats,
        canceled or not).
    windows : list of tuple
        Per beat, the (start, end) sample of the subtracted window (end exclusive;
        (p, p), an empty range, for a beat not canceled).
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    # A single lead in either orientation (n x 1 column as well): one row, as MATLAB's isvector.
    if x.shape[1] == 1:
        x = x.T
    _nch, n = x.shape
    pos = np.asarray(positions, dtype=int).ravel()
    nb = pos.size
    res = x.copy()
    mask = np.zeros(n, dtype=bool)
    windows = [(int(p), int(p)) for p in pos]
    # No beats: nothing to cancel.
    if nb == 0:
        return res, mask, windows
    lab = np.zeros(nb, dtype=int) if labels is None else np.asarray(labels, dtype=int).ravel()
    # Durations in ms to samples.
    ms = lambda v: int(np.round(v * fs / 1000.0))

    # Per-beat points as floats, None becoming NaN.
    def _arr(v):
        if v is None:
            return np.full(nb, np.nan)
        return np.array([np.nan if (u is None) else float(u) for u in v], dtype=float)

    on, off, toff, nxp = _arr(qrs_onsets), _arr(qrs_offsets), _arr(t_offsets), _arr(next_p_onsets)
    g = ms(guard_ms)
    Lt = ms(t_lag_ms)
    tw = ms(taper_ms)
    for k in np.unique(lab):
        mem = np.flatnonzero(lab == k)
        # The cluster's median QRS onset, QRS offset and T offset relative to the R peak (samples), else the defaults.
        d_on = np.nanmedian(on[mem] - pos[mem]) if np.any(np.isfinite(on[mem])) else -ms(default_qrs_ms[0])
        d_off = np.nanmedian(off[mem] - pos[mem]) if np.any(np.isfinite(off[mem])) else ms(default_qrs_ms[1])
        d_t = np.nanmedian(toff[mem] - pos[mem]) if np.any(np.isfinite(toff[mem])) else ms(default_t_end_ms)
        # Template window [a, b) from the R peak: guard_ms before the QRS onset to t_margin_ms after the T offset, and
        # at least guard_ms past the QRS offset.
        a = int(np.round(d_on)) - g
        b = max(int(np.round(d_t)) + ms(t_margin_ms), int(np.round(d_off)) + g + 1)  # b exclusive: d_off + g kept
        segs = [x[:, p + a:p + b] for p in pos[mem] if p + a >= 0 and p + b <= n]

        def _qrs_interval(j):
            """[mon, moff) of beat j: its own QRS onset - guard_ms to its QRS offset + mask_post_ms (cluster medians
            when missing)."""
            p = int(pos[j])
            mon = p + (int(np.round(on[j] - p)) if np.isfinite(on[j]) else int(np.round(d_on))) - g
            moff = p + (int(np.round(off[j] - p)) if np.isfinite(off[j]) else int(np.round(d_off))) + ms(mask_post_ms)
            return mon, moff

        if not segs:
            # No template: the cluster is left uncanceled; its beats are masked (the QRS is still in the residual).
            for j in mem:
                mon, moff = _qrs_interval(j)
                mask[max(mon, 0):max(min(moff, n), 0)] = True
            continue
        # The median beat of the members whose window lies within the record.
        tpl = np.median(np.stack(segs), axis=0)
        jj = int(np.round(d_off)) + ms(mask_post_ms)          # junction of the QRS and T parts, from the R peak
        for j in mem:
            p = int(pos[j])
            s = p + a
            e = p + b
            # The window stops at the next beat's template start and before the next beat's P onset.
            if j + 1 < nb:
                e = min(e, int(pos[j + 1]) + a)
                if np.isfinite(nxp[j]):
                    e = min(e, int(nxp[j]) - 1)
            lo, hi = max(s, 0), min(e, n)
            # Mask from the beat's own QRS onset - guard_ms to its QRS offset + mask_post_ms (cluster medians when
            # missing), whether or not the beat is canceled.
            mon, moff = _qrs_interval(j)
            if hi - lo < MIN_WINDOW_SAMPLES:
                mask[max(mon, 0):max(min(moff, n), 0)] = True  # too short a window: not canceled, masked
                continue
            windows[j] = (lo, hi)
            J = p + jj
            # One part when the T lag is off or the junction lies within a taper of the window ends.
            if Lt <= 0 or J + tw >= hi or J - tw <= lo:
                _sub(res, x, tpl, s, lo, hi, scale_range, tw)
            else:
                # QRS part at the beat's alignment, up to the junction plus one taper length.
                _sub(res, x, tpl, s, lo, J + tw, scale_range, tw)
                # T part at the lag of best multilead correlation with the beat within t_lag_ms.
                tT = tpl[:, J - s:]
                best, bl = -np.inf, 0
                for lag in range(-Lt, Lt + 1):
                    t0, t1 = J + lag, min(J + lag + tT.shape[1], hi)
                    if t0 < max(lo, 0) or t1 - t0 < MIN_WINDOW_SAMPLES:
                        continue
                    v = _ncc(tT[:, :t1 - t0], x[:, t0:t1])
                    if v > best:
                        best, bl = v, lag
                # Subtracted from the residual left by the QRS part.
                t0 = J + bl
                t1 = min(t0 + tT.shape[1], hi)
                if t1 - t0 >= MIN_WINDOW_SAMPLES and t0 >= 0:  # a negative start would wrap the slice
                    _sub(res, x, tT, t0, t0, t1, scale_range, tw, base=res)
                # The mask covers the junction of the two parts.
                moff = max(moff, J + abs(bl) + tw)
            mask[max(mon, 0):max(min(moff, n), 0)] = True
    return res, mask, windows
