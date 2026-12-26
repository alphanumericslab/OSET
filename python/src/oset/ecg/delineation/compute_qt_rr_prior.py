"""
compute_qt_rr_prior - Per-cluster QT and RR prior from clean, slow, high-quality beats.

Used by ecg_delineate_lsim_long as a prior for the QT-RR curve of the T-wave offset search
in noisy or exercise periods.

Revision History:
    2024: First release (MATLAB)
    2026: Python port (0-based indexes); method documented
    2026 (v5.1.0): fewer than 3 beats and a cluster without beats give the empty prior (they raised), and an empty
        num_cls gives an empty list (it raised), as documented and as in MATLAB

Authors:
    Sajjad Karimi, 2024
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import (
    colon,
    fillmissing,
    gausswin,
    islocalmax_prom,
    islocalmin_prom,
    linspace,
    movmean,
    movstd,
    mround,
    prctile,
    std,
)
from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase


def _empty(cid):
    """Default prior (NaN medians, no beats) of a cluster with too few valid beats."""
    return {"QT": np.zeros(0), "RR": np.zeros(0), "median_QT": np.nan, "median_RR": np.nan,
            "qt_template": np.nan, "num_beats": 0, "cluster_id": cid, "clean_beat_idx": np.zeros(0)}


def _detect_toff(sig, t_peak, s10, s70, win_T):
    """T-wave offset of one beat (or template) segment.

    ``sig`` starts at the QRS offset and ``t_peak`` is the T peak (1-based sample of ``sig``).
    The search starts ``win_T`` samples after the T peak. The feature is the mean of the
    absolute lag-``win_T`` difference and the +/-``win_T`` moving standard deviation (the
    features of ecg_delineate_lsim_long), both weighted by a decaying half Gaussian that
    suppresses late activity (the next P wave). The offset is the first sample, after 20 ms,
    where the feature falls below 20% of its peak over the first 50 ms; otherwise the feature
    minimum. Returns the offset as a 1-based sample of ``sig`` (at most its length); a segment
    too short to search returns its length, and a flat feature returns one third of the
    search range.
    """
    L = len(sig)
    after_start = min(t_peak + win_T, L)
    # Too little signal after the T peak to search
    if after_start >= L - 2 * s10:
        return L
    after = sig[after_start - 1:]
    n = len(after)
    if n < 3 * s10:
        return L
    # Decaying half Gaussian: the right half of a Gaussian window of length 4 max(n, 70 ms) + 1
    # (padded with its last value if needed)
    gw_full = gausswin(4 * max(s70, n) + 1)
    mid = int(np.ceil(len(gw_full) / 2))
    gw = gw_full[mid - 1:min(len(gw_full), mid + n - 1)]
    if len(gw) < n:
        gw = np.concatenate([gw, gw[-1] * np.ones(n - len(gw))])
    # Slope feature: absolute difference over win_T samples; activity feature: moving
    # standard deviation over +/-win_T samples
    nd = np.zeros(n)
    if win_T + 1 <= n:
        nd[win_T:] = np.abs(after[win_T:] - after[:n - win_T])
    ls = movstd(after, [win_T, win_T])
    feat = (nd * gw + ls * gw) / 2
    # Offset: first drop below 20% of the early feature peak, searched after 20 ms so that the
    # T-wave descent itself is not taken
    search_from = min(n, 2 * s10 + 1)
    peak_f = np.max(feat[:min(n, 5 * s10)])
    if peak_f < 1e-10:  # flat segment: no T-wave activity to track
        return min(after_start + int(mround(n / 3)), L)
    below = np.flatnonzero(feat[search_from - 1:] < 0.20 * peak_f)
    idx = below[0] + 1 if below.size else int(np.argmin(feat[search_from - 1:])) + 1
    idx = idx + search_from - 1
    return min(after_start + idx - 1, L)


def compute_qt_rr_prior(data_bias, ecg_rpeaks_index, ecg_qrson_index, ecg_qrsoff_index,
                        beat_quality_twave, avg_intervals_ecg, rr_intervals_ecg, index_clustering,
                        num_cls, fs, win_sample_T, quality_thr=None, rr_percentile=None):
    """Per-cluster QT and RR prior from clean, slow, high-quality beats.

    Estimates, for each beat-morphology cluster, the QT and RR intervals of a clean subset of
    beats. The result is used by ecg_delineate_lsim_long as a prior that adjusts the QT-RR
    curve, so that the T-wave offset search stays robust in noisy or exercise segments, where
    the T wave is small and may merge with the next P wave.

    Parameters
    ----------
    data_bias : array_like
        Bias-corrected single-channel ECG (vector, any orientation).
    ecg_rpeaks_index, ecg_qrson_index, ecg_qrsoff_index : array_like of int
        0-based R-peak, QRS onset and QRS offset samples (N beats).
    beat_quality_twave : array_like
        Beat quality score per beat (N), higher is better.
    avg_intervals_ecg, rr_intervals_ecg : array_like
        Smoothed and raw RR intervals (samples), per beat (N).
    index_clustering : array_like
        M x 2 array [inner_beat_index, cluster_id]; the 0-based inner index i refers to
        beat i + 1 (inner beats exclude the first and last beats).
    num_cls : array_like
        Unique cluster identifiers.
    fs : float
        Sampling frequency (Hz).
    win_sample_T : int
        Window of the T-wave offset features (samples).
    quality_thr : float, optional
        Minimum quality of the clean subset. Default 0.75.
    rr_percentile : float, optional
        Percentile of the smoothed RR above which beats are selected (higher = prefer lower
        heart rate). Default 50.

    Returns
    -------
    qt_rr_prior : list of dict
        One dict per cluster (order of ``num_cls``), intervals in ms: 'QT' and 'RR' of the
        clean beats, 'median_QT', 'median_RR', 'qt_template' (QT of the average T-wave
        template), 'num_beats' (clean beats used), 'cluster_id' and 'clean_beat_idx'
        (0-based beat indices). Clusters with fewer than 2 clean beats (or a NaN median QT)
        inherit the values of the cluster with the most clean beats (cluster_id kept), so
        every cluster has a usable prior. If no cluster has 2 clean beats, the empty defaults
        (NaN medians, num_beats = 0) are returned.

    Notes
    -----
    1. T-wave signal: each QRS complex (onset to offset) is replaced by a straight line, the
       result is low-pass filtered at 10 Hz (zero phase) and shifted by the median QRS-offset
       level, which serves as the isoelectric reference of the ST-T segment.
    2. Clean subset per cluster: beats whose quality is at least max(quality_thr, 90th
       percentile of the cluster). Among these, beats with a smoothed RR at or above the
       ``rr_percentile`` percentile are kept (slower rates separate the T wave from the next
       P wave). If too few beats remain (fewer than max(3, 10% of the cluster)), the criteria
       are relaxed step by step, down to all beats of the cluster.
    3. T-wave segment of each clean beat: from the QRS offset to the earlier of 420 ms (scaled
       by the RR in seconds when RR > 1 s) and 100 ms before the next QRS onset; at most
       700 ms, and a fixed 250 ms when the available segment is shorter than 140 ms.
    4. Template: the NaN-aware mean of the segments, smoothed by a +/-10 ms moving average.
       The T peak is the most prominent local extremum after the first 30 ms (either
       polarity); if none is found, the sample farthest from the end-point baseline.
    5. T offset (``_detect_toff``): after the T peak, a feature combining the absolute lagged
       difference and the moving standard deviation (window ``win_sample_T``) is weighted by
       a decaying half Gaussian, which de-emphasises late activity such as the next P wave.
       The offset is the first sample, 20 ms after the search start, where the feature falls
       below 20% of its maximum over the first 50 ms.
    6. QT = QRS duration + T offset measured from the QRS offset; computed on the template
       ('qt_template') and on every clean beat, whose T peak is refined within +/-30 ms of
       the template peak. Per-beat QT outliers beyond 3 robust standard deviations
       (1.4826 x MAD) are discarded when more than 5 beats are available.

    Same results as the MATLAB compute_qt_rr_prior, with 0-based sample and beat indices.
    """
    quality_thr = 0.75 if quality_thr is None else quality_thr
    rr_percentile = 50 if rr_percentile is None else rr_percentile
    # Fixed durations in samples (fs need not be an integer)
    s10, s70, s100 = (int(mround(fs * v)) for v in (0.01, 0.07, 0.1))
    s250, s350 = int(mround(fs * 0.25)), int(mround(fs * 0.35))
    win_T = int(win_sample_T)
    # MATLAB 1-based sample numbers internally
    R = np.asarray(ecg_rpeaks_index, dtype=float).ravel() + 1
    on = np.asarray(ecg_qrson_index, dtype=float).ravel() + 1
    off = np.asarray(ecg_qrsoff_index, dtype=float).ravel() + 1
    quality = np.asarray(beat_quality_twave, dtype=float).ravel()
    avg_rr = np.asarray(avg_intervals_ecg, dtype=float).ravel()
    rr_all = np.asarray(rr_intervals_ecg, dtype=float).ravel()
    clus = np.atleast_2d(np.asarray(index_clustering, dtype=float))
    num_cls = np.atleast_1d(np.asarray(num_cls)).ravel()
    N = len(R)
    data = np.asarray(data_bias, dtype=float).ravel()
    n_data = len(data)

    # T-wave signal: bridge each QRS by a straight line so that only the ST-T activity remains,
    # low-pass at 10 Hz and reference it to the median QRS-offset level (same preprocessing as
    # the T-wave search of ecg_delineate_lsim_long)
    tw = data.copy()
    new_baseline = np.full(max(N - 2, 0), np.nan)  # fewer than 3 beats: no inner beat
    for p in range(2, N):
        a, b = on[p - 1], off[p - 1]
        if b < a or a < 1 or b > n_data:
            continue
        idx = np.arange(int(a), int(b) + 1)
        tw[idx - 1] = linspace(tw[idx[0] - 1], tw[idx[-1] - 1], len(idx))
        new_baseline[p - 2] = tw[idx[-1] - 1]
    tw = lp_filter_zero_phase(tw, 10 / fs)
    # no inner QRS bridged (fewer than 3 beats): no reference level, as MATLAB's median of an empty set (NaN)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        tw = tw - (np.nanmedian(new_baseline) if new_baseline.size else np.nan)

    # Pre-allocate so every cluster index is always valid downstream, even when a cluster has
    # too few beats to estimate QT/RR
    prior = [_empty(c) for c in num_cls]
    if not prior:  # no cluster: one element per cluster is an empty list
        return prior
    for c, cid in enumerate(num_cls):
        p_all = (clus[clus[:, 1] == cid, 0] + 1 + 1).astype(int)  # 1-based inner index + 1
        if p_all.size == 0:  # a cluster without beats keeps the empty prior
            continue
        q_c = quality[p_all - 1]
        a_c = avg_rr[p_all - 1]
        # Clean subset, step 1: the best-quality beats of the cluster; step 2: among them,
        # prefer slower beats (longer smoothed RR), whose T wave is well separated from the
        # next P wave
        q_mask = q_c >= max(quality_thr, float(prctile(q_c, 90)))
        if np.sum(q_mask) > 3:
            clean = q_mask & (a_c >= float(prctile(a_c[q_mask], rr_percentile)))
        else:
            clean = q_mask
        # Relax the selection until enough beats remain, so that every cluster gets its own
        # estimate whenever possible
        min_beats = max(3, int(mround(0.1 * len(p_all))))
        if np.sum(clean) < min_beats:
            clean = q_mask
        if np.sum(clean) < min_beats:
            clean = q_c >= max(0.5, quality_thr - 0.25)
        if np.sum(clean) < 3:
            clean = np.ones(len(p_all), dtype=bool)
        clean_p = p_all[clean]
        n_clean = len(clean_p)
        # T-wave segments from the QRS offset (rows NaN-padded to 700 ms)
        beats = np.full((n_clean, 2 * s350), np.nan)
        lens = np.zeros(n_clean, dtype=int)
        qrs_dur = np.zeros(n_clean)
        for k, p in enumerate(clean_p):
            if p + 1 > N:  # the next QRS onset is needed
                continue
            qrs_dur[k] = off[p - 1] - on[p - 1]
            # End: 420 ms (stretched for RR > 1 s) or 100 ms before the next QRS onset,
            # whichever comes first
            t_end = off[p - 1] + min((s350 + s70) * max(1, avg_rr[p - 1] / fs),
                                     on[p] - off[p - 1] - s100)
            seg = colon(off[p - 1] + 1, 1, t_end)
            if seg.size == 0 or seg[-1] > n_data or seg[0] < 1:
                continue
            # Too short (very fast rate or a QRS misdetection): use a fixed 250 ms window; too
            # long: cap at the 700 ms buffer
            if len(seg) < 2 * s70:
                seg = colon(off[p - 1] + 1, 1, min(n_data, off[p - 1] + s250))
            elif len(seg) > 2 * s350:
                seg = seg[:2 * s350]
            if seg[-1] > n_data:
                continue
            v = tw[seg.astype(int) - 1]
            beats[k, :len(v)] = v
            lens[k] = len(v)
        valid = lens > 0
        if np.sum(valid) < 2:  # a template needs at least two segments
            prior[c] = _empty(cid)
            continue
        # Average T-wave template over the mean segment length, lightly smoothed
        avg_len = max(int(mround(np.mean(lens[valid]))), 2 * s70)
        with warnings.catch_warnings():  # all-NaN columns give NaN, as in MATLAB
            warnings.simplefilter("ignore", RuntimeWarning)
            avg_tw = np.nanmean(beats[valid, :avg_len], axis=0)
        avg_tw = fillmissing(movmean(avg_tw, [s10, s10]), "nearest")

        # T peak of the template: the more prominent of the largest local maximum and minimum,
        # skipping the first 30 ms (ST junction); if there is no extremum, the sample farthest
        # from the end-point baseline
        skip = 3 * s10
        tsrch = avg_tw[skip:]
        opts = ("MaxNumExtrema", 2, "MinSeparation", s70, "MinProminence", 0.05 * std(tsrch))
        _, pv_max = islocalmax_prom(tsrch, *opts)
        _, pv_min = islocalmin_prom(tsrch, *opts)
        mx_i, mn_i = int(np.argmax(pv_max)) + 1, int(np.argmax(pv_min)) + 1
        mx_v, mn_v = pv_max[mx_i - 1], pv_min[mn_i - 1]
        if mx_v > 0 and mn_v > 0:
            t_peak = (mx_i if mx_v >= mn_v else mn_i) + skip
        elif mx_v > 0:
            t_peak = mx_i + skip
        elif mn_v > 0:
            t_peak = mn_i + skip
        else:
            bl = np.mean(np.concatenate([avg_tw[:s10], avg_tw[max(1, len(avg_tw) - s10 + 1) - 1:]]))
            t_peak = int(np.argmax(np.abs(avg_tw - bl))) + 1
        # T offset of the template, relative to the QRS offset; QT is counted from the QRS onset,
        # hence the median QRS duration is added
        toff_tmpl = _detect_toff(avg_tw, t_peak, s10, s70, win_T)
        qt_template = mround(np.nanmedian(qrs_dur[valid])) + toff_tmpl

        # Per-beat QT and RR; the T peak is refined within +/-30 ms of the template peak
        qt_vals = np.full(n_clean, np.nan)
        rr_vals = np.full(n_clean, np.nan)
        for k, p in enumerate(clean_p):
            if not valid[k]:
                continue
            L = lens[k]
            bsig = fillmissing(movmean(beats[k, :L], [s10, s10]), "nearest")
            t_pk = min(t_peak, L - s10)
            rgn = np.arange(max(1, t_pk - 3 * s10), min(L, t_pk + 3 * s10) + 1)
            bl_b = np.mean(np.concatenate([bsig[:min(L, s10)], bsig[max(1, L - s10 + 1) - 1:L]]))
            t_pk = int(rgn[int(np.argmax(np.abs(bsig[rgn - 1] - bl_b)))])
            qt_vals[k] = qrs_dur[k] + _detect_toff(bsig, t_pk, s10, s70, win_T)
            rr_vals[k] = rr_all[min(p, len(rr_all)) - 1]
        # Reject QT outliers beyond 3 robust standard deviations (1.4826 x MAD estimates the
        # standard deviation of Gaussian data)
        ok = ~np.isnan(qt_vals)
        if np.sum(ok) > 5:
            qt_md = np.median(qt_vals[ok])
            qt_mad = 1.4826 * np.median(np.abs(qt_vals[ok] - qt_md))
            with np.errstate(invalid="ignore"):
                qt_vals[np.abs(qt_vals - qt_md) > 3 * qt_mad] = np.nan
        # Keep the beats with both intervals and convert samples to ms
        final = ~np.isnan(qt_vals) & ~np.isnan(rr_vals)
        QT = 1000 * qt_vals[final] / fs
        RR = 1000 * rr_vals[final] / fs
        prior[c] = {"QT": QT, "RR": RR,
                    "median_QT": np.nanmedian(QT) if QT.size else np.nan,
                    "median_RR": np.nanmedian(RR) if RR.size else np.nan,
                    "qt_template": 1000 * qt_template / fs, "num_beats": int(np.sum(final)),
                    "cluster_id": cid, "clean_beat_idx": clean_p[final] - 1}

    # Clusters with too few beats inherit the prior of the best cluster, so downstream code can
    # index the prior of every cluster
    counts = [d["num_beats"] for d in prior]
    best = int(np.argmax(counts))
    if counts[best] >= 2:
        for c in range(len(prior)):
            if prior[c]["num_beats"] < 2 or np.isnan(prior[c]["median_QT"]):
                prior[c] = dict(prior[best], cluster_id=prior[c]["cluster_id"])
    return prior
