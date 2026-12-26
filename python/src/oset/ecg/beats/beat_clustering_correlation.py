"""
beat_clustering_correlation - Groups the beats of a multilead ECG by the shape of
their QRS complex (template matching by correlation) and names the dominant group.

Revision History:
    2026: First release (ecg-diagnosis project, R90)
    2026: A window that lies wholly outside the record is NaN (was a shape error); peaks that are not
        increasing raise ValueError; `amp_ratio` described as the norm (amplitude) ratio it is, not an energy
        ratio
    2026: The premature RR ratio 0.9 is empirical; the vendor citation is removed
    2026 (v5.1.0): A beat the record does not wholly contain is incomplete: its window with the lag search leaves
        the record, or enters a run at the record's edge in which every lead is constant (a flat tail or head).
        It gets no cluster (label -1, lag 0, correlation NaN), does not enter the typicality or a template, and
        is reported in the new output `incomplete` (the fourth, returned with return_incomplete=True; the
        default return stays the three arrays). Before, its window was zero-padded, and a QRS cut by the
        record's end started a cluster of its own. exclude_incomplete=False clusters every beat, as before;
        edge_signal gives the record on which the flat runs are looked for (default x)
    2026 (v5.1.0): Help and comments only (code unchanged): references to internal review records
        removed; the text states each change.

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def _segments(x, peaks, a, b):
    """Windows [p - a, p + b] of every peak p (beats x leads x samples), NaN outside the record, and a flag per
    beat: wholly inside. A window wholly outside the record stays all NaN."""
    n = x.shape[1]
    segs, ok = [], []
    for p in peaks:
        if p - a < 0 or p + b + 1 > n:
            seg = np.full((x.shape[0], a + b + 1), np.nan)
            lo, hi = max(0, p - a), min(n, p + b + 1)
            if hi > lo:         # else the whole window lies outside the record: all NaN
                seg[:, lo - (p - a):hi - (p - a)] = x[:, lo:hi]
            ok.append(False)
        else:
            seg = x[:, p - a:p + b + 1].copy()
            ok.append(True)
        segs.append(seg)
    return np.asarray(segs), np.asarray(ok)


def _valid_span(x):
    """(first, last) sample (0-based) of the record without the runs at its two edges in which every lead is
    constant: `first` is the last sample of the leading run and `last` the first sample of the trailing run, so a
    record without flat edges gives (0, n - 1). NaN counts as a value (a run of NaN in a lead is constant). A record
    that is constant throughout gives (n - 1, 0), which holds no window."""
    n = x.shape[1]
    if n < 2:
        return 0, n - 1
    with np.errstate(invalid="ignore"):
        d = np.diff(x, axis=1)
    same = np.all((d == 0) | (np.isnan(x[:, 1:]) & np.isnan(x[:, :-1])), axis=0)    # sample k + 1 repeats sample k
    change = np.flatnonzero(~same)
    if change.size == 0:
        return n - 1, 0
    return int(change[0]), int(change[-1] + 1)


def _vec(seg):
    """A window as one vector: each lead minus its mean, leads concatenated, NaN set to 0 (a lead row wholly NaN,
    or a window wholly outside the record, gives zeros)."""
    if not np.isfinite(seg).any():
        return np.zeros(seg.size)       # a window wholly outside the record (all NaN)
    with np.errstate(invalid="ignore"):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)   # a lead row wholly NaN: its mean is NaN, then 0
            s = seg - np.nanmean(seg, axis=1, keepdims=True)
    return np.nan_to_num(s).ravel()


def _corr(u, v):
    """Correlation coefficient of two zero-mean vectors and the ratio of their norms (0 and inf for a zero vector)."""
    du, dv = np.linalg.norm(u), np.linalg.norm(v)
    if du == 0 or dv == 0:
        return 0.0, np.inf  # a flat segment: no match (ratio outside any amp_ratio)
    return float(u @ v / (du * dv)), du / dv


def _width(seg, fs, frac):
    """Span (ms) of the samples where the spatial velocity of a segment reaches `frac` of its maximum.

    The spatial velocity (norm over the leads of the first difference) is large on the QRS and small on the flat
    segments around it, so the span above a fraction of its peak approximates the QRS width."""
    v = np.sqrt(np.sum(np.diff(np.nan_to_num(seg), axis=1) ** 2, axis=0))
    if v.size == 0 or np.max(v) <= 0:
        return 0.0
    k = np.flatnonzero(v >= frac * np.max(v))
    return float((k[-1] - k[0]) * 1000.0 / fs)


def beat_clustering_correlation(x, fs, peaks, pre_ms=60.0, post_ms=80.0, corr_threshold=0.9, amp_ratio=2.0,
                                max_lag_ms=10.0, width_tol_ms=None, width_frac=0.2, tie_beats=1,
                                premature_ratio=0.9, tie_min_beats=3, exclude_incomplete=True, edge_signal=None,
                                return_incomplete=False):
    """Groups the beats of a multilead ECG by the shape of their QRS complex and names the dominant group.

    Greedy template matching by correlation. Each beat is represented by the concatenation over leads of a window
    around its R-peak (each lead's window minus its mean, so that the baseline level does not enter the
    correlation). The beats are visited from the most typical one (largest median correlation with all others) to
    the least, so that the first templates are typical beats rather than ectopic or noisy ones. A beat joins the
    cluster whose running median template it matches best: the largest correlation coefficient over the clusters
    and over the lags of a search of +/- ``max_lag_ms`` around the R-peak (which absorbs R-peak jitter), among the
    matches whose amplitude ratio (the ratio of the Euclidean norms of the beat's window and of the template) lies
    within [1/``amp_ratio``, ``amp_ratio``]. It joins when that correlation is at least ``corr_threshold``, else it
    starts a new cluster; optionally a beat also needs a QRS width close to the cluster's (``width_tol_ms``). The
    template of a cluster is the sample-by-sample median of its members, each at its own lag, which keeps it robust
    to a misassigned member.

    Clusters are numbered by size (0 = the dominant shape, the most frequent one). Near ties (sizes within
    ``tie_beats``, e.g. a bigeminy of 6 + 5 or 5 + 5 beats) go to the cluster of the highest origin as the RR
    intervals and the width show it: the one whose beats are not premature, then the narrower one. GE chooses its
    primary beat type by "the RR intervals and the location of any pacer spikes ... which beat type has the highest
    level of origin", not by the number of beats (GE 12SL Physician's Guide, p. 25). Remaining ties go to the
    larger cluster, then to the cluster of the more typical beat. Cluster 0 is the "same QRS shape as the dominant
    beat" reading of a normal beat.

    Incomplete beats. A QRS that the record does not wholly contain cannot be compared with a template. A beat is
    incomplete when its window with the lag search, R - ``pre_ms`` - ``max_lag_ms`` to R + ``post_ms`` +
    ``max_lag_ms``, leaves the record, or enters a run at the start or the end of the record in which every lead
    is constant (a record padded with a flat tail, whose last QRS is cut). No threshold is involved: the run is of
    exactly equal samples in all leads, up to the record's edge, and its first sample (last, at the start) still
    counts as recorded. With ``exclude_incomplete`` (default) such a beat gets no cluster (label -1), is left out
    of the typicality, the templates, the cluster sizes and the near-tie rule, and is flagged in ``incomplete``;
    its R peak stays in ``peaks``, so the RR intervals of the near-tie rule (and of the caller) are unchanged.

    Parameters
    ----------
    x : array_like
        Baseline-free ECG (channels x samples, or a vector), any unit.
    fs : float
        Sampling frequency (Hz).
    peaks : array_like of int
        0-based R-peak indexes, increasing (ValueError otherwise). A beat whose window leaves the record is
        incomplete (see above). With ``exclude_incomplete=False`` its window is NaN outside the record, and its
        NaN samples count as zeros in the correlations (a window wholly outside the record is a zero vector).
    pre_ms, post_ms : float, optional
        Window before and after the R peak that represents the QRS (ms). Defaults 60, 80.
    corr_threshold : float, optional
        Minimum correlation coefficient (unitless) with a cluster template. Default 0.9.
    amp_ratio : float, optional
        Maximum ratio of the Euclidean norm (amplitude) of the beat's window to that of the template (either
        way; a norm ratio, not an energy ratio). Default 2.
    max_lag_ms : float, optional
        Lag search for the best match (ms). Default 10.
    width_tol_ms : float or None, optional
        A beat joins a cluster only when its QRS width (the span where the spatial velocity
        of its window reaches `width_frac` of its maximum) differs from the median width of
        the cluster's beats by at most this (ms). None (default): no width condition.
    width_frac : float, optional
        Fraction of the spatial-velocity maximum that delimits the width. Default 0.2.
    tie_beats : int, optional
        Clusters whose size is within this many beats of the largest one (and of at least
        `tie_min_beats` beats) compete for cluster 0: the first not premature (median ratio of the
        preceding RR interval to the record's median RR >= `premature_ratio`), then the
        narrowest, then the largest. 0: by size only. Default 1.
    premature_ratio : float, optional
        RR ratio below which a beat is premature (unitless). Default 0.9, empirical (no published source).
    tie_min_beats : int, optional
        Fewest beats (count) of a cluster that competes in a near tie (`tie_beats`). Default 3.
    exclude_incomplete : bool, optional
        True (default): an incomplete beat gets no cluster and no template contribution. False: every beat is
        clustered, a window that leaves the record being zero-padded (the behavior of OSET 5.0.0); ``incomplete``
        is still returned.
    edge_signal : array_like, optional
        The record on which the constant runs at the edges are looked for (channels x samples, or a vector, of
        the length of ``x``; any unit). Default None: ``x``. Give the recorded ECG when ``x`` was filtered: a
        filter turns a flat tail into a transient that is no longer constant.
    return_incomplete : bool, optional
        True: also return ``incomplete``, as the fourth output (the fourth output of the MATLAB version). Default
        False: the three outputs of OSET 5.0.0, so that ``labels, lags, corr = ...`` keeps working; an incomplete
        beat is then seen by its label -1.

    Returns
    -------
    labels : ndarray of int
        Cluster of every beat; 0 is the dominant cluster, -1 an incomplete beat (no cluster).
    lags : ndarray of int
        Lag (samples) of the best match of every beat with its cluster template: the beat's
        samples from R-peak + lag - pre to R-peak + lag + post match the template, i.e. sample
        R-peak + lag of the beat sits at the template's R-peak position. 0 for an incomplete beat.
    corr : ndarray
        Correlation (unitless) of every beat with its cluster template (1 for the beat that started a cluster,
        NaN for an incomplete beat).
    incomplete : ndarray of bool
        Only with ``return_incomplete=True``: True for the beats the record does not wholly contain (see above),
        whatever ``exclude_incomplete``.

    Notes
    -----
    The thresholds are not given by the cited documents; their defaults (correlation 0.9, amplitude (norm) ratio
    2, lag 10 ms, tie of 1 beat, width fraction 0.2) were chosen and checked against the 12SL beat classification
    on PTB-XL, and are parameters; the premature RR ratio 0.9 is empirical (no published source).

    References
    ----------
    Kligfield, P., et al. (2007). Recommendations for the standardization and interpretation of the
    electrocardiogram, Part I. Circulation, 115(10), 1306-1324. doi:10.1161/CIRCULATIONAHA.106.180200
    (classification of the complexes and the representative complex of the dominant type, pp. 3-5).

    GE Healthcare. Marquette 12SL ECG Analysis Program, Physician's Guide, 2056246-002C (12SL v23, Rev C, 2019),
    p. 25 (the primary beat type: highest origin from the RR intervals, not the beat count).

    Page numbers are PDF page indices.

    Examples
    --------
    QRS shape clusters of a 12-lead ECG (12 x N, baseline removed, sampled at ``fs``); beats outside cluster 0
    are candidate ectopic beats:

    >>> _, r = peak_det_local_search(ecg[1], 1.2 / fs)  # doctest: +SKIP
    >>> labels, lags, corr = beat_clustering_correlation(ecg, fs, r)  # doctest: +SKIP
    >>> ectopic = r[labels > 0]  # doctest: +SKIP
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    peaks = np.asarray(peaks, dtype=int).ravel()
    nb = peaks.size
    if nb == 0:
        out = np.zeros(0, int), np.zeros(0, int), np.zeros(0), np.zeros(0, bool)
        return out if return_incomplete else out[:3]
    if nb > 1 and not np.all(np.diff(peaks) > 0):
        raise ValueError("beat_clustering_correlation: peaks must be increasing")
    # Window and lag in samples
    a = int(np.round(pre_ms * fs / 1000.0))
    b = int(np.round(post_ms * fs / 1000.0))
    L = int(np.round(max_lag_ms * fs / 1000.0))
    segs, _ = _segments(x, peaks, a + L, b + L)       # padded for the lag search
    # Incomplete beats: the padded window leaves the record without its constant edge runs (looked for on
    # edge_signal, the record before any filtering, when given).
    if edge_signal is None:
        first, last = _valid_span(x)
    else:
        e = np.atleast_2d(np.asarray(edge_signal, dtype=float))
        if e.shape[1] != x.shape[1]:
            raise ValueError("beat_clustering_correlation: edge_signal must have the number of samples of x")
        first, last = _valid_span(e)
    incomplete = (peaks - a - L < first) | (peaks + b + L > last)
    if exclude_incomplete and incomplete.any():
        # The complete beats are clustered alone (the incomplete ones enter no typicality, template or tie rule; the
        # RR intervals of the tie rule stay those of all the R peaks).
        keep = np.flatnonzero(~incomplete)
        labels = np.full(nb, -1)
        lags = np.zeros(nb, dtype=int)
        best_c = np.full(nb, np.nan)
        if keep.size:
            labels[keep], lags[keep], best_c[keep] = _cluster(
                segs[keep], keep, peaks, fs, a, b, L, corr_threshold, amp_ratio, width_tol_ms, width_frac,
                tie_beats, premature_ratio, tie_min_beats)
        return (labels, lags, best_c, incomplete) if return_incomplete else (labels, lags, best_c)
    labels, lags, best_c = _cluster(segs, np.arange(nb), peaks, fs, a, b, L, corr_threshold, amp_ratio,
                                    width_tol_ms, width_frac, tie_beats, premature_ratio, tie_min_beats)
    return (labels, lags, best_c, incomplete) if return_incomplete else (labels, lags, best_c)


def _cluster(segs, beat, peaks, fs, a, b, L, corr_threshold, amp_ratio, width_tol_ms, width_frac, tie_beats,
             premature_ratio, tie_min_beats):
    """(labels, lags, correlations) of the beats whose padded windows are `segs` (beats x leads x samples); `beat`
    gives the index of each of them in `peaks` (all the R peaks of the record, for the RR intervals of the near-tie
    rule). The method is that of beat_clustering_correlation."""
    nb = segs.shape[0]
    core = segs[:, :, L:L + a + b + 1]  # the zero-lag window inside the padding
    # Typicality of a beat: its median correlation (at zero lag) with all beats; the visit starts from the most typical,
    # so the first templates are typical beats (stable sort: equal values in beat order).
    vecs = np.array([_vec(s) for s in core])
    norms = np.linalg.norm(vecs, axis=1)
    norms[norms == 0] = 1.0  # a flat beat correlates 0, not 0/0
    c = (vecs @ vecs.T) / np.outer(norms, norms)
    typical = np.median(c, axis=1)
    visit = np.argsort(-typical, kind="stable")

    # QRS width (ms) of every beat, used by the width condition and the near-tie rule
    widths = np.array([_width(sg, fs, width_frac) for sg in core])
    members, templates = [], []
    labels = np.full(nb, -1)
    lags = np.zeros(nb, dtype=int)
    best_c = np.zeros(nb)
    for i in visit:
        # Best match over the clusters and the lags; a match counts only within the amplitude (norm) ratio.
        best = (-np.inf, None, 0)
        for k, t in enumerate(templates):
            for lag in range(-L, L + 1):
                v = _vec(segs[i][:, L + lag:L + lag + a + b + 1])
                r, ratio = _corr(v, t)
                if r > best[0] and 1.0 / amp_ratio <= ratio <= amp_ratio:
                    best = (r, k, lag)
        # Optional width condition: a beat far from the median width of the cluster does not join it.
        if best[1] is not None and width_tol_ms is not None and \
                abs(widths[i] - np.median(widths[members[best[1]]])) > width_tol_ms:
            best = (-np.inf, None, 0)
        if best[1] is not None and best[0] >= corr_threshold:
            # Join: the template becomes the sample-by-sample median of the members, each at its own lag.
            k = best[1]
            members[k].append(i)
            labels[i], lags[i], best_c[i] = k, best[2], best[0]
            stack = np.array([_vec(segs[j][:, L + lags[j]:L + lags[j] + a + b + 1]) for j in members[k]])
            templates[k] = np.median(stack, axis=0)
        else:
            # No match: a new cluster with this beat as its template (lag 0, correlation 1).
            members.append([i])
            templates.append(vecs[i])
            labels[i], lags[i], best_c[i] = len(templates) - 1, 0, 1.0
    # Renumber by size (equal sizes: the first created, i.e. of the more typical beat, first).
    order = sorted(range(len(members)), key=lambda k: (-len(members[k]), k))
    if tie_beats and len(order) > 1 and peaks.size > 2:
        # Near ties (bigeminy): the supraventricular-looking cluster first (not premature, then narrow), as GE chooses
        # the primary beat type by its origin, not by its count. The rule needs more than two beats in the record.
        rr = np.diff(peaks).astype(float)
        med = float(np.median(rr))
        big = len(members[order[0]])
        # Candidates: clusters of at least tie_min_beats beats within tie_beats of the largest.
        cand = [k for k in order if len(members[k]) >= max(tie_min_beats, big - int(tie_beats))]
        if len(cand) > 1:
            def key(k):
                # Prematurity: median ratio of the RR interval preceding each member to the median RR (the first beat
                # has none); then the median width, the size and the size order.
                ratios = [rr[beat[i] - 1] / med for i in members[k] if beat[i] > 0]
                prem = bool(ratios) and float(np.median(ratios)) < premature_ratio
                return (prem, float(np.median(widths[members[k]])), -len(members[k]), order.index(k))
            first = min(cand, key=key)
            order.remove(first)
            order.insert(0, first)
    remap = {k: j for j, k in enumerate(order)}
    labels = np.array([remap[k] for k in labels], dtype=int)
    return labels, lags, best_c
