"""
beat_select_similar - Selects the beats of a group whose segment matches the group's
median segment.

Revision History:
    2026: First release (ecg-diagnosis project, R90)
    2026: The min_keep fallback sorts stably (equal correlations keep the earlier beats; the default sort could
        pick any)
    2026 (v5.1.0): Help and comments only (code unchanged): references to internal review records
        removed; the text states each change.

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def beat_select_similar(x, positions, start, end, min_corr=0.9, max_rel_rms=0.5, min_keep=1):
    """Selects the beats of a group whose segment matches the group's median segment.

    The segment is a window around each beat's alignment sample, all leads together; the selected beats are the
    ones averaged into a representative beat, so that beats disturbed by spikes, baseline jumps or noise do not
    distort it. Two manuals describe such a selection before averaging. MEANS: "For the calculation of the averaged
    complex, only complexes are selected that have not only similar QRS, but also similar ST-T. In this way
    complexes that are disturbed by spikes or sudden baseline jumps are discarded" (MEANS Physicians' Manual, p. 5);
    the ST-T window is then the segment to match. Philips DXL: "The beats are matched to exclude outliers, and are
    then aligned and averaged"; "all beats are compared against each other, and only the beats that appear similar
    are used" (Philips DXL Physician's Guide, Rev J, pp. 19, 166); the whole beat is then the segment. Neither gives
    the similarity measure or its limit.

    Method. Each lead of each segment is centered (minus its mean, so a baseline offset does not count) and the
    leads are concatenated. The reference is the sample-by-sample median segment of the group, robust to the
    outlying beats being rejected. For each beat, the correlation coefficient with the median segment measures the
    shape match, and the ratio of the RMS of the difference to the RMS of the median segment measures the amplitude
    mismatch; a beat is selected when the correlation is at least ``min_corr`` and the ratio at most
    ``max_rel_rms``. When fewer than ``min_keep`` beats pass, the ``min_keep`` best-correlated beats are kept (of
    equal correlations, the earlier beat).

    Parameters
    ----------
    x : array_like
        ECG, channels x samples (a 1-D vector is one channel), any unit.
    positions : array_like of int
        0-based alignment sample of every beat of the group.
    start, end : int
        The segment, in samples relative to the alignment sample (inclusive; start may be
        negative), e.g. ``round(-0.1*fs)`` and ``round(0.4*fs)`` for the QRS and ST-T.
    min_corr : float, optional
        Smallest correlation coefficient with the median segment. Default 0.9.
    max_rel_rms : float, optional
        Largest RMS of (segment - median segment) / RMS of the median segment (each lead
        minus its mean). Default 0.5.
    min_keep : int, optional
        At least this many beats are selected (the best-correlated). Default 1.

    Returns
    -------
    keep : ndarray of bool
        One flag per beat: selected.
    corr : ndarray
        Correlation of every beat with the median segment (NaN for a beat whose segment
        leaves the record; such a beat is not selected unless needed for `min_keep`).
    rel_rms : ndarray
        The RMS ratio of every beat (NaN as for corr).

    Notes
    -----
    The defaults (``min_corr`` 0.9, ``max_rel_rms`` 0.5) are not given by either manual and are parameters. With
    no beat whose segment lies inside the record, the first ``min_keep`` beats (at least one) are kept, with NaN
    measures.

    References
    ----------
    Welch Allyn. MEANS ECG Physicians' Manual for Welch Allyn CP Series Electrocardiographs, DIR 80011564 Ver F
    (2016), p. 5.

    Philips. DXL ECG Algorithm Physician's Guide, PN 453564106411 Revision J (2025), pp. 19, 166.

    Kligfield, P., et al. (2007). Recommendations for the standardization and interpretation of the
    electrocardiogram, Part I. Circulation, 115(10), 1306-1324. doi:10.1161/CIRCULATIONAHA.106.180200 ("selected,
    accurately aligned complexes", p. 5).

    Page numbers are PDF page indices.

    Examples
    --------
    Beats of the dominant cluster of a 12-lead ECG (12 x N, sampled at ``fs``) whose QRS-ST-T segment (-100 ms
    to +400 ms) matches the median beat:

    >>> _, r = peak_det_local_search(ecg[1], 1.2 / fs)  # doctest: +SKIP
    >>> labels, _, _ = beat_clustering_correlation(ecg, fs, r)  # doctest: +SKIP
    >>> rd = r[labels == 0]  # doctest: +SKIP
    >>> keep, _, _ = beat_select_similar(ecg, rd, round(-0.1 * fs), round(0.4 * fs))  # doctest: +SKIP
    >>> beat, n = avg_beat_multilead(ecg, rd[keep], round(0.3 * fs), round(0.5 * fs))  # doctest: +SKIP
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    pos = np.asarray(positions, dtype=int).ravel()
    n = x.shape[1]
    a, b = int(start), int(end)
    nb = pos.size
    corr = np.full(nb, np.nan)
    rel = np.full(nb, np.nan)
    if nb == 0:
        return np.zeros(0, dtype=bool), corr, rel
    # Only beats whose segment lies wholly inside the record are compared
    inside = (pos + a >= 0) & (pos + b < n)
    # No beat can be compared: the first min_keep beats are kept (at least one), with NaN measures
    if not np.any(inside):
        keep = np.zeros(nb, dtype=bool)
        keep[:min(nb, max(1, int(min_keep)))] = True
        return keep, corr, rel
    segs = np.stack([x[:, p + a:p + b + 1] for p in pos[inside]])
    # Each lead of each segment minus its mean, so a baseline offset does not count; the reference is the
    # sample-by-sample median segment.
    segs = segs - segs.mean(axis=2, keepdims=True)
    med = np.median(segs, axis=0)
    mv = med.ravel()
    mn = np.linalg.norm(mv)
    # Correlation with the median segment (0 when either is flat) and RMS of the difference relative to it (inf when
    # the median segment is flat).
    for j, i in enumerate(np.flatnonzero(inside)):
        v = segs[j].ravel()
        vn = np.linalg.norm(v)
        corr[i] = float(v @ mv / (vn * mn)) if vn > 0 and mn > 0 else 0.0
        rel[i] = float(np.linalg.norm(v - mv) / mn) if mn > 0 else np.inf
    # Selected: correlation at least min_corr and relative RMS at most max_rel_rms (NaN: not compared)
    keep = inside & (np.nan_to_num(corr, nan=-np.inf) >= min_corr) & (np.nan_to_num(rel, nan=np.inf) <= max_rel_rms)
    # Too few selected: the min_keep best-correlated beats are selected as well (at least one beat)
    need = max(1, int(min_keep))
    if keep.sum() < need:
        order = np.argsort(-np.nan_to_num(corr, nan=-np.inf), kind="stable")    # a tie: the earlier beat
        keep[order[:min(need, nb)]] = True
    return keep, corr, rel
