"""
Shared implementation of ecg_delineate_lsim and ecg_delineate_lsim_long (private).

A line-by-line port of the MATLAB delineators: sample positions are MATLAB's 1-based numbers
internally (see _matlab_semantics) and are converted to 0-based indexes on output.

TODO:
    - P-wave amplitude score: the polarity sign multiplies (P_amp - P_thr), so small inverted P
      waves always score 1; candidate: exp(3*(sign_amp*P_amp - P_thr)/P_thr) or a polarity-free
      (RMS/power-envelope) measure. Kept for reproducibility (docs/TODO.md, T02).
    - Noisy-P flag: the P-extremum jitter is measured over all beats, not the cluster's
      (docs/TODO.md, T06); the per-cluster variant was benchmarked with no accuracy
      difference. Kept.
    - Edge beats: the first and last R-peaks get quality 0 and are dropped (all points NaN);
      the next beats copy their neighbors' R-relative offsets with quality 0, so 4 beats per
      record are not delineated (large on 10-s records); positions["R"] returns the input
      R-peaks while the other points use the re-located ones. Candidate: exempt the edge beats
      from the low-quality removal (docs/TODO.md, T03). Kept.
    - QRS-onset guard: if any(this_qrson_index<1) indexes the features with the invalid
      samples (error) and assigns the same cell twice instead of skipping the beat; unreachable
      through the public interface (docs/TODO.md, T07). Kept.
    - Failed LSIM decoding: a NaN from lsim_fit_detect becomes the last sample of the search
      block (min(length(this_index), NaN)), with no flag (docs/TODO.md, T01). Kept.
    - With flag_post_processing = 1, the context keeps the QRS onsets from before
      regularize_interval while the offsets are read after it (docs/TODO.md, T04). Kept.
    - Random state: the fuzzy c-means initialization draws from the global random stream
      (oset._compat), so the delineation depends on what ran earlier in the process; call
      oset.generic.random.rng(seed) before LSIM for reproducible results. Candidate: a local seeded
      stream (docs/TODO.md, T05). Kept.

Revision History:
    2024: First release (MATLAB, Sajjad Karimi and Reza Sameni)
    2026: Python implementation
    2026: Per-beat T-wave minimum: the second minimum only with a positive prominence; the P-wave
        blocks of a noisy cluster are averaged across beats only (a one-beat cluster is unchanged)
    2026 (v5.1.0): A strip with too few beats for the beat clustering (4 R-peaks, or more with a larger
        max_clusters) and a constant record without R-peaks return status 'failed' with NaN positions instead of
        raising; results unchanged otherwise. The TODO items refer to docs/TODO.md.

Authors:
    Sajjad Karimi, Reza Sameni, 2024
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from __future__ import annotations

import warnings

import numpy as np
from scipy.spatial.distance import cdist

from oset._compat import (
    fillmissing,
    gausswin,
    islocalmax_prom,
    islocalmin_prom,
    linspace,
    movmean,
    movmedian,
    movstd,
    mround,
    prctile,
    round_digits,
)
from oset.ecg.delineation._matlab_semantics import (
    Cell,
    Grow,
    MatlabError,
    cond,
    contains,
    empty,
    find,
    ix,
    max2,
    min2,
    mmax,
    mmin,
    mn,
    mx,
    rng,
    sc,
    setx,
    truth,
)
from oset.ecg.delineation.compute_qt_rr_prior import compute_qt_rr_prior
from oset.ecg.delineation.lsim_fit_detect import lsim_fit_detect
from oset.ecg.peak_detection.peak_det_likelihood_long_recs import peak_det_likelihood_long_recs
from oset.ecg.rhythm.hr_smoother_conditional_z_score import hr_smoother_conditional_z_score
from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase
from oset.generic.machine_learning.fuzzy_c_means import fuzzy_c_means

FIELDS = ("Pon", "P", "Poff", "QRSon", "R", "QRSoff", "Ton", "T", "Toff")


# Small MATLAB helpers.
def _std(x):
    """MATLAB std (N-1 normalization) of the flattened values; NaN when empty, 0 for one value."""
    x = np.asarray(x, dtype=float).ravel()
    if x.size == 0:
        return np.nan
    return float(np.std(x, ddof=1)) if x.size > 1 else 0.0


def _median(x):
    """MATLAB median of the flattened values; NaN when empty."""
    x = np.asarray(x, dtype=float).ravel()
    return float(np.median(x)) if x.size else np.nan


def _nanmedian(x):
    """Median of the non-NaN values; NaN when there is none."""
    x = np.asarray(x, dtype=float).ravel()
    x = x[~np.isnan(x)]
    return float(np.median(x)) if x.size else np.nan


def _nanmean(x):
    """Mean of the non-NaN values; NaN when there is none."""
    x = np.asarray(x, dtype=float).ravel()
    x = x[~np.isnan(x)]
    return float(np.mean(x)) if x.size else np.nan


def _mean(x):
    """MATLAB mean of the flattened values; NaN when empty."""
    x = np.asarray(x, dtype=float).ravel()
    return float(np.mean(x)) if x.size else np.nan


def _lmax(x, *opts):
    """[TF, P] = islocalmax(x, opts...) with 1-based find(TF)."""
    tf, P = islocalmax_prom(np.asarray(x, dtype=float).ravel(), *opts)
    return find(tf), P


def _lmin(x, *opts):
    """[TF, P] = islocalmin(x, opts...) with 1-based find(TF)."""
    tf, P = islocalmin_prom(np.asarray(x, dtype=float).ravel(), *opts)
    return find(tf), P


def _interp1(n, y, m):
    """interp1(1:n, y, linspace(1, n, m), 'linear')."""
    xi = np.linspace(1, n, int(m))
    if m >= 2:
        xi[0], xi[-1] = 1, n
    return np.interp(xi, np.arange(1, n + 1), y)


def _corr2(a, b):
    """corrcoef(a, b)(1, 2) of two vectors."""
    return float(np.corrcoef(np.ravel(a), np.ravel(b))[0, 1])


def _corr_complete(M):
    """corrcoef(M, 'Rows', 'complete') (columns are the variables)."""
    M = np.asarray(M, dtype=float)
    M = M[~np.any(np.isnan(M), axis=1)]
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.atleast_2d(np.corrcoef(M, rowvar=False))


def _ndiff(x, w):
    """[zeros(1,w-ceil(w/2)), x(w+1:end) - x(1:end-w), zeros(1,w-floor(w/2))]."""
    w = int(w)
    return np.concatenate([np.zeros(w - int(np.ceil(w / 2))), x[w:] - x[:len(x) - w],
                           np.zeros(w - int(np.floor(w / 2)))])


def _mov(fun, x, k):
    """Centred moving statistic `fun` (movmean, movmedian, movstd) over k samples on each side."""
    return fun(np.asarray(x, dtype=float), [int(k), int(k)])


def bqs2snr(q):
    """Beat SNR (dB) from the beat quality score q (the correlation of a beat with its cluster mean).

    With q read as a correlation coefficient, the signal-to-noise power ratio is q^2 / (1 - q^2); |q| is clipped to
    [1e-4, 0.9999] to keep the ratio finite. A removed beat (q = 0) gets -100 dB; NaN stays NaN.
    """
    q = np.asarray(q, dtype=float)
    snr = np.full(q.shape, np.nan)
    removed = q == 0
    valid = ~np.isnan(q) & ~removed
    qc = np.minimum(0.9999, np.maximum(0.0001, np.abs(q[valid])))
    snr[valid] = 10 * np.log10(qc ** 2 / (1 - qc ** 2))
    snr[removed] = -100
    return snr


def select_time_prior(raw, mode):
    """Time prior of the fiducial search: 1 ("disabled") or `raw` divided by its 90th percentile ("normalized")."""
    if mode == "disabled":
        return 1.0
    if mode == "normalized":
        return raw / prctile(raw, 90)
    raise ValueError(f"Unsupported time-prior mode: {mode}.")


def expand_cluster_labels(index_clustering, num_beats):
    """Cluster label of every beat (NaN for the beats not clustered, e.g. the edge beats).

    `index_clustering` rows are [inner-beat number (1-based), label]; inner beat k is beat k + 1 of the record.
    """
    labels = np.full(int(num_beats), np.nan)
    if empty(index_clustering):
        return labels
    beat = index_clustering[:, 0] + 1
    ok = (beat >= 1) & (beat <= num_beats)
    labels[beat[ok].astype(int) - 1] = index_clustering[ok, 1]
    return labels


def _cluster_rows(index_clustering, label):
    """1-based inner-beat numbers of the beats of one cluster."""
    return index_clustering[index_clustering[:, 1] == label, 0].astype(int)


# Clustering.
def _xie_beni(data, centers, U, m):
    """Xie-Beni validity index of a fuzzy partition: the fuzzy within-cluster scatter divided by N times the
    squared minimum distance between distinct centers (smaller is better). Raises MatlabError when all centers
    coincide."""
    U = U.T
    num = np.sum((U ** m) * (cdist(data, centers) ** 2))
    cd = cdist(centers, centers)
    pos = cd[cd > 0]
    if pos.size == 0:
        raise MatlabError("empty minimum distance")
    return num / (U.shape[0] * np.min(pos) ** 2)


def find_optimal_clusters(data, max_clusters, exponent):
    """Number of fuzzy c-means clusters (2..max_clusters) with the smallest Xie-Beni index (a failed index is
    +inf)."""
    xb = np.zeros(int(max_clusters) - 1)
    for c in range(2, int(max_clusters) + 1):
        centers, U, _ = fuzzy_c_means(data, c, exponent, 100, 1e-5)
        try:
            xb[c - 2] = _xie_beni(data, centers, U, exponent)
        except Exception:  # noqa: BLE001 (MATLAB catch)
            xb[c - 2] = np.inf
    return mmin(xb)[1] + 1


def cluster_beats_fcm(features, max_clusters, beat_length):
    """Shape clusters of the beats by fuzzy c-means on the resampled beat blocks.

    The fuzzifier is the data-size-dependent exponent of the MATLAB code (clipped to [1, 2]); the number of clusters
    is chosen by the Xie-Beni index, then reduced while the correlation matrices of the cluster centers (QRS part,
    first 40% of the block; T part; and their sum) all have a condition number above 10, i.e. while some centers are
    nearly alike.
    Each beat goes to its maximum-membership cluster. Returns (index_clustering, labels): rows
    [inner-beat number (1-based), label] and the distinct labels.
    """
    centers = U = None
    if max_clusters > 1:
        N, D = features.shape
        expo = 1 + (1418 / N + 22.05) / D ** 2 + (12.33 / N + 0.243) * D ** (-0.0406 * np.log(N) - 0.1134)
        expo = mn(2, mx(expo, 1))
        # TODO (docs/TODO.md, T05): see the module docstring
        optimal = find_optimal_clusters(features, max_clusters, expo)
        centers, U, _ = fuzzy_c_means(features, optimal, expo, 25)
        num_cluster = optimal
    else:
        num_cluster = 1
    if num_cluster > 1:
        sq = int(np.ceil(beat_length * 0.4))
        Rt = _corr_complete(centers[:, sq:].T)
        Rq = _corr_complete(centers[:, :sq].T)
        while np.nanmin([cond(Rq), cond(Rt), cond(Rq + Rt)]) > 10 and num_cluster > 1:
            num_cluster -= 1
            centers, U, _ = fuzzy_c_means(features, num_cluster, expo, 25)
            if num_cluster == 1:
                break
            Rt = _corr_complete(centers[:, sq:].T)
            Rq = _corr_complete(centers[:, :sq].T)
    if num_cluster > 1:
        label = np.argmax(U, axis=0) + 1
    else:
        label = np.ones(features.shape[0], dtype=int)
    rows = [np.column_stack([np.flatnonzero(label == c) + 1, np.full(np.sum(label == c), c)])
            for c in range(1, num_cluster + 1)]
    index_clustering = np.vstack(rows) if rows else np.zeros((0, 2))
    return index_clustering.astype(float), np.unique(index_clustering[:, 1])


def _beat_blocks(data, r, rr, avg, fs, s70, s250, s350):
    """FCM feature blocks of the inner beats (shared by preprocess_rpeaks and the context)."""
    size_T = np.floor(s350 * mn(2, np.nanmax(np.fmax(1, avg / (2 * s350))))) - s70
    beat_length = int(np.ceil(0.8 * _median(avg)))
    sample_qrs = int(np.ceil(beat_length * 0.4))
    sample_t = beat_length - sample_qrs
    n = len(r)
    blocks = np.zeros((n - 2, beat_length))
    for p in range(2, n):
        rp = ix(r, p)
        q_idx = rng(rp - mn(s250, np.floor(0.3 * ix(rr, p - 1))), rp)
        nq = rng(ix(r, p + 1) - mn(s250, np.floor(0.3 * ix(rr, p))), ix(r, p + 1))
        sample_T = size_T + s70
        t_idx = rng(rp + 1, mx(rp + 2 * s70, mn(nq[0] - 1, rp + sample_T)))
        if len(t_idx) < s70 / 2:
            t_idx = rng(rp + s70 + 1, rp + 2 * s70)
        if np.any(q_idx < 1) or np.any(q_idx > len(data)):
            continue
        if np.any(t_idx > len(data)):
            continue
        blocks[p - 2, :sample_qrs] = _interp1(len(q_idx), ix(data, q_idx), sample_qrs)
        blocks[p - 2, sample_qrs:] = _interp1(len(t_idx), ix(data, t_idx), sample_t)
    hi = prctile(blocks, 99.5)
    lo = prctile(blocks, 0.5)
    hi, lo = np.ravel(hi), np.ravel(lo)
    for i in range(blocks.shape[1]):
        col = blocks[:, i]
        col[col > hi[i]] = hi[i]
        col[col < lo[i]] = lo[i]
    feats = blocks.copy()
    for i in range(feats.shape[1]):
        feats[:, i] = fillmissing(feats[:, i], "linear")
    return blocks, feats, beat_length


def _beat_quality(blocks, index_clustering, num_cls):
    """Beat quality score: the largest correlation (2 decimals) of each inner beat block with the cluster means,
    padded with 0 for the first and last beats; also returns the cluster means."""
    cls_mn = np.vstack([np.mean(blocks[_cluster_rows(index_clustering, c) - 1], axis=0)
                        for c in num_cls])
    B = blocks
    with np.errstate(invalid="ignore", divide="ignore"):
        q = (1 / cls_mn.shape[1]) * (B - B.mean(axis=1, keepdims=True)) @ \
            (cls_mn - cls_mn.mean(axis=1, keepdims=True)).T / \
            np.outer(np.std(B, axis=1, ddof=1), np.std(cls_mn, axis=1, ddof=1))
    q = round_digits(np.array([mmax(row)[0] for row in q]), 2)
    return np.r_[0, q, 0], cls_mn


# R-peak preprocessing.
def _optimal_qrs_highpass(data, r, fs, s70):
    """High-pass cut-off (Hz) of the QRS search signal and the samples within 70 ms of the inner R peaks.

    The 35 Hz low-passed ECG is high-passed at 0.5, 1, ..., 8 Hz; around the R peaks, the low-passed signal is
    regressed (gain and offset) on each high-passed one, and the cut-off is the first one at which the fit
    correlation drops below 0.975, i.e. where the high-pass starts to distort the QRS (8.5 Hz if none does).
    """
    idx = np.concatenate([rng(ix(r, p) - s70, ix(r, p) + s70) for p in range(2, len(r))])
    L = len(idx)
    data_rh_full = lp_filter_zero_phase(data, 35 / fs)
    Cxy = np.zeros(17)
    for f in range(1, 17):
        data_r = data_rh_full - lp_filter_zero_phase(data_rh_full, 0.5 * f / fs)
        A = np.column_stack([ix(data_r, idx), np.ones(L)])
        y = ix(data_rh_full, idx)
        hat = A @ (np.linalg.pinv(A) @ y)
        Cxy[f - 1] = _corr2(hat, y)
    Cxy[16] = 0
    return find(Cxy < 0.975, 1, "first")[0] / 2, idx


def preprocess_rpeaks(data, r, fs, max_clusters):
    """Relocate the R peaks on the QRS-band signal and score each beat.

    Each R peak moves to the more prominent local extremum within 100 ms (prominence weighted by
    exp(-distance / 250 ms)), else to the larger absolute extremum; the sign of the chosen extremum is the QRS
    polarity. The beats are then clustered by shape and scored against their cluster means. Returns (quality,
    relocated R peaks, R prominence, polarity +1/-1, index_clustering); sample positions 1-based.
    """
    s350, s70, s100, s250 = mround(fs * 0.350), mround(fs * 0.07), mround(fs * 0.1), mround(fs * 0.25)
    f_opt, _ = _optimal_qrs_highpass(data, r, fs, s70)
    data_r = lp_filter_zero_phase(data, 35 / fs)
    data_r = data_r - lp_filter_zero_phase(data_r, f_opt / fs)
    r = r.astype(float).copy()
    P_r = r.copy()
    max_min_r = np.zeros(len(r))
    for p in range(1, len(r) + 1):
        q = rng(ix(r, p) - s100, ix(r, p) + s100)
        q = q[(q >= 1) & (q <= len(data))]
        seg = ix(data_r, q)
        TF_min, P = _lmin(seg, "MaxNumExtrema", 1)
        R_min = P[TF_min[0] - 1] * np.exp(-abs(TF_min[0] - s100) / s250) if TF_min.size else 0
        TF_max, P = _lmax(seg, "MaxNumExtrema", 1)
        R_max = P[TF_max[0] - 1] * np.exp(-abs(TF_max[0] - s100) / s250) if TF_max.size else 0
        if R_max >= R_min and R_max > 0:
            r[p - 1], P_r[p - 1], max_min_r[p - 1] = q[TF_max[0] - 1], R_max, 1
        elif R_min > 0:
            r[p - 1], P_r[p - 1], max_min_r[p - 1] = q[TF_min[0] - 1], R_min, -1
        else:
            R_min, i_min = mmin(seg)
            R_min = abs(R_min)
            R_max, i_max = mmax(seg)
            R_max = abs(R_max)
            if R_max >= R_min and R_max > 0:
                r[p - 1], P_r[p - 1], max_min_r[p - 1] = q[i_max - 1], R_max, 1
            elif R_min > 0:
                r[p - 1], P_r[p - 1], max_min_r[p - 1] = q[i_min - 1], R_min, -1
    rr = hr_smoother_conditional_z_score(r)
    rr = np.r_[rr, rr[-1]]
    avg = movmean(rr, [60, 60])
    avg = np.r_[avg, avg[-1]]
    blocks, feats, beat_length = _beat_blocks(data, r, rr, avg, fs, s70, s250, s350)
    index_clustering, num_cls = cluster_beats_fcm(feats, max_clusters, beat_length)
    sub = blocks[:, s70 - 1:blocks.shape[1] - s100]
    q, _ = _beat_quality(sub, index_clustering, num_cls)
    return q, r, P_r, max_min_r, index_clustering


# Beat context, LSIM decoding and interval regularization.
def build_beat_context(ctx):
    """Add the beat context to `ctx`: smoothed RR intervals (capped at 1.75 s) and their moving average, the beat
    clusters, the samples within 70 ms of the R peaks and the isoelectric samples (from the expected T end to before
    the next QRS). Sample positions 1-based."""
    data, r, fs = ctx["data"], ctx["ecg_rpeaks_index"], ctx["fs"]
    s70, s250, s350 = ctx["sample_70ms"], ctx["sample_250ms"], ctx["sample_350ms"]
    rr = hr_smoother_conditional_z_score(r)
    N = mx(5, mn(60, int(np.ceil(len(r) / 20))))
    rr[rr > 1.75 * fs] = 1.75 * fs
    avg = movmean(rr, [N, N])
    avg = np.r_[avg, avg[-1]]
    rr = np.r_[rr, rr[-1]]
    _, feats, beat_length = _beat_blocks(data, r, rr, avg, fs, s70, s250, s350)
    index_clustering, num_cls = cluster_beats_fcm(feats, ctx["max_clusters"], beat_length)
    T = len(data)
    rp_int, bl_int = [], []
    for p in range(2, len(r)):
        rp = ix(r, p)
        rp_int.append(rng(rp - s70, rp + s70))
        scale = mn(2, mx(1, ix(avg, p) / (2 * s350)))
        t_end = rp + mn(s350 * scale, np.floor(0.7 * ix(rr, p)))
        nxt = ix(r, p + 1) - mn(2 * s70 * scale, np.floor(0.25 * ix(rr, p)))
        t_end = mx(1, t_end)
        nxt = mn(T, nxt)
        bl_int.append(rng(np.ceil(t_end), np.floor(nxt)))
    ctx.update(avg_intervals_ecg=avg, rr_intervals_ecg=rr, index_clustering=index_clustering,
               num_cls=num_cls, ecg_blocks=feats, rpeak_intervals_mat=np.concatenate(rp_int),
               baseline_intervals_mat=np.concatenate(bl_int))
    return ctx


def lsim_onoff_detection(obs, init_1, init_2, bloks_index, type_det, lock_where, dur_block,
                         index_clustering, num_cls, r, data_len, fs, s10, diff_offset,
                         noisy_pwave, noisy_mode):
    """Shared LSIM on/off transition decoder (1-based fiducials, NaN where missing)."""
    parts = []
    for ci, c in enumerate(num_cls):
        ind_c = _cluster_rows(index_clustering, c)
        seg = [obs.get(i) for i in ind_c]
        v = lsim_fit_detect(seg, type_det, [init_1.get(i) for i in ind_c],
                            [init_2.get(i) for i in ind_c])
        if not empty(noisy_pwave) and noisy_pwave.get(ci + 1) > 0:
            if noisy_mode == "collapse2to1":
                v[:, 1] = v[:, 0]
            elif noisy_mode == "collapse1to2":
                v[:, 0] = v[:, 1]
        if "last" in lock_where:
            db = np.array([dur_block.get(i) for i in ind_c])
            v = db[:, None] - v
        md = mround(_nanmedian(v)) if not np.all(np.isnan(v)) else np.nan
        off = float(np.fmax(0, 0.1 * fs - md))
        v = off + v
        m = movmedian(np.mean(v, axis=1), [100, 100], "omitnan")
        v3 = np.mean(v, axis=1)
        filt = v3.copy()
        for p in range(len(ind_c)):
            if abs(v[p, 0] - v[p, 1]) > s10:
                _, k = mmin(np.abs(np.r_[v[p], v3[p]] - m[p]))
                filt[p] = np.r_[v[p], v3[p]][k - 1]
        if "last" in lock_where:
            out = db - (filt - off)
        else:
            out = filt - off
        out = mround(out) + diff_offset
        out = np.asarray(out, dtype=float)
        out[out < 1] = 1
        parts.append(out)
    temp = np.concatenate(parts) if parts else np.zeros(0)
    perm = temp.copy()
    setx(perm, index_clustering[:, 0], temp)
    mat = np.r_[np.nan, perm, np.nan]
    n = len(r)
    fid = np.full(n, np.nan)
    for p in range(2, n):
        idx = bloks_index.get(p - 1)
        idx = np.zeros(0) if idx is None else idx
        # TODO (docs/TODO.md, T01): see the module docstring
        fid[p - 1] = ix(idx, min2(len(idx), mat[p - 1]))
        if p == 2:
            if fid[p - 1] - ix(r, p) + ix(r, 1) > 0:
                fid[0] = fid[p - 1] - ix(r, p) + ix(r, 1)
        elif p == n - 1:  # noqa: SIM102 (MATLAB if/elseif structure)
            if fid[p - 1] - ix(r, p) + ix(r, p + 1) <= data_len:
                fid[p] = fid[p - 1] - ix(r, p) + ix(r, p + 1)
    return fid


def regularize_interval(fid, r, index_clustering, num_cls, fs, direction, em_params, mm_win, mm_thr):
    """Smooth a fiducial's distance to the R peak within each beat cluster.

    The R-to-fiducial durations (direction +1: after R, -1: before) are smoothed per cluster by the conditional
    z-score smoother of the heart rate (em_params), then, if mm_win is given, a duration farther than mm_thr times
    the cluster median from its moving median is replaced by the cluster median. Durations are offset so that their
    median is at least 100 ms during the smoothing. Returns the regularized fiducials (1-based samples).
    """
    dur = fid - r if direction > 0 else r - fid
    md = _median(dur)
    off = float(np.fmax(0, 0.1 * fs - md))
    dur = off + dur
    for c in num_cls:
        ind_c = _cluster_rows(index_clustering, c) + 1
        x = np.column_stack([np.zeros(len(ind_c)), ix(dur, ind_c)])
        dur[ind_c - 1] = hr_smoother_conditional_z_score(x, em_params[0], em_params[1], em_params[2])
        if not empty(mm_win):
            d = dur[ind_c - 1]
            with np.errstate(invalid="ignore"):
                bad = np.abs(d - movmedian(d, list(mm_win))) / _median(d) > mm_thr
            dur[(ind_c - 1)[bad]] = _median(d)
    dur = mround(dur - off)
    return r + dur if direction > 0 else r - dur


# QRS.
def _sort_desc(P):
    """[p_sort, idx_sort] = sort(P, 'descend') (stable; NaN first)."""
    P = np.asarray(P, dtype=float)
    key = np.where(np.isnan(P), np.inf, P)
    order = np.argsort(-key, kind="stable")
    return P[order], order + 1


def detect_qrs(ctx):
    """QRS onsets and offsets of every beat by LSIM decoding of QRS-band features; returns (positions, ctx)."""
    data, fs, r = ctx["data"], ctx["fs"], ctx["ecg_rpeaks_index"]
    s10, s70, s100 = ctx["sample_10ms"], ctx["sample_70ms"], ctx["sample_100ms"]
    s350 = ctx["sample_350ms"]
    win_qrs = ctx["win_sample_qrs"]
    bl_mat = ctx["baseline_intervals_mat"]
    max_min_r, avg, rr = ctx["max_min_r"], ctx["avg_intervals_ecg"], ctx["rr_intervals_ecg"]
    index_clustering, num_cls = ctx["index_clustering"], ctx["num_cls"]
    n = len(r)

    f, _ = _optimal_qrs_highpass(data, r, fs, s70)
    win_qrs = mround(win_qrs * mn(1.25, mx(0.75, 4 / f)))
    data_qrs = lp_filter_zero_phase(data, 35 / fs)
    data_qrs = data_qrs - lp_filter_zero_phase(data_qrs, f / fs)

    std_prior = _mov(movstd, data_qrs, 3 * win_qrs)
    ndiff = np.abs(_ndiff(data, win_qrs))
    baseline_std = _mov(movstd, data, 3 * s10)
    perc = mx(1e-10, prctile(baseline_std, 1))
    baseline_std[baseline_std < perc] = perc
    w = 1 / baseline_std ** 4
    bias = np.sum(ix(data, bl_mat) * ix(w, bl_mat)) / np.sum(ix(w, bl_mat))
    data_bias = data - bias
    prior = select_time_prior(std_prior, ctx["time_prior_mode"])
    data_r_diff = prior * ndiff / 2
    den_std = prior * _mov(movstd, data, win_qrs)
    md_diff = _median(data_r_diff)
    data_env = np.abs(data_bias)

    blocks_on, idx_on = Cell(n - 2), Cell(n - 2)
    init_on_1, init_on_2 = Cell(n - 2), Cell(n - 2)
    dur_block = Grow()
    for p in range(2, n):
        rp = ix(r, p)
        temp_index = rng(rp - mn(2 * s100, mround(ix(avg, p) / 5)), rp - s10)
        val_rpeak = mmax(ix(data_env, rng(rp - s70, rp + s70)))[0]
        seg = ix(data_bias, temp_index)
        if ix(max_min_r, p) < 0:
            TF, P = _lmax(seg, "MaxNumExtrema", 1, "MinProminence", 0.5 * val_rpeak)
        else:
            TF, P = _lmin(seg, "MaxNumExtrema", 1, "MinProminence", 0.5 * val_rpeak)
        if not empty(TF):
            if truth(np.abs(ix(data_bias, ix(temp_index, TF))) < 0.25 * val_rpeak):
                TF = np.zeros(0, dtype=int)
        else:
            gain = linspace(0.5 * mn(1, s70 / len(temp_index)), 1, len(temp_index))
            if ix(max_min_r, p) < 0:
                TF, P = _lmax(seg * gain, "MaxNumExtrema", 1, "MinProminence", 0.25 * val_rpeak)
            else:
                TF, P = _lmin(seg * gain, "MaxNumExtrema", 1, "MinProminence", 0.25 * val_rpeak)
            if not empty(TF) and sc(np.abs(ix(data_bias, ix(temp_index, TF))) < 0.15 * val_rpeak):
                TF = np.zeros(0, dtype=int)
            else:
                P, idx_sort = _sort_desc(P)
                if not empty(TF) and sc(len(temp_index) - TF > 5 * s10):
                    TF = np.zeros(0, dtype=int)
                elif empty(TF) and sc(1.2 * ix(P, 1) > 0.25 * val_rpeak) and \
                        sc(len(temp_index) - ix(idx_sort, 1) < 4 * s10):
                    TF = np.array([ix(idx_sort, 1)])
        change_sign = 1
        if not empty(TF) and sc(np.sign(ix(data_qrs, ix(temp_index, TF))) != np.sign(ix(data_qrs, rp))):
            start = float(ix(temp_index, TF)[0])
            change_sign = -1
        else:
            start = rp
        this_thr = 0.1 * mmax(ix(data_r_diff, rng(start - 3 * s10, start)))[0] + md_diff
        hit = find(ix(data_r_diff, rng(start - 2 * s100, start)) < this_thr, 1, "last")
        thr = (2 * s100 + 1 - hit) if hit.size else np.zeros(0)
        thr = min2(thr, s100 + s70)
        thr = min2(thr, s70) if not empty(TF) else min2(thr, s100 + s70)
        if empty(thr):
            thr = s70
        thr = 2 * float(np.ravel([thr])[0])
        msq = mround((s100 + 2 * s10) * mx(1, ix(rr, p - 1) / (2 * s350)))
        msq = mx(msq, thr) if change_sign == 1 else mx(s70, thr)
        msq = mn(mx(mx(s70, thr), mround(ix(avg, p) / 5)), msq)
        q_idx = rng(start - msq, start)
        # TODO (docs/TODO.md, T07): see the module docstring
        if np.any(q_idx < 1):
            ix(ndiff, q_idx)  # MATLAB indexes the features with these samples: error
        temp = ix(den_std, q_idx[:len(q_idx) - 3 * s10]) if change_sign == 1 else ix(den_std, q_idx)
        if len(temp) > mn(5 * s10, mround(ix(avg, p) / 10)) and \
                _mean(ix(temp, rng(len(temp) - 2 * s10, len(temp)))) < 3 * _mean(ix(temp, rng(1, 2 * s10))):
            a = np.polyfit(np.arange(1, len(temp) + 1), temp, 2)
            if a[0] > 0:
                drop = mround(-a[1] / (2 * a[0]))
                drop = mn(len(temp) - 3 * s10, mx(1, drop))
            else:
                drop = 1
            q_idx = ix(q_idx, rng(drop, len(q_idx)))
        pw = ix(data_bias, rng(q_idx[0] - 3 * s10, q_idx[-1]))
        TF_pmax, _ = _lmax(pw, "MaxNumExtrema", 1, "MinProminence", 0.05 * val_rpeak)
        TF_pmin, _ = _lmin(pw, "MaxNumExtrema", 1, "MinProminence", 0.05 * val_rpeak)
        if not empty(TF_pmax) and not empty(TF_pmin) and abs(TF_pmax[0] - TF_pmin[0]) > 3 * s10 and \
                len(pw) - mx(TF_pmax[0], TF_pmin[0]) > 3 * s10 and mx(TF_pmax[0], TF_pmin[0]) > 5 * s10:
            drop = mx(1, mx(TF_pmax[0], TF_pmin[0]) - 5 * s10)
            q_idx = ix(q_idx, rng(drop, len(q_idx)))
        if change_sign > 0:
            dur_this = mn(len(q_idx) - 1, mx(s70, mround(len(q_idx) / 2)))
        else:
            dur_this = mn(s70, mround(len(q_idx) / 2))
        gain_sig = np.ones(len(q_idx))
        ind_extrm = None
        if change_sign > 0:
            rpeak_val = abs(ix(data_bias, start))
        else:
            rpeak_val = mx(abs(ix(data_bias, start)), abs(ix(data_bias, rp)))
        part_idx = q_idx[len(q_idx) - dur_this - 1:len(q_idx) - s10] if len(q_idx) - s10 >= len(q_idx) - dur_this \
            else np.zeros(0)
        if len(q_idx) - dur_this < 1:
            ix(q_idx, len(q_idx) - dur_this)  # error as MATLAB
        part = ix(data, part_idx)
        if (ix(max_min_r, p) < 0 and change_sign > 0) or (ix(max_min_r, p) > 0 and change_sign < 0):
            flag_type = 1
            TF, P = _lmax(part, "MaxNumExtrema", 1, "MinProminence", 0.1 * rpeak_val)
        else:
            flag_type = -1
            TF, P = _lmin(part, "MaxNumExtrema", 1, "MinProminence", 0.1 * rpeak_val)
        if not empty(TF) and sc(np.abs(ix(data_bias, ix(part_idx, TF))) > ix(P, TF) / 2):
            first_try = 1
        else:
            TF = np.zeros(0, dtype=int)
            first_try = 0
        p_sort, idx_sort = _sort_desc(P)
        cond_a = (not empty(TF)) or \
            (change_sign > 0 and ix(p_sort, 2) != 0 and ix(p_sort, 1) / ix(p_sort, 2) > 10 and
             ix(p_sort, 1) > 0.03 * rpeak_val and ix(idx_sort, 1) > ix(idx_sort, 2)) or \
            (ix(p_sort, 2) == 0 and ix(p_sort, 1) > 0.05 * rpeak_val) or \
            (change_sign > 0 and ix(p_sort, 1) > 0.05 * rpeak_val and dur_this - ix(idx_sort, 1) < 4 * s10)
        Pk = None
        if cond_a:
            if empty(TF):
                TF = np.array([mmax(P)[1]])
            if change_sign > 0 and ix(p_sort, 1) > 0.05 * rpeak_val and dur_this - ix(idx_sort, 1) < 4 * s10:
                first_try = 1
            ind_extrm = len(q_idx) - dur_this - 1 + int(TF[0])
            Pk = ix(P, TF[0])
        if ind_extrm is not None and ind_extrm > 2 * s10 and ind_extrm < len(q_idx) - 2 * s10:
            tmp = ix(data, part_idx)
            T0 = int(TF[0])
            if flag_type > 0:
                hit = find(tmp[:T0] < tmp[T0 - 1] - 0.8 * Pk, 1, "last")
            else:
                hit = find(tmp[:T0] > tmp[T0 - 1] + 0.8 * Pk, 1, "last")
            swg = T0 - hit[0] + 1 if hit.size else s10
            if ind_extrm - swg > 2 * s10 * mn(2, mx(0.5, ix(avg, p) / fs)) and \
                    swg < 1.2 * (len(q_idx) - ind_extrm + s10):
                g = mn(10, mx(0, rpeak_val / Pk - 1)) * gausswin(2 * swg + 1)
                k = rng(ind_extrm - swg, ind_extrm)
                setx(gain_sig, k, ix(gain_sig, k) + g[swg:])
            else:
                ind_extrm = None
        else:
            ind_extrm = None

        if len(q_idx) > s70:
            temp = ix(den_std, q_idx)
            thr_pq = _mean(ix(temp, rng(len(temp) - 3 * s10, len(temp)))) / 10
            hit = find(ix(temp, rng(len(temp) - 3 * s10, len(temp))) < 2 * thr_pq, 1, "last")
            ind_last = hit - 1
            if empty(ind_last):
                temp = ix(den_std, q_idx[:len(q_idx) - 2 * s10])
                thr_pq = mn(thr_pq / 2, _mean(ix(temp, rng(len(temp) - 3 * s10, len(temp)))) / 5)
                hit = find(ix(temp, rng(len(temp) - 3 * s10, len(temp))) < 2 * thr_pq, 1, "last")
                ind_last = hit - 1 if hit.size else np.array([0])
            ind_last = int(ind_last[0])
            TFd, P = _lmin(ix(temp, rng(1, len(temp) - 3 * s10 + ind_last)), "MaxNumExtrema", 1,
                           "MinProminence", thr_pq)
            drop = TFd
            if ind_extrm is None:
                ind_extrm = len(q_idx)
            if empty(drop) or (sc(drop > ind_extrm - 2 * s10) and ind_extrm < len(q_idx)) or \
                    sc(ix(temp, drop) > 5 * _mean(ix(temp, rng(1, drop[0])))) or \
                    sc(drop > len(q_idx) - 4 * s10):
                drop = 1
            else:
                d0 = int(drop[0])
                hit = find(ix(temp, rng(1, d0)) > ix(temp, d0) + 0.2 * ix(P, d0), 1, "last")
                drop = int(hit[0]) if hit.size else int(TFd[0])
            if drop == 1:
                temp = ix(den_std, q_idx)
                TFd, P = _lmax(ix(temp, rng(1, len(temp) - 5 * s10)), "MaxNumExtrema", 1,
                               "MinProminence", thr_pq)
                drop = TFd
                if empty(drop) or (sc(drop > ind_extrm - 5 * s10) and ind_extrm < len(q_idx)) or \
                        sc(drop > len(q_idx) - 7 * s10):
                    drop = 1
                else:
                    d0 = int(drop[0])
                    hit = find(ix(temp, rng(d0 + 1, len(temp))) < ix(temp, d0) - 0.8 * ix(P, d0), 1, "last")
                    drop = d0 + int(hit[0]) if hit.size else int(TFd[0])
        else:
            drop = 1
        if ind_extrm is None:
            ind_extrm = len(q_idx)
        ind_extrm = ind_extrm - drop + 1
        gain_sig = ix(gain_sig, rng(drop, len(gain_sig)))
        q_idx = ix(q_idx, rng(drop, len(q_idx)))
        L = len(q_idx)
        pw_win = gausswin(4 * mx(s70, L) + 1)
        c0 = int(np.ceil(len(pw_win) / 2))
        pw_win = pw_win[c0 - 2 * L - 1:c0 + 2 * L]
        gain_sig = gain_sig * pw_win[L + 1:2 * L + 1]
        if change_sign > 0 and first_try > 0 and drop == 1:
            q_idx = ix(q_idx, rng(1, ind_extrm))
            gain_sig = ix(gain_sig, rng(1, ind_extrm))
        blocks_on.set(p - 1, np.vstack([ix(data_r_diff, q_idx) * gain_sig, ix(den_std, q_idx) * gain_sig]))
        idx_on.set(p - 1, q_idx)
        dur_block.set(p - 1, len(q_idx))
        setx(data_r_diff, q_idx, ix(data_r_diff, q_idx) * gain_sig)
        setx(den_std, q_idx, ix(den_std, q_idx) * gain_sig)
        h = mround(len(q_idx) / 2)
        init_on_1.set(p - 1, np.vstack([ix(data_r_diff, q_idx[:h]), ix(den_std, q_idx[:h])]))
        init_on_2.set(p - 1, np.vstack([ix(data_r_diff, q_idx[h - 1:]), ix(den_std, q_idx[h - 1:])]))

    positions = {"QRSon": lsim_onoff_detection(
        blocks_on, init_on_1, init_on_2, idx_on, "qrson", "last", dur_block, index_clustering,
        num_cls, r, len(data), fs, s10, -int(np.ceil(win_qrs / 2)), None, "")}
    qrson = positions["QRSon"]

    blocks_off, idx_off = Cell(n - 2), Cell(n - 2)
    init_off_1, init_off_2 = Cell(n - 2), Cell(n - 2)
    mn_qrson = _nanmean(r - qrson)
    sample_off_search = mround(mx(s100 + 2 * s10, 3 * s100 - mn_qrson))
    for p in range(2, n):
        rp = ix(r, p)
        temp_index = rng(rp + s10, rp + mn(2 * s100, mround(ix(avg, p) / 5)))
        val_rpeak = mmax(ix(data_env, rng(rp - s70, rp + s70)))[0]
        seg = ix(data_bias, temp_index)
        if ix(max_min_r, p) < 0:
            TF, P = _lmax(seg, "MaxNumExtrema", 1, "MinProminence", 0.5 * val_rpeak)
        else:
            TF, P = _lmin(seg, "MaxNumExtrema", 1, "MinProminence", 0.5 * val_rpeak)
        if not empty(TF):
            if truth(np.abs(ix(data_bias, ix(temp_index, TF))) < 0.25 * val_rpeak):
                TF = np.zeros(0, dtype=int)
        elif sc(rp - ix(qrson, p) < s70):
            gain = linspace(1, 0.5 * mn(1, s70 / len(temp_index)), len(temp_index))
            if ix(max_min_r, p) < 0:
                TF, P = _lmax(seg * gain, "MaxNumExtrema", 1, "MinProminence", 0.25 * val_rpeak)
            else:
                TF, P = _lmin(seg * gain, "MaxNumExtrema", 1, "MinProminence", 0.25 * val_rpeak)
            if not empty(TF) and sc(np.abs(ix(data_bias, ix(temp_index, TF))) < 0.15 * val_rpeak):
                TF = np.zeros(0, dtype=int)
            else:
                P, idx_sort = _sort_desc(P)
                if not empty(TF) and sc(TF > 5 * s10):
                    TF = np.zeros(0, dtype=int)
                elif empty(TF) and sc(1.2 * ix(P, 1) > 0.25 * val_rpeak) and sc(ix(idx_sort, 1) < 4 * s10):
                    TF = np.array([ix(idx_sort, 1)])
        change_sign = 1
        if not empty(TF) and sc(np.sign(ix(data_qrs, ix(temp_index, TF))) != np.sign(ix(data_qrs, rp))):
            stop = float(ix(temp_index, TF)[0])
            change_sign = -1
        else:
            stop = rp
        this_thr = 0.1 * ix(data_r_diff, stop) + md_diff
        hit = find(ix(data_r_diff, rng(stop, stop + 2 * s100)) < this_thr, 1, "first")
        thr = hit.astype(float) if hit.size else np.zeros(0)
        thr = min2(thr, s70) if not empty(TF) else min2(thr, s100 + s70)
        if empty(thr):
            thr = s70
        thr = 2 * float(np.ravel([thr])[0])
        msq = mround((s100 + 2 * s10) * mx(1, ix(rr, p - 1) / (2 * s350)))
        msq = mx(msq, mn(thr, sample_off_search))
        msq = mn(mx(mx(s70, thr), mround(ix(avg, p) / 5)), msq)
        q_idx = rng(stop + s10, stop + msq)
        if np.any(q_idx > len(data)):
            continue
        flag_st = 0
        temp = ix(den_std, q_idx)
        if len(temp) > mn(s100, mround(ix(avg, p) / 8)) and \
                _mean(ix(temp, rng(1, 2 * s10))) < 5 * _mean(ix(temp, rng(len(temp) - 2 * s10, len(temp)))):
            a = np.polyfit(np.arange(1, len(temp) + 1), temp, 2)
            if a[0] > 0:
                drop = mround(-a[1] / (2 * a[0]))
                drop = mn(len(temp), mx(3 * s10, drop))
            else:
                flag_st = 1
                drop = len(temp)
            q_idx = ix(q_idx, rng(1, drop))
        dur_this = mround(len(q_idx) / 2)
        gain_sig = np.ones(len(q_idx))
        ind_extrm = None
        if change_sign > 0:
            rpeak_val = abs(ix(data_bias, stop))
        else:
            rpeak_val = mx(abs(ix(data_bias, stop)), abs(ix(data_bias, rp)))
        part_idx = ix(q_idx, rng(s10, dur_this))
        part = ix(data, part_idx)
        if (ix(max_min_r, p) < 0 and change_sign > 0) or (ix(max_min_r, p) > 0 and change_sign < 0):
            flag_type = 1
            TF, P = _lmax(part, "MaxNumExtrema", 1, "MinProminence", 0.1 * rpeak_val)
        else:
            flag_type = -1
            TF, P = _lmin(part, "MaxNumExtrema", 1, "MinProminence", 0.1 * rpeak_val)
        first_try = 1 if len(part) else 0  # MATLAB tests ~isempty(TF) on the logical vector
        p_sort, idx_sort = _sort_desc(P)
        cond_a = (not empty(TF)) or \
            (change_sign > 0 and ix(p_sort, 2) != 0 and ix(p_sort, 1) / ix(p_sort, 2) > 10 and
             ix(p_sort, 1) > 0.03 * rpeak_val and ix(idx_sort, 1) < ix(idx_sort, 2)) or \
            (ix(p_sort, 2) == 0 and ix(p_sort, 1) > 0.05 * rpeak_val) or \
            (change_sign > 0 and ix(p_sort, 1) > 0.05 * rpeak_val and ix(idx_sort, 1) < 4 * s10)
        Pk = None
        if cond_a:
            if empty(TF):
                TF = np.array([mmax(P)[1]])
            if change_sign > 0 and ix(p_sort, 1) > 0.05 * rpeak_val and ix(idx_sort, 1) < 4 * s10:
                first_try = 1
            ind_extrm = s10 - 1 + int(TF[0])
            Pk = ix(P, TF[0])
        if ind_extrm is not None and ind_extrm > 2 * s10 and ind_extrm < len(q_idx) - 2 * s10:
            tmp = ix(data, part_idx)
            T0 = int(TF[0])
            if flag_type > 0:
                hit = find(tmp[T0 - 1:] < tmp[T0 - 1] - 0.8 * Pk, 1, "first")
            else:
                hit = find(tmp[T0 - 1:] > tmp[T0 - 1] + 0.8 * Pk, 1, "first")
            swg = hit[0] + 1 if hit.size else s10
            if swg < 1.2 * (ind_extrm + s10):
                g = mn(5, mx(0, rpeak_val / Pk - 1)) * gausswin(2 * swg + 1)
                k = rng(ind_extrm, ind_extrm + swg)
                setx(gain_sig, k, ix(gain_sig, k) + g[:swg + 1])
            else:
                ind_extrm = None
        if ind_extrm is None:
            ind_extrm = 1
        if change_sign > 0 and first_try > 0 and flag_st == 1:
            q_idx = ix(q_idx, rng(ind_extrm, len(q_idx)))
            gain_sig = ix(gain_sig, rng(ind_extrm, len(gain_sig)))
        blocks_off.set(p - 1, np.vstack([ix(data_r_diff, q_idx) * gain_sig, ix(den_std, q_idx) * gain_sig]))
        idx_off.set(p - 1, q_idx)
        dur_block.set(p - 1, len(q_idx))
        setx(data_r_diff, q_idx, ix(data_r_diff, q_idx) * gain_sig)
        setx(den_std, q_idx, ix(den_std, q_idx) * gain_sig)
        h = mround(len(q_idx) / 2)
        init_off_1.set(p - 1, np.vstack([ix(data_r_diff, q_idx[:h]), ix(den_std, q_idx[:h])]))
        init_off_2.set(p - 1, np.vstack([ix(data_r_diff, q_idx[h - 1:]), ix(den_std, q_idx[h - 1:])]))

    positions["QRSoff"] = lsim_onoff_detection(
        blocks_off, init_off_1, init_off_2, idx_off, "qrsoff", "first", dur_block, index_clustering,
        num_cls, r, len(data), fs, s10, 0, None, "")
    if ctx["flag_post_processing"] > 0:
        positions["QRSon"] = regularize_interval(positions["QRSon"], r, index_clustering, num_cls, fs,
                                                 -1, [0.12, 0.1, 180], [120, 120], 0.1)
        positions["QRSoff"] = regularize_interval(positions["QRSoff"], r, index_clustering, num_cls,
                                                  fs, +1, [0.12, 0.1, 180], [120, 120], 0.1)
    ctx["data_bias"] = data_bias
    # TODO (docs/TODO.md, T04): see the module docstring
    ctx["ecg_qrson_index"] = qrson
    return positions, ctx


# T-wave.
QT_CURVE = np.array([168, 181, 196, 211, 225, 238, 250, 262, 274, 284, 295, 304, 313, 322, 331, 338,
                     346, 353, 360, 366, 372, 378, 383, 388, 393, 397, 401, 405, 409, 412, 415, 418,
                     421, 424, 426, 428, 431, 433, 435, 436, 438, 439, 441, 442, 443, 445, 446, 447,
                     448, 449, 449, 450, 451, 452, 452, 453, 453, 454, 454, 455, 455, 456, 456, 456,
                     457, 457, 457, 457, 458, 458, 458, 458, 458], dtype=float)
LINEAR_RR = np.arange(200, 2001, 25, dtype=float)


def _qt_prior_twave_length(p, qt_curve_cls, avg, qrson, qrsoff, fs, s10, s70):
    """T-wave search length (samples) of beat p from the cluster's QT-RR prior curve.

    The prior QT at the beat's averaged RR (piecewise-linear on LINEAR_RR, ms; extrapolated beyond it), minus the
    QRS duration, plus a guard of 20% of the QT times max(0.5, RR in s) (at least 30 ms); bounded below by 140 ms
    and above by the gap to the next QRS onset less 140 ms x RR (s).
    """
    rr_ms = 1000 * ix(avg, p) / fs
    if np.isnan(rr_ms):
        k = None
    elif rr_ms <= LINEAR_RR[0]:
        k = 0
    elif rr_ms >= LINEAR_RR[-1]:
        k = len(LINEAR_RR) - 2
    else:
        k = int(np.searchsorted(LINEAR_RR, rr_ms) - 1)
    if k is None:
        qt_ms = np.nan
    else:
        x0, x1, y0, y1 = LINEAR_RR[k], LINEAR_RR[k + 1], qt_curve_cls[k], qt_curve_cls[k + 1]
        qt_ms = y0 + (rr_ms - x0) * (y1 - y0) / (x1 - x0)
    qt_samp = mround(qt_ms * fs / 1000)
    guard = mx(mround(0.2 * mx(0.5, rr_ms / 1000) * qt_samp), 3 * s10)
    qrs_dur = ix(qrsoff, p) - ix(qrson, p)
    t_search = qt_samp - qrs_dur + guard
    return max2(2 * s70, min2(t_search, ix(qrson, p + 1) - ix(qrsoff, p) - mround(2 * s70 * (rr_ms / 1000))))


def _t_peaks(temp, s70, frac):
    """Up to two local maxima and two minima of a T segment, 70 ms apart, with prominence >= frac x its std."""
    TF_max, Pv_max = _lmax(temp, "MaxNumExtrema", 2, "MinSeparation", s70, "MinProminence", frac * _std(temp))
    TF_min, Pv_min = _lmin(temp, "MaxNumExtrema", 2, "MinSeparation", s70, "MinProminence", frac * _std(temp))
    return TF_max, Pv_max, TF_min, Pv_min


def _detrend(temp, s10):
    """Remove the straight line between the means of the first and last 20 ms of a segment."""
    return temp - linspace(_mean(ix(temp, rng(1, 2 * s10))),
                           _mean(ix(temp, rng(len(temp) - 2 * s10, len(temp)))), len(temp))


def _search_peaks(temp, s10, s70, biphasic):
    """The extrema search of detect_twave when the 0.1*std search failed: the missing polarity
    with 0.01*std (bi-phasic) or both polarities with 0.05*std."""
    def redo(t, TFa, Pa, TFi, Pi):
        if biphasic:
            if empty(TFa):
                TFa, Pa, _, _ = _t_peaks(t, s70, 0.01)
            if empty(TFi):
                _, _, TFi, Pi = _t_peaks(t, s70, 0.01)
        else:
            TFa, Pa, TFi, Pi = _t_peaks(t, s70, 0.05)
        return TFa, Pa, TFi, Pi
    return redo


def _select_pair(TF, Pv, temp):
    """P_max/P_maxU selection of the two extrema of one polarity (1-based TF; None if empty)."""
    if empty(TF):
        return np.zeros(0, dtype=int), 1e-10, 1e-12
    P = np.array(Pv, dtype=float)
    TF = [int(v) for v in np.ravel(TF)]
    if len(TF) == 1:
        Pm = ix(P, TF[0]) + abs(ix(temp, TF[0]))
        setx(P, TF[0], 0)
        PU, TFU = mmax(P)
        if PU > 0:  # the second extremum only with a positive prominence
            TF = [TF[0], TFU]
    else:
        Pm = ix(P, TF[0]) + abs(ix(temp, TF[0]))
        PU = ix(P, TF[1]) + abs(ix(temp, TF[1]))
        if Pm < PU and ix(P, TF[0]) / ix(P, TF[1]) < 4:
            TF = TF[::-1]
            Pm = ix(P, TF[0]) + abs(ix(temp, TF[0]))
            PU = ix(P, TF[1]) + abs(ix(temp, TF[1]))
    return np.array(TF, dtype=int), Pm, PU


def _t_index(p, qrson, qrsoff, avg, fs, s70, s100, s350, s10, long_curve):
    """T-wave search samples of beat p (1-based): from after the QRS offset, of a length set by the averaged RR and
    the next QRS onset, or by the QT-RR prior when `long_curve` is given."""
    if long_curve is None:
        end = min2((s350 + s100) * mx(1, ix(avg, p) / fs),
                   min2(s350 * mx(1, ix(avg, p) / (2 * s350)), ix(qrson, p + 1) - ix(qrsoff, p) - s70))
    else:
        end = _qt_prior_twave_length(p, long_curve, avg, qrson, qrsoff, fs, s10, s70)
    return rng(ix(qrsoff, p) + 1, ix(qrsoff, p) + end)


def detect_twave(ctx, positions, long=False):
    """T-wave peak, onset and offset of every beat (LSIM on/off decoding around the T extrema); `long` uses the
    QT-RR prior of compute_qt_rr_prior for the search window. Returns the updated positions (1-based)."""
    data, fs, r = ctx["data"], ctx["fs"], ctx["ecg_rpeaks_index"]
    data_bias, qrson = ctx["data_bias"], ctx["ecg_qrson_index"]
    s10, s70, s100 = ctx["sample_10ms"], ctx["sample_70ms"], ctx["sample_100ms"]
    s250, s350 = ctx["sample_250ms"], ctx["sample_350ms"]
    win_T, avg = ctx["win_sample_T"], ctx["avg_intervals_ecg"]
    index_clustering, num_cls = ctx["index_clustering"], ctx["num_cls"]
    shape = ctx["twave_shape"]
    bi_shape = shape == "bi-phasic"
    n = len(r)
    qrsoff = positions["QRSoff"]

    curves = None
    if long:
        prior = compute_qt_rr_prior(
            data_bias, r - 1, qrson - 1, qrsoff - 1, ctx["beat_quality_twave"], avg,
            ctx["rr_intervals_ecg"], np.column_stack([index_clustering[:, 0] - 1, index_clustering[:, 1]]),
            num_cls, fs, win_T)
        curves = []
        for c in range(len(num_cls)):
            k = mmin(np.abs(LINEAR_RR - prior[c]["median_RR"]))[1]
            curves.append(prior[c]["median_QT"] / QT_CURVE[k - 1] * QT_CURVE)

    Tw = data_bias.copy()
    for p in range(2, n):
        q = rng(ix(qrson, p), ix(qrsoff, p))
        setx(Tw, q, linspace(ix(Tw, ix(q, 1)), ix(Tw, ix(q, len(q))), len(q)))
    Tw = lp_filter_zero_phase(Tw, 10 / fs)
    data_length = len(Tw)

    T_peaks = np.full(n, np.nan)
    before_peak = np.full(n, np.nan)
    after_peak = np.full(n, np.nan)
    biphasic_shape = np.full(n, np.nan)
    T_type = [None] * n
    T_peaks_cls_samples = np.full(len(num_cls), np.nan)
    avg_cls, T_type_cls = Cell(), Cell()
    before_cls, after_cls, first_maxpeak, biph_cls, T_peaks_cls = Grow(), Grow(), Grow(), Grow(), Grow()
    T_index_cell = Cell()

    for ci, c in enumerate(num_cls):
        cnum = ci + 1
        curve = curves[ci] if long else None
        ind_c = _cluster_rows(index_clustering, c)
        beats = np.full((len(ind_c), 2 * s350), np.nan)
        samples = np.zeros(len(ind_c))
        for k, i in enumerate(ind_c):
            p = int(i) + 1
            t_idx = _t_index(p, qrson, qrsoff, avg, fs, s70, s100, s350, s10, curve)
            if np.any(t_idx > len(data)):
                continue
            if len(t_idx) < 2 * s70:
                t_idx = rng(ix(qrsoff, p) + 1, ix(qrsoff, p) + s250)
            elif len(t_idx) > 2 * s350:
                t_idx = ix(t_idx, rng(1, 2 * s350))
            temp = ix(Tw, t_idx)
            beats[k, :len(temp)] = temp
            samples[k] = len(temp)
        ncol = mround(_mean(samples))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            avg_tw = np.nanmean(beats[:, :ncol], axis=0)
        sm = movmean(avg_tw, [s10, s10])
        sm = fillmissing(sm, "nearest")
        avg_cls.set(cnum, sm)
        temp = ix(sm, rng(3 * s10 + 1, len(sm)))
        T_peaks_cls_samples[ci] = mround(_mean(samples))
        TF_max, Pv_max, TF_min, Pv_min = _t_peaks(temp, s70, 0.1)
        redo = _search_peaks(temp, s10, s70, bi_shape)
        cond_Tpeak = 0
        if (empty(TF_max) and empty(TF_min)) or (bi_shape and (empty(TF_max) or empty(TF_min))):
            cond_Tpeak = 1
            TF_max, Pv_max, TF_min, Pv_min = redo(temp, TF_max, Pv_max, TF_min, Pv_min)
        if (empty(TF_max) and empty(TF_min)) or (bi_shape and (empty(TF_max) or empty(TF_min))):
            cond_Tpeak = 2
            temp = _detrend(temp, s10)
            TF_max, Pv_max, TF_min, Pv_min = redo(temp, TF_max, Pv_max, TF_min, Pv_min)
        max_size = fs
        if not empty(TF_max) and not empty(TF_min):
            thr = 3 * s100
            P_max, ind_max = mmax(Pv_max)
            P_min, ind_min = mmax(Pv_min)
            if mx(P_max / P_min, P_min / P_max) < 4 and not bi_shape and (ind_max < thr or ind_min < thr):
                if np.any(TF_max > thr) or np.any(TF_min > thr):
                    max_size = mmax(np.r_[TF_max, TF_min])[0] + 5 * s10
                Pv_max, Pv_min = np.array(Pv_max, dtype=float), np.array(Pv_min, dtype=float)
                if P_max / P_min < 1.2:
                    setx(Pv_max, TF_max[TF_max > thr], 0)
                    TF_max = TF_max[~(TF_max > thr)]
                elif P_min / P_max < 1.2:
                    setx(Pv_min, TF_min[TF_min > thr], 0)
                    TF_min = TF_min[~(TF_min > thr)]
                P_max, ind_max = mmax(Pv_max)
                P_min, ind_min = mmax(Pv_min)
                sd = _std(temp)
                if ind_min - ind_max > 0:
                    level_thr = (_mean(ix(temp, rng(1, ind_max))) - _mean(ix(temp, rng(ind_min, len(temp))))) / sd
                else:
                    level_thr = (_mean(ix(temp, rng(ind_max, len(temp)))) - _mean(ix(temp, rng(1, ind_min)))) / sd
                ratio = mx(P_max / P_min, P_min / P_max)
                if not empty(TF_max) and not empty(TF_min) and \
                        (ratio >= 1.5 or mx(P_max, P_min) < 0.75 * sd or level_thr > 1.25) and ratio < 3:
                    big = mx(ind_min, ind_max)
                    if (level_thr > 1.75 or abs(ind_min - ind_max) / mn(TF_max.min(), TF_min.min()) > 1 or
                            big > 0.9 * thr) and (big > 0.75 * thr or abs(ind_min - ind_max) > s100) and \
                            big > 0.7 * thr:
                        if ind_min - ind_max > 0 and (P_min / P_max < 1.2 or P_min < 0.75 * sd or
                                                      level_thr > 1.75) and P_min / P_max < 2:
                            max_size = mround(mx(0.75 * thr, ind_min, ind_max) + 5 * s10)
                            setx(Pv_min, ind_min, 0)
                            TF_min = TF_min[TF_min != ind_min]
                        elif ind_max - ind_min > 0 and (P_max / P_min < 1.2 or P_max < 0.75 * sd or
                                                        level_thr > 1.75) and P_max / P_min < 2:
                            max_size = mround(mx(0.75 * thr, ind_min, ind_max) + 5 * s10)
                            setx(Pv_max, ind_max, 0)
                            TF_max = TF_max[TF_max != ind_max]
        temp = _detrend(temp, s10) / 100
        TF_max, P_max, P_maxU = _select_pair(TF_max, Pv_max, temp)
        TF_max = 3 * s10 + TF_max
        TF_min, P_min, P_minU = _select_pair(TF_min, Pv_min, temp)
        TF_min = 3 * s10 + TF_min
        ratio = mx(P_max / P_min, P_min / P_max)
        if bi_shape or (shape == "none" and not empty(TF_max) and not empty(TF_min)
                        and mx(ix(TF_min, 1), ix(TF_max, 1)) < s350 and
                        ((ratio < 2 and abs(ix(TF_min, 1) - ix(TF_max, 1)) < s100 + 5 * s10) or
                         (ratio < 3 and abs(ix(TF_min, 1) - ix(TF_max, 1)) < s100 + 2 * s10) or
                         ((ratio < 4 and abs(ix(TF_min, 1) - ix(TF_max, 1)) < s100) and
                          ((P_max > 1e-10 or P_min > 1e-10) and mn(P_min, P_max) / mx(P_minU, P_maxU) > 10)))):
            T_type_cls.set(cnum, "bi-phasic")
            before_cls.set(cnum, mn(ix(TF_min, 1), ix(TF_max, 1)))
            after_cls.set(cnum, mx(ix(TF_min, 1), ix(TF_max, 1)))
            first_maxpeak.set(cnum, ix(TF_min, 1) - ix(TF_max, 1))
            if P_min / P_max > 1 or (P_min / P_max >= 0.99 and ix(TF_min, 1) > ix(TF_max, 1)):
                biph_cls.set(cnum, 1)
                T_peaks_cls.set(cnum, ix(TF_min, 1))
            else:
                biph_cls.set(cnum, 2)
                T_peaks_cls.set(cnum, ix(TF_max, 1))
        elif (shape == "none" and P_min / P_max > 3) or shape == "min":
            T_type_cls.set(cnum, "min")
            before_cls.set(cnum, ix(TF_min, 1))
            after_cls.set(cnum, ix(TF_min, 1))
            T_peaks_cls.set(cnum, ix(TF_min, 1))
        elif (shape == "none" and P_max / P_min > 3) or shape == "max":
            T_type_cls.set(cnum, "max")
            before_cls.set(cnum, ix(TF_max, 1))
            after_cls.set(cnum, ix(TF_max, 1))
            T_peaks_cls.set(cnum, ix(TF_max, 1))
        elif len(TF_max) > 1 and P_max / P_min > 2 and (ix(TF_max, 2) > ix(TF_max, 1) and
                                                       ix(TF_max, 2) > ix(TF_min, 1) and ix(TF_max, 1) < ix(TF_min, 1)):
            T_type_cls.set(cnum, "Umax")
            before_cls.set(cnum, ix(TF_max, 1))
            after_cls.set(cnum, ix(TF_max, 1))
            T_peaks_cls.set(cnum, ix(TF_max, 1))
            biph_cls.set(cnum, mround(mx(mn(T_peaks_cls_samples[ci], s350), (ix(TF_max, 2) + 2 * ix(TF_min, 1)) / 3)))
        elif len(TF_min) > 1 and P_min / P_max > 2 and (ix(TF_min, 2) > ix(TF_max, 1) and
                                                       ix(TF_min, 2) > ix(TF_min, 1) and ix(TF_max, 1) > ix(TF_min, 1)):
            T_type_cls.set(cnum, "Umin")
            before_cls.set(cnum, ix(TF_min, 1))
            after_cls.set(cnum, ix(TF_min, 1))
            T_peaks_cls.set(cnum, ix(TF_min, 1))
            biph_cls.set(cnum, mround(mx(mn(T_peaks_cls_samples[ci], s350), (ix(TF_min, 2) + 2 * ix(TF_max, 1)) / 3)))
        else:
            if P_max / P_min >= 1:
                T_type_cls.set(cnum, "Nmax")
                before_cls.set(cnum, ix(TF_max, 1))
                after_cls.set(cnum, ix(TF_max, 1))
                T_peaks_cls.set(cnum, ix(TF_max, 1))
                biph_cls.set(cnum, s350)
            elif P_min / P_max > 1:
                T_type_cls.set(cnum, "Nmin")
                before_cls.set(cnum, ix(TF_min, 1))
                after_cls.set(cnum, ix(TF_min, 1))
                T_peaks_cls.set(cnum, ix(TF_min, 1))
                biph_cls.set(cnum, s350)
        T_type_cls.get(cnum)  # MATLAB reads T_type_cls{c} here (error if never assigned)
        cls_type = T_type_cls.get(cnum)
        cls_bi = cls_type == "bi-phasic"

        for i in ind_c:
            p = int(i) + 1
            t_idx = _t_index(p, qrson, qrsoff, avg, fs, s70, s100, s350, s10, curve)
            if np.any(t_idx > len(data)):
                continue
            if len(t_idx) < 2 * s70 and ix(avg, p) / fs > 0.5:
                t_idx = rng(ix(qrsoff, p) + 1, ix(qrsoff, p) + s250)
            elif len(t_idx) > 2 * s350:
                t_idx = ix(t_idx, rng(1, 2 * s350))
            elif len(t_idx) > max_size:
                t_idx = ix(t_idx, rng(1, max_size))
            counter = 1
            T_minL = None
            while counter < 8:
                try:
                    if counter > 1:
                        t_idx = rng(ix(t_idx, 1), ix(t_idx, 1) + T_minL - 1)
                    temp = ix(Tw, ix(t_idx, rng(3 * s10 + 1, len(t_idx))))
                    TFa, Pa, TFi, Pi = np.zeros(0, dtype=int), None, np.zeros(0, dtype=int), None
                    if cond_Tpeak == 0:
                        TFa, Pa, TFi, Pi = _t_peaks(temp, s70, 0.1)
                    redo = _search_peaks(temp, s10, s70, cls_bi)
                    if cond_Tpeak == 1 or (empty(TFa) and empty(TFi)) or ((empty(TFa) or empty(TFi)) and cls_bi):
                        TFa, Pa, TFi, Pi = redo(temp, TFa, Pa, TFi, Pi)
                    if cond_Tpeak == 2 or (empty(TFa) and empty(TFi)) or ((empty(TFa) or empty(TFi)) and cls_bi):
                        temp = _detrend(temp, s10)
                        TFa, Pa, TFi, Pi = redo(temp, TFa, Pa, TFi, Pi)
                    temp = _detrend(temp, s10) / 100
                    TFa, _, _ = _select_pair(TFa, Pa, temp)
                    TFa = 3 * s10 + TFa
                    TFi, _, _ = _select_pair(TFi, Pi, temp)
                    TFi = 3 * s10 + TFi
                    if cls_type == "max":
                        T_type[p - 1] = "max"
                        before_peak[p - 1] = ix(TFa, 1)
                        after_peak[p - 1] = ix(TFa, 1)
                        T_peaks[p - 1] = ix(t_idx, ix(TFa, 1))
                    elif cls_type == "min":
                        T_type[p - 1] = "min"
                        before_peak[p - 1] = ix(TFi, 1)
                        after_peak[p - 1] = ix(TFi, 1)
                        T_peaks[p - 1] = ix(t_idx, ix(TFi, 1))
                    elif cls_bi:
                        T_type[p - 1] = "bi-phasic"
                        before_peak[p - 1] = mn(ix(TFi, 1), ix(TFa, 1))
                        after_peak[p - 1] = mx(ix(TFi, 1), ix(TFa, 1))
                        if biph_cls.get(cnum) == 1:
                            biphasic_shape[p - 1] = 1
                            T_peaks[p - 1] = ix(t_idx, ix(TFi, 1))
                        else:
                            biphasic_shape[p - 1] = 2
                            T_peaks[p - 1] = ix(t_idx, ix(TFa, 1))
                    elif cls_type == "Umax":
                        T_type[p - 1] = "Umax"
                        before_peak[p - 1] = ix(TFa, 1)
                        after_peak[p - 1] = ix(TFa, 1)
                        T_peaks[p - 1] = ix(t_idx, ix(TFa, 1))
                        biphasic_shape[p - 1] = mround(mx(mn(len(t_idx), s350), (ix(TFa, 2) + 2 * ix(TFi, 1)) / 3))
                    elif cls_type == "Umin":
                        T_type[p - 1] = "Umin"
                        before_peak[p - 1] = ix(TFi, 1)
                        after_peak[p - 1] = ix(TFi, 1)
                        T_peaks[p - 1] = ix(t_idx, ix(TFi, 1))
                        biphasic_shape[p - 1] = mround(mx(mn(len(t_idx), s350), (ix(TFi, 2) + 2 * ix(TFa, 1)) / 3))
                    elif cls_type == "Nmax":
                        T_type[p - 1] = "Nmax"
                        before_peak[p - 1] = ix(TFa, 1)
                        after_peak[p - 1] = ix(TFa, 1)
                        T_peaks[p - 1] = ix(t_idx, ix(TFa, 1))
                        biphasic_shape[p - 1] = s350
                    elif cls_type == "Nmin":
                        T_type[p - 1] = "Nmin"
                        before_peak[p - 1] = ix(TFi, 1)
                        after_peak[p - 1] = ix(TFi, 1)
                        T_peaks[p - 1] = ix(t_idx, ix(TFi, 1))
                        biphasic_shape[p - 1] = s350
                    T_index_cell.set(p, t_idx)
                    break
                except Exception:  # noqa: BLE001 (MATLAB catch)
                    tw_c = avg_cls.get(cnum)
                    t0 = ix(t_idx, 1)
                    T_minL = mx(1, mn(data_length - t0 + 1, len(tw_c)))
                    k = rng(t0, t0 + T_minL - 1)
                    setx(Tw, k, (ix(Tw, k) + counter * ix(tw_c, rng(1, T_minL))) / (1 + counter))
                    counter += 1
                    if counter == 7:
                        setx(Tw, k, ix(tw_c, rng(1, T_minL)))
                    if counter == 8:
                        t_idx = rng(t0, t0 + T_minL - 1)
                        fb = mround(T_peaks_cls.get(cnum))
                        if not np.isfinite(fb):
                            fb = mround(T_minL / 2)
                        fb = mn(T_minL, mx(1, fb))
                        fb_b = mround(before_cls.get(cnum))
                        fb_a = mround(after_cls.get(cnum))
                        if not np.isfinite(fb_b):
                            fb_b = fb
                        if not np.isfinite(fb_a):
                            fb_a = fb
                        T_type[p - 1] = T_type_cls.get(cnum)
                        before_peak[p - 1] = mn(T_minL, mx(1, fb_b))
                        after_peak[p - 1] = mn(T_minL, mx(1, fb_a))
                        biphasic_shape[p - 1] = biph_cls.get(cnum)
                        T_peaks[p - 1] = ix(t_idx, fb)
                        T_index_cell.set(p, t_idx)
                        break

    t_prior = select_time_prior(_mov(movstd, Tw, 3 * win_T), ctx["time_prior_mode"])
    T_ndiff = t_prior * np.abs(_ndiff(Tw, win_T)) / 2
    T_std = t_prior * _mov(movstd, Tw, win_T)
    before_peak = mround(before_peak)
    after_peak = mround(after_peak)

    blocks_on, idx_on, init_on_1, init_on_2 = Cell(n - 2), Cell(n - 2), Cell(n - 2), Cell(n - 2)
    blocks_off, idx_off, init_off_1, init_off_2 = Cell(n - 2), Cell(n - 2), Cell(n - 2), Cell(n - 2)
    for p in range(2, n):
        if np.isnan(after_peak[p - 1]):
            after_peak[p - 1] = 1
        t_idx = T_index_cell.get(p)
        t_idx = np.zeros(0) if t_idx is None else t_idx
        if np.any(t_idx > len(data)):
            continue
        if len(t_idx) < 2 * s70:
            t_idx = rng(ix(qrsoff, p) + 1, ix(qrsoff, p) + s250)
        T_dur = len(t_idx)
        tt = T_type[p - 1]
        if contains(tt, "max") or contains(tt, "min") or contains(tt, "bi-phasic"):
            pass
        elif contains(tt, "Umax") or contains(tt, "Umin"):
            t_idx = ix(t_idx, rng(1, mn(T_dur, mx(after_peak[p - 1] + s70, biphasic_shape[p - 1]))))
        bp = before_peak[p - 1]
        try:
            bT = ix(t_idx, rng(1, bp - s10))
        except Exception:  # noqa: BLE001 (MATLAB catch)
            bT = ix(t_idx, rng(1, bp / 2))
        dur = int(np.ceil(len(bT) / 3))
        thr_ST = np.atleast_1d(mmax(ix(T_std, ix(bT, rng(2 * dur, len(bT)))))[0]) / 2
        hit = find(ix(T_std, bT) < thr_ST, 1, "first") if thr_ST.size else np.zeros(0, dtype=int)
        drop = min2(dur, hit)
        drop = s10 if empty(drop) else int(np.ravel([drop])[0])
        bT = ix(bT, rng(drop, len(bT)))
        blocks_on.set(p - 1, np.vstack([ix(T_ndiff, bT), ix(T_std, bT)]))
        idx_on.set(p - 1, bT)
        dur = int(np.ceil(len(bT) / 3))
        init_on_1.set(p - 1, np.vstack([ix(T_ndiff, ix(bT, rng(1, dur))), ix(T_std, ix(bT, rng(1, dur)))]))
        init_on_2.set(p - 1, np.vstack([ix(T_ndiff, ix(bT, rng(dur, len(bT)))),
                                        ix(T_std, ix(bT, rng(dur, len(bT))))]))
        ap = after_peak[p - 1]
        aT = ix(t_idx, rng(ap + win_T, len(t_idx)))
        if empty(aT):
            aT = ix(t_idx, rng(np.ceil(bp / 2), len(t_idx)))
        elif len(aT) < 2 * s10:
            aT = ix(t_idx, rng(ap, len(t_idx)))
        temp = ix(T_std, aT)
        if len(temp) > 5 * s10:
            thr_tp = _mean(ix(temp, rng(1, 3 * s10))) / 5
            TF, _ = _lmin(ix(temp, rng(3 * s10 + 1, len(temp))), "MaxNumExtrema", 1, "MinProminence", thr_tp)
            ind = 3 * s10 + TF
            TF2 = None
            if not empty(ind) and sc(mmax(ix(temp, rng(ind[0], len(temp))))[0] > 3 * ix(temp, ind[0])) and \
                    sc(mmax(ix(temp, rng(ind[0], len(temp))))[0] > 2 * thr_tp):
                ind = np.zeros(0, dtype=int)
            elif not empty(ind):
                TF2, _ = _lmin(ix(Tw, aT), "MaxNumExtrema", 1)
                if not empty(TF2):
                    ind = np.array([mx(ind[0], mn(len(aT), TF2[0] + 5 * s10))])
                else:
                    ind = np.zeros(0, dtype=int)
            if empty(ind):
                ind = len(temp)
            else:
                i0 = int(ind[0])
                hit = find(ix(temp, rng(i0 + 1, len(temp))) > 1.2 * ix(temp, i0), 1, "first")
                if empty(hit):
                    ind = mn(len(aT), int(TF2[0]) + 5 * s10)
                else:
                    ind = i0 + int(hit[0])
            aT = ix(aT, rng(1, ind))
        L = len(aT)
        pw_win = gausswin(4 * mx(s70, L) + 1)
        c0 = int(np.ceil(len(pw_win) / 2))
        pw_win = pw_win[c0 - 2 * L - 1:c0 + 2 * L]
        gain = pw_win[2 * L:3 * L]
        blocks_off.set(p - 1, np.vstack([ix(T_ndiff, aT) * gain, ix(T_std, aT) * gain]))
        idx_off.set(p - 1, aT)
        setx(T_ndiff, aT, ix(T_ndiff, aT) * gain)
        setx(T_std, aT, ix(T_std, aT) * gain)
        dur = int(np.ceil(L / 2))
        init_off_1.set(p - 1, np.vstack([ix(T_ndiff, ix(aT, rng(1, dur))), ix(T_std, ix(aT, rng(1, dur)))]))
        init_off_2.set(p - 1, np.vstack([ix(T_ndiff, ix(aT, rng(dur, L))), ix(T_std, ix(aT, rng(dur, L)))]))

    if ix(T_peaks, 2) - ix(r, 2) + ix(r, 1) > 0:
        T_peaks[0] = ix(T_peaks, 2) - ix(r, 2) + ix(r, 1)
    if ix(T_peaks, n - 1) - ix(r, n - 1) + ix(r, n) <= len(data):
        T_peaks[n - 1] = ix(T_peaks, n - 1) - ix(r, n - 1) + ix(r, n)
    positions["T"] = T_peaks
    post = ctx["flag_post_processing"] > 0
    if post:
        positions["T"] = regularize_interval(positions["T"], r, index_clustering, num_cls, fs, +1,
                                             [0.20, 0.15, 60], [30, 30], 0.1)
    positions["Ton"] = lsim_onoff_detection(blocks_on, init_on_1, init_on_2, idx_on, "on", "first", None,
                                            index_clustering, num_cls, r, len(data), fs, s10,
                                            -int(np.ceil(win_T / 4)), None, "")
    positions["Toff"] = lsim_onoff_detection(blocks_off, init_off_1, init_off_2, idx_off, "off", "first", None,
                                             index_clustering, num_cls, r, len(data), fs, s10,
                                             -int(np.ceil(win_T / 4)), None, "")
    if post:
        positions["Ton"] = regularize_interval(positions["Ton"], r, index_clustering, num_cls, fs, +1,
                                               [0.20, 0.15, 60], [30, 30], 0.1)
        positions["Toff"] = regularize_interval(positions["Toff"], r, index_clustering, num_cls, fs, +1,
                                                [0.20, 0.15, 60], [30, 30], 0.1)
    return positions


# P-wave.
def _p_back(qrson_p, toff_prev, rr_prev, s10, s70, s100, s250, wide=False):
    """Length (samples) of the P-wave search before the QRS onset: the gap from the previous T end (+10 ms) to
    the QRS onset, at most 500 ms (`wide`: also at most max(0.4 RR, min(250 ms, 0.3 RR))); 100 ms when 70 ms or
    less is left."""
    gap = qrson_p - toff_prev - s10
    if wide:
        tb = mn(2 * s250, mx(mn(gap, np.floor(0.4 * rr_prev)), mn(s250, np.floor(0.3 * rr_prev))))
    else:
        tb = mn(2 * s250, mx(gap, mn(s250, np.floor(0.3 * rr_prev))))
    tb = mn(gap, tb)
    return s100 if tb <= s70 else tb


def _pair_p(TF, P, n_idx):
    """P-wave extrema selection of detect_pwave (TF 1-based; P already weighted)."""
    P = np.array(P, dtype=float)
    if not empty(TF):
        TF = [int(v) for v in TF]
        if len(TF) == 1:
            Pm = ix(P, TF[0])
            setx(P, TF[0], 0)
            PU, TFU = mmax(P)
            TF = [TF[0], TFU]
        else:
            Pm, PU = ix(P, TF[0]), ix(P, TF[1])
            if Pm < PU:
                TF = TF[::-1]
                Pm, PU = ix(P, TF[0]), ix(P, TF[1])
        return np.array(TF), Pm, PU
    return np.array([int(np.ceil(n_idx / 2))]), 1e-10, 1e-12


def _smooth_cluster_blocks(blocks, blocks_std, rows, k):
    """Moving mean across the beats (rows) of a noisy cluster, in place.

    The window k runs along the beats (MATLAB dim 1), so a one-beat cluster is unchanged; before
    2026 MATLAB's default dimension smoothed a single beat's row along
    its samples instead.
    """
    blocks[rows] = movmean(blocks[rows], k, 1)
    blocks_std[rows] = movmean(blocks_std[rows], k, 1)


def detect_pwave(ctx, positions):
    """P-wave peak, onset and offset of every beat (LSIM on/off decoding around the P extrema) and the P score of
    each beat. With flag_prune_P, the P waves whose score is below a threshold are removed: the P scores are split in
    two by fuzzy c-means and the threshold is the mean - 3 std of the higher class, clipped to [0.5, 0.65]. Also
    stores the beat quality and SNR. Returns the updated positions (1-based)."""
    data, fs, r = ctx["data"], ctx["fs"], ctx["ecg_rpeaks_index"]
    data_bias, qrson = ctx["data_bias"], ctx["ecg_qrson_index"]
    s10, s70, s100, s250 = ctx["sample_10ms"], ctx["sample_70ms"], ctx["sample_100ms"], ctx["sample_250ms"]
    win_P, rr = ctx["win_sample_P"], ctx["rr_intervals_ecg"]
    index_clustering, num_cls = ctx["index_clustering"], ctx["num_cls"]
    n = len(r)
    toff = positions["Toff"]

    def p_index(p, wide=False, end_offset=s10):
        tb = _p_back(ix(qrson, p), ix(toff, p - 1), ix(rr, p - 1), s10, s70, s100, s250, wide)
        return rng(ix(qrson, p) - tb, ix(qrson, p) - end_offset)

    nP = np.full(len(data), np.nan)
    for p in range(2, n):
        pi = p_index(p)
        if np.any(pi < 1) or np.any(pi > len(data)):
            continue
        setx(nP, pi, ix(data_bias, pi))
    nP = fillmissing(nP, "linear")
    nP = lp_filter_zero_phase(nP, 20 / fs)
    prior = select_time_prior(_mov(movstd, nP, 3 * win_P), ctx["time_prior_mode"])
    P_diff = prior * np.abs(_ndiff(nP, win_P)) / 2
    P_std = prior * _mov(movstd, nP, win_P)

    max_idx, max_val = np.full(n - 2, np.nan), np.full(n - 2, np.nan)
    min_idx, min_val = np.full(n - 2, np.nan), np.full(n - 2, np.nan)
    blocks = np.zeros((n - 2, 2 * s250))
    blocks_std = np.zeros((n - 2, 2 * s250))
    for p in range(2, n):
        pi = p_index(p)
        if np.any(pi < 1) or np.any(pi > len(data)):
            continue
        tp = rng(ix(qrson, p) - 2 * s250 - s10 + 1, ix(qrson, p) - s10)
        tp = tp[~(tp < 1)]
        blocks[p - 2, blocks.shape[1] - len(tp):] = ix(P_diff, tp)
        blocks_std[p - 2, blocks.shape[1] - len(tp):] = ix(P_std, tp)
        pi = pi[::-1]
        TF, P = _lmax(ix(nP, pi), "MaxNumExtrema", 1)
        if not empty(TF):
            max_idx[p - 2] = TF[0]
            max_val[p - 2] = ix(P, TF[0])
        TF, P = _lmin(ix(nP, pi), "MaxNumExtrema", 1)
        if not empty(TF):
            min_idx[p - 2] = TF[0]
            min_val[p - 2] = ix(P, TF[0])

    noisy = Grow([0])
    for ci, c in enumerate(num_cls):
        ind_c = _cluster_rows(index_clustering, c)
        std_index = max_idx if abs(_nanmean(max_val[ind_c - 1])) > abs(_nanmean(min_val[ind_c - 1])) else min_idx
        # TODO (docs/TODO.md, T06): see the module docstring
        mn_std = _nanmean(movstd(std_index, [60, 60]))
        if mn_std > s10:
            noisy.set(ci + 1, 1)
            _smooth_cluster_blocks(blocks, blocks_std, ind_c - 1, [30, 30])
        else:
            noisy.set(ci + 1, 0)
    for p in range(2, n):
        pi = p_index(p)
        if np.any(pi < 1) or np.any(pi > len(data)):
            continue
        setx(P_diff, pi, blocks[p - 2, blocks.shape[1] - len(pi):])
        setx(P_std, pi, blocks_std[p - 2, blocks.shape[1] - len(pi):])

    P_peaks = np.full(n, np.nan)
    Pbefore = np.full(n, np.nan)
    Pafter = np.full(n, np.nan)
    P_type = [None] * n
    P_type[0] = P_type[-1] = "x"
    for p in range(2, n):
        pi = p_index(p, wide=True, end_offset=0)
        if np.any(pi > len(data)):
            continue
        if len(pi) < 2 * s10:
            pi = rng(ix(qrson, p) - s100 - s70, ix(qrson, p))
        gain = linspace(1, 0.5, len(pi))
        pi = pi[::-1]
        TF, P = _lmax(ix(nP, pi), "MaxNumExtrema", 2, "MinSeparation", s10)
        TFa, Pm_a, _ = _pair_p(TF, P * gain, len(pi))
        TF, P = _lmin(ix(nP, pi), "MaxNumExtrema", 2, "MinSeparation", s10)
        TFi, Pm_i, _ = _pair_p(TF, P * gain, len(pi))
        if Pm_a / Pm_i >= 1:
            P_type[p - 1] = "max"
            Pbefore[p - 1] = Pafter[p - 1] = TFa[0]
            P_peaks[p - 1] = ix(pi, TFa[0])
        elif Pm_i / Pm_a > 1:
            P_type[p - 1] = "min"
            Pbefore[p - 1] = Pafter[p - 1] = TFi[0]
            P_peaks[p - 1] = ix(pi, TFi[0])

    off_b, off_idx, off_1, off_2 = Cell(n - 2), Cell(n - 2), Cell(n - 2), Cell(n - 2)
    on_b, on_idx, on_1, on_2 = Cell(n - 2), Cell(n - 2), Cell(n - 2), Cell(n - 2)
    for p in range(2, n):
        if np.isnan(Pafter[p - 1]):
            Pafter[p - 1] = 1
        pi = p_index(p, end_offset=0)
        if np.any(pi > len(data)):
            continue
        if len(pi) < 2 * s10:
            pi = rng(ix(qrson, p) - s100 - s70, ix(qrson, p))
        pi = pi[::-1]
        T_dur = len(pi)
        pb, pa = Pbefore[p - 1], Pafter[p - 1]
        if contains(P_type[p - 1], "max") or contains(P_type[p - 1], "min"):
            P_peaks[p - 1] = ix(pi, mn(T_dur, pb))
        try:
            if pb > 4 * s10:
                bP = ix(pi, rng(1, pb - 2 * s10))
            elif pb > 3 * s10:
                bP = ix(pi, rng(1, pb - s10))
            else:
                bP = ix(pi, rng(1, pb))
        except Exception:  # noqa: BLE001 (MATLAB catch)
            bP = ix(pi, rng(1, mround(pb / 2)))
        dur = int(np.ceil(len(bP) / 3))
        thr = np.atleast_1d(mmax(ix(P_std, ix(bP, rng(2 * dur, len(bP)))))[0]) / 5
        hit = find(ix(P_std, bP) < thr, 1, "first") if thr.size else np.zeros(0, dtype=int)
        drop = min2(dur, hit)
        drop = 1 if empty(drop) else int(np.ravel([drop])[0])
        bP = ix(bP, rng(drop, len(bP)))
        off_b.set(p - 1, np.vstack([ix(P_diff, bP), ix(P_std, bP)]))
        off_idx.set(p - 1, bP)
        dur = int(np.ceil(len(bP) / 3))
        off_1.set(p - 1, np.vstack([ix(P_diff, ix(bP, rng(1, dur))), ix(P_std, ix(bP, rng(1, dur)))]))
        off_2.set(p - 1, np.vstack([ix(P_diff, ix(bP, rng(dur, len(bP)))), ix(P_std, ix(bP, rng(dur, len(bP))))]))
        if len(pi) - pb > 3 * s10:
            aP = ix(pi, rng(pa + s10, len(pi)))
        else:
            aP = ix(pi, rng(pa, len(pi)))
        if empty(aP):
            aP = ix(pi, rng(np.ceil(pb / 2), len(pi)))
        elif len(aP) < 2 * s10:
            aP = ix(pi, rng(pa - s10, len(pi)))
        temp = ix(P_std, aP)
        if len(temp) > 5 * s10:
            thr_tp = _mean(ix(temp, rng(1, 2 * s10))) / 10
            TF, _ = _lmin(ix(temp, rng(2 * s10 + 1, len(temp))), "MaxNumExtrema", 1, "MinProminence", thr_tp)
            ind = 2 * s10 + TF
            if empty(ind):
                ind = len(temp)
            else:
                i0 = int(ind[0])
                hit = find(ix(temp, rng(i0 + 1, len(temp))) > 1.2 * ix(temp, i0), 1, "first")
                ind = i0 + int(hit[0]) if hit.size else int(2 * s10 + TF[0])
            aP = ix(aP, rng(1, ind))
        L = len(aP)
        pw_win = gausswin(4 * mx(s70, L) + 1)
        c0 = int(np.ceil(len(pw_win) / 2))
        pw_win = pw_win[c0 - 2 * L - 1:c0 + 2 * L]
        g = pw_win[2 * L:3 * L]
        on_b.set(p - 1, np.vstack([ix(P_diff, aP) * g, ix(P_std, aP) * g]))
        on_idx.set(p - 1, aP)
        setx(P_diff, aP, ix(P_diff, aP) * g)
        setx(P_std, aP, ix(P_std, aP) * g)
        dur = int(np.ceil(L / 2))
        on_1.set(p - 1, np.vstack([ix(P_diff, ix(aP, rng(1, dur))), ix(P_std, ix(aP, rng(1, dur)))]))
        on_2.set(p - 1, np.vstack([ix(P_diff, ix(aP, rng(dur, L))), ix(P_std, ix(aP, rng(dur, L)))]))

    if ix(P_peaks, 2) - ix(r, 2) + ix(r, 1) > 0:
        P_peaks[0] = ix(P_peaks, 2) - ix(r, 2) + ix(r, 1)
    if ix(P_peaks, n - 1) - ix(r, n - 1) + ix(r, n) <= len(data):
        P_peaks[n - 1] = ix(P_peaks, n - 1) - ix(r, n - 1) + ix(r, n)
    positions["P"] = P_peaks
    post = ctx["flag_post_processing"] > 0
    if post:
        positions["P"] = regularize_interval(positions["P"], r, index_clustering, num_cls, fs, -1,
                                             [0.2, 0.1, 30], None, None)
    positions["Poff"] = lsim_onoff_detection(off_b, off_1, off_2, off_idx, "on", "first", None, index_clustering,
                                             num_cls, r, len(data), fs, s10, s10, noisy, "collapse2to1")
    positions["Pon"] = lsim_onoff_detection(on_b, on_1, on_2, on_idx, "off", "first", None, index_clustering,
                                            num_cls, r, len(data), fs, s10, 0, noisy, "collapse1to2")
    positions["R"] = r.astype(float).copy()
    if post:
        positions["Poff"] = regularize_interval(positions["Poff"], r, index_clustering, num_cls, fs, -1,
                                                [0.2, 0.1, 30], None, None)
        positions["Pon"] = regularize_interval(positions["Pon"], r, index_clustering, num_cls, fs, -1,
                                               [0.2, 0.1, 30], None, None)

    q, _ = _beat_quality(ctx["ecg_blocks"], index_clustering, num_cls)
    qrson_i = positions["QRSon"].copy()
    qrson_i[np.isnan(qrson_i)] = 1
    qrs_dur = _nanmedian(positions["QRSoff"] - positions["QRSon"])
    R_amp = abs(_median(ix(data, positions["R"]) - ix(data, qrson_i)))
    P_thr = R_amp / 20
    Pidx = np.column_stack([positions["Pon"], positions["P"], positions["Poff"]])
    Pidx[np.isnan(Pidx.sum(axis=1))] = 1
    d1, d2, d3 = ix(data, Pidx[:, 0]), ix(data, Pidx[:, 1]), ix(data, Pidx[:, 2])
    P_amp = d2 - (d1 + d3) / 2
    sign_amp = np.sign(_median(P_amp))
    P_amp = d2 - (np.fmax(d1, d3) if sign_amp > 0 else np.fmin(d1, d3))
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        # TODO (docs/TODO.md, T02): see the module docstring
        amp_score = np.fmin(1, np.exp(3 * sign_amp * (P_amp - P_thr) / P_thr))
        den = mx(s100 / 2, qrs_dur / 2)
        dur_score = (np.fmin(1, np.exp(-3 * np.abs(Pidx[:, 2] - Pidx[:, 1] - qrs_dur / 2) / den)) +
                     np.fmin(1, np.exp(-3 * np.abs(Pidx[:, 1] - Pidx[:, 0] - qrs_dur / 2) / den))) / 2
        lim = np.fmin(s100, rr / 6)
        pt_score = (np.fmin(1, np.exp((lim - (qrson_i - Pidx[:, 0])) / lim)) +
                    np.fmin(1, np.exp(3 * (qrson_i - Pidx[:, 2] - s10) / s10))) / 2
    P_score = (amp_score + dur_score + pt_score) / 3
    fcm_in = P_score.copy()
    fcm_in[np.isnan(fcm_in)] = 0.4
    # TODO (docs/TODO.md, T05): see the module docstring
    centers, U, _ = fuzzy_c_means(fcm_in, 2, 1.1, 25)
    label = np.argmax(U, axis=0) + 1
    cls_max = mmax(centers[:, 0])[1]
    sel = fcm_in[label == cls_max]
    thr_fcm = _mean(sel) - 3 * _std(sel)
    thr_fcm = mn(mx(thr_fcm, 0.5), 0.65)
    if ctx["flag_prune_P"] > 0:
        drop = find(P_score < thr_fcm) - 1
        for k in ("Pon", "P", "Poff"):
            positions[k][drop] = np.nan
    positions["P_score"] = P_score
    positions["beat_quality_score"] = q
    positions["beat_snr"] = bqs2snr(q)
    return positions


# Main function.
def _detect_rpeaks(data, fs):
    """R peaks (1-based) when none are given, and the lower cut-off (Hz) of the band-pass used.

    A first likelihood-based detection marks the QRS neighbourhoods (+/- 75 ms); the lower cut-off is the first
    high-pass frequency (1..15 Hz) at which the QRS-to-rest std ratio exceeds 3 times its 0.5 Hz value (16 Hz if
    none does). Detection is repeated with three threshold sets, and the one with the smallest std of successive RR
    differences (the most regular rhythm) is kept.
    """
    x = np.asarray(data, dtype=float).ravel()
    seg = mn(10, len(x) / fs)
    params = {"bp_upper_cutoff": mn(30, fs / 2 - 1), "likelihood_power_env_hist_peak_th": 90,
              "p_signal_th": 90, "p_residual_th": 95}
    lp = np.array([_std(lp_filter_zero_phase(x, f / fs)) / _std(x) for f in range(1, 16)])
    f_low = find(lp < 0.5, 1, "last")
    params["bp_lower_cutoff"] = float(f_low[0]) if f_low.size else 8.0
    init = peak_det_likelihood_long_recs(x, fs, seg, 1, dict(params))[1] + 1
    mask = np.zeros(len(x), dtype=bool)
    half = mround(0.075 * fs)
    for rp in init:
        mask[int(mx(1, rp - half)) - 1:int(mn(len(x), rp + half))] = True
    filt = x - lp_filter_zero_phase(x, 0.5 / fs)
    init_ratio = _std(filt[mask]) / _std(filt[~mask])
    lp = np.zeros(16)
    lp[15] = init_ratio * 4
    for f in range(1, 16):
        filt = x - lp_filter_zero_phase(x, f / fs)
        if mask.any() and (~mask).any():
            d = _std(filt[~mask])
            lp[f - 1] = _std(filt[mask]) / d if d > 0 else np.nan
        else:
            lp[f - 1] = np.nan
    f_low = find(lp > init_ratio * 3, 1, "first")
    params["bp_lower_cutoff"] = float(f_low[0]) if f_low.size else 8.0
    cutoff = params["bp_lower_cutoff"]
    x = x - lp_filter_zero_phase(x, cutoff / fs)
    cands, sd2 = [], []
    for th in ((95, 95, 97), (90, 90, 95), (85, 85, 90)):
        params.update(likelihood_power_env_hist_peak_th=th[0], p_signal_th=th[1], p_residual_th=th[2])
        rp = peak_det_likelihood_long_recs(x, fs, seg, 1, dict(params))[1] + 1
        rr_ms = 1000 * np.diff(rp) / fs
        hrv = np.diff(rr_ms)
        hrv = hrv[~((hrv > 1000) | (hrv < -1000))]
        cands.append(rp.astype(float))
        sd2.append(_std(hrv) if hrv.size else np.nan)
    return cands[mmin(np.array(sd2))[1] - 1], cutoff


def _nan_positions(L, R, cutoff):
    """Output positions of a record that cannot be delineated: every fiducial NaN except the given R peaks."""
    pos = {k: np.full(L, np.nan) for k in FIELDS}
    pos["R"] = R
    pos["P_score"] = np.zeros(L)
    pos["beat_quality_score"] = np.zeros(L)
    pos["beat_snr"] = bqs2snr(pos["beat_quality_score"])
    pos["index_clustering"] = np.full(L, np.nan)
    pos["rpeak_bp_lower_cutoff_hz"] = cutoff
    return pos


def delineate(data, fs, ecg_rpeaks_index=None, flag_post_processing=None, flag_prune_P=None,
              win_qrs=None, win_T=None, win_P=None, max_clusters=None, twave_shape=None,
              time_prior_mode=None, long=False):
    """ecg_delineate_lsim (long=False) and ecg_delineate_lsim_long (long=True); 1-based
    positions."""
    name = "ecg_delineate_lsim_long" if long else "ecg_delineate_lsim"
    exitflag = {"status": "succeeded", "message": None}
    cutoff = np.nan
    if not np.isscalar(fs) and np.size(fs) != 1:
        raise ValueError(f"{name}: fs must be a scalar. The input order is (data, fs, ecg_rpeaks_index, ...).")
    fs = float(np.ravel([fs])[0])
    data = np.asarray(data, dtype=float).ravel()
    s10, s70, s100 = mround(fs * 0.01), mround(fs * 0.07), mround(fs * 0.1)
    s250, s350 = mround(fs * 0.25), mround(fs * 0.35)
    flag_post = 0 if flag_post_processing is None else flag_post_processing
    flag_prune = 0 if flag_prune_P is None else flag_prune_P
    max_clusters = mx(3, mn(6, int(np.ceil(len(data) / (10 * fs))))) if max_clusters is None else max_clusters
    twave_shape = "none" if twave_shape is None else twave_shape
    mode = "disabled" if time_prior_mode is None else str(time_prior_mode).strip().lower()
    if mode not in ("disabled", "normalized"):
        raise ValueError(f"time_prior_mode must be 'disabled' or 'normalized'; received '{mode}'.")
    if ecg_rpeaks_index is None or np.size(ecg_rpeaks_index) == 0:
        # A constant (or empty) record has no R peak to detect and no variance for the detector's std ratios:
        # the documented failure return, with no beat.
        if data.size == 0 or np.max(data) == np.min(data):
            warnings.warn("LSIM failed in computing all fiducial points")
            exitflag = {"status": "failed",
                        "message": ValueError(f"{name}: the record is constant; no R peak can be detected.")}
            return _nan_positions(0, np.full(0, np.nan), cutoff), exitflag
        r, cutoff = _detect_rpeaks(data, fs)
    else:
        r = np.asarray(ecg_rpeaks_index, dtype=float).ravel()
    if len(r) < 4:
        L = len(r)
        return _nan_positions(L, np.full(L, np.nan), cutoff), exitflag

    data = data - lp_filter_zero_phase(data, 0.5 / fs)
    r_org = r.copy()
    ind_org = np.arange(1, len(r) + 1)
    # The beat clustering of the preprocessing needs more inner beats than clusters; a strip that is too short for
    # it is a failed delineation (NaN positions, the given R peaks), not an exception.
    try:
        q, r, P_r, max_min_r, _ = preprocess_rpeaks(data, r, fs, mx(2, max_clusters))
    except Exception as err:  # noqa: BLE001 (documented failure return)
        warnings.warn("LSIM failed in computing all fiducial points")
        return _nan_positions(len(r_org), r_org.copy(), cutoff), {"status": "failed", "message": err}
    q_tw = q.copy()
    # TODO (docs/TODO.md, T03): see the module docstring
    rm1 = find(q < (0.5 if flag_post > 0 else 0.4))
    keep = np.ones(len(r), dtype=bool)
    keep[rm1 - 1] = False
    r, ind_org, q_tw = r[keep], ind_org[keep], q_tw[keep]
    rr = hr_smoother_conditional_z_score(r)
    N = mx(5, mn(60, int(np.ceil(len(r) / 20))))
    rr[rr > 1.75 * fs] = 1.75 * fs
    avg = movmean(rr, [N, N])
    d = np.diff(r)
    with np.errstate(invalid="ignore", divide="ignore"):
        rm = 1 + find(((d / avg - 1 < -0.4) & ~(d > 0.8 * fs)) | (d < 0.25 * fs))
    keep = np.ones(len(r), dtype=bool)
    keep[rm - 1] = False
    rm2 = ind_org[rm - 1]
    r, q_tw = r[keep], q_tw[keep]
    index_remove = np.unique(np.r_[rm1, rm2]).astype(int)
    g = mn(1, mx(0.5, 1.25 * _median(avg) / fs)) if flag_post > 0 else 1
    ctx = {"data": data, "ecg_rpeaks_index": r, "fs": fs, "max_clusters": max_clusters,
           "flag_post_processing": flag_post, "flag_prune_P": flag_prune, "twave_shape": twave_shape,
           "time_prior_mode": mode, "beat_quality_twave": q_tw, "max_min_r": max_min_r,
           "P_rpeaks_index": P_r,
           "win_sample_qrs": mround(fs * win_qrs) if win_qrs is not None else mround(s10 * g),
           "win_sample_T": mround(fs * win_T) if win_T is not None else mround(2 * s10 * g),
           "win_sample_P": mround(fs * win_P) if win_P is not None else mround(s10 * g),
           "sample_10ms": s10, "sample_70ms": s70, "sample_100ms": s100, "sample_250ms": s250,
           "sample_350ms": s350}
    L = len(r_org)
    index_R = np.setdiff1d(np.arange(1, L + 1), index_remove)
    positions = None
    try:
        ctx = build_beat_context(ctx)
        positions, ctx = detect_qrs(ctx)
        positions = detect_twave(ctx, dict(positions), long)
        positions = detect_pwave(ctx, dict(positions))
        out = {}
        for k in FIELDS:
            out[k] = np.full(L, np.nan)
            out[k][index_R - 1] = positions[k]
        out["R"] = r_org.copy()
        out["P_score"] = np.zeros(L)
        out["P_score"][index_R - 1] = positions["P_score"]
        out["beat_quality_score"] = np.zeros(L)
        out["beat_quality_score"][index_R - 1] = positions["beat_quality_score"]
        out["beat_snr"] = bqs2snr(out["beat_quality_score"])
        out["index_clustering"] = np.full(L, np.nan)
        out["index_clustering"][index_R - 1] = expand_cluster_labels(ctx["index_clustering"], len(r))
        out["rpeak_bp_lower_cutoff_hz"] = cutoff
        return out, exitflag
    except Exception as err:  # noqa: BLE001 (MATLAB catch: return the points found so far)
        warnings.warn("LSIM failed in computing all fiducial points")
        exitflag = {"status": "failed", "message": err}
        if positions is None:
            out = _nan_positions(L, r_org.copy(), cutoff)
            if "index_clustering" in ctx:
                out["index_clustering"][index_R - 1] = expand_cluster_labels(ctx["index_clustering"], len(r))
            return out, exitflag
        out = {}
        for k in FIELDS:
            out[k] = np.full(L, np.nan)
            if k in positions and k != "R":
                out[k][index_R - 1] = positions[k]
        if "R" in positions:
            out["R"] = r_org.copy()
        for k in ("P_score", "beat_quality_score"):
            out[k] = np.zeros(L)
            if k in positions:
                out[k][index_R - 1] = positions[k]
        out["beat_snr"] = bqs2snr(out["beat_quality_score"])
        out["index_clustering"] = np.full(L, np.nan)
        if "index_clustering" in ctx:
            out["index_clustering"][index_R - 1] = expand_cluster_labels(ctx["index_clustering"], len(r))
        out["rpeak_bp_lower_cutoff_hz"] = cutoff
        return out, exitflag


def to_zero_based(positions):
    """1-based MATLAB fiducials -> 0-based Python indexes (NaN kept)."""
    out = dict(positions)
    for k in FIELDS:
        out[k] = np.asarray(positions[k], dtype=float) - 1
    return out
