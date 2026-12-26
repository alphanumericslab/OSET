"""Named statistics of the OSET benchmarks, their record-level bootstrap and the paired differences between methods.

Every statistic is computed from the unrounded errors and is named for what it is (``STATISTICS``: the key, the
table header and the definition printed in each report; benchmarks/PROTOCOL.md defines each one). Uncertainty is
computed by resampling **records**, never beats: the per-beat points of a record are correlated (they come from one
template), so the record is the unit.

The headline statistics of a point or an interval are the **robust bias** (the median over records of each record's
median error) and the **robust SD** (1.4826 times the median absolute deviation of the per-record median errors,
the SD of a normal distribution with that MAD); the pooled mean, the pooled SD and the RMS are given beside them,
never alone.

Intervals (``CI_METHOD``): percentile intervals of B record-bootstrap resamples (B and the seed in
config/protocol.json). A resample draws as many records as there are, with replacement, and every statistic of the
resample is computed on the pooled errors of the drawn records (a record drawn twice counts twice); every statistic
of a table has an interval, the order statistics (median, percentiles, trimmed SD, the median and MAD of the record
medians) included.

One rule for a statistic and its resamples (``order_stats``, ``weighted_median``): every order statistic is defined
on a sample in which each value counts as often as its integer weight, and the value printed in a table is the same
function with every weight 1. The median is the middle value of the sorted sample, or the mean of the two middle
values of an even count; a percentile is linearly interpolated between the two nearest order statistics (position
q (n - 1), numpy's default); the trimmed SD drops int(0.05 n) values from the low end and n - int(0.95 n) from the
high end of the sorted sample (by rank, so tied values at a cut are split) and is the population SD of the rest. A
resample with every weight 1 therefore returns the printed value, and an interval cannot lie beside its estimate
because of a different rule.

Paired differences and the mark rule (``paired``, ``paired_ratio``, ``paired_sums``, ``highlight``): two methods
are compared by the difference of a statistic (method - reference row) on the same records, with the 95 %
percentile interval of that difference over the same resampled records, in the unit of the statistic. A value is
bold only when that interval excludes 0 on the side of a lower error (or a higher Se). The intervals are not
adjusted for the number of comparisons, so among many comparisons a few marked differences are expected by chance
(about 5 in 100 when no method differs); there is no minimal relevant difference and no floor condition: the
sampling floor is descriptive only. Generated text says "lower by X (95 % CI a to b)" or "no difference detected"
(``verdict``).

Bootstrap p of a paired difference d (``boot_p``; stored in scores.csv, unadjusted, printed in no table and used by
no mark): p = 2 min(P*(d <= 0), P*(d >= 0)) over the resamples in which d is defined, the uncentered bootstrap
distribution: the smallest two-sided level at which the percentile interval excludes 0 (CI inversion), floored at
1 / (the count of those resamples).

Statistics that are functions of per-record sums (Pearson's r, MAE over the SD of the reference values) have
record-bootstrap intervals and paired differences from those sums (``record_sums``, ``boot_sums``, ``paired_sums``):
a resample weights each record by its count. The statistics are unit-free: errors in ms for the delineation, in µV,
deg or bpm for the measurements (each report names the unit); only ``gross`` (share beyond 100 ms) is ms-specific.

Clustered intervals (``clusters`` of ``boot_error_ci`` and ``paired``; the patient-clustered sensitivity of the
PTB-XL tables, ecg-fiducial-points/archive_analyses.py): the resampled units are clusters of records (patients),
drawn with replacement with the same seed scheme, every record of a drawn cluster entering as often as its cluster is
drawn. The clusters are numbered in the order of their first record (records sorted as the record bootstrap sorts
them), so with one record per cluster the clustered intervals are the record intervals, value for value.

Paired comparisons join two methods' rows on their keys (database, record, beat, lead, point): only the keys both
score enter, the counts left out are reported, and the bootstrap resamples the records of the common set.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import re

import numpy as np

from benchmarks.common import archive

MS_PER_S = 1000.0               # ms per s
TRIM90 = (0.05, 0.95)           # fraction: the central 90 % of the errors (the trimmed SD)
ERROR_PCT = (5, 95)             # percent: the low and high percentiles of the errors reported
CI_PERCENTILES = (2.5, 97.5)    # percent: the bounds of the 95 % bootstrap interval
LOA_Z = 1.96                    # scalar: normal quantile of the 95 % limits of agreement
#: scalar: the sampling floor of a point against a quantized reference is Ts / sqrt(6), of an interval Ts / sqrt(3)
#: (the SD of the difference of two independent uniform rounding errors of one sample, one or two ends)
FLOOR_DIV_POINT, FLOOR_DIV_INTERVAL = np.sqrt(6.0), np.sqrt(3.0)
MIN_WITHIN = 2                  # count: the fewest errors of a record for its within-record SD
WITHIN_DDOF = 1                 # the within-record SD is the sample SD (n - 1 in the denominator)
BOOT_CELLS = 2_000_000          # count: resamples x errors held in memory at once by the bootstrap
CI_METHOD = "percentile interval of the record bootstrap"
GROSS_MS = 100.0                # ms: an error of more magnitude is gross (the 'gross' statistic)
#: scalar: the SD of a normal distribution over its median absolute deviation, 1 / Phi^-1(3/4)
MAD_TO_SD = 1.4826
MIN_ROBUST_RECORDS = 2          # count: the fewest records for a robust SD (a MAD of one value is not a spread)

#: key -> (table header, definition)
STATISTICS = {
    "robust_bias": ("Robust bias (median of record medians)", ("the median over records of each record's median "
                    "error; the headline bias of a point or an interval")),
    "robust_sd": ("Robust SD (1.4826 × MAD of record medians)", ("1.4826 times the median absolute deviation (MAD) of "
                  "the per-record median errors about their median, the SD of a normal distribution with that MAD; "
                  "the headline spread (records with at least 2 needed)")),
    "n": ("Pairs n", "the count of scored (reference, method) pairs (beats, or records for one value per record)"),
    "records": ("Records n", "the count of records with at least one scored pair"),
    "mean": ("Mean (pooled)", "the mean error over all scored pairs (bias)"),
    "sd": ("SD (pooled)", "the population SD of the errors over all scored pairs"),
    "rms": ("RMS (pooled)", "the root mean square of the errors over all scored pairs, (mean^2 + SD^2)^1/2"),
    "rms_rec_median": ("RMS of record medians", "the root mean square over records of each record's median error"),
    "mean_within_sd": ("Mean within-record SD", ("the mean over records (with at least 2 pairs) of the sample SD "
                       "(n - 1) of the record's errors (the s of Martinez et al. 2004)")),
    "median": ("Median", "the median error"),
    "mae": ("MAE", "the mean absolute error"),
    "sd_trim90": ("Trimmed SD (90 %)", "the SD of the central 90 % of the errors"),
    "p5": ("p5", "the 5th percentile of the errors"),
    "p95": ("p95", "the 95th percentile of the errors"),
    "gross": ("Share > 100 ms", "the share of errors whose magnitude exceeds 100 ms (gross errors)"),
    "se": ("Se", "sensitivity, TP / (TP + FN)"),
    "ppv": ("PPV", "positive predictive value, TP / (TP + FP)"),
}


def error_stats(err, rec):
    """The named error statistics of errors `err` (ms) of records `rec` (same length); None without errors."""
    e = np.asarray(err, float)
    r = np.asarray(rec)
    ok = np.isfinite(e)
    e, r = e[ok], r[ok]
    if not e.size:
        return None
    recs = sorted(set(r.tolist()))
    by = [e[r == k] for k in recs]
    med = np.asarray([median(v) for v in by])
    within = [v.std(ddof=WITHIN_DDOF) for v in by if v.size >= MIN_WITHIN]
    rb, rsd = robust(med)
    q = {k: float(v[0]) for k, v in order_stats(e).items()}
    return {"robust_bias": rb, "robust_sd": rsd, "n": int(e.size), "records": len(recs), "mean": float(e.mean()), "sd": float(e.std()),
            "rms": float(np.sqrt(np.mean(e ** 2))), "rms_rec_median": float(np.sqrt(np.mean(med ** 2))),
            "mean_within_sd": float(np.mean(within)) if within else float("nan"),
            "median": q["median"], "mae": float(np.mean(np.abs(e))),
            "sd_trim90": q["sd_trim90"], "p5": q["p5"], "p95": q["p95"],
            "gross": float(np.mean(np.abs(e) > GROSS_MS))}


def resample_indices(n_rec, n_boot, seed):
    """(n_boot x n_rec) indices of the records drawn in each bootstrap resample (numpy default_rng, PCG64)."""
    return np.random.default_rng(seed).integers(0, n_rec, (n_boot, n_rec))


def _weights(n_rec, n_boot, seed):
    """(n_boot x n_rec) counts of each record in each bootstrap resample of records."""
    # The same seed gives the same resamples for every statistic, so intervals of one table are consistent.
    idx = resample_indices(n_rec, n_boot, seed)
    # The run's archive keeps the resampled-record counts (a sealed run also stores the index arrays).
    archive.note_bootstrap(n_rec)
    w = np.zeros((n_boot, n_rec))
    np.add.at(w, (np.repeat(np.arange(n_boot), n_rec), idx.ravel()), 1.0)
    return w


def cluster_index(recs, clusters):
    """The cluster number of each record of `recs` (sorted record ids): `clusters` {record: cluster label} (a record
    without a label is its own cluster), the clusters numbered 0, 1, ... in the order of their first record."""
    order = {}
    return np.asarray([order.setdefault(clusters.get(str(r), f"record:{r}"), len(order)) for r in recs], int)


def cluster_weights(groups, n_boot, seed):
    """(n_boot x n_rec) counts of each record in each bootstrap resample of clusters: `groups` the cluster number of
    each record (``cluster_index``); the clusters are drawn as ``_weights`` draws records, and a record counts as
    often as its cluster is drawn."""
    g = np.asarray(groups, int)
    return _weights(int(g.max()) + 1, n_boot, seed)[:, g] if g.size else np.zeros((n_boot, 0))


def _unit_weights(recs, n_boot, seed, clusters):
    """(weights, the count of resampled units): records, or the clusters of `clusters` when given."""
    if clusters is None:
        return _weights(len(recs), n_boot, seed), len(recs)
    g = cluster_index(recs, clusters)
    if np.array_equal(g, np.arange(g.size)):
        # one record per cluster: the record weights themselves (the same draws, the same floating-point sums)
        return _weights(len(recs), n_boot, seed), len(recs)
    return cluster_weights(g, n_boot, seed), int(g.max()) + 1 if g.size else 0


def _ci(a):
    a = a[np.isfinite(a)]
    if not a.size:
        return (float("nan"), float("nan"))
    return (float(np.percentile(a, CI_PERCENTILES[0])), float(np.percentile(a, CI_PERCENTILES[1])))


def _sums(err, rec):
    e = np.asarray(err, float)
    r = np.asarray(rec)
    ok = np.isfinite(e)
    e, r = e[ok], r[ok]
    recs, inv = np.unique(r, return_inverse=True)
    n = np.bincount(inv, minlength=recs.size).astype(float)
    return n, np.bincount(inv, e, recs.size), np.bincount(inv, e ** 2, recs.size)


def _at(vs, c, k):
    """Per resample (rows of `c`: the cumulative integer weights of the sorted values `vs`, one row of values or one
    per resample), the order statistic of rank `k` (from 0, one per row) of the sample in which each value counts as
    often as its weight: the first value whose cumulative weight exceeds k."""
    i = np.argmax(c > np.asarray(k, float)[:, None], axis=1)
    return vs[i] if vs.ndim == 1 else vs[np.arange(vs.shape[0]), i]


def _lerp(a, b, t):
    """a + t (b - a), computed from the nearer end as numpy.percentile does."""
    d = b - a
    return np.where(t >= 0.5, b - d * (1.0 - t), a + d * t)


def _wmedian_sorted(vs, c):
    """Per resample, the median of the weighted sample (``_at``): the middle value, or the mean of the two middle
    values of an even total weight (NaN for a total of 0)."""
    n = c[:, -1]
    with np.errstate(invalid="ignore"):
        out = 0.5 * (_at(vs, c, np.floor((n - 1) / 2.0)) + _at(vs, c, np.floor(n / 2.0)))
    return np.where(n > 0, out, np.nan)


def _wpercentile_sorted(vs, c, pct):
    """Per resample, the percentile `pct` (0 to 100) of the weighted sample (``_at``), linearly interpolated between
    the two nearest order statistics at the position q (n - 1) (numpy.percentile's default rule)."""
    n = c[:, -1]
    q = pct / 100.0
    h = np.clip(n * q + (1.0 - q) - 1.0, 0.0, np.maximum(n - 1.0, 0.0))
    lo = np.floor(h)
    out = _lerp(_at(vs, c, lo), _at(vs, c, np.minimum(lo + 1.0, np.maximum(n - 1.0, 0.0))), h - lo)
    return np.where(n > 0, out, np.nan)


def _trim_weights(w, c):
    """Per resample, the weights of the sorted values kept by the 90 % trim: with n the total weight, the ranks
    int(0.05 n) to int(0.95 n) - 1 of the weighted sample (every rank when int(0.95 n) is 0), a value at a cut
    keeping only the part of its weight inside (`w`: the weights of the sorted values, `c` their cumulative sum)."""
    n = c[:, -1:]
    a, b = np.floor(TRIM90[0] * n), np.floor(TRIM90[1] * n)
    b = np.where(b > 0, b, n)
    return np.clip(np.minimum(c, b) - np.maximum(c - w, a), 0.0, w)


def _order_stats_sorted(es, wr):
    """The order statistics of every resample: `es` the sorted values, `wr` (resamples x values) their integer
    weights. {median, p5, p95, sd_trim90}, one value per resample."""
    c = np.cumsum(wr, axis=1)
    wt = _trim_weights(wr, c)
    with np.errstate(invalid="ignore", divide="ignore"):
        tot = wt.sum(axis=1)
        mt = (wt @ es) / tot
        sd = np.sqrt((wt * (es[None, :] - mt[:, None]) ** 2).sum(axis=1) / tot)
    return {"median": _wmedian_sorted(es, c), "p5": _wpercentile_sorted(es, c, ERROR_PCT[0]),
            "p95": _wpercentile_sorted(es, c, ERROR_PCT[1]), "sd_trim90": sd}


def order_stats(values, weights=None):
    """The order statistics of the errors `values` (finite, any order): {median, p5, p95, sd_trim90}, each an array
    with one value per row of `weights` (resamples x values, integer counts of each value; default one row of ones:
    the statistics of the sample itself). The one implementation behind the values of ``error_stats`` and the
    resamples of ``boot_error_ci`` (the rules are in the module help)."""
    v = np.asarray(values, float).ravel()
    w = np.ones((1, v.size)) if weights is None else np.atleast_2d(np.asarray(weights, float))
    if not v.size:
        return {k: np.full(w.shape[0], np.nan) for k in ("median", "p5", "p95", "sd_trim90")}
    o = np.argsort(v, kind="stable")
    return _order_stats_sorted(v[o], w[:, o])


def weighted_median(v, w):
    """Per row of the integer weights `w` (resamples x values), the median of the values `v` (one row, or a matrix
    of the shape of `w`) in which each value counts as often as its weight: the middle value, or the mean of the two
    middle values of an even total (the rule of ``median``, which is this function with every weight 1)."""
    w = np.atleast_2d(np.asarray(w, float))
    v = np.broadcast_to(np.asarray(v, float), w.shape)
    o = np.argsort(v, axis=1, kind="stable")
    vs, ws = np.take_along_axis(v, o, axis=1), np.take_along_axis(w, o, axis=1)
    return _wmedian_sorted(vs, np.cumsum(ws, axis=1))


def median(v):
    """The median of the values `v` (``weighted_median`` with every weight 1; NaN without values)."""
    v = np.asarray(v, float).ravel()
    return float(weighted_median(v, np.ones((1, v.size)))[0]) if v.size else float("nan")


def boot_robust(med, w):
    """(robust bias, robust SD) of every resample: `med` the per-record median errors, `w` (resamples x records)
    the count of each record in each resample (see ``_weights``); the median and the MAD by ``weighted_median``."""
    rb = weighted_median(med, w)
    rsd = MAD_TO_SD * weighted_median(np.abs(np.asarray(med, float)[None, :] - rb[:, None]), w)
    return rb, rsd


def robust(med):
    """(robust bias, robust SD) of the per-record median errors `med`: their median and 1.4826 times their median
    absolute deviation about it (NaN with fewer than 2 records), ``boot_robust`` with every weight 1."""
    med = np.asarray(med, float).ravel()
    if not med.size:
        return float("nan"), float("nan")
    rb, rsd = boot_robust(med, np.ones((1, med.size)))
    return float(rb[0]), float(rsd[0]) if med.size >= MIN_ROBUST_RECORDS else float("nan")


def record_medians(err, rec):
    """(record ids, the median error of each record) of errors `err` (ms) of records `rec`, NaN left out."""
    e = np.asarray(err, float)
    r = np.asarray(rec)
    ok = np.isfinite(e)
    e, r = e[ok], r[ok]
    recs, inv = np.unique(r, return_inverse=True) if e.size else (np.zeros(0), np.zeros(0, int))
    return recs, np.asarray([median(e[inv == k]) for k in range(recs.size)])


def boot_error_ci(err, rec, n_boot, seed, clusters=None):
    """95 % record-bootstrap percentile intervals of every error statistic of ``error_stats`` (robust_bias,
    robust_sd, mean, sd, rms, rms_rec_median, mean_within_sd, median, mae, sd_trim90, p5, p95, gross) and of the two
    95 % limits of agreement (mean -/+ 1.96 SD): {stat: (low, high)}. With `clusters` ({record: cluster label}, e.g.
    the patient of each record) the clusters are the resampled units (NaN intervals with fewer than 2 clusters).
    Every resample is computed by the functions that give the value of ``error_stats`` (``order_stats``,
    ``boot_robust``), so a resample that draws every record once returns that value."""
    keys = ("robust_bias", "robust_sd", "mean", "sd", "rms", "loa_lo", "loa_hi", "rms_rec_median", "mean_within_sd",
            "median", "mae", "sd_trim90", "p5", "p95", "gross")
    e = np.asarray(err, float)
    r = np.asarray(rec)
    ok = np.isfinite(e)
    e, r = e[ok], r[ok]
    recs, inv = np.unique(r, return_inverse=True) if e.size else (np.zeros(0), np.zeros(0, int))
    if recs.size < 2:
        return {k: (float("nan"), float("nan")) for k in keys}
    w, units = _unit_weights(recs, n_boot, seed, clusters)
    if units < 2:
        return {k: (float("nan"), float("nan")) for k in keys}
    # Linear statistics from per-record sums: a resample is a weighting of the records.
    n = np.bincount(inv, minlength=recs.size).astype(float)
    s1, s2 = np.bincount(inv, e, recs.size), np.bincount(inv, e ** 2, recs.size)
    sa, sg = np.bincount(inv, np.abs(e), recs.size), np.bincount(inv, (np.abs(e) > GROSS_MS) * 1.0, recs.size)
    med = np.asarray([median(e[inv == k]) for k in range(recs.size)])
    wsd = np.asarray([e[inv == k].std(ddof=WITHIN_DDOF) if n[k] >= MIN_WITHIN else np.nan for k in range(recs.size)])
    has = np.isfinite(wsd)
    out = {}
    rb_b, rsd_b = boot_robust(med, w)
    out.update(robust_bias=rb_b, robust_sd=rsd_b if recs.size >= MIN_ROBUST_RECORDS else np.full(n_boot, np.nan))
    with np.errstate(invalid="ignore", divide="ignore"):
        N = w @ n
        m = (w @ s1) / N
        sd = np.sqrt(np.maximum((w @ s2) / N - m ** 2, 0.0))
        out.update(mean=m, sd=sd, rms=np.sqrt((w @ s2) / N), loa_lo=m - LOA_Z * sd, loa_hi=m + LOA_Z * sd,
                   mae=(w @ sa) / N, gross=(w @ sg) / N,
                   rms_rec_median=np.sqrt((w @ med ** 2) / w.sum(axis=1)),
                   mean_within_sd=(w[:, has] @ wsd[has]) / w[:, has].sum(axis=1))
    # Order statistics from the sorted errors, weighted by their record's count in the resample, in chunks.
    o = np.argsort(e, kind="stable")
    es, ri = e[o], inv[o]
    qs = {"median": [], "p5": [], "p95": [], "sd_trim90": []}
    step = max(1, BOOT_CELLS // es.size)
    for b0 in range(0, n_boot, step):
        for k, v in _order_stats_sorted(es, w[b0:b0 + step][:, ri]).items():
            qs[k].append(v)
    out.update({k: np.concatenate(v) for k, v in qs.items()})
    return {k: _ci(out[k]) for k in keys}


def boot_ratio_ci(num, den, n_boot, seed):
    """95 % record-bootstrap interval of sum(num) / sum(den) (per-record counts, e.g. TP and TP + FN)."""
    num, den = np.asarray(num, float), np.asarray(den, float)
    if num.size < 2:
        return (float("nan"), float("nan"))
    w = _weights(num.size, n_boot, seed)
    with np.errstate(invalid="ignore", divide="ignore"):
        return _ci((w @ num) / (w @ den))


def paired(a, b, n_boot, seed, clusters=None):
    """Paired comparison of method b with method a (the reference row) on their common keys.

    Parameters
    ----------
    a, b : dict
        {key: (record, error ms)}; a key is (database, record, beat, lead, point).
    n_boot, seed : int
        Bootstrap resamples of records, and the seed.
    clusters : dict, optional
        {record: cluster label} (e.g. the patient of each record): the clusters are the resampled units, and the
        result also holds ``clusters`` (their count on the common keys).

    Returns
    -------
    dict
        n (common keys), only_a / only_b (keys left out), records, rms_a, rms_b, and the differences b - a with their
        95 % intervals over the same resampled records: d_rms (RMS, pooled), d_sd (SD, pooled), d_rbias (|robust
        bias|: the magnitudes, so a negative value is a smaller bias), d_rsd (robust SD), each in the unit of the
        errors; d_X_p, the unadjusted two-sided bootstrap p of each difference (``boot_p``), and p, that of d_rms
        (NaN with fewer than 2 records). The intervals are not adjusted for the number of comparisons.
    """
    # Only the keys both methods score enter; the counts left out are returned, so a method cannot win on easier pairs.
    keys = sorted(set(a) & set(b))
    nan2 = (float("nan"),) * 2
    out = {"n": len(keys), "only_a": len(set(a) - set(b)), "only_b": len(set(b) - set(a)), "records": 0,
           "rms_a": float("nan"), "rms_b": float("nan"), "d_rms": float("nan"), "d_rms_ci": nan2,
           "d_sd": float("nan"), "d_sd_ci": nan2, "d_rbias": float("nan"), "d_rbias_ci": nan2,
           "d_rsd": float("nan"), "d_rsd_ci": nan2, "p": float("nan"),
           "d_rms_p": float("nan"), "d_sd_p": float("nan"), "d_rbias_p": float("nan"), "d_rsd_p": float("nan")}
    # The p keys exist on every return path (NaN when there are no common keys or fewer than 2 records), so callers
    # read them without a special case.
    if clusters is not None:
        out["clusters"] = 0
    if not keys:
        return out
    rec = np.asarray([str(a[k][0]) for k in keys])
    ea = np.asarray([a[k][1] for k in keys], float)
    eb = np.asarray([b[k][1] for k in keys], float)
    recs, inv = np.unique(rec, return_inverse=True)
    ma = np.asarray([median(ea[inv == k]) for k in range(recs.size)])
    mb = np.asarray([median(eb[inv == k]) for k in range(recs.size)])
    rob = lambda m: (abs(robust(m)[0]), robust(m)[1])
    (ra0, sa0), (rb0, sb0) = rob(ma), rob(mb)
    out.update({"records": int(recs.size), "rms_a": float(np.sqrt(np.mean(ea ** 2))),
                "rms_b": float(np.sqrt(np.mean(eb ** 2))),
                "d_rms": float(np.sqrt(np.mean(eb ** 2)) - np.sqrt(np.mean(ea ** 2))),
                "d_sd": float(eb.std() - ea.std()), "d_rbias": rb0 - ra0, "d_rsd": sb0 - sa0})
    if recs.size < 2:
        if clusters is not None:
            out["clusters"] = int(recs.size)
        return out
    n = np.bincount(inv, minlength=recs.size).astype(float)
    sa1, sa2 = np.bincount(inv, ea, recs.size), np.bincount(inv, ea ** 2, recs.size)
    sb1, sb2 = np.bincount(inv, eb, recs.size), np.bincount(inv, eb ** 2, recs.size)
    # Both methods are resampled with the same records (or clusters), which keeps the pairing.
    w, units = _unit_weights(recs, n_boot, seed, clusters)
    if clusters is not None:
        out["clusters"] = units
        if units < 2:
            return out
    N = w @ n
    ra, rb = np.sqrt((w @ sa2) / N), np.sqrt((w @ sb2) / N)
    sda = np.sqrt(np.maximum((w @ sa2) / N - ((w @ sa1) / N) ** 2, 0.0))
    sdb = np.sqrt(np.maximum((w @ sb2) / N - ((w @ sb1) / N) ** 2, 0.0))
    (rba, rsa), (rbb, rsb) = boot_robust(ma, w), boot_robust(mb, w)
    d = rb - ra
    diffs = {"d_rms": d, "d_sd": sdb - sda, "d_rbias": np.abs(rbb) - np.abs(rba), "d_rsd": rsb - rsa}
    out.update({f"{k}_ci": _ci(v) for k, v in diffs.items()})
    out.update({f"{k}_p": boot_p(v, n_boot) for k, v in diffs.items()})
    out["p"] = out["d_rms_p"]
    return out


def boot_p(d, n_boot=None):
    """Two-sided bootstrap p of a zero difference from the resampled differences `d`: 2 min(P*(d <= 0),
    P*(d >= 0)) over the resamples in which the difference is defined (finite), the smallest level at which the
    percentile interval excludes 0, floored at 1 / (the count of those resamples) (NaN without a finite resample).
    A resample without a value (e.g. a ratio with a zero denominator) is left out of both the numerators and the
    denominator. `n_boot` (the resamples drawn) is accepted for the call's readability and not used. Unadjusted."""
    d = np.asarray(d, float)
    d = d[np.isfinite(d)]
    if not d.size:
        return float("nan")
    p = 2.0 * min(np.mean(d <= 0), np.mean(d >= 0))
    return float(min(1.0, max(p, 1.0 / d.size)))


def record_sums(rec, columns):
    """(record ids, records x k per-record sums) of the row values `columns` (k arrays, one value per row) grouped by
    the rows' records `rec`: the sufficient statistics of a statistic that is a function of sums (``boot_sums``)."""
    r = np.asarray(rec)
    recs, inv = np.unique(r, return_inverse=True) if r.size else (np.zeros(0), np.zeros(0, int))
    cols = [np.bincount(inv, np.asarray(c, float), recs.size) for c in columns]
    return recs, (np.column_stack(cols) if cols else np.zeros((recs.size, 0)))


def boot_sums(sums, fn, n_boot, seed):
    """(value, 95 % record-bootstrap interval, resampled values) of a statistic fn(S) of column sums S (a resample
    weights each record by its count, so S = w @ sums): `sums` records x k (``record_sums``); fn maps an (m x k)
    array of sums to m values. The value is fn of the plain sums; with fewer than 2 records the interval is NaN."""
    sums = np.asarray(sums, float)
    with np.errstate(invalid="ignore", divide="ignore"):
        v = float(fn(sums.sum(axis=0)[None, :])[0]) if sums.size else float("nan")
        if sums.shape[0] < 2:
            return v, (float("nan"), float("nan")), np.full(0, np.nan)
        b = fn(_weights(sums.shape[0], n_boot, seed) @ sums)
    return v, _ci(b), b


def pearson_from_sums(s):
    """Pearson's r from the sums (n, x, y, x^2, y^2, xy), one row per resample (``boot_sums``)."""
    n, sx, sy, sxx, syy, sxy = (s[:, i] for i in range(6))
    cov = sxy / n - (sx / n) * (sy / n)
    vx, vy = sxx / n - (sx / n) ** 2, syy / n - (sy / n) ** 2
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where((vx > 0) & (vy > 0), cov / np.sqrt(np.maximum(vx * vy, 0.0)), np.nan)


def pearson_columns(ref, val):
    """The per-row columns of ``pearson_from_sums`` for reference values `ref` and method values `val`."""
    x, y = np.asarray(ref, float), np.asarray(val, float)
    return [np.ones(x.size), x, y, x * x, y * y, x * y]


def mae_sd_from_sums(s):
    """MAE over the SD of the reference values, from the sums (n, |error|, ref, ref^2), one row per resample: the
    error in units of the reference's spread (0 identical, 1 an error as large as the spread)."""
    n, sa, sr, srr = (s[:, i] for i in range(4))
    sd = np.sqrt(np.maximum(srr / n - (sr / n) ** 2, 0.0))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(sd > 0, (sa / n) / sd, np.nan)


def mae_sd_columns(ref, err):
    """The per-row columns of ``mae_sd_from_sums`` for reference values `ref` and errors `err`."""
    r, e = np.asarray(ref, float), np.asarray(err, float)
    return [np.ones(r.size), np.abs(e), r, r * r]


def paired_sums(rec, cols_a, cols_b, fn, n_boot, seed):
    """Paired record-bootstrap difference fn(b) - fn(a) of a statistic of sums (``boot_sums``) of two methods on the
    same rows (records `rec`): {d (difference), ci (its 95 % interval), p (unadjusted two-sided bootstrap p,
    ``boot_p``), valid (the count of resamples in which the difference is defined)}."""
    k = len(cols_a)
    recs, s = record_sums(rec, list(cols_a) + list(cols_b))
    d0 = float(fn(s[:, k:].sum(axis=0)[None, :])[0] - fn(s[:, :k].sum(axis=0)[None, :])[0]) if s.size else np.nan
    if recs.size < 2:
        return {"d": d0, "ci": (float("nan"),) * 2, "p": float("nan"), "valid": 0}
    w = _weights(recs.size, n_boot, seed)
    with np.errstate(invalid="ignore", divide="ignore"):
        d = fn(w @ s[:, k:]) - fn(w @ s[:, :k])
    d = d[np.isfinite(d)]
    return {"d": d0, "ci": _ci(d), "p": boot_p(d, n_boot), "valid": int(d.size)}


def wrap_deg(d):
    """Angle differences (deg) wrapped to (-180, 180]."""
    d = np.asarray(d, float)
    w = np.mod(d + 180.0, 360.0) - 180.0
    return np.where(w == -180.0, 180.0, w)


def excludes_zero(ci):
    """True when the interval `ci` (low, high) is finite and does not contain 0 (either side)."""
    return bool(ci is not None and len(ci) == 2 and all(v is not None and np.isfinite(v) for v in ci)
                and not (ci[0] <= 0 <= ci[1]))


#: a number printed as a negative zero ("-0.0", "-0.00", "-0", with "-" or the minus sign "−"): the minus, then the
#: zero; not part of a longer number, a word or a range ("5-0", "-0.05" and "e-06" are left alone)
_NEGATIVE_ZERO = re.compile(r"(?<![\w.])[-−](0(?:\.0+)?)(?![\d.])")


def unsigned_zero(text):
    """`text` with every number printed as a negative zero ("-0.0", "-0.00", "-0") printed without its sign ("0.0").
    A negative value that rounds to zero at the printed precision is formatted "-0.0" by Python; every report, table
    and page is passed through this before it is written, so none prints a signed zero that reads as a negative
    value. Only the text changes: the marks are decided on the unrounded intervals, and scores.csv keeps the
    values. A list of lines is returned as a list."""
    if isinstance(text, (list, tuple)):
        return [unsigned_zero(t) for t in text]
    return _NEGATIVE_ZERO.sub(r"\1", text) if isinstance(text, str) else text


def highlight(ci, higher=False):
    """The mark rule: True when the 95 % interval `ci` of the paired difference (method - reference row) excludes 0
    on the side of a lower error (above 0 when `higher`, e.g. a sensitivity); False for a missing interval. The
    interval is not adjusted for the number of comparisons; no minimal relevant difference and no floor enter."""
    if not excludes_zero(ci):
        return False
    return bool(ci[0] > 0) if higher else bool(ci[1] < 0)


def verdict(d, ci, unit="ms", spec="+.1f", scale=1.0):
    """The generated wording of a paired difference (method − comparison method): 'lower by X unit (95 % CI a to
    b unit)' or 'higher by ...' when its 95 % interval `ci` excludes 0 (``highlight``'s test, either side), else
    'no difference detected'. The size of the reduction or increase is positive and so are both endpoints, in
    increasing order: a difference of −7.5 with the interval [−8.9, −6.1] reads 'lower by 7.5 ms (95 % CI 6.1 to
    8.9 ms)', so the estimate lies inside the interval printed beside it."""
    if d is None or not np.isfinite(d) or not excludes_zero(ci):
        return "no difference detected"
    word = "lower" if d < 0 else "higher"
    sp = spec.lstrip("+")
    u = f" {unit}" if unit else ""
    lo, hi = sorted((abs(ci[0]) * scale, abs(ci[1]) * scale))
    return f"{word} by {format(abs(d) * scale, sp)}{u} (95 % CI {format(lo, sp)} to {format(hi, sp)}{u})"


def expected_by_chance(n_tests):
    """The count of marked differences expected by chance alone among `n_tests` paired comparisons when no method
    differs: n_tests times the protocol's alpha (the level of the intervals, 0.05 for 95 %)."""
    from benchmarks.common import config
    return n_tests * config.protocol()["alpha"]


def pearson(x, y):
    """Pearson's correlation of the paired values x, y (NaN with fewer than 3 pairs or a constant input)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if x.size < 3 or x.std() == 0 or y.std() == 0:
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])


def sampling_floor_ms(fs, interval=False):
    """The sampling floor (ms) of a point (Ts / sqrt 6) or an interval (Ts / sqrt 3) at `fs` (Hz)."""
    return MS_PER_S / fs / (FLOOR_DIV_INTERVAL if interval else FLOOR_DIV_POINT)


def detection(tp, fn, fp):
    """Sensitivity and PPV (fractions) of `tp` true, `fn` missed and `fp` false detections."""
    return {"tp": int(tp), "fn": int(fn), "fp": int(fp),
            "se": tp / (tp + fn) if tp + fn else float("nan"), "ppv": tp / (tp + fp) if tp + fp else float("nan")}


def paired_ratio(num_a, den_a, num_b, den_b, n_boot, seed):
    """Paired record-bootstrap difference of two pooled ratios (e.g. sensitivities) on the same records: b - a, its
    95 % interval, the unadjusted two-sided bootstrap p of a zero difference (``boot_p``) and `valid`, the count
    of resamples in which both ratios are defined (a resample with a zero denominator has no difference and enters
    neither the interval nor p). Inputs: per-record counts, same order."""
    na, da, nb_, db = (np.asarray(v, float) for v in (num_a, den_a, num_b, den_b))
    with np.errstate(invalid="ignore", divide="ignore"):
        d0 = nb_.sum() / db.sum() - na.sum() / da.sum()
    if na.size < 2:
        return {"d": float(d0), "ci": (float("nan"),) * 2, "p": float("nan"), "valid": 0}
    w = _weights(na.size, n_boot, seed)
    with np.errstate(invalid="ignore", divide="ignore"):
        d = (w @ nb_) / (w @ db) - (w @ na) / (w @ da)
    return {"d": float(d0), "ci": _ci(d), "p": boot_p(d, n_boot), "valid": int(np.isfinite(d).sum())}
