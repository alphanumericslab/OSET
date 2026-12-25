"""The evaluation of measured values against a reference value (the ST-level and the measurement sections): one
value per key (a key is (database, record, item, lead, quantity)), its error method − reference in the unit of the
quantity (µV, ms, deg, bpm), the named statistics of benchmarks.common.stats with record-bootstrap intervals, the
coverage, Pearson's r and the MAE over the SD of the reference values, the paired comparisons with the reference
row (Holm within a table, Benjamini-Hochberg across the tables of a report), the identical-output check, and for
the measurement section the family score (the median over a family's entries of MAE / SD of the reference, with
its record bootstrap and paired difference) and the agreement and Cohen's kappa of a binary measurement.

Rules (benchmarks/PROTOCOL.md): the record is the resampling unit (4000 resamples, seed 0, config/protocol.json),
however many values a record holds (several ST episodes, or twelve leads); a reference value the method does not
give is a counted miss (coverage), never an exclusion; the paired comparisons use the keys both methods give; a
value is bold only when its paired 95 % interval against the reference row excludes 0 after Holm adjustment within
its table (the methods compared, one statistic at a time; stats.highlight); the reference row is never bold. Angles (deg) are compared by their difference wrapped to (−180, 180].

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from benchmarks.common import config, stats

#: the statistics of a row whose paired difference can make it bold: (statistic, paired difference, higher is the side highlighted)
BOLD = (("robust_bias", "d_rbias_ci", False), ("robust_sd", "d_rsd_ci", False), ("sd", "d_sd_ci", False),
        ("rms", "d_rms_ci", False), ("mae_sd", "d_mae_sd_ci", False))


def boot():
    """(resamples, seed) of the record bootstrap (config/protocol.json)."""
    b = config.protocol()["bootstrap"]
    return b["resamples"], b["seed"]


def errors(values, angle=False):
    """{key: (record, error)} of {key: (record, reference, method value)} (NaN values left out); with `angle` the
    differences are wrapped to (−180, 180] deg."""
    out = {}
    for k, (r, ref, v) in values.items():
        if v is None or ref is None or not (np.isfinite(v) and np.isfinite(ref)):
            continue
        d = v - ref
        out[k] = (r, float(stats.wrap_deg(d)) if angle else float(d))
    return out


def evaluate_row(values, reference, angle=False):
    """The statistics of one method on one quantity.

    Parameters
    ----------
    values : dict
        {key: (record, reference value, method value)} of the keys the method gives (a value may be NaN: a miss).
    reference : dict
        {key: (record, reference value)} of every reference value of the quantity (the coverage denominator).
    angle : bool
        Angles in degrees (wrapped differences).

    Returns
    -------
    dict
        err (stats.error_stats), ci (stats.boot_error_ci), r and r_ci (Pearson), mae_sd and mae_sd_ci (MAE over the
        SD of the reference values of the scored keys), median_abs (median |error|), coverage and coverage_ci
        (the share of reference values the method gives), n_ref (reference values), records_ref, errors ({key:
        (record, error)}), pairs (n x 2: reference, method).
    """
    nb, seed = boot()
    e = errors(values, angle)
    keys = sorted(e)
    rec = np.asarray([e[k][0] for k in keys], dtype=object).astype(str)
    err = np.asarray([e[k][1] for k in keys], float)
    ref = np.asarray([values[k][1] for k in keys], float)
    val = np.asarray([values[k][2] for k in keys], float)
    out = {"errors": e, "n_ref": len(reference), "records_ref": len({r for r, _ in reference.values()}),
           "pairs": np.c_[ref, val] if keys else np.zeros((0, 2))}
    out["err"] = stats.error_stats(err, rec) if keys else None
    out["ci"] = stats.boot_error_ci(err, rec, nb, seed) if keys else {}
    nan2 = (float("nan"), float("nan"))
    if keys:
        _, s = stats.record_sums(rec, stats.pearson_columns(ref, ref + err if angle else val))
        out["r"], out["r_ci"], _ = stats.boot_sums(s, stats.pearson_from_sums, nb, seed)
        _, s = stats.record_sums(rec, stats.mae_sd_columns(ref, err))
        out["mae_sd"], out["mae_sd_ci"], _ = stats.boot_sums(s, stats.mae_sd_from_sums, nb, seed)
        out["median_abs"] = float(np.median(np.abs(err)))
    else:
        out.update(r=float("nan"), r_ci=nan2, mae_sd=float("nan"), mae_sd_ci=nan2, median_abs=float("nan"))
    # Coverage: per record, the reference values and those the method gives (the record bootstrap of the ratio).
    rr = sorted({r for r, _ in reference.values()})
    idx = {r: i for i, r in enumerate(rr)}
    den, num = np.zeros(len(rr)), np.zeros(len(rr))
    for k, (r, _) in reference.items():
        den[idx[r]] += 1
        num[idx[r]] += k in e
    out["coverage"] = float(num.sum() / den.sum()) if den.sum() else float("nan")
    out["coverage_ci"] = stats.boot_ratio_ci(num, den, nb, seed) if len(rr) >= 2 else nan2
    return out


def compare(a, b):
    """The paired comparison of method row `b` with the reference row `a` (evaluate_row outputs) on the keys both
    give: stats.paired (d_rms, d_sd, d_rbias, d_rsd with intervals; p of d_rms) and the paired difference of the
    MAE over the SD of the reference values (d_mae_sd, d_mae_sd_ci, p_mae_sd)."""
    nb, seed = boot()
    q = stats.paired(a["errors"], b["errors"], nb, seed)
    keys = sorted(set(a["errors"]) & set(b["errors"]))
    if keys:
        pa = {tuple(k): v for k, v in zip(_keys(a), a["pairs"])}
        rec = [a["errors"][k][0] for k in keys]
        ref = np.asarray([pa[k][0] for k in keys], float)
        ea = np.asarray([a["errors"][k][1] for k in keys], float)
        eb = np.asarray([b["errors"][k][1] for k in keys], float)
        d = stats.paired_sums(rec, stats.mae_sd_columns(ref, ea), stats.mae_sd_columns(ref, eb),
                              stats.mae_sd_from_sums, nb, seed)
        q.update(d_mae_sd=d["d"], d_mae_sd_ci=d["ci"], p_mae_sd=d["p"], d_mae_sd_p=d["p"])
    else:
        q.update(d_mae_sd=float("nan"), d_mae_sd_ci=(float("nan"),) * 2, p_mae_sd=float("nan"),
                 d_mae_sd_p=float("nan"))
    return q


def _keys(row):
    """The keys of a row's pairs, in the order of row["pairs"] (sorted)."""
    return sorted(row["errors"])


def identical(rows, order):
    """{method: the earlier method of `order` whose errors it repeats on every key} (reported as one method)."""
    seen, out = {}, {}
    for m in order:
        if m not in rows:
            continue
        sig = tuple(sorted((k, round(v[1], 6)) for k, v in rows[m]["errors"].items()))
        if sig in seen and sig:
            out[m] = seen[sig]
        else:
            seen.setdefault(sig, m)
    return out


def compare_table(rows, ref_row, twins=None):
    """{method: compare(rows[ref_row], rows[method])} for every method but the reference row and its twins, with
    the Holm-adjusted p of d_rms (p_holm) and of every difference (d_X_p_holm, stats.holm_family) within the
    table (the family: the methods of the table, one statistic at a time)."""
    twins = twins or {}
    out = {m: compare(rows[ref_row], r) for m, r in rows.items() if m != ref_row and m not in twins}
    ms = list(out)
    for m, h in zip(ms, stats.holm([out[m]["p"] for m in ms])):
        out[m]["p_holm"] = float(h)
    stats.holm_family([out[m] for m in ms])
    return out


def bh_across(tables):
    """Benjamini-Hochberg q (q_bh) of d_rms's p across every comparison of `tables` (a list of compare_table
    outputs), written into them; returns the count of tests and the count expected below alpha by chance."""
    flat = [(t, m) for t in tables for m in t]
    for (t, m), q in zip(flat, stats.bh([t[m]["p"] for t, m in flat])):
        t[m]["q_bh"] = float(q)
    n = sum(1 for t, m in flat if np.isfinite(t[m]["p"]))
    return n, n * config.protocol()["alpha"]


def bold_marks(q):
    """{statistic: bold} of a method row from its paired comparison `q` with the reference row (None: the reference
    row or a twin, never bold)."""
    return {s: bool(q and stats.highlight(q.get(d), q.get(d[:-3] + "_p_holm"), h)) for s, d, h in BOLD}


def cell(v, c=None, spec="+.1f"):
    """'v [low, high]' ('–' for a missing value; the value alone without an interval)."""
    if v is None or not np.isfinite(v):
        return "–"
    if c is None or not all(np.isfinite(c)):
        return format(v, spec)
    return f"{format(v, spec)} [{format(c[0], spec)}, {format(c[1], spec)}]"


def stat_cell(row, key, spec="+.1f"):
    """The statistic `key` of an evaluate_row output with its interval ('–' when not defined)."""
    e = row.get("err")
    if not e or not np.isfinite(e.get(key, np.nan)):
        return "–"
    return cell(e[key], row["ci"].get(key), spec)


def pct(v, c=None):
    """A share as 'percent [low, high]'."""
    if v is None or not np.isfinite(v):
        return "–"
    if c is None or not all(np.isfinite(c)):
        return f"{100 * v:.1f}"
    return f"{100 * v:.1f} [{100 * c[0]:.1f}, {100 * c[1]:.1f}]"


def flat(row, prefix=""):
    """The flat scores.csv fields of an evaluate_row output (and its comparison, when given as row['cmp'])."""
    out = {}
    if row.get("err"):
        out.update({f"{prefix}err_{k}": v for k, v in row["err"].items()})
    for k, c in (row.get("ci") or {}).items():
        out[f"{prefix}ci_{k}_low"], out[f"{prefix}ci_{k}_high"] = c
    for k in ("r", "mae_sd", "coverage"):
        out[f"{prefix}{k}"] = row.get(k)
        c = row.get(f"{k}_ci") or (float("nan"),) * 2
        out[f"{prefix}{k}_low"], out[f"{prefix}{k}_high"] = c
    out[f"{prefix}median_abs"] = row.get("median_abs")
    out[f"{prefix}n_ref"] = row.get("n_ref")
    q = row.get("cmp")
    if q:
        for k in ("d_rms", "d_sd", "d_rbias", "d_rsd", "d_mae_sd"):
            out[f"{prefix}{k}"] = q.get(k)
            out[f"{prefix}{k}_low"], out[f"{prefix}{k}_high"] = q.get(f"{k}_ci", (float("nan"),) * 2)
            out[f"{prefix}{k}_p"], out[f"{prefix}{k}_p_holm"] = q.get(f"{k}_p"), q.get(f"{k}_p_holm")
        out[f"{prefix}common_keys"] = q.get("n")
        out[f"{prefix}p"] = q.get("p")
        out[f"{prefix}p_holm"] = q.get("p_holm")
        out[f"{prefix}q_bh"] = q.get("q_bh")
    return out


# ---- family scores (the measurement section): the median over entries of the MAE over the SD of the reference ----

def _ref_err(row, keys=None):
    """(records, reference values, errors) of an evaluate_row output on `keys` (default: every scored key)."""
    ks = _keys(row)
    ref = {k: p[0] for k, p in zip(ks, row["pairs"])}
    keys = ks if keys is None else [k for k in ks if k in keys]
    return ([row["errors"][k][0] for k in keys], np.asarray([ref[k] for k in keys], float),
            np.asarray([row["errors"][k][1] for k in keys], float))


def _family_sums(blocks, recs):
    """records x 4E sums of the mae_sd columns of E entries (blocks: [(records, reference, errors)]) on the record
    index `recs` (sorted unique ids)."""
    idx = {r: i for i, r in enumerate(recs)}
    out = np.zeros((len(recs), 4 * len(blocks)))
    for j, (rec, ref, err) in enumerate(blocks):
        ii = np.asarray([idx[r] for r in rec], int)
        for c, col in enumerate(stats.mae_sd_columns(ref, err)):
            out[:, 4 * j + c] = np.bincount(ii, col, len(recs)) if ii.size else 0.0
    return out


def _median_mae_sd(s):
    """The median over entries of the MAE over the SD of the reference, from (m x 4E) sums (NaN entries left out)."""
    m = s.shape[0]
    v = stats.mae_sd_from_sums(s.reshape(-1, 4)).reshape(m, -1)
    if not v.shape[1]:
        return np.full(m, np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)     # a resample in which every entry is NaN
        return np.nanmedian(v, axis=1)


def family_score(rows):
    """The family score of one method: the median over its entries (evaluate_row outputs `rows`) of the MAE over the
    SD of the reference values, with its 95 % record-bootstrap interval (every entry resampled by the same records).
    Returns (value, (low, high)); NaN without entries."""
    rows = [r for r in rows if r and r["errors"]]
    if not rows:
        return float("nan"), (float("nan"),) * 2
    nb, seed = boot()
    blocks = [_ref_err(r) for r in rows]
    recs = sorted({x for b in blocks for x in b[0]})
    v, ci, _ = stats.boot_sums(_family_sums(blocks, recs), _median_mae_sd, nb, seed)
    return v, ci


def family_paired(rows_a, rows_b):
    """The paired difference of family scores b - a on the entries both give (rows_a, rows_b: {entry: evaluate_row
    output}), each entry on the keys both give: {d, ci, p (two-sided bootstrap, floored at 1 / resamples),
    entries}."""
    nb, seed = boot()
    common = [e for e in rows_a if e in rows_b and rows_a[e]["errors"] and rows_b[e]["errors"]]
    ba, bb = [], []
    for e in common:
        keys = set(rows_a[e]["errors"]) & set(rows_b[e]["errors"])
        if keys:
            ba.append(_ref_err(rows_a[e], keys))
            bb.append(_ref_err(rows_b[e], keys))
    nan2 = (float("nan"),) * 2
    if not ba:
        return {"d": float("nan"), "ci": nan2, "p": float("nan"), "entries": 0}
    recs = sorted({x for b in ba for x in b[0]})
    sa, sb = _family_sums(ba, recs), _family_sums(bb, recs)
    d0 = float(_median_mae_sd(sb.sum(axis=0)[None, :])[0] - _median_mae_sd(sa.sum(axis=0)[None, :])[0])
    if len(recs) < 2:
        return {"d": d0, "ci": nan2, "p": float("nan"), "entries": len(ba)}
    w = stats._weights(len(recs), nb, seed)
    d = _median_mae_sd(w @ sb) - _median_mae_sd(w @ sa)
    d = d[np.isfinite(d)]
    p = 2.0 * min(np.mean(d <= 0), np.mean(d >= 0)) if d.size else float("nan")
    return {"d": d0, "ci": stats._ci(d), "p": float(min(1.0, max(p, 1.0 / nb))) if d.size else float("nan"),
            "entries": len(ba)}


def agreement(values, reference):
    """Agreement of a binary method value with a binary reference, one value per record: {values: {record: 0/1},
    reference: {record: 0/1}} -> {n, n_ref, coverage, agree, agree_ci, kappa, kappa_ci, ref_pos, method_pos} (Cohen's
    kappa; record bootstrap; a reference record the method does not give is a miss)."""
    nb, seed = boot()
    recs = sorted(r for r in reference if r in values)
    nan2 = (float("nan"),) * 2
    out = {"n": len(recs), "n_ref": len(reference), "coverage": len(recs) / len(reference) if reference else
           float("nan")}
    if not recs:
        return {**out, "agree": float("nan"), "agree_ci": nan2, "kappa": float("nan"), "kappa_ci": nan2,
                "ref_pos": float("nan"), "method_pos": float("nan")}
    a = np.asarray([values[r] for r in recs], float)
    b = np.asarray([reference[r] for r in recs], float)
    cols = np.column_stack([np.ones(a.size), a * b, a, b])     # n, both 1, method 1, reference 1

    def stat(s, kappa):
        n, both, ma, rb = (s[:, i] for i in range(4))
        po = (both + (n - ma - rb + both)) / n
        pe = (ma / n) * (rb / n) + (1 - ma / n) * (1 - rb / n)
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(pe < 1, (po - pe) / (1 - pe), np.nan) if kappa else po
    out["agree"], out["agree_ci"], _ = stats.boot_sums(cols, lambda s: stat(s, False), nb, seed)
    out["kappa"], out["kappa_ci"], _ = stats.boot_sums(cols, lambda s: stat(s, True), nb, seed)
    out["ref_pos"], out["method_pos"] = float(b.mean()), float(a.mean())
    return out
