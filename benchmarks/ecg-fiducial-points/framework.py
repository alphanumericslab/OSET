"""The shared flow of the delineation benchmarks: raw outputs (cached), keyed rows, the evaluation of every point
(detection and error, with record-bootstrap intervals), the paired comparisons with the reference row, the OSET
default Per-beat median (OSET) (Holm within each table, Benjamini-Hochberg across the tables), the bold rule, the
identical-output check, the error-correlation matrices, the figures and the report sections.

The protocol is benchmarks/PROTOCOL.md (protocol_version 2 of config/protocol.json, which holds its parameters):
the headline of a point is its robust bias and robust SD (of the per-record median errors), its pooled mean, SD and
RMS beside them, and its Se within the CSE tolerance; a value is bold only when its paired record-bootstrap
interval against the reference row excludes 0 after Holm adjustment within its table (the methods compared, one
statistic at a time; stats.highlight), on the side of a lower error or a higher Se, and never on a tuning list or on
a record set that holds one. No minimal relevant difference and no floor enter the rule.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import argparse
import sys
import time

import numpy as np

from benchmarks.common import config, metadata, models, report, runner, stats, style
from benchmarks.ecg_fiducial_points import methods as M
from benchmarks.ecg_fiducial_points.scoring import INTERVALS, LABELS

BOUND_FLAG_SHARE = 0.05         # fraction: a point on its search bound in at least this share of values is flagged


#: the start of the current benchmark (set by ``parser``), for the run time of the report
_START = [time.time()]


def parser(doc):
    """The common command line of a delineation benchmark."""
    _START[0] = time.time()
    ap = argparse.ArgumentParser(description=doc.strip().splitlines()[0])
    ap.add_argument("--methods", default="all", help="comma-separated methods (default all): " + ", ".join(M.METHODS))
    ap.add_argument("--workers", type=int, default=runner.DEFAULT_WORKERS, help="worker processes")
    ap.add_argument("--limit", type=int, default=0, help="only the first N records of each list (0: all; reported)")
    ap.add_argument("--no-cache", action="store_true", help="delineate again even when a cached raw output exists")
    ap.add_argument("--out", default="", help="results root (default benchmarks/: <application>/<benchmark>/results)")
    ap.add_argument("--allow-dirty", action="store_true", help="run on a tree with uncommitted changes (marked)")
    return ap


def _raw_task(item, stage, db, method, fn, use_cache, extra):
    return runner.cached(stage, db, method, str(item), lambda: fn(item, method, *extra), use_cache)


#: the external methods left out of the current benchmark, {key: reason} (set by ``select_methods``; stated in the
#: report's Methods section)
SKIPPED = {}


def select_methods(args, allowed_external=None):
    """The methods of --methods that can run here: an external method whose program or package is missing
    (methods.available) is skipped with a message (kept in SKIPPED for the report), never a failure;
    `allowed_external` (keys) limits the external methods a benchmark scores (None: all)."""
    SKIPPED.clear()
    out = []
    for m in M.selected(args.methods):
        if M.is_external(m):
            if allowed_external is not None and m not in allowed_external:
                continue
            ok, why = M.available(m)
            if not ok:
                SKIPPED[m] = why
                print(f"  {M.label(m)}: skipped: {why}", file=sys.stderr)
                continue
        out.append(m)
    return out


def skipped_note():
    """The report sentence on the external methods skipped by this run ('' when none)."""
    if not SKIPPED:
        return ""
    return (" **Skipped here** (a missing dependency, stated, not a failure): "
            + "; ".join(f"{M.label(m)} ({why})" for m, why in SKIPPED.items()) + ".")


def prefetcher(db, args, span_fn=None, r_source="pipeline"):
    """The prefetch of raw_outputs for database `db`: ecg-kit on every record not yet cached, one MATLAB start per
    batch (benchmarks.common.external.records.prefetch), the pipeline's R peaks computed first in parallel."""
    from benchmarks.common.external import records

    def run(m, recs):
        records.prefetch(db, recs, m, span_fn, r_source, not args.no_cache,
                         lambda t: print(t, file=sys.stderr, flush=True), args.workers)
    return run


def raw_outputs(stage, db, fn, items, methods, args, extra=(), ext_fn=None, ext_extra=None, prefetch=None):
    """{method: {str(item): raw output}} of fn(item, method, *extra), cached per record, in parallel. An external
    method (methods.is_external) runs ext_fn(item, method, *ext_extra) (ext_extra: `extra` when None), after
    prefetch(method, items not cached) when given (ecg-kit: one MATLAB start per batch)."""
    out = {}
    for m in methods:
        f, ex = fn, extra
        if M.is_external(m):
            if ext_fn is None:
                raise ValueError(f"{stage}: no external entry point for {m}")
            f, ex = ext_fn, (extra if ext_extra is None else ext_extra)
            if prefetch is not None:
                todo = [i for i in items if args.no_cache or not runner.is_cached(stage, db, m, str(i))]
                if todo:
                    prefetch(m, todo)
        res = runner.pmap(_raw_task, items, (stage, db, m, f, not args.no_cache, tuple(ex)), args.workers,
                          f"{stage} {m}")
        out[m] = {str(i): r for i, r in zip(items, res)}
        bad = [(i, r) for i, r in out[m].items() if "error" in r]
        if bad:
            print(f"  {stage} {m}: {len(bad)} record(s) failed, first: {bad[0][0]} {bad[0][1]['error']}",
                  file=sys.stderr)
    return out


def limit(recs, args):
    return list(recs)[:args.limit] if args.limit else list(recs)


def _select(a, k, recs=None, lead=None):
    s = a["point"] == k
    if recs is not None:
        s &= np.isin(a["rec"], list(recs))
    if lead is not None:
        s &= a["lead"] == lead
    return s


def point_eval(a, k, tol, recs=None, stratum=None, boot=True, keys=None):
    """Detection and error of point `k` in rows `a` (optionally restricted to records `recs`, a stratum, or the
    (record, beat) pairs in `keys`)."""
    p = config.protocol()
    nb, seed = p["bootstrap"]["resamples"], p["bootstrap"]["seed"]
    cse = p["cse_tolerance_ms"].get(k)
    s = _select(a, k, recs)
    if stratum is not None:
        s &= a["stratum"] == stratum
    if keys is not None:
        s &= np.asarray([(r, b) in keys for r, b in zip(a["rec"], a["beat"])], bool)
    rec, ref, val, det, err, bnd = (a[c][s] for c in ("rec", "ref", "val", "detected", "err", "bound"))
    # A method value counts only on a matched beat; a missed beat leaves its reference point an FN, never an
    # exclusion, so a method cannot gain accuracy by skipping hard beats (review 8538c64, item 70).
    has_ref, has_val = np.isfinite(ref), np.isfinite(val) & det
    pair = has_ref & has_val
    ae = np.abs(np.where(pair, err, np.inf))
    # A tolerance of inf keeps every pair (the paper's convention in wavedet_martinez).
    within = pair & (ae <= tol)
    # A pair beyond the tolerance is an FN and an FP, and stays out of the error statistics (item 126). The pairing
    # tolerance defines TP / FN / FP only: the Se at it is not a performance claim.
    beyond = pair & ~within
    tp, fn, fp = within, has_ref & ~within, has_val & ~within
    out = {"ref_n": int(has_ref.sum()), "detected": int((has_ref & det).sum()), "beyond": int(beyond.sum()),
           **stats.detection(tp.sum(), fn.sum(), fp.sum()), "err": stats.error_stats(err[within], rec[within])}
    in_cse = (ae <= cse) if cse is not None else np.zeros(ae.size, bool)
    # The headline sensitivity: the share of reference points the method gives within the CSE tolerance (item 124).
    if cse is not None:
        out["se_cse"] = float(in_cse.sum() / has_ref.sum()) if has_ref.sum() else float("nan")
        out["cse_tp"] = int(in_cse.sum())
        out["cse_ms"] = cse
    recs_u, inv = np.unique(rec, return_inverse=True) if rec.size else (np.zeros(0), np.zeros(0, int))
    cnt = lambda v: np.bincount(inv, v.astype(float), recs_u.size)
    # Per-record counts (reference points, within the CSE tolerance), for the paired Se comparison.
    out["rec_counts"] = {str(r): (float(n), float(c)) for r, n, c in zip(recs_u, cnt(has_ref), cnt(in_cse))}
    curve = [(ae <= t) for t in p["tolerance_curve_ms"]]
    out["tol_curve"] = [float(c.sum() / has_ref.sum()) if has_ref.sum() else float("nan") for c in curve]
    # Per-record counts, so that the bootstrap resamples records: beats of one record are not independent
    # (item 73).
    if boot and recs_u.size:
        nref = cnt(has_ref)
        out["se_ci"] = stats.boot_ratio_ci(cnt(tp), nref, nb, seed)
        out["ppv_ci"] = stats.boot_ratio_ci(cnt(tp), cnt(tp) + cnt(fp), nb, seed)
        if cse is not None:
            out["se_cse_ci"] = stats.boot_ratio_ci(cnt(in_cse), nref, nb, seed)
        out["tol_curve_ci"] = [stats.boot_ratio_ci(cnt(c), nref, nb, seed) for c in curve]
        out["ci"] = stats.boot_error_ci(err[within], rec[within], nb, seed)
    # The share of values on a search bound shows a point the delineator could not place.
    b = bnd[has_val & (bnd >= 0)]
    out["bound"] = (float(b.mean()), int(b.size)) if b.size else None
    out["abs_err"] = ae[within]
    out["pairs_xy"] = np.c_[ref[within], val[within]] if within.any() else np.zeros((0, 2))
    out["pairs_rec"] = rec[within]
    out["pairs_err"] = err[within]
    return out


def evaluate(rows, keys, recs=None, tol=None, boot=True, beat_keys=None):
    """{key: {method: point_eval}} of every method's rows (dict method -> arrays); tol {key: ms} overrides the
    protocol's point tolerances; beat_keys restricts to a set of (record, beat)."""
    tol = tol or config.protocol()["point_tolerance_ms"]
    return {k: {m: point_eval(a, k, tol[k], recs, boot=boot, keys=beat_keys) for m, a in rows.items()} for k in keys}


def keyed(a, k, recs=None, tol=None):
    """{(record, beat, lead, point): (record, error)} of the scored pairs of point k (within the pairing tolerance)."""
    tol = tol if tol is not None else config.protocol()["point_tolerance_ms"][k]
    s = _select(a, k, recs) & np.isfinite(a["err"]) & a["detected"] & (np.abs(a["err"]) <= tol)
    return {(r, b, ld, k): (r, e) for r, b, ld, e in zip(a["rec"][s], a["beat"][s], a["lead"][s], a["err"][s])}


def identical(rows, methods, recs=None):
    """{method: the earlier method whose outputs it repeats}: two methods are identical on a benchmark when every
    row of the scored records has the same detection flag and the same value (NaN equal to NaN). Such a pair is
    reported as one method, never ranked as two."""
    def sig(a):
        s = np.ones(a["rec"].size, bool) if recs is None else np.isin(a["rec"], list(recs))
        return {(r, b, ld, k): (bool(d), None if not np.isfinite(v) else round(float(v), 6))
                for r, b, ld, k, d, v in zip(a["rec"][s], a["beat"][s], a["lead"][s], a["point"][s], a["detected"][s],
                                             a["val"][s])}
    sigs, out = {}, {}
    for m in methods:
        if m not in rows:
            continue
        sm = sig(rows[m])
        twin = next((o for o, so in sigs.items() if so == sm), None)
        if twin is not None:
            out[m] = twin
        else:
            sigs[m] = sm
    return out


def identical_note(twins):
    """The report sentence of the identical methods ('' when none)."""
    if not twins:
        return ""
    pairs = "; ".join(f"{M.label(m)} gives the same output as {M.label(t)}" for m, t in twins.items())
    return (f"**Identical outputs**: {pairs} on every scored point of this benchmark; each such pair is one method "
            "here, ranked once (under the first label) and never bold.")


def ref_of(cmp, k):
    """The reference row the comparisons of key `k` used (each comparison of ``compare`` holds it), else the active
    reference row (methods.reference_row)."""
    return next((q["reference_row"] for q in (cmp or {}).get(k, {}).values() if "reference_row" in q),
                M.reference_row())


def compare(rows, keys, recs=None, ev=None, twins=None):
    """{key: {method: paired comparison with the reference row}} with Holm-adjusted p within each key's
    table (p_holm of ΔRMS, and d_X_p_holm of every difference, stats.holm_family) and BH q across every table of the
    benchmark; with `ev` (evaluate's output on the same records), also the
    paired difference of the Se within the CSE tolerance (d_se_cse, its interval). A method identical to an earlier
    one (`twins`) is not compared again. The reference row is the active one (methods.reference_row: the
    benchmark's row of config/protocol.json reference_method_by_scenario, else reference_method); a table (key) in
    which that row has no scored pair falls back to reference_method. Every comparison holds the row it used
    (``reference_row``; ``ref_of``)."""
    p = config.protocol()
    nb, seed = p["bootstrap"]["resamples"], p["bootstrap"]["seed"]
    twins = twins or {}
    out = {}
    # Join on (record, beat, lead, point) so both methods are compared on exactly the same pairs (item 71).
    for k in keys:
        ref = M.reference_row()
        a = keyed(rows[ref], k, recs) if ref in rows else {}
        if not a and ref != M.DEFAULT:
            # the pre-registered row is not in this table: reference_method, and the row used is recorded
            ref = M.DEFAULT
            a = keyed(rows[ref], k, recs) if ref in rows else {}
        if ref not in rows:
            continue
        out[k] = {m: stats.paired(a, keyed(r, k, recs), nb, seed) for m, r in rows.items()
                  if m != ref and m not in twins}
        for q in out[k].values():
            q["reference_row"] = ref
        if ev is not None and ev[k][ref].get("cse_ms") is not None:
            ca = ev[k][ref]["rec_counts"]
            for m in out[k]:
                cb = ev[k][m]["rec_counts"]
                rr = sorted(set(ca) | set(cb))
                # The same records for both methods: the resample keeps the pairing.
                d = stats.paired_ratio([ca.get(r, (0, 0))[1] for r in rr], [ca.get(r, (0, 0))[0] for r in rr],
                                       [cb.get(r, (0, 0))[1] for r in rr], [cb.get(r, (0, 0))[0] for r in rr], nb,
                                       seed)
                out[k][m].update({"d_se_cse": d["d"], "d_se_cse_ci": d["ci"], "d_se_cse_p": d["p"]})
        # Holm controls the family-wise error within the methods of one table, one statistic at a time.
        ms = list(out[k])
        for m, h in zip(ms, stats.holm([out[k][m]["p"] for m in ms])):
            out[k][m]["p_holm"] = float(h)
        stats.holm_family([out[k][m] for m in ms])
    # Benjamini-Hochberg across every table of the report bounds the false discoveries of the whole benchmark.
    flat = [(k, m) for k in out for m in out[k]]
    for (k, m), q in zip(flat, stats.bh([out[k][m]["p"] for k, m in flat])):
        out[k][m]["q_bh"] = float(q)
    return out


def ci(v, c, spec="+.1f"):
    """`v` with its interval `c` as 'v [low, high]' (signed by default)."""
    if v is None or not np.isfinite(v):
        return "–"
    if c is None or not all(np.isfinite(c)):
        return format(v, spec)
    return f"{format(v, spec)} [{format(c[0], spec)}, {format(c[1], spec)}]"


def pct_ci(v, c):
    if v is None or not np.isfinite(v):
        return "–"
    return f"{100 * v:.1f} [{100 * c[0]:.1f}, {100 * c[1]:.1f}]" if c and all(np.isfinite(c)) else f"{100 * v:.1f}"


def bound_cell(b):
    if not b:
        return "–"
    t = f"{100 * b[0]:.1f} %"
    return t + " †" if b[0] >= BOUND_FLAG_SHARE else t


def floor_line(floors, k, fs):
    """The floors of point k: the sampling floor and any benchmark floor (name, ms, n, rule)."""
    parts = [(f"sampling {stats.sampling_floor_ms(fs, k in INTERVALS):.2f} ms (Ts/√{'3' if k in INTERVALS else '6'}, "
             f"{fs:g} Hz)")]
    for name, v, n, rule in floors.get(k, []):
        parts.append(f"{name} {v:.1f} ms (n = {n}; {rule})")
    return "Floors: " + "; ".join(parts) + "."


def method_label(m, twins=None):
    """The label of method `m`, with '(identical to ...)' when it repeats an earlier method's outputs."""
    t = (twins or {}).get(m)
    return M.label(m) + (f" (identical to {M.label(t)})" if t else "")


#: (statistic, its paired difference in compare, higher is the side highlighted) of the bold cells of the accuracy
#: table
BOLD_STATS = (("se_cse", "d_se_cse_ci", True), ("robust_bias", "d_rbias_ci", False), ("robust_sd", "d_rsd_ci", False),
              ("sd", "d_sd_ci", False), ("rms", "d_rms_ci", False))


def bold_marks(q, may_bold):
    """{statistic: bold} of one method's row from its paired comparison `q` (the highlight rule, stats.highlight:
    the interval excludes 0 after Holm adjustment within the table)."""
    return {s: bool(may_bold and q and stats.highlight(q.get(d), q.get(d[:-3] + "_p_holm"), h))
            for s, d, h in BOLD_STATS}


def accuracy_table(ev, cmp, k, methods, may_bold=True, twins=None):
    """The headline table of point k: per method, the records and reference points, the Se within the CSE
    tolerance, the robust bias and robust SD, and beside them the pooled mean, SD and RMS, each with its 95 %
    record-bootstrap interval; bold by the highlight rule (paired interval against the reference row excluding 0
    after Holm adjustment within the table)."""
    S = stats.STATISTICS
    cse = ev[k][methods[0]].get("cse_ms")
    ref = ref_of(cmp, k)
    rows = []
    for m in methods:
        r = ev[k][m]
        e, c = r["err"], r.get("ci", {})
        q = cmp.get(k, {}).get(m) if m != ref and m not in (twins or {}) else None
        b = bold_marks(q, may_bold)
        se = pct_ci(r.get("se_cse", float("nan")), r.get("se_cse_ci")) if cse else "–"
        if not e:
            rows.append([method_label(m, twins), 0, r["ref_n"], se] + ["–"] * 5)
            continue
        rows.append([method_label(m, twins) + (" (reference row)" if m == ref else ""), e["records"],
                     r["ref_n"], report.bold(se, b["se_cse"]),
                     report.bold(ci(e["robust_bias"], c.get("robust_bias")), b["robust_bias"]),
                     report.bold(ci(e["robust_sd"], c.get("robust_sd"), ".1f"), b["robust_sd"]),
                     ci(e["mean"], c.get("mean")), report.bold(ci(e["sd"], c.get("sd"), ".1f"), b["sd"]),
                     report.bold(ci(e["rms"], c.get("rms"), ".1f"), b["rms"])])
    return report.table(["Method", S["records"][0], "Reference points n",
                         f"Se within CSE ±{cse:g} ms % [95 % CI]" if cse else "Se within CSE (no CSE tolerance)",
                         f"{S['robust_bias'][0]} (ms) [95 % CI]", f"{S['robust_sd'][0]} (ms) [95 % CI]",
                         f"{S['mean'][0]} (ms) [95 % CI]", f"{S['sd'][0]} (ms) [95 % CI]",
                         f"{S['rms'][0]} (ms) [95 % CI]"], rows, [None, "d", "d"] + [None] * 6)


def point_tables(ev, cmp, k, methods, floors, fs, tol, may_bold=True, twins=None):
    """The accuracy, detection, error and comparison tables of point k."""
    S = stats.STATISTICS
    twins = twins or {}
    d_rows = []
    for m in methods:
        r = ev[k][m]
        d_rows.append([method_label(m, twins), r["ref_n"], r["detected"], r["tp"], r["fn"], r["fp"], r["beyond"],
                       pct_ci(r["se"], r.get("se_ci")), pct_ci(r["ppv"], r.get("ppv_ci")), bound_cell(r["bound"])])
    det = report.table(["Method", "Reference points", "On detected beats", "TP", "FN", "FP",
                        f"Beyond ±{tol:g} ms", (f"Se at the ±{tol:g} ms pairing tolerance % [95 % CI] (not a "
                                                 "performance claim)"), f"{S['ppv'][0]} % [95 % CI]", "On bound"],
                       d_rows, [None, "d", "d", "d", "d", "d", "d", None, None, None])
    loc, spread = [], []
    for m in methods:
        r = ev[k][m]
        e, c = r["err"], r.get("ci", {})
        if not e:
            # no scored pair (e.g. a point the method never gives): the counts are 0
            loc.append([method_label(m, twins), 0, 0] + ["–"] * 4)
            spread.append([method_label(m, twins)] + ["–"] * 6)
            continue
        loc.append([method_label(m, twins), e["records"], e["n"], ci(e["mean"], c.get("mean")),
                    ci(e["median"], c.get("median")),
                    ci(e["p5"], c.get("p5")) + " / " + ci(e["p95"], c.get("p95")),
                    ci(100 * e["gross"], [100 * v for v in c.get("gross", (np.nan, np.nan))], ".1f")])
        spread.append([method_label(m, twins), ci(e["sd"], c.get("sd"), ".1f"), ci(e["rms"], c.get("rms"), ".1f"),
                       ci(e["mae"], c.get("mae"), ".1f"), ci(e["sd_trim90"], c.get("sd_trim90"), ".1f"),
                       ci(e["mean_within_sd"], c.get("mean_within_sd"), ".1f"),
                       ci(e["rms_rec_median"], c.get("rms_rec_median"), ".1f")])
    t_loc = report.table(["Method", S["records"][0], S["n"][0], f"{S['mean'][0]} (ms) [95 % CI]",
                          f"{S['median'][0]} (ms) [95 % CI]", "p5 / p95 (ms) [95 % CI]",
                          f"{S['gross'][0]} (%) [95 % CI]"], loc, [None, "d", "d", None, None, None, None])
    t_spread = report.table(["Method", f"{S['sd'][0]} (ms) [95 % CI]", f"{S['rms'][0]} (ms) [95 % CI]",
                             f"{S['mae'][0]} (ms) [95 % CI]", f"{S['sd_trim90'][0]} (ms) [95 % CI]",
                             f"{S['mean_within_sd'][0]} (ms) [95 % CI]", f"{S['rms_rec_median'][0]} (ms) [95 % CI]"],
                            spread, [None] * 7)
    out = [f"#### {LABELS[k]}", "", ("Accuracy (the headline: Se within the CSE tolerance, robust bias and robust "
           "SD of the per-record median errors, and beside them the pooled mean, SD and RMS; bold: the paired 95 % "
           f"interval against the reference row, {M.label(ref_of(cmp, k))}, excludes 0 after Holm adjustment within this "
           "table (the methods compared, one statistic at a time), on the side of a lower error or a higher Se"
           + ("" if may_bold else "; this record set is never bold") + "):"), "",
           accuracy_table(ev, cmp, k, methods, may_bold, twins), "",
           (f"Detection (the ±{tol:g} ms pairing tolerance defines TP, FN and FP of the error statistics; the Se at it "
            "is not a performance claim):"), "", det, "",
           "Error, location (ms; method − reference, on the pairs within the pairing tolerance):", "", t_loc, "",
           "Error, spread (ms):", "", t_spread, "", floor_line(floors, k, fs), ""]
    if cmp.get(k):
        c_rows = []
        for m in methods:
            if m == ref_of(cmp, k) or m not in cmp[k]:
                continue
            q = cmp[k][m]
            bb = lambda key, h=False, q=q: may_bold and stats.highlight(q.get(key), q.get(key[:-3] + "_p_holm"), h)
            pp = (lambda v, c: "–" if v is None or not np.isfinite(v) else
                  f"{100 * v:+.1f} [{100 * c[0]:+.1f}, {100 * c[1]:+.1f}]" if c and all(np.isfinite(c))
                  else f"{100 * v:+.1f}")
            c_rows.append([M.label(m), q["n"], q["records"], q["only_a"], q["only_b"],
                           report.bold(ci(q["d_rms"], q["d_rms_ci"]), bb("d_rms_ci")),
                           report.bold(ci(q["d_sd"], q["d_sd_ci"]), bb("d_sd_ci")),
                           report.bold(ci(q["d_rbias"], q["d_rbias_ci"]), bb("d_rbias_ci")),
                           report.bold(ci(q["d_rsd"], q["d_rsd_ci"]), bb("d_rsd_ci")),
                           report.bold(pp(q.get("d_se_cse"), q.get("d_se_cse_ci")), bb("d_se_cse_ci", True)),
                           stats.verdict(q["d_rms"], q["d_rms_ci"], q.get("p_holm")),
                           q["p"], q.get("p_holm"), q.get("q_bh")])
        alpha = config.protocol()["alpha"]
        out += [(f"Paired with the reference row, {M.label(ref_of(cmp, k))}, joined on the keys (Δ = method − reference "
                 f"row over the common pairs, the same resampled records for both; Δ abs. robust bias compares the "
                 f"magnitudes): {len(c_rows)} tests of ΔRMS, {alpha * len(c_rows):.2f} expected below α = {alpha:g} "
                 f"by chance alone; Holm within this table ({len(c_rows)} comparisons per statistic); bold: the "
                 "interval excludes 0 after Holm adjustment, on the side of a lower error or a higher Se; ΔRMS, Holm: "
                 "the wording of that test."), "",
                report.table(["Method", "Common pairs", "Records", "Default only", "Method only",
                              "ΔRMS (ms) [95 % CI]", "ΔSD pooled (ms) [95 % CI]", "Δ abs. robust bias (ms) [95 % CI]",
                              "Δrobust SD (ms) [95 % CI]", "ΔSe within CSE (pct points) [95 % CI]",
                              "ΔRMS, Holm (this table)", "p (bootstrap, ΔRMS)", "p (Holm, this table)",
                              "q (BH, all tables)"], c_rows,
                             [None, "d", "d", "d", "d", None, None, None, None, None, None, ".4f", ".4f", ".4f"]), ""]
    return out


def _robust_cell(r):
    """'robust bias / robust SD / Se within CSE' of one point_eval ('–' parts where undefined)."""
    e = r["err"]
    if not e:
        return "–"
    se = f"{100 * r['se_cse']:.1f}" if np.isfinite(r.get("se_cse", np.nan)) else "–"
    rsd = f"{e['robust_sd']:.1f}" if np.isfinite(e["robust_sd"]) else "–"
    return f"{e['robust_bias']:+.1f} / {rsd} / {se}"


def overview(ev, keys, methods, twins=None):
    """Robust bias (ms) / robust SD (ms) / Se within the CSE tolerance (%) per point and method; never bold."""
    rows = [[method_label(m, twins)] + [_robust_cell(ev[k][m]) for k in keys] for m in methods]
    return report.table(["Method"] + [LABELS[k] for k in keys], rows, [None] * (len(keys) + 1))


OVERVIEW_TITLE = "robust bias (ms) / robust SD (ms) / Se within the CSE tolerance (%)"
ALL_STRATA = "all"              # the column of every beat, whatever its class, in the beat-type tables


def strata_eval(rows, keys, methods, recs, strata, boot=True):
    """{stratum: {key: {method: point_eval}}} on records `recs` for every stratum, and ALL_STRATA (every beat)."""
    tol = config.protocol()["point_tolerance_ms"]
    return {st: {k: {m: point_eval(rows[m], k, tol[k], recs, None if st == ALL_STRATA else st, boot=boot)
                     for m in methods} for k in keys} for st in tuple(strata) + (ALL_STRATA,)}


def strata_table(sev, keys, methods):
    """The beat-type table of strata_eval's `sev`: per (point, method) and stratum, the Se within the CSE tolerance
    (%), the robust bias and robust SD, m ± s (the mean error and the mean within-record SD, Martínez et al. 2004's
    statistics), and the reference points n with their records. A stratum without a reference point is left out.
    Never bold (the classes are small)."""
    strata = [st for st in sev if any(sev[st][k][m]["ref_n"] for k in keys for m in methods)]
    out = []
    for k in keys:
        for m in methods:
            cells = [LABELS[k], M.label(m)]
            for st in strata:
                r = sev[st][k][m]
                e = r["err"]
                n = f"({r['ref_n']} / {e['records'] if e else 0})"
                sd = e["mean_within_sd"] if e else float("nan")
                ms = f"{e['mean']:+.1f} ± {sd:.1f}" if e and np.isfinite(sd) else (f"{e['mean']:+.1f}" if e else "–")
                cells.append("–" if not r["ref_n"] else f"– {n}" if not e else f"{_robust_cell(r)} / {ms} {n}")
            out.append(cells)
    return report.table(["Point", "Method"] + [f"{st}: robust bias / robust SD / Se within CSE % / m ± s (ms) "
                                               "(n / records)" for st in strata], out, [None] * (2 + len(strata)))


def record_median_errors(ev_k_m):
    """{record: median error (ms)} of one point_eval (the pairs within the pairing tolerance)."""
    recs, med = stats.record_medians(ev_k_m["pairs_err"], ev_k_m["pairs_rec"])
    return {str(r): float(v) for r, v in zip(recs, med)}


def error_correlation(ev, keys, methods, folder, title, twins=None):
    """The Pearson correlation of the per-record median errors between methods, per point, on the records both
    give: (markdown lines with one matrix table per point and the figure, scores rows). It shows how independent
    the inputs of a fusion are (a correlation near 1: the same errors)."""
    ms = [m for m in methods if m not in (twins or {})]
    if len(ms) < 2:
        return [], []
    panels, md, rows = [], [], []
    for k in keys:
        med = {m: record_median_errors(ev[k][m]) for m in ms}
        mat = np.full((len(ms), len(ms)), np.nan)
        nmin = None
        for i, a in enumerate(ms):
            for j, b in enumerate(ms):
                common = sorted(set(med[a]) & set(med[b]))
                mat[i, j] = stats.pearson([med[a][r] for r in common], [med[b][r] for r in common])
                if i < j:
                    nmin = len(common) if nmin is None else min(nmin, len(common))
                    rows.append({"part": "error_correlation", "point": k, "method": a, "method_b": b,
                                 "pearson_r": mat[i, j], "records": len(common)})
        if not np.isfinite(mat).any():
            continue
        panels.append((LABELS[k], mat, nmin or 0))
        md += [f"{LABELS[k]} (records with both medians: at least {nmin or 0}):", "",
               report.table(["Method"] + [M.label(m) for m in ms],
                            [[M.label(a)] + [report.fmt(mat[i, j], ".2f") for j in range(len(ms))]
                             for i, a in enumerate(ms)], [None] * (len(ms) + 1)), ""]
    if not panels:
        return [], []
    style.save(style.correlation_grid(panels, [M.label(m) for m in ms], f"{title}: error correlation"),
               folder / "figures", "error_correlation")
    head = ["### Error correlation between methods", "",
            ("Pearson correlation of the per-record median errors (ms; method − reference, pairs within the pairing "
             "tolerance) between methods, per point, on the records both give a median for: how independent the "
             "inputs of a fusion are (near 1: the same errors, little to gain by fusing them). Never bold."), "",
            ("**Figure.** Correlation matrices of the per-record median errors between methods, one panel per point "
             "(colour from −1 to 1; each cell prints r). ![error correlation](figures/error_correlation.png)"), ""]
    return head + md, rows


def figures(ev, keys, methods, folder, ref_label, fs, floors_plot, title):
    """Agreement grids (one per point), the ECDF grid and the tolerance grid; returns markdown lines with a full
    caption per figure."""
    p = config.protocol()
    ts = 1000.0 / fs
    names = []
    # One agreement grid (scatter and Bland-Altman per method) per point.
    for k in keys:
        rows = []
        for m in methods:
            r = ev[k][m]
            if len(r["pairs_xy"]):
                rows.append((M.label(m), M.index(m), r["pairs_xy"], r.get("ci", {})))
        if not rows:
            continue
        unit = f"{LABELS[k]} (ms)" if k in INTERVALS else f"{LABELS[k]} from the reference R peak (ms)"
        fl = {"sampling": stats.sampling_floor_ms(fs, k in INTERVALS), **floors_plot.get(k, {})}
        # The values lie on the sampling grid: a jitter of one sample keeps coincident points visible.
        fig = style.agreement_grid(rows, unit, ref_label, fl, title, jitter_ms=ts)
        style.save(fig, folder / "figures", k)
        names.append((k, sum(len(r[2]) for r in rows), len(rows)))
    # The ECDF and tolerance grids put every method on one panel per point.
    ecdf = [(LABELS[k], [(M.label(m), M.index(m), ev[k][m]["abs_err"]) for m in methods]) for k in keys]
    style.save(style.ecdf_grid(ecdf, f"{title}: |error| distribution"), folder / "figures", "ecdf")
    nan2 = (float("nan"), float("nan"))
    tol = [(LABELS[k], [(M.label(m), M.index(m), p["tolerance_curve_ms"], ev[k][m]["tol_curve"],
                         [c[0] for c in ev[k][m].get("tol_curve_ci", [nan2] * len(p["tolerance_curve_ms"]))],
                         [c[1] for c in ev[k][m].get("tol_curve_ci", [nan2] * len(p["tolerance_curve_ms"]))])
                        for m in methods]) for k in keys]
    marks = {LABELS[k]: p["cse_tolerance_ms"][k] for k in keys if k in p["cse_tolerance_ms"]}
    style.save(style.tolerance_grid(tol, f"{title}: sensitivity against tolerance", marks), folder / "figures",
               "tolerance")
    nb = p["bootstrap"]["resamples"]
    out = ["Every figure is in `figures/` as a 300-dpi PNG; the vector PDF is written next to it by the command.", "",
           (f"**Figure 1.** Empirical distribution of |method − reference| (ms) per point, one curve per method, over "
           f"the pairs within the pairing tolerance ({len(methods)} methods). ![ECDF](figures/ecdf.png)"), "",
           (f"**Figure 2.** Sensitivity (%) against the tolerance (ms) per point: the share of all reference points "
           f"(missed beats and points included) the method gives within the tolerance; bands: 95 % record-bootstrap "
           f"percentile intervals (B = {nb}); dashed line: the CSE tolerance of the point (the headline Se). "
           f"![tolerance](figures/tolerance.png)"), ""]
    for i, (k, n, nm) in enumerate(names, 3):
        out += [(f"**Figure {i}.** {LABELS[k]}: per method (rows), the method's value against the reference "
                f"({ref_label}; left) and the Bland-Altman plot (right): difference against mean, bias (solid) and "
                f"95 % limits of agreement (dashed) with their 95 % record-bootstrap intervals (bands); grey band: "
                f"±1.96 × the sampling floor. {n} pairs over {nm} methods, ms; points jittered by ±{ts / 2:g} ms "
                f"(half a sample) for display. ![{LABELS[k]}](figures/{k}.png)"), ""]
    return out


def score_rows(ev, cmp, keys, methods, part, twins=None):
    """Flat rows of scores.csv."""
    out = []
    for k in keys:
        for m in methods:
            r = ev[k][m]
            row = {"part": part, "method": m, "point": k, "reference_points": r["ref_n"], "detected": r["detected"],
                   "tp": r["tp"], "fn": r["fn"], "fp": r["fp"], "beyond_tolerance": r["beyond"], "se": r["se"],
                   "ppv": r["ppv"], "se_cse": r.get("se_cse"), "cse_tp": r.get("cse_tp"),
                   "cse_tolerance_ms": r.get("cse_ms"), "identical_to": (twins or {}).get(m),
                   "reference_row": ref_of(cmp, k)}
            for s in ("se", "ppv", "se_cse"):
                if f"{s}_ci" in r:
                    row[f"{s}_low"], row[f"{s}_high"] = r[f"{s}_ci"]
            if r["err"]:
                row.update({f"err_{s}": v for s, v in r["err"].items()})
            for s, c in r.get("ci", {}).items():
                row[f"ci_{s}_low"], row[f"ci_{s}_high"] = c
            if r["bound"]:
                row["on_bound_share"] = r["bound"][0]
            q = cmp.get(k, {}).get(m)
            if q:
                row.update({"d_rms_vs_default": q["d_rms"], "d_rms_low": q["d_rms_ci"][0],
                            "d_rms_high": q["d_rms_ci"][1], "d_sd": q["d_sd"], "d_sd_low": q["d_sd_ci"][0],
                            "d_sd_high": q["d_sd_ci"][1], "d_rbias": q["d_rbias"],
                            "d_rbias_low": q["d_rbias_ci"][0], "d_rbias_high": q["d_rbias_ci"][1],
                            "d_rsd": q["d_rsd"], "d_rsd_low": q["d_rsd_ci"][0], "d_rsd_high": q["d_rsd_ci"][1],
                            "p": q["p"], "p_holm": q.get("p_holm"), "q_bh": q.get("q_bh"), "common_pairs": q["n"]})
                if "d_se_cse" in q:
                    row.update({"d_se_cse": q["d_se_cse"], "d_se_cse_low": q["d_se_cse_ci"][0],
                                "d_se_cse_high": q["d_se_cse_ci"][1]})
                # The raw and the Holm-adjusted p of every difference (the highlight rule's input).
                for d in ("d_rms", "d_sd", "d_rbias", "d_rsd", "d_se_cse"):
                    if f"{d}_p" in q:
                        row[f"{d}_p"], row[f"{d}_p_holm"] = q[f"{d}_p"], q.get(f"{d}_p_holm")
            out.append(row)
    return out


METRICS_TEXT = """The protocol is benchmarks/PROTOCOL.md (protocol_version {version}); in short:

**Reference beats and matching.** Every method is scored on the **same reference beats**, built from the annotations
alone. Each method's beats are matched to them one to one within ±{beat:g} ms by an optimal assignment (the largest
number of pairs, then the smallest total distance; ``scipy.optimize.linear_sum_assignment``). Every (reference beat,
lead, point) is one row keyed by (database, record, beat, lead, point).

**Detection.** A reference point is a **TP** when the method's beat is matched and its point lies within the pairing
tolerance (±{tol:g} ms), and an **FN** otherwise: a missed beat, a missing point or a point beyond the tolerance are
all misses, never exclusions. A method point is an **FP** when its beat is matched and the reference has no such
point or the point lies beyond the tolerance; a pair beyond the tolerance is therefore an FN and an FP, is counted in
the "Beyond" column, and is left out of the error statistics. The pairing tolerance only defines TP, FN and FP: the
**Se at the pairing tolerance is not a performance claim**. The headline sensitivity of a point is its **Se within
the CSE tolerance** ({cse}; {cse_src}); the tolerance curve gives Se at every tolerance from {tmin:g} to {tmax:g} ms.

**Errors.** Method − reference (ms), on the pairs within the pairing tolerance. The headline of a point or an
interval is its **robust bias** (the median of the per-record median errors) and its **robust SD** (1.4826 × the
MAD of the per-record median errors); the pooled mean, the pooled SD and the RMS are given beside them, never alone.
Statistics (each table names its statistic):
{stat_list}

**Uncertainty.** Every number of the error and detection tables has a 95 % interval: the {ci_method} with
B = {nb} resamples (seed {seed}). A resample draws records with replacement and pools their beats; records, never
beats, are resampled, because the per-beat points of a record are correlated: {per_beat}. Order statistics (median,
percentiles, trimmed SD, the robust bias and SD) are taken in each resample as the inverted empirical distribution.

**Comparisons and bold.** The paired comparisons with the reference row, {default}, join the two methods' rows on
their keys and use only the keys both score (the counts left out are given), on the same resampled records. A value
is **bold only when its paired 95 % interval against the reference row excludes 0 after Holm adjustment within the
table** (the methods compared with the reference row, one statistic at a time; the Holm-adjusted bootstrap p below
α), on the side of a lower error or a higher Se; there is no minimal relevant difference and the floors gate
nothing. Ties and overlapping intervals are not bold, a tuning list or a record set holding one is never bold, and
two methods with identical outputs are ranked once. The bootstrap p of a difference is 2 min(P*(d <= 0), P*(d >= 0))
over the resamples (the inversion of the percentile interval), floored at 1 / B; scores.csv keeps the raw and the
Holm-adjusted p of every difference (d_*_p, d_*_p_holm). Holm within each comparison table and
Benjamini-Hochberg across all the tables of this report; the count of tests expected below α = {alpha:g} by chance
alone is printed under each table.

**Floors.** Below each point: the sampling floor (Ts/√6 for a point, Ts/√3 for an interval) and, where the database
gives one, the inter-observer floor (QTDB q2c − q1c) or the across-lead offset of the reference (LUDB). The floors
are descriptive: they gate no bold mark and no comparison.

**On bound**: the share of the method's points on a search bound of the delineator
(``ecg_delineate_avg_beat.DEFAULTS``, ±1 sample); † marks 5 % or more. Every statistic is computed from the unrounded
errors."""

PER_BEAT = ("every point of a beat is the window's template point shifted to the beat (per-beat median, average "
            "beat, Bayesian fusion) or the per-beat delineation of a single-beat delineator given the pipeline's R "
            "peaks (wavedet, LSIM, and the external ecg-kit and NeuroKit2 methods), so beats of one record share most "
            "of their information")


def metrics_text():
    p = config.protocol()
    stat_list = "\n".join(f"- **{h}**: {d}." for k, (h, d) in stats.STATISTICS.items())
    tol = sorted(set(p["point_tolerance_ms"].values()))
    cse = ", ".join(f"{LABELS[k]} ±{v:g} ms" for k, v in p["cse_tolerance_ms"].items())
    return METRICS_TEXT.format(version=p["protocol_version"], beat=p["beat_match_ms"],
                               tol=tol[0] if len(tol) == 1 else max(tol), cse=cse,
                               cse_src=p["cse_tolerance_source"], tmin=min(p["tolerance_curve_ms"]),
                               tmax=max(p["tolerance_curve_ms"]), stat_list=stat_list, ci_method=stats.CI_METHOD,
                               nb=p["bootstrap"]["resamples"], seed=p["bootstrap"]["seed"], alpha=p["alpha"],
                               per_beat=PER_BEAT, default=M.label(M.reference_row()))


EXTERNAL_TRAINING = "compared method, not OSET's; never a reference (benchmarks/common/external/README.md)"


def external_text(methods):
    """The Methods-section paragraph on the external comparison methods of `methods` (and those skipped)."""
    ext = [m for m in methods if M.is_external(m) and not M.is_precomputed(m)]
    pre = [m for m in methods if M.is_precomputed(m)]
    pre_txt = "".join(f" **{M.label(m)}** is a compared method whose outputs were computed by others and are read, "
                      f"never run (`{M.SPECS[m]['source']}`; global: {M.SPECS[m]['multilead']}): never a reference and "
                      "never the reference row (benchmarks/common/external/ecgdeli.py). Its points are read in the "
                      "way that matches 12SL's definitions best, the choice made on training records only: 12SL's "
                      "global intervals are multilead measurements, ECGDeli's own global points their counterpart; "
                      "PTB-XL+'s \"Global\" feature columns (the maxima over the leads) are not scored. The 12-lead "
                      "measurement section (ecg-12lead-measurements/ptbxl_12sl) reads ECGDeli's global intervals with the "
                      "same loader and definition." for m in pre)
    if not ext and not SKIPPED:
        return pre_txt
    return pre_txt + (" **Compared methods that are not OSET's** (" + (", ".join(M.label(m) for m in ext) or "none here")
            + "): external, benchmark-only, never references and never the reference row "
            "(benchmarks/common/external/README.md). The R peaks are given (r_source 'pipeline': the R peaks and "
            "dominant flags of ecg_delineate_12lead, fiducial_source 'average', the R peaks OSET's own wavedet and "
            "LSIM are given), so QRS detection is not part of their comparison; ecg-kit keeps its own multilead "
            "rule (SLR), and the single-lead NeuroKit2 methods take as multilead point the median over the leads "
            "(OSET's rule for LSIM). The paired comparisons stay against the reference row." + skipped_note())


def methods_table(methods, folder, in_sample_note="", cal_sha=None):
    """The Methods section: every method's label, OSET function (linked from `folder`, the report's folder, to its
    Python source and MATLAB twin) with the function of its points, keyword arguments and training; an external
    method: "external, not OSET" (linked to benchmarks/common/external/README.md), its arguments, R peaks,
    preprocessing and multilead rule, and "compared method" for its training. `cal_sha`: the calibration's sha256
    (12 characters) recorded by the run (default: the calibration in the tree)."""
    rows = []
    for m in methods:
        lab, kw, trained = M.METHODS[m]
        if M.is_external(m):
            rows.append([lab, models.external_cell(M.SPECS[m]["function"], folder), models.external_kwargs(M.SPECS[m]),
                         EXTERNAL_TRAINING])
            continue
        cal = cal_sha if (cal_sha and m == "bayes") else M.calibration_sha(m)
        note = " (the OSET default of these benchmarks)" if m == M.DEFAULT else ""
        rows.append([lab, models.function_cell(M.SPECS[m]["function"], folder, M.SPECS[m].get("points_by")),
                     f"`{models.kwargs_text(kw)}`{note}",
                     (trained or "–") + (f" (calibration sha256 {cal})" if cal else "")])
    return ("Every OSET method is `oset.ecg.delineation.ecg_delineate_12lead` with one `fiducial_source` "
            "(config/methods.json; the method set is fixed in config); the chain up to the points (filter, R peaks, "
            "beat groups, average beat) is the same, and the points are computed by the function named after it "
            "(as ecg_delineate_12lead documents it). The OSET default of these benchmarks, the reference row of the "
            f"paired comparisons unless the benchmark has its own, is {M.label(M.DEFAULT)} (config/protocol.json, "
            "reference_method; ecg_delineate_12lead's own default, fiducial_source None, is the Bayesian fusion). "
            + M.reference_note() + " The wavedet method "
            "is OSET's reimplementation of wavedet, inspired by the ecg-kit code and the authors' published papers; "
            "it is not the reference design and not a reference implementation of wavedet. The shipped "
            "calibrations are used as shipped (their sha256 in metadata.json). Full parameters: "
            "metadata.json." + in_sample_note + external_text(methods) + "\n\n"
            + report.table(["Method", "OSET function", "Keyword arguments", "Training"], rows, [None] * 4))


def header(title, module, prov, sl, extra=""):
    """The report header: title, provenance, command, protocol, review and the scored list's disclosure."""
    p = config.protocol()
    return [f"# {title}", "", (f"OSET commit {prov}, run {metadata.today()}. Generated by `python -m {module}` "
            f"({' '.join(sys.argv[1:]) or 'default arguments'}). Protocol: benchmarks/PROTOCOL.md, protocol_version "
            f"{p['protocol_version']} of config/protocol.json (test_set = {p['test_set']}, ptbxl_split = "
            f"{p['ptbxl_split']}). Review: {config.REVIEW}."), "",
            f"> {sl['disclosure']}" if sl else "", extra, ""]


def summary(head, sl, n_methods, extra=""):
    """The summary section: what was scored, its data use and the headline results."""
    lines = [f"{n_methods} methods scored on the list `{sl['split']}` / {sl['list']} ({len(sl['records'])} records; "
             f"data use: {sl['data_use']})." if sl else f"{n_methods} methods scored."]
    if extra:
        lines += ["", extra]
    if head:
        lines += [""] + report.headline_md(head)
    return ["## Summary", ""] + lines + [""]


def elapsed():
    """Seconds since the benchmark's command line was parsed."""
    return time.time() - _START[0]


def consort(lines):
    """A CONSORT-style counts table from [(stage, count, note)]."""
    return report.table(["Stage", "Count", "Note"], [list(r) for r in lines], [None, "d", None])


def to_arrays(rows_by_method):
    """{method: Rows} -> {method: numpy columns}."""
    return {m: r.arrays() for m, r in rows_by_method.items()}


def _num(v):
    try:
        v = float(v)
    except (TypeError, ValueError):
        return float("nan")
    return v


def _se_cse(r):
    """Se within the CSE tolerance of a scores row, cse_tp / reference_points from the counts when present: scores.csv
    keeps Se to 4 decimals, and a rounded value (e.g. 0.9585 for 3395 / 3542 = 0.958498) can print differently from
    the exact one at 0.1 %."""
    tp, n = _num(r.get("cse_tp")), _num(r.get("reference_points"))
    return tp / n if np.isfinite(tp) and np.isfinite(n) and n else _num(r.get("se_cse"))


def _cell(v, lo, hi, spec="+.1f"):
    v, lo, hi = _num(v), _num(lo), _num(hi)
    return ci(v, (lo, hi) if np.isfinite(lo) and np.isfinite(hi) else None, spec)


def headline(scores, keys, label, part, may_bold=True):
    """Leaderboard lines from the rows of scores.csv (`part`: the rows of one record list): per key, a table of every
    method with its RMS (pooled) and robust bias, each with its 95 % interval, its robust SD, its Se within the CSE
    tolerance and its records / reference points; never the RMS alone. A value is bold only when its paired
    interval against the reference row excludes 0 after Holm adjustment within its table (the d_*_low / d_*_high
    and d_*_p_holm columns; stats.highlight), never when
    `may_bold` is False; a method identical to another is listed once."""
    out = []
    for k in keys:
        rows = [r for r in scores if r.get("part") == part and r.get("point") == k
                and np.isfinite(_num(r.get("err_rms")))]
        if not rows:
            continue
        cse = _num(rows[0].get("cse_tolerance_ms"))
        twins = [r for r in rows if r.get("identical_to")]
        rows = [r for r in rows if not r.get("identical_to")]
        is_ref = lambda r: r["method"] == (r.get("reference_row") or M.DEFAULT)
        rows.sort(key=lambda r: (not is_ref(r), list(M.METHODS).index(r["method"])
                                 if r["method"] in M.METHODS else 0))
        cells = []
        for r in rows:
            b = lambda name, h=False, r=r, is_ref=is_ref: may_bold and not is_ref(r) and stats.highlight(
                (_num(r.get(f"{name}_low")), _num(r.get(f"{name}_high"))), _num(r.get(f"{name}_p_holm")), h)
            se = (report.bold(f"{100 * _se_cse(r):.1f} [{100 * _num(r.get('se_cse_low')):.1f}, "
                              f"{100 * _num(r.get('se_cse_high')):.1f}]", b("d_se_cse", True))
                  if np.isfinite(cse) else "–")
            rsd = _num(r.get("err_robust_sd"))
            cells.append([M.label(r["method"]) + (" (reference row)" if is_ref(r) else ""),
                          report.bold(_cell(r["err_rms"], r.get("ci_rms_low"), r.get("ci_rms_high"), ".1f"),
                                      b("d_rms")),
                          report.bold(_cell(r.get("err_robust_bias"), r.get("ci_robust_bias_low"),
                                            r.get("ci_robust_bias_high")), b("d_rbias")),
                          report.bold(f"{rsd:.1f}" if np.isfinite(rsd) else "–", b("d_rsd")), se,
                          f"{int(_num(r.get('err_records')))} / {int(_num(r.get('reference_points')))}"])
        note = ("" if not twins else " " + "; ".join(f"{M.label(t['method'])} is identical to "
                                                      f"{M.label(t['identical_to'])}" for t in twins) + ".")
        out += [f"**{LABELS[k]}** ({label}).{note}", "",
                report.table(["Method", "RMS (pooled) (ms) [95 % CI]", "Robust bias (ms) [95 % CI]",
                              "Robust SD (ms)", f"Se within CSE ±{cse:g} ms (%) [95 % CI]" if np.isfinite(cse)
                              else "Se within CSE (no CSE tolerance)", "Records / reference beats"],
                             cells, [None] * 6), ""]
    return out


def write_report(spec, args, prov, methods, rows, sl, tune, fs):
    """Evaluate, compare, draw and write one delineation benchmark: summary, data and counts, methods, protocol,
    results, figures with captions, literature, limitations, references and how to reproduce (item 128).

    Parameters
    ----------
    spec : dict
        application, benchmark, module, title, dbs, keys, ref_label, convention, data (markdown), reference
        (markdown), limitations (markdown), and optionally floors {key: [(name, ms, n, rule)]}, floors_plot
        {key: {'interobserver' | 'spread': ms}}, strata (tuple), strata_lists (list of (heading, records, note,
        scores part, may bold): one beat-type table each, the scored list by default), extra (list of markdown
        lines, given the evaluation, after the beat-type tables), after_points (markdown lines between the per-point
        tables and the beat-type tables), extra_fn (callable(ev) -> markdown lines), literature (markdown lines),
        references (list), consort (rows), meta (dict), headline_keys, headline_label, headline_extra (leaderboard
        lines after the scored list's), scores_extra (rows of scores.csv), in_sample_note, summary (markdown).
    rows : dict
        {method: numpy columns} over the scored and the tuning records.
    sl : dict
        config.scored_list(...).
    tune : list
        The tuning records (appendix).
    """
    keys = spec["keys"]
    folder = report.run_dir(spec["application"], spec["benchmark"], args.out or None)
    scored = [str(r) for r in sl["records"]]
    res, scores, head, ev = [], [], [], None
    # A locked test list prints no score: unlocking it is a change of config/ only (item 68).
    if sl["locked"] or not scored:
        res += ["**Scores withheld**: " + sl["disclosure"], ""]
    else:
        twins = identical(rows, methods, scored)
        ev = evaluate(rows, keys, scored)
        cmp = compare(rows, keys, scored, ev, twins)
        res += [f"Data use of these numbers: {sl['data_use']}.", ""]
        note = M.reference_note({ref_of(cmp, k) for k in keys})
        if note:
            res += [note, ""]
        if twins:
            res += [identical_note(twins), ""]
        res += [f"### Overview: {OVERVIEW_TITLE}, list `{sl['split']}` / {sl['list']}", "",
                overview(ev, keys, methods, twins), "", "### Per point", ""]
        for k in keys:
            res += point_tables(ev, cmp, k, methods, spec.get("floors", {}), fs,
                                config.protocol()["point_tolerance_ms"][k], True, twins)
        res += spec.get("after_points", [])
        if spec.get("strata"):
            lists = spec.get("strata_lists") or [(f"list `{sl['split']}` / {sl['list']}", scored, "", sl["list"])]
            for title, recs, note, part, *_ in lists:
                sev = strata_eval(rows, keys, methods, recs, spec["strata"])
                res += [f"### By beat type (AAMI EC57 classes): {title}", "", note, "",
                        ("Per class and over every beat (`all`): robust bias (ms) / robust SD (ms) / Se within the "
                         "CSE tolerance (%) / m ± s (ms; m the mean error, s the mean within-record SD, as Martínez "
                         "et al. 2004), and (reference points n / records with a pair). A class with few records is "
                         "indicative only; a class with no beat in the list is left out. Never bold."), "",
                        strata_table(sev, keys, methods), ""]
                # The 'all' column repeats the list's own rows of scores.csv; an empty class has none.
                for st, ev_st in sev.items():
                    if st != ALL_STRATA and any(ev_st[k][m]["ref_n"] for k in keys for m in methods):
                        scores += score_rows(ev_st, {}, keys, methods, f"{part}/{st}")
        res += spec.get("extra", [])
        if spec.get("extra_fn"):
            res += spec["extra_fn"](ev)
        # The appendix pages (extras: secondary metrics, strata, calibrations): wide tables on their own pages.
        appendix = []
        for fn in spec.get("appendices", ()):
            md_a, sc_a = fn(ev, folder)
            appendix += md_a
            scores += sc_a
        corr_md, corr_rows = error_correlation(ev, keys, methods, folder, spec["title"], twins)
        res += corr_md
        scores += corr_rows
        res += (["### Appendix pages", ""] + appendix if appendix else [])
        res += ["### Figures", ""] + figures(ev, keys, methods, folder, spec["ref_label"], fs,
                                              spec.get("floors_plot", {}), spec["title"]) + [""]
        scores += score_rows(ev, cmp, keys, methods, sl["list"], twins)
        head = headline(scores, spec.get("headline_keys", keys), spec.get("headline_label", spec["ref_label"])
                        + f"; {sl['data_use']}", sl["list"])
        head += spec.get("headline_extra", [])
        scores += spec.get("scores_extra", [])
    # The tuning records are shown apart and never ranked or bold: the methods were chosen on them.
    tune = [str(r) for r in tune]
    if tune:
        evt = evaluate(rows, keys, tune, boot=False)
        res += ["## Appendix: the tuning list", "", (f"Not ranked and never bold: the {len(tune)} records the "
                f"methods were tuned on (data use: tuning). {OVERVIEW_TITLE[0].upper() + OVERVIEW_TITLE[1:]}."), "",
                overview(evt, keys, methods), ""]
        scores += score_rows(evt, {}, keys, methods, "tune")
    md = header(spec["title"], spec["module"], prov, sl)
    md += summary(head, sl, len(methods), spec.get("summary", ""))
    md += ["## Data", "", spec["data"], "", "### Counts (from the data)", "", consort(spec.get("consort", [])), "",
           "## Methods", "", methods_table(methods, folder, spec.get("in_sample_note", "")), "",
           "## Protocol", "", metrics_text(), "", "## Results", "", spec["reference"], "",
           f"Convention: {spec['convention']}.", ""] + res
    if spec.get("literature"):
        md += ["## Literature", ""] + spec["literature"] + [""]
    md += ["## Limitations", "", spec["limitations"], "", "## References", ""]
    md += report.references(spec["dbs"], spec.get("references", ())) + [""]
    md += ["## How to reproduce", ""] + report.reproduce(spec["module"], sys.argv[1:], elapsed(), spec["dbs"]) + [""]
    meta = metadata.build(spec["application"], spec["benchmark"], spec["dbs"], M.parameter_record(methods),
                          split={"scored": {k: v for k, v in sl.items() if k != "records"}, "records": scored,
                                 "tune": tune}, extra=dict(spec.get("meta") or {}, skipped_external=dict(SKIPPED)))
    report.finish(spec["application"], spec["benchmark"], folder, "\n".join(md), scores, meta, spec["title"],
                  head, sl["data_use"])
    return ev


def scored_and_tune(name, args):
    """(scored list dict, tuning records) of split `name`, cut to --limit (the cut stated in the disclosure)."""
    sl = config.scored_list(name)
    if args.limit:
        sl["records"] = list(sl["records"])[:args.limit]
        sl["disclosure"] += f" Subset: the first {len(sl['records'])} records of the list (--limit {args.limit})."
    return sl, limit(config.tune_list(name), args)
