"""Checks of the external delineators (not a benchmark: no report is written).

``python -m benchmarks.common.external.validate ecgkit --db ludb --records 1,2,3``
    ecg-kit 1.0 wavedet (MATLAB) against OSET's reimplementation in faithful mode
    (``ecg_delineate_wavedet(x, fs, r, params={'faithful': True})``), on the same input (the signal as recorded, or
    with ``--baseline`` the median baseline removed) and the same R peaks (the reference beats), lead by lead and for
    the multilead marks: per point, the beats both mark, the share identical, the beats only one marks, and the
    differences (OSET minus ecg-kit, ms: median, 5th and 95th percentiles, largest absolute).

``python -m benchmarks.common.external.validate neurokit --db ludb --records 1,2,3``
    NeuroKit2 dwt, cwt and peak on every lead (R peaks the reference beats): per point the share of lead-beats
    marked, the order violations within a beat (P onset <= P peak <= P end <= QRS onset <= R <= QRS end <= T onset
    <= T peak <= T end, on the points present), the beat-assignment conflicts, the leads NeuroKit2 failed on and the
    time per record.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import argparse
import sys
import time

import numpy as np

from benchmarks.common.external import ecgkit, neurokit, records
from benchmarks.common.external.marks import POINT_OF

#: the points compared (ecg-kit's single-lead fields)
COMPARED = ("Pon", "P", "Poff", "QRSon", "Q", "R", "S", "QRSoff", "Ton", "T", "Tprima", "Toff")
ML_COMPARED = ("Pon", "P", "Poff", "QRSon", "QRSoff", "Ton", "T", "Toff")
ORDER = ("p_onset", "p_peak", "p_offset", "qrs_onset", "r", "qrs_offset", "t_onset", "t_peak", "t_offset")
MS_PER_S = 1000.0


def _arr(v):
    return np.asarray([np.nan if x is None else float(x) for x in v], float)


def _acc():
    return {"both": 0, "same": 0, "only_ecgkit": 0, "only_oset": 0, "d": []}


def _add(acc, a, b, ms):
    """Accumulate ecg-kit marks `a` and OSET marks `b` (arrays per R peak)."""
    fa, fb = np.isfinite(a), np.isfinite(b)
    both = fa & fb
    acc["both"] += int(both.sum())
    acc["same"] += int((a[both] == b[both]).sum())
    acc["only_ecgkit"] += int((fa & ~fb).sum())
    acc["only_oset"] += int((~fa & fb).sum())
    acc["d"] += list((b[both] - a[both]) * ms)


def _summary(acc):
    d = np.asarray(acc["d"], float)
    q = (np.percentile(d, [50, 5, 95]) if d.size else [np.nan] * 3)
    return {"both": acc["both"], "identical": acc["same"] / acc["both"] if acc["both"] else np.nan,
            "only_ecgkit": acc["only_ecgkit"], "only_oset": acc["only_oset"], "median_ms": q[0], "p5_ms": q[1],
            "p95_ms": q[2], "max_abs_ms": float(np.abs(d).max()) if d.size else np.nan,
            "within_1_sample": float(np.mean(np.abs(d) <= MS_PER_S / acc.get("fs", 1e9) + 1e-9)) if d.size else np.nan}


def ecgkit_vs_oset(db, recs, baseline=False, use_cache=True, log=print):
    """Agreement of ecg-kit 1.0 wavedet with OSET's faithful reimplementation (module text): ({'lead': {point:
    summary}, 'multilead': {...}}, per-record seconds {'ecgkit': [...], 'oset': [...]}, per-record identical share)."""
    from oset.ecg.delineation.ecg_delineate_wavedet import ecg_delineate_wavedet
    method = "ecgkit_wavedet_baseline" if baseline else "ecgkit_wavedet"
    records.prefetch(db, recs, method, None, "reference", use_cache, log)
    lead = {f: _acc() for f in COMPARED}
    ml = {f: _acc() for f in ML_COMPARED}
    sec = {"ecgkit": [], "oset": []}
    per_rec = {}
    for rec in recs:
        job = records._job(db, str(rec), method, None, "reference", use_cache)
        m = ecgkit.run([job], use_cache=use_cache)[job["id"]]
        t0 = time.perf_counter()
        o = ecg_delineate_wavedet(job["x"], job["fs"], np.asarray(job["r"], int), params={"faithful": True})
        sec["oset"].append(time.perf_counter() - t0)
        sec["ecgkit"].append(m["seconds"])
        ms = MS_PER_S / job["fs"]
        rec_acc = _acc()
        for i, ld in enumerate(m["leads"]):
            pl = o["per_lead"][i]
            if ld is None or not pl:
                continue
            for f in COMPARED:
                a = _arr(ld[POINT_OF[f]])
                b = np.asarray(pl[f], float)
                _add(lead[f], a, b, ms)
                _add(rec_acc, a, b, ms)
        if m.get("multilead") and m.get("multilead_mode") == "SLR":
            for f in ML_COMPARED:
                _add(ml[f], _arr(m["multilead"][POINT_OF[f]]), np.asarray(o[f], float), ms)
        per_rec[str(rec)] = rec_acc["same"] / rec_acc["both"] if rec_acc["both"] else np.nan
        for a in list(lead.values()) + list(ml.values()):
            a["fs"] = job["fs"]
    return ({"lead": {f: _summary(a) for f, a in lead.items()},
             "multilead": {f: _summary(a) for f, a in ml.items() if a["both"] or a["only_ecgkit"] or a["only_oset"]}},
            sec, per_rec)


def neurokit_sanity(db, recs, methods=neurokit.METHODS):
    """Per NeuroKit2 method: {'marked': {point: share of lead-beats}, 'order_violations': share of lead-beats with
    a point out of order, 'conflicts': count, 'seconds': [per record], 'beats': lead-beats, 'failed_leads': count}."""
    from benchmarks.common import data
    out = {}
    for meth in methods:
        marked = {p: 0 for p in neurokit.POINTS}
        viol, lb, conflicts, sec, failed = 0, 0, 0, [], 0
        for rec in recs:
            x, fs, _ = data.read_record(db, str(rec))
            r, _ = records.reference_r(db, str(rec), x.shape[1])
            m = neurokit.run(x, fs, r, meth)
            sec.append(m["seconds"])
            conflicts += m["conflicts"]
            failed += sum(e is not None for e in m["errors"])
            for ld in m["leads"]:
                if ld is None:
                    continue
                for j, rr in enumerate(m["r"]):
                    lb += 1
                    for p in neurokit.POINTS:
                        marked[p] += ld[p][j] is not None
                    seq = [rr if k == "r" else ld[k][j] for k in ORDER]
                    seq = [v for v in seq if v is not None]
                    viol += any(seq[i] > seq[i + 1] for i in range(len(seq) - 1))
        out[meth] = {"marked": {p: v / lb for p, v in marked.items()}, "order_violations": viol / lb if lb else np.nan,
                     "conflicts": conflicts, "seconds": sec, "beats": lb, "failed_leads": failed}
    return out


def _print_table(title, summ):
    print(f"\n{title}")
    print(f"{'point':8s} {'both':>6s} {'ident.':>7s} {'<=1smp':>7s} {'only_ek':>7s} {'only_os':>7s} {'med':>7s} "
          f"{'p5':>7s} {'p95':>7s} {'max|d|':>7s}")
    for f, s in summ.items():
        print(f"{f:8s} {s['both']:6d} {s['identical']:7.3f} {s['within_1_sample']:7.3f} {s['only_ecgkit']:7d} "
              f"{s['only_oset']:7d} {s['median_ms']:7.1f} {s['p5_ms']:7.1f} {s['p95_ms']:7.1f} {s['max_abs_ms']:7.1f}")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("what", choices=("ecgkit", "neurokit"))
    ap.add_argument("--db", default="ludb")
    ap.add_argument("--records", required=True, help="comma-separated record names")
    ap.add_argument("--baseline", action="store_true", help="ecgkit: remove the median baseline first")
    ap.add_argument("--no-cache", action="store_true")
    a = ap.parse_args(argv)
    recs = [s.strip() for s in a.records.split(",") if s.strip()]
    if a.what == "ecgkit":
        summ, sec, per_rec = ecgkit_vs_oset(a.db, recs, a.baseline, not a.no_cache,
                                            lambda s: print(s, file=sys.stderr))
        _print_table(f"{a.db}, {len(recs)} records, lead by lead (OSET faithful minus ecg-kit 1.0)", summ["lead"])
        if summ["multilead"]:
            _print_table("multilead (SLR)", summ["multilead"])
        print(f"\nper record identical share: min {np.nanmin(list(per_rec.values())):.3f}, "
              f"median {np.nanmedian(list(per_rec.values())):.3f}")
        print(f"seconds per record: ecg-kit {np.median(sec['ecgkit']):.2f} (median, inside MATLAB), "
              f"OSET {np.median(sec['oset']):.2f}")
    else:
        res = neurokit_sanity(a.db, recs)
        for meth, s in res.items():
            print(f"\nNeuroKit2 {meth}: {s['beats']} lead-beats, order violations {s['order_violations']:.3f}, "
                  f"conflicts {s['conflicts']}, failed leads {s['failed_leads']}, {np.median(s['seconds']):.2f} s per record (median)")
            print("  marked: " + ", ".join(f"{p} {v:.2f}" for p, v in s["marked"].items()))


if __name__ == "__main__":
    main()
