"""PTB-XL against Uni-G (University of Glasgow ECG analysis program; PTB-XL+): the global PR, P duration, QRS
duration and QT, and the global P onset and end, QRS onset and end and T end, of every record of the scored PTB-XL
list.

    python -m benchmarks.ecg_fiducial_points.ptbxl_unig [--methods all] [--tune-methods LIST] [--workers N] [--limit N]
                                                [--no-cache] [--out DIR] [--allow-dirty]

Protocol: that of benchmarks.ecg_fiducial_points.ptbxl_12sl (the same split, scored list, methods, raw outputs,
matching, statistics, appendices and test list, scored once on 2026-12-25 and spent), with Uni-G in place of GE 12SL:
- Reference: Uni-G's global intervals and points (features/unig_features.csv of PTB-XL+), at 500 Hz (records500).
  Uni-G and 12SL are two commercial programs, second in the reference order; their scores are reported apart
  (this benchmark and ptbxl_12sl), never pooled. A Uni-G value of 0 or an empty cell is "not measured"; Uni-G
  writes a PR interval and a P duration even where it found no P wave (P_Found_Global 0): its P values (PR, P
  duration, P onset and end) count only where it found one.
- Global points: Uni-G's points lie on its own median beat (median_beats/unig, 500 Hz, 1.2 s, ms from its first
  sample). They are put on each method's axis by the median-beat alignment of the 12SL alignment of the archive
  (export.median_alignment): the lag that maximizes the correlation, summed over the common leads, of OSET's
  average beat (the reference method's, ``protocol.json`` reference_method, whose R is the pipeline's R peak) with
  Uni-G's median beat. The reference point is then (Uni-G point - the position of OSET's R on Uni-G's beat), the
  method's point (its global point - its R), both in ms. Every method's global points are R-relative on the same
  pipeline R peaks (the external methods are given them), so one alignment per record serves every method; its
  error is common to all methods, so it cancels in the paired comparisons and adds to each method's SD. ECGDeli's
  points are on the record's axis, not on an average beat: ECGDeli is scored on the intervals only.
- Reference against reference: Uni-G - 12SL on the scored list (intervals directly; points with each median-beat
  alignment), with no method output; a measure of how far the two commercial references disagree.
- The headline is the intervals' (as ptbxl_12sl's); the points are a second table, under the same rules.
- The strata of the appendix are those of ptbxl_12sl (12SL's rate and QRS duration, the SCP codes), so that a
  record falls in the same stratum against either reference.
- Calibration: the fusion's shipped calibrations (trained against 12SL and the cardiologists); no shipped
  calibration is trained against Uni-G. Once benchmarks.ecg_fiducial_points.ptbxl_unig.refit_unig has been run, the
  benchmark-only fusion calibrated against Uni-G on the PTB-XL v2 training pool (bayes_unig; config/methods.json,
  unig_calibration_methods) is scored beside them, out of sample on the scored list.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import sys

import numpy as np

from benchmarks.common import archive, config, report, stats
from benchmarks.common.external import records as external
from benchmarks.ecg_fiducial_points import export, framework, raw
from benchmarks.ecg_fiducial_points import methods as M
from benchmarks.ecg_fiducial_points.ptbxl_12sl import benchmark as SL
from benchmarks.ecg_fiducial_points.scoring import (
    INTERVALS,
    LABELS,
    REF_POINT_COLUMNS,
    Rows,
    ptbxl_point_rows,
    sl_points,
    sl_table,
    unig_table,
)

MODULE = "benchmarks.ecg_fiducial_points.ptbxl_unig"
TITLE = "Delineation: PTB-XL against the University of Glasgow Program (Uni-G)"
POINTS = tuple(REF_POINT_COLUMNS)
PTBXL_FS = SL.PTBXL_FS
CITATION = ("Macfarlane PW, Devine B, Clark E. The University of Glasgow (Uni-G) ECG analysis program. Computers in "
            "Cardiology 2005;32:451-454. doi:10.1109/CIC.2005.1588134")
DATA = """**PTB-XL** {version} ({licence}; {page}): 21 799 12-lead records of 10 s at 500 Hz (`records500`). The
reference is **Uni-G's global intervals and points** (University of Glasgow ECG analysis program) from **PTB-XL+**
{plus_version} ({plus_licence}; `features/unig_features.csv`: `PR_Int_Global`, `P_Dur_Global`, `QRS_Dur_Global`,
`QT_Int_Global`, the points `P_On_Global`, `P_Off_Global`, `QRS_On_Global`, `QRS_Off_Global`, `T_Off_Global`, and
`P_Found_Global`; the median beats `median_beats/unig`). Split: `config/splits/{split}.json` ({derivation})."""
REFERENCE = f"""Reference: **Uni-G** (University of Glasgow; second in the reference order beside GE 12SL; convention:
Uni-G's global intervals and points from its own median beat). Uni-G is concordance with a commercial program, not
truth; its scores are reported apart from 12SL's (ecg-fiducial-points/ptbxl_12sl), never pooled with them, and the
rankings against the cardiologists come first. Uni-G: {CITATION}."""
LIMITS = """- Uni-G is an algorithm: this benchmark measures concordance with it, not accuracy. Read it after the
  cardiologist benchmarks (LUDB, QTDB, P waves), which can rank the methods differently, and beside ptbxl_12sl:
  the two commercial references disagree (the reference-against-reference table).
- The points depend on the median-beat alignment (one per record, from OSET's average beat): its error is common to
  every method (it cancels in the paired comparisons) and adds to every method's SD.
- Uni-G's P values count only where Uni-G found a P wave (P_Found_Global); 12SL's where its value is not 0.
- No shipped calibration of the fusion is trained against Uni-G: the 12SL-trained fusion is scored as shipped;
  the Uni-G calibration (bayes_unig, when refit_unig has been run) is benchmark-only, fitted on the training pool.
- One value per record: the record is both the pair and the bootstrap unit."""
UNIG = dict(SL.REF, key="unig", benchmark="ptbxl_unig", module=MODULE, title=TITLE, label="Uni-G",
            ref_label="Uni-G (University of Glasgow, PTB-XL+)", table=unig_table, data=DATA, reference=REFERENCE,
            limits=LIMITS, headline_label="Uni-G", in_sample_note="", doc=__doc__,
            convention=("Uni-G global: each method's global intervals against Uni-G's global intervals; the global "
                        "points against Uni-G's, aligned on its median beat"))


def main(argv=None):
    return SL.run(argv, dict(UNIG, hook=hook))


def alignments(scored, args, all_out):
    """{record: ((Uni-G offset ms, correlation), (12SL offset ms, correlation))} of OSET's average beat (the
    reference method's raw output: shared with ptbxl_12sl, cached and archived) on the two median beats."""
    out = all_out.get(M.DEFAULT)
    if out is None:
        out = framework.raw_outputs("delin", "ptbxl", raw.ptbxl_record, scored, [M.DEFAULT], args,
                                    ext_fn=external.ptbxl_record)[M.DEFAULT]
    al = {}
    for r in scored:
        o = out.get(r) or {}
        c = (o.get("windows") or [{}])[0].get("context") if "error" not in o else None
        if not c:
            al[r] = ((None, None), (None, None))
            continue
        args_ = (c["avg_beat_uv"], c.get("avg_center"), o["names"], o["fs"])
        al[r] = (export.unig_alignment(r, *args_), export.sl12_alignment(r, *args_))
    return al


def point_rows(methods, all_out, scored, al):
    """{method: arrays} of the global points against Uni-G's (scoring.ptbxl_point_rows); ECGDeli has none."""
    tab = unig_table()
    rows = {}
    for m in methods:
        if M.is_precomputed(m) or m not in all_out:
            continue
        rr = Rows()
        for r in scored:
            o = all_out[m][r]
            bad = archive.failure_kind(o) if "error" in o else False
            rr.extend(ptbxl_point_rows(o, r, tab.get(int(r), {}), al[r][0][0], bad))
        rows[m] = rr.arrays()
    return rows


def ref_vs_ref(scored, al):
    """{key: ([Uni-G - 12SL (ms)], [record], [(record, 12SL, Uni-G)])} on the scored records: the intervals directly,
    the points on OSET's axis with each reference's median-beat alignment."""
    u, s, sp = unig_table(), sl_table(), sl_points()
    out = {k: ([], [], []) for k in (*INTERVALS, *POINTS)}
    for r in scored:
        ur, sr, pr = u.get(int(r), {}), s.get(int(r), {}), sp.get(int(r), {})
        (ua, _), (sa, _) = al[r]
        for k in INTERVALS:
            a, b = sr.get(k), ur.get(k)
            if a is not None and b is not None:
                out[k][0].append(b - a)
                out[k][1].append(r)
                out[k][2].append((r, a, b))
        for k in POINTS:
            a, b = pr.get(k), ur.get(k)
            if None not in (a, b, ua, sa):
                a, b = a - sa, b - ua
                out[k][0].append(b - a)
                out[k][1].append(r)
                out[k][2].append((r, a, b))
    return out


def ref_vs_ref_section(rv, n_scored):
    """(markdown, scores rows) of Uni-G against 12SL."""
    p = config.protocol()
    nb, seed = p["bootstrap"]["resamples"], p["bootstrap"]["seed"]
    rows, scores = [], []
    for k, (e, r, _) in rv.items():
        st = stats.error_stats(e, r)
        if not st:
            rows.append([LABELS[k], 0] + ["–"] * 5)
            continue
        c = stats.boot_error_ci(e, r, nb, seed)
        rows.append([LABELS[k], st["n"], framework.ci(st["mean"], c["mean"]), framework.ci(st["sd"], c["sd"], ".1f"),
                     framework.ci(st["robust_bias"], c["robust_bias"]),
                     framework.ci(st["robust_sd"], c["robust_sd"], ".1f"), framework.ci(st["rms"], c["rms"], ".1f")])
        scores.append({"part": "unig_vs_12sl", "method": "unig", "point": k, "reference": "12sl",
                       "reference_points": st["n"], **{s_: st[s_] for s_ in ("mean", "sd", "robust_bias", "robust_sd",
                                                                              "rms", "median", "mae")},
                       **{f"{s_}_low": c[s_][0] for s_ in ("mean", "sd", "robust_bias", "robust_sd", "rms")},
                       **{f"{s_}_high": c[s_][1] for s_ in ("mean", "sd", "robust_bias", "robust_sd", "rms")}})
    md = ["### Uni-G against 12SL (reference against reference)", "",
          (f"Uni-G − 12SL (ms) on the scored records where both give a value (of {n_scored}): the intervals as both "
           "programs give them; the points on OSET's axis, each program's median beat aligned with OSET's average "
           "beat (so the two alignments' errors add). No method output is used. Record bootstrap, "
           f"B = {nb}, seed {seed}. A description of how far the two commercial references disagree, not a score: "
           "never bold, never ranked."), "",
          report.table(["Interval / point", "Records", "Mean (ms) [95 % CI]", "SD (ms) [95 % CI]",
                        "Robust bias (ms) [95 % CI]", "Robust SD (ms) [95 % CI]", "RMS (ms) [95 % CI]"], rows,
                       [None, "d", None, None, None, None, None]), ""]
    return md, scores


def hook(spec, args, methods, rows, all_out, scored, sl, name):
    """ptbxl_12sl.run's hook: the aligned global points, Uni-G against 12SL, the alignments in the archive."""
    al = alignments(scored, args, all_out)
    for r, ((ua, uc), _) in al.items():
        archive.record_info("ptbxl", r, unig_align_ms=ua, unig_align_corr=uc)
    prow = point_rows(methods, all_out, scored, al)
    rv = ref_vs_ref(scored, al)
    export.delineation("unig_points", "ptbxl", prow, PTBXL_FS, None, reference=UNIG["ref_label"],
                       time_base="none", params={"split": name, "list": sl["list"],
                                                 "alignment": "OSET's average beat on Uni-G's median beat"},
                       lists=export.list_membership([name]))
    t = archive.table("values")
    if t is not None:
        sid = archive.scenario(archive.bench_tag(), "ptbxl", "unig_vs_12sl", "GE 12SL (PTB-XL+)",
                               split=name, list=sl["list"])
        for k, (_, _, trip) in rv.items():
            for r, a, b in trip:
                t.add(scenario_id=sid, record=r, lead="global", method="unig", entry=k, unit="ms", ref_value=a,
                      method_value=b, error=b - a, extra_json={"kind": "interval" if k in INTERVALS else "point"})
    if sl["locked"] or not scored:
        return
    corr = np.asarray([c for (_, c), _ in al.values() if c is not None], float)
    pm = [m for m in methods if m in prow]
    twins = framework.identical(prow, pm, scored)
    ev = framework.evaluate(prow, POINTS, scored)
    cmp = framework.compare(prow, POINTS, scored, ev, twins)
    md = ["### Global points against Uni-G (aligned on its median beat)", "",
          (f"Alignment of OSET's average beat with Uni-G's median beat: {corr.size} of {len(scored)} records, "
           + (f"correlation median {np.median(corr):.3f}, 5th percentile {np.percentile(corr, 5):.3f}, minimum "
              f"{corr.min():.3f}" if corr.size else "none") + ". ECGDeli is not in these tables (its points are on "
           "the record's axis). The headline is the intervals'."), "",
          f"#### Overview: {framework.OVERVIEW_TITLE}", "", framework.overview(ev, POINTS, pm, twins), ""]
    for k in POINTS:
        md += framework.point_tables(ev, cmp, k, pm, {}, PTBXL_FS, config.protocol()["point_tolerance_ms"][k], True,
                                     twins)
    sec, sc = ref_vs_ref_section(rv, len(scored))
    spec["extra"] = list(spec.get("extra", [])) + md + sec
    spec["scores_extra"] = (list(spec.get("scores_extra", []))
                            + framework.score_rows(ev, cmp, POINTS, pm, f"points/{sl['list']}", twins) + sc)
    print(f"{UNIG['benchmark']}: points of {len(pm)} methods, Uni-G against 12SL", file=sys.stderr)


if __name__ == "__main__":
    main()
