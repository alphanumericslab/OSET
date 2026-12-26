"""QTDB: the fiducial points of every annotated beat against the first cardiologist (q1c), by beat type, with the
inter-observer floor (q2c against q1c on the same beats) and the methods against q2c.

    python -m benchmarks.ecg_fiducial_points.qtdb [--methods all] [--workers N] [--limit N] [--no-cache] [--out DIR]
                                          [--allow-dirty]

Reference: the cardiologists (first in the reference order). The reference beats are ALL the beats q1c labels
(3623 in 105 records, sel232 included). Each beat's type is the
source database's beat label (.atr) matched to it, else its q1c label (scoring.qtdb_beat_types), and its stratum the
AAMI EC57 class of the type. Each record's annotated span is delineated in overlap-and-discard 10 s windows as a
two-lead record; the methods' beats are matched to the reference beats one to one.

Three record sets are reported (OSET decision 27, 2026-12-20): the validation list (records seen during development;
the headline, bold by the bold rule), the tuning list (appendix, never bold) and every record, i.e. all 3623 q1c beats
as Martínez et al. 2004 score them (it holds the tuning half: never bold). The validation list and every record are
each given overall and by beat type.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import sys
from collections import Counter

from benchmarks.common import archive, config, data, metadata, report, stats
from benchmarks.common.external import records as external
from benchmarks.ecg_fiducial_points import export, extras, framework, raw
from benchmarks.ecg_fiducial_points import methods as M
from benchmarks.ecg_fiducial_points.literature import CSE_REF, MARTINEZ_2004, MARTINEZ_2004_REF
from benchmarks.ecg_fiducial_points.scoring import (
    KEYS,
    LABELS,
    QTDB_TYPE_ANNOTATOR,
    STRATA,
    Rows,
    qtdb_interobserver,
    qtdb_reference,
    qtdb_rows,
)

MODULE = "benchmarks.ecg_fiducial_points.qtdb"
TITLE = "Delineation: QTDB, every annotated beat (cardiologists)"
QTDB_FS = 250.0                 # Hz: the QTDB sampling rate
DATA = """**QT Database (QTDB)** {version} ({licence}; {page}): 105 two-lead records of 15 min, 250 Hz, with the P,
QRS and T boundaries of selected beats marked by a cardiologist (`q1c`) and, on 11 records, by a second one (`q2c`).
Reference beats: every beat `q1c` labels ({q1c} beats in {nrec} records), not only the normal ones. Beat types:
the q1c labels are not beat types (the annotators labeled paced, fusion, ventricular and supraventricular beats N),
so a beat's type is the label of the source database's beat (`.atr`, cardiologist-reviewed) matched to it one to one
within the beat matching tolerance; on the {n_own_rec} records without `.atr` (sel30-sel52) it is the q1c label
itself (`.pu` labels every beat N and carries no type). Sources: {sources}. AAMI EC57 classes: {strata}.
Record lists: config/splits/qtdb.json (tuning list {ntune} records, validation list {nval}). **Data use**: QTDB has
no unseen test data. Every record was used for tuning or selection during development (the methods' defaults were
tuned and selected on these records), so every score here is validation (records seen during development); the
tuning list is an appendix and the every-record tables hold the tuning half: neither is ever bold."""
REFERENCE = """Reference: **the first cardiologist (`q1c`)**. The inter-observer floor is the second cardiologist
(`q2c`) against the first on the same reference beats (the `q1c` beats `q2c` also marks, within 60 ms), computed with
the same rows and the same statistics as the methods."""
LIMITS = """- Two leads only: the 12-lead global rules run on two leads, and the lead names of some records (ECG1, ECG2)
  are unknown to the delineator.
- The cardiologist-trained fusion is scored here (its rows are in every table): it is the calibration distributed
  with OSET, fitted on 12-lead LUDB records at 500 Hz, applied to these 2-lead records at 250 Hz, out of sample
  (the fusion warns that the sampling frequency differs from its calibration's). No calibration fitted on 2-lead
  records exists, so the row is not a fusion calibrated for QTDB.
- The `q1c` beats are few per record (about 30) and were selected by the annotators; P is not marked on many beats.
- The inter-observer floor rests on the records with `q2c` (11 in all) that lie in the scored list.
- The bound flags use the search limits of ecg_delineate_avg_beat for every method (indicative for wavedet and LSIM).
- The beat classes other than N are small and sit in few records ({class_records}); their numbers are indicative,
  and a class absent from a list is left out of its table. The every-record figures hold the tuning half of the
  development split (flagged).
- The beat types of the {n_own_rec} records without `.atr` are the q1c labels, which mark only N, V, Q and B.
- LSIM draws from numpy's global random state, reset to seed 0 before every window."""


LITERATURE_NOTE = [("The published wavedet results (Martínez et al. 2004, the literature table under Results) use "
                   "one lead at a time and the better of the two leads per beat, on all 3623 beats; the table under "
                   "Results gives the OSET methods' global two-lead points on the same 3623 beats (every record) in the "
                   "same statistic. The protocols differ, so the comparison is indicative; "
                   "benchmarks.ecg_fiducial_points.wavedet_martinez runs OSET's wavedet reimplementation with the paper's "
                   "protocol.")]
ALL_PART = "all_records"        # the scores.csv part of every record (all q1c beats)
HEADLINE_KEYS = ("qrs_onset", "qrs_offset", "t_offset", "QT")
HEADLINE_LABEL = "q1c"


def all_beats_table(ev, methods):
    """Per point and method on every record: reference points, Se within the CSE tolerance, the robust bias and
    robust SD, m ± s (Martínez et al. 2004's statistics) and the pooled RMS, with record-bootstrap intervals. Never
    bold: the record set holds the tuning half."""
    out = []
    for k in KEYS:
        for m in methods:
            r = ev[k][m]
            e, c = r["err"], r.get("ci", {})
            if not r["ref_n"]:
                continue
            out.append([LABELS[k], M.label(m), r["ref_n"], e["records"] if e else 0,
                        framework.pct_ci(r.get("se_cse", float("nan")), r.get("se_cse_ci")),
                        framework.ci(e["robust_bias"], c.get("robust_bias")) if e else "–",
                        framework.ci(e["robust_sd"], c.get("robust_sd"), ".1f") if e else "–",
                        framework.ci(e["mean"], c.get("mean")) if e else "–",
                        framework.ci(e["mean_within_sd"], c.get("mean_within_sd"), ".1f") if e else "–",
                        framework.ci(e["rms"], c.get("rms"), ".1f") if e else "–"])
    return report.table(["Point", "Method", "Reference points", "Records", "Se within CSE % [95 % CI]",
                         "Robust bias (ms) [95 % CI]", "Robust SD (ms) [95 % CI]", "m: mean (ms) [95 % CI]",
                         "s: mean within-record SD (ms) [95 % CI]", "RMS (pooled) (ms) [95 % CI]"], out,
                        [None, None, "d", "d"] + [None] * 6)


def literature(ev):
    """The literature table: Martínez et al. 2004 next to the OSET methods in the paper's statistic, on the same beats
    (every record)."""
    tol = config.protocol()["cse_tolerance_ms"]
    rows = []
    for k, (m0, s0) in MARTINEZ_2004.items():
        cells = [LABELS[k], f"{m0:+.1f} ± {s0:.1f}", f"±{tol[k]:g}" if k in tol else "–"]
        for m in ev[k]:
            e = ev[k][m]["err"]
            cells.append(f"{e['mean']:+.1f} ± {e['mean_within_sd']:.1f}" if e else "–")
        rows.append(cells)
    methods = list(ev[next(iter(ev))])
    return ["### Literature: Martínez et al. 2004 (wavedet, QTDB)", "",
            ("m ± s (ms; method − annotation; m the mean error, s the average within-record SD). Martínez 2004: "
            "Table III, single-lead wavedet, for each point the channel with less error, all 3623 q1c beats (checked "
            "against Table III). OSET methods: global two-lead points on every record (all q1c beats, the tuning half "
            "included). CSE tolerance: 2 s_CSE, Martínez 2004, Table III, last row (config/protocol.json)."), "",
            report.table(["Point", "Martínez 2004", "CSE tolerance (ms)"] + [M.label(m) for m in methods], rows,
                         [None] * (3 + len(methods))), ""]


FLOOR_PART = "interobserver_floor"   # the scores.csv part of the inter-observer floor (q2c - q1c)


def floor_rows(floors):
    """scores.csv rows of the inter-observer floor of every point (pooled SD and robust SD of q2c - q1c, ms)."""
    return [{"part": FLOOR_PART, "point": k, "interobserver_sd": v[0][1], "pairs": v[0][2],
             "interobserver_robust_sd": v[1][1], "records": v[1][2]} for k, v in floors.items()]


def headline_extra(scores, n_all):
    """The leaderboard lines after the validation tables: the inter-observer floor of the headline points, then
    every record (all `n_all` q1c beats, never bold), from the rows of scores.csv."""
    fl = [r for r in scores if r.get("part") == FLOOR_PART and r.get("point") in HEADLINE_KEYS]
    out = []
    if fl:
        out += [(f"Floors (scored list): the sampling floor Ts/√6 = {stats.sampling_floor_ms(QTDB_FS):.2f} ms per "
                 f"point and Ts/√3 = {stats.sampling_floor_ms(QTDB_FS, True):.2f} ms per interval at {QTDB_FS:g} "
                 "Hz; the inter-observer floor, q2c − q1c on the same beats: "
                 + "; ".join(f"{LABELS[r['point']]} SD {float(r['interobserver_sd']):.1f} ms, robust SD "
                             f"{float(r['interobserver_robust_sd']):.1f} ms ({int(r['pairs'])} pairs)" for r in fl)
                 + "."), ""]
    return out + framework.headline(scores, HEADLINE_KEYS, f"q1c, all {n_all} beats, every record; holds the tuning "
                              "half (records seen during development): never bold", ALL_PART, may_bold=False)


def class_records(beats, sp):
    """'S: sel232, sel891 (tuning); sel821 (validation); ...' for every class other than N."""
    parts = []
    for c in STRATA:
        if c == "N":
            continue
        recs = sorted({r for r, bs in beats.items() for b in bs if b["stratum"] == c})
        if recs:
            halves = [f"{', '.join(x for x in recs if x in sp[h])} ({name})" for h, name in
                      (("tune", "tuning"), ("validation", "validation")) if any(x in sp[h] for x in recs)]
            parts.append(f"{c}: " + "; ".join(halves))
    return "; ".join(parts)


def nominal_text(scored, items):
    """The Data-section paragraph on the records read at WFDB's nominal gain (uncalibrated signals): every record
    processed, and how many of them are in the scored list ('' when none)."""
    note = data.nominal_gain_note("qtdb", items, "QTDB")
    if not note:
        return ""
    n_val = len(data.nominal_gain_records("qtdb", scored))
    return "\n\n" + note + f" Of them, {n_val} are in the scored list ({len(scored)} records)."


def main(argv=None):
    # The cardiologist-trained fusion (config/methods.json, cross_reference_methods): out of sample on QTDB.
    M.register_cross("qtdb")
    try:
        return _main(argv)
    finally:
        M.unregister_cross()


def _main(argv):
    args = framework.parser(__doc__).parse_args(argv)
    msg = data.require("qtdb")
    if msg:
        print(f"qtdb: {msg}")
        return None
    # A dirty tree is refused, so every result names the code that made it.
    prov = metadata.require_clean(args.allow_dirty)
    methods = framework.select_methods(args)
    sl, tune = framework.scored_and_tune("qtdb", args)
    # Delineate the scored and the tuning records once (cached per record), then build the keyed rows.
    items = sorted(set(sl["records"]) | set(tune))
    out = framework.raw_outputs("delin", "qtdb", raw.qtdb_record, items, methods, args, ext_fn=external.qtdb_record,
                                prefetch=framework.prefetcher("qtdb", args, external.qtdb_span))
    rows, rows2, failed = {}, {}, {}
    for m in methods:
        r1, r2 = Rows(), Rows()
        for rec in items:
            o = out[m][rec]
            # A failed record keeps its reference beats: all of them become misses.
            if "error" in o:
                failed.setdefault(m, []).append(rec)
                o = {"fs": QTDB_FS, "windows": [], "failure": archive.failure_kind(o)}
            r1.extend(qtdb_rows(o, rec, "q1c"))
            if data.has_ann("qtdb", rec, "q2c"):
                r2.extend(qtdb_rows(o, rec, "q2c"))
        rows[m], rows2[m] = r1.arrays(), r2.arrays()
    # The second cardiologist against the first on the same q1c beats gives the inter-observer floor.
    io, q2_extra = Rows(), 0
    for rec in items:
        r, n_extra = qtdb_interobserver(rec)
        io.extend(r)
        q2_extra += n_extra
    io = io.arrays()
    # The archive: both cardiologists' rows (q1c the reference, q2c the second annotator), every method's points,
    # and the inter-observer rows (q2c against q1c).
    lists = export.list_membership(["qtdb"])
    export.mitdb_record_info(items, "qtdb")
    for ann_name, rr in (("q1c", rows), ("q2c", rows2)):
        export.delineation(ann_name, "qtdb", rr, QTDB_FS, out if ann_name == "q1c" else None,
                           reference=f"QTDB {ann_name}", lists=lists,
                           ref_ctx={rec: export.qtdb_ref_context(rec, ann_name, qtdb_reference(rec, ann_name), QTDB_FS)
                                    for rec in items if data.has_ann("qtdb", rec, ann_name)},
                           params={"annotator": ann_name})
    export.delineation("q2c_vs_q1c", "qtdb", {"q2c": io}, QTDB_FS, reference="QTDB q1c", lists=lists,
                       params={"annotator": "q2c", "against": "q1c"}, annotate=False)
    scored = [str(r) for r in sl["records"]]
    tol = config.protocol()["point_tolerance_ms"]
    floors, floors_plot, io_tab = {}, {}, []
    for k in KEYS:
        r = framework.point_eval(io, k, tol[k], scored, boot=False)
        e = r["err"]
        if e:
            floors[k] = [("inter-observer SD (q2c − q1c)", e["sd"], e["n"], "pooled SD on the same q1c beats"),
                         ("inter-observer robust SD (q2c − q1c)", e["robust_sd"], e["records"],
                          "1.4826 × MAD of the per-record median differences, records n")]
            floors_plot[k] = {"interobserver": e["sd"]}
            io_tab.append([LABELS[k], e["records"], e["n"], e["robust_bias"], e["robust_sd"], e["mean"], e["sd"],
                           e["rms"], e["mean_within_sd"], 100 * r["se"]])
    # The methods against the second cardiologist, to show how much the ranking depends on the annotator.
    # The methods on exactly the beats of the floor, so the floor and the methods compare like with like.
    io_keys = {(r, b) for r, b in zip(io["rec"], io["beat"]) if str(r) in set(scored)}
    ev_io = framework.evaluate(rows, KEYS, scored, beat_keys=io_keys)
    io_rows = []
    for k in KEYS:
        fl = next((f for f in floors.get(k, [])), None)
        for m in methods:
            e, c = ev_io[k][m]["err"], ev_io[k][m].get("ci", {})
            if e and fl:
                io_rows.append([LABELS[k], M.label(m), e["n"], framework.ci(e["robust_bias"], c.get("robust_bias")),
                                framework.ci(e["robust_sd"], c.get("robust_sd"), ".1f"),
                                framework.ci(e["mean"], c.get("mean")),
                                framework.ci(e["sd"], c.get("sd"), ".1f"), f"{fl[1]:.1f}"])
    # The methods against the second cardiologist, to show how much the ranking depends on the annotator.
    ev2 = framework.evaluate(rows2, KEYS, scored, boot=False)
    # The counts are taken from the data (the smoke test checks them against config/expected_counts.json).
    all_q1c = [r for r in data.records("qtdb") if data.has_ann("qtdb", r, "q1c")]
    beats = {r: qtdb_reference(r, "q1c") for r in all_q1c}
    cls = {c: sum(1 for r in all_q1c for b in beats[r] if b["stratum"] == c) for c in STRATA}
    cls_txt = ", ".join(f"{c} {n}" for c, n in cls.items() if n)
    src = Counter(b["type_source"] for r in all_q1c for b in beats[r])
    src_txt = ", ".join(f"{n} beats from {'.atr' if k == QTDB_TYPE_ANNOTATOR else 'the ' + k + ' label'}"
                        for k, n in sorted(src.items()))
    n_own_rec = sum(1 for r in all_q1c if not data.has_ann("qtdb", r, QTDB_TYPE_ANNOTATOR))
    sp = config.split("qtdb")["lists"]

    def cls_of(recs):
        c = Counter(b["stratum"] for r in recs if r in beats for b in beats[r])
        return ", ".join(f"{k} {c[k]}" for k in STRATA if c[k])
    ref_n = sum(len(beats[r]) for r in scored if r in beats)
    # Every record: all the q1c beats, Martínez et al. 2004's beat set (OSET decision 27); it holds the tuning half.
    ev_all = framework.evaluate(rows, KEYS, items)
    n_all = sum(len(beats[r]) for r in items if r in beats)
    flag = (f"**Holds the tuning half**: every record ({len(items)} records, {n_all} q1c beats, sel232 included), "
            f"the tuning list included, so these are not validation numbers and are never bold; they are the beat "
            f"set of Martínez et al. 2004 (all 3623 q1c beats), for comparison with the literature. OSET decision "
            f"27.")
    extra = ["### Inter-observer floor: the second cardiologist against the first (ms)", "",
             (f"On the scored list's records with `q2c`; {q2_extra} `q2c` beats of the processed records have no "
             f"`q1c` beat within 60 ms."), "",
             report.table(["Point", "Records n", "Pairs n", "Robust bias (ms)", "Robust SD (ms)", "Mean (pooled) (ms)",
                           "SD (pooled) (ms)", "RMS (pooled) (ms)", "Mean within-record SD (ms)",
                           "q2c Se against q1c at the pairing tolerance (%)"],
                          io_tab, [None, "d", "d", "+.1f", ".1f", "+.1f", ".1f", ".1f", ".1f", ".1f"]), "",
             f"### The methods on the beats of the floor ({len(io_keys)} q1c beats with a q2c mark)", "",
             ("Each method's errors against `q1c` on exactly the beats the inter-observer floor uses, next to the "
             "floor's SD (q2c − q1c) on the same beats."), "",
             report.table(["Point", "Method", "Pairs n", "Robust bias (ms) [95 % CI]", "Robust SD (ms) [95 % CI]",
                           "Mean (pooled) (ms) [95 % CI]", "SD (pooled) (ms) [95 % CI]",
                           "Inter-observer SD (pooled, same beats) (ms)"], io_rows,
                          [None, None, "d", None, None, None, None, None]), "",
             f"### Against the second cardiologist (`q2c`): {framework.OVERVIEW_TITLE}",
             "", framework.overview(ev2, KEYS, methods), ""]
    every = [f"### Every record: all {n_all} q1c beats (OSET decision 27)", "", flag, "",
             f"{framework.OVERVIEW_TITLE[0].upper() + framework.OVERVIEW_TITLE[1:]}:", "",
             framework.overview(ev_all, KEYS, methods), "",
             "Per point, with 95 % record-bootstrap intervals:", "", all_beats_table(ev_all, methods), ""]
    # The counts from the database to the scored beats (review 8538c64, item 69: no beat is left out).
    consort = [("QTDB records", len(data.records("qtdb")), "RECORDS file"),
               ("records with q1c", len(all_q1c), "q1c annotation files"),
               ("q1c beats, all records", sum(len(v) for v in beats.values()), f"AAMI classes: {cls_txt}"),
               ("records with .atr (beat types)", len(all_q1c) - n_own_rec, src_txt),
               ("records in the scored list", len(scored), f"{sl['split']} / {sl['list']}"),
               ("q1c beats in the scored list", ref_n, f"every one is a reference beat; {cls_of(scored)}"),
               ("records in the tuning list", len(tune), "appendix"),
               ("q1c beats in the tuning list", sum(len(beats[r]) for r in tune if r in beats),
                f"{cls_of(tune)}; sel232 (all its 30 beats S) is in the tuning list"),
               ("q1c beats, every record scored", n_all, "the every-record tables (tuning half included)")]
    consort += [(f"records failed: {M.label(m)}", len(v), ", ".join(v[:5])) for m, v in failed.items()]
    strata_lists = [(f"validation list `{sl['split']}` / {sl['list']}", scored,
                     f"The scored list ({len(scored)} records, {ref_n} q1c beats: {cls_of(scored)}).", sl["list"]),
                    (f"every record, all {n_all} q1c beats", items, flag, ALL_PART)]
    spec = {"application": "ecg-fiducial-points", "benchmark": "qtdb", "module": MODULE, "title": TITLE, "dbs": ("qtdb",),
            "keys": KEYS, "ref_label": "first cardiologist (QTDB q1c)",
            "convention": "QTDB global, two-lead: each method's global beat points of the two-lead record against "
                          "the cardiologist's single set of marks per beat",
            "data": DATA.format(q1c=sum(len(v) for v in beats.values()), nrec=len(all_q1c),
                                ntune=len(config.tune_list("qtdb")), n_own_rec=n_own_rec, sources=src_txt,
                                nval=len(config.split("qtdb")["lists"]["validation"]), strata=cls_txt,
                                **data.db_info("qtdb")) + nominal_text(scored, items),
            "reference": REFERENCE, "floors": floors, "floors_plot": floors_plot,
            "limitations": LIMITS.format(class_records=class_records(beats, sp), n_own_rec=n_own_rec),
            "strata": STRATA, "strata_lists": strata_lists, "after_points": every, "extra": extra,
            "extra_fn": lambda ev: literature(ev_all), "literature": [], "references": [MARTINEZ_2004_REF, CSE_REF],
            "consort": consort,
            "summary": (f"The first {len(HEADLINE_KEYS)} tables are on the validation list (records seen during "
                        f"development; bold by the bold rule); the last {len(HEADLINE_KEYS)} on every record, all "
                        f"{n_all} q1c beats (OSET decision 27), the tuning half included: not validation numbers, "
                        f"never bold. Inter-observer floor (q2c − q1c, scored list): " + "; ".join(
                            f"{LABELS[k]} SD {v[0][1]:.1f} ms" for k, v in floors.items()
                            if k in HEADLINE_KEYS) + "."),
            "meta": {"failed": failed, "q2c_unpaired_beats": q2_extra, "beat_type_sources": dict(src),
                     "all_records": {"records": len(items), "q1c_beats": n_all}},
            "headline_keys": HEADLINE_KEYS, "headline_label": HEADLINE_LABEL,
            "appendices": [lambda ev, folder: extras.secondary(ev, KEYS, methods, folder)],
            "scores_extra": framework.score_rows(ev_all, {}, KEYS, methods, ALL_PART) + floor_rows(floors)}
    spec["headline_extra"] = headline_extra(spec["scores_extra"], n_all)
    spec["literature"] = LITERATURE_NOTE
    framework.write_report(spec, args, prov, methods, rows, sl, tune, QTDB_FS)
    print("qtdb: done", file=sys.stderr)
    return rows


if __name__ == "__main__":
    main()
