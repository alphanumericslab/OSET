"""P waves on BUT PDB and the MIT-BIH P-wave annotations: detection (Se, PPV) of every marked P wave and the P-peak
error, against the cardiologists.

    python -m benchmarks.ecg_fiducial_points.pwave [--methods all] [--workers N] [--limit N] [--no-cache] [--out DIR]
                                           [--allow-dirty]

Protocol:
- Records: every record of both databases (config/splits/butpdb.json, pwave.json; no tuning list exists for them).
- Reference: the cardiologists' P-peak marks, every atrial event, conducted or not.
- Method P waves: the P peaks of the method's beats, from overlap-and-discard 10 s windows over the whole record.
- Matching: marks and P peaks one to one within pwave_match_ms (config/protocol.json); an unmatched mark is a miss,
  an unmatched P peak a false detection.
- Statistics: those of the framework, the record the unit of the bootstrap; paired differences with their 95 %
  intervals, not adjusted for the number of comparisons.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import sys

from benchmarks.common import archive, config, data, metadata, report, stats
from benchmarks.common.external import records as external
from benchmarks.ecg_fiducial_points import framework, raw
from benchmarks.ecg_fiducial_points import methods as M
from benchmarks.ecg_fiducial_points.scoring import Rows, pwave_rows

MODULE = "benchmarks.ecg_fiducial_points.pwave"
TITLE = "Delineation: P waves, BUT PDB and MIT-BIH P-wave annotations (cardiologists)"
DBS = ("butpdb", "pwave")
DB_LABEL = {"butpdb": "BUT PDB", "pwave": "MIT-BIH P-wave annotations"}
PWAVE_FS = 360.0                # Hz: both databases
KEYS = ("p_peak",)
DATA = """- **Brno University of Technology ECG P-wave database (BUT PDB)** {b[version]} ({b[licence]}; {b[page]}): 50
  two-lead records of 2 min at 360 Hz from MIT-BIH databases, chosen for pathologies with abnormal P waves (AV
  blocks, atrial ectopy), with the P peaks marked by cardiologists (`pwave`; {nb_marks} marks).
- **MIT-BIH P-wave annotations** {p[version]} ({p[licence]}; {p[page]}): 12 two-lead records of 30 min at 360 Hz
  of the MIT-BIH arrhythmia database with every P wave marked (`pwave`; {np_marks} marks).

**Data use**: every record is in the scored list, and every record was seen during development (ecg-diagnosis
reported both databases in its snapshot tables; history in config/splits/), so the scores are validation (records
seen during development). A P wave without a QRS (non-conducted) has no beat, so no method here can detect it."""
REFERENCE = """Reference: **the cardiologists' P-peak marks**. Detection: a mark matched one to one to a method's P peak
within ±{tol:g} ms is a TP, an unmatched mark a FN, an unmatched P peak a FP. Error: P peak minus mark (ms), on the
matched pairs."""
#: the matching and detection paragraphs of this benchmark's Protocol section (framework.metrics_text): P marks are
#: paired with P peaks directly, at pwave_match_ms, and no beat is matched
MATCHING = """**Reference marks and matching.** Every method is scored on the **same reference marks**, the cardiologists'
P-peak marks. There is no beat matching in this benchmark: each mark is matched one to one to a P peak of the method
within ±{tol:g} ms (``pwave_match_ms``) by an optimal assignment (the largest number of pairs, then the smallest
total distance; ``scipy.optimize.linear_sum_assignment``). Every mark is one row keyed by (database, record, mark).

**Detection.** A mark is a **TP** when a P peak of the method is matched to it within the pairing tolerance
(±{tol:g} ms), and an **FN** otherwise; a P peak of the method matched to no mark is an **FP**. A mark and a P peak
further apart than the tolerance are never paired, so the "Beyond" column is 0 and such a pair counts as an FN and
an FP. The P peak has no CSE tolerance: the detection numbers of this benchmark are the Se and the PPV at the
±{tol:g} ms pairing tolerance, and the tolerance curve gives the share of the marks matched within every tolerance
from {tmin:g} to {tmax:g} ms (constant above the pairing tolerance)."""
LIMITS = """- The P waves detected are the P peaks of the beats: non-conducted P waves (AV block, blocked atrial
  premature beats) are missed by construction; a signal-level atrial-event detector is not part of this benchmark.
- BUT PDB headers give the unit as µV, but the values are in mV (equal to their MIT-BIH sources); they are read as
  mV.
- The matching tolerance is an evaluation choice (tolerance curves in the figures).
- LSIM draws from numpy's global random state, reset to seed 0 before every window."""


def headline(scores):
    """The leaderboard lines from the rows of scores.csv: per database, the P-peak table of framework.headline (RMS
    and robust bias with their intervals, robust SD, records / reference P waves), then each method's share of the P
    waves found within the P-wave matching tolerance (Se and PPV; P peaks have no CSE tolerance). Bold only by the
    bold rule."""
    head = []
    for db in DBS:
        rows = [r for r in scores if r.get("database") == db and r.get("point") == "p_peak" and r.get("part") == "all"]
        if not rows:
            continue
        head += framework.headline(rows, KEYS, f"{DB_LABEL[db]}; validation (records seen during development)", "all")
        head += [f"{DB_LABEL[db]}, P waves found within ±{config.protocol()['pwave_match_ms']:g} ms (Se / PPV): "
                 + "; ".join(f"{M.label(r['method'])} {100 * r['se']:.1f} % / {100 * r['ppv']:.1f} %"
                             for r in rows if not r.get("identical_to")), ""]
    return head


def main(argv=None):
    args = framework.parser(__doc__).parse_args(argv)
    msg = data.require(*DBS)
    if msg:
        print(f"pwave: {msg}")
        return None
    prov = metadata.require_clean(args.allow_dirty)
    methods = framework.select_methods(args)
    p = config.protocol()
    # P waves are matched with their own, narrower tolerance: at high rates the next P wave lies within 150 ms.
    tol = {"p_peak": p["pwave_match_ms"]}
    folder = report.run_dir("ecg-fiducial-points", "pwave", args.out or None)
    sls, rows, evs, cmps, failed, twins = {}, {}, {}, {}, {}, {}
    for db in DBS:
        sls[db], _ = framework.scored_and_tune(db, args)
        recs = [str(r) for r in sls[db]["records"]]
        out = framework.raw_outputs("delin", db, raw.whole_record, recs, methods, args, (db,),
                                    ext_fn=external.whole_record, prefetch=framework.prefetcher(db, args))
        rows[db] = {}
        for m in methods:
            rr = Rows()
            for rec in recs:
                o = out[m][rec]
                # A failed record keeps its reference P waves: every one is a miss.
                if "error" in o:
                    failed.setdefault(f"{db} {m}", []).append(rec)
                    o = {"fs": PWAVE_FS, "windows": [], "failure": archive.failure_kind(o)}
                rr.extend(pwave_rows(o, rec, db))
            rows[db][m] = rr.arrays()
        if not sls[db]["locked"] and archive.recording():
            # beat = the mark's sample (a false P peak: minus its own sample); ref_ms, method_ms from the method's R
            from benchmarks.ecg_fiducial_points import export
            export.delineation("p_peak", db, rows[db], PWAVE_FS, out,
                               reference="cardiologists' P-peak marks (every atrial event)", time_base="none",
                               params={"pwave_match_ms": p["pwave_match_ms"]})
        if not sls[db]["locked"]:
            twins[db] = framework.identical(rows[db], methods, recs)
            evs[db] = framework.evaluate(rows[db], KEYS, recs, tol)
            cmps[db] = framework.compare(rows[db], KEYS, recs, evs[db], twins[db])
    # The counts are taken from the data.
    nrec = {db: len(data.records(db)) for db in DBS}
    marks = {db: sum(len(data.ann(db, r, "pwave")[0]) for r in data.records(db)) for db in DBS}
    res, scores, head = [], [], []
    for db in DBS:
        res += [f"### {DB_LABEL[db]}", ""]
        if db not in evs:
            res += ["**Scores withheld**: " + sls[db]["disclosure"], ""]
            continue
        if twins[db]:
            res += [framework.identical_note(twins[db]), ""]
        res += framework.point_tables(evs[db], cmps[db], "p_peak", methods, {}, PWAVE_FS, p["pwave_match_ms"],
                                      True, twins[db])
        sub = folder / db
        sub.mkdir(exist_ok=True)
        res += [f"Figures ({DB_LABEL[db]}):", ""] + [ln.replace("figures/", f"{db}/figures/") for ln in
                                                     framework.figures(evs[db], KEYS, methods, sub,
                                                                       f"cardiologists ({DB_LABEL[db]})", PWAVE_FS,
                                                                       {}, f"{TITLE}: {DB_LABEL[db]}")] + [""]
        scores += [dict(r, database=db) for r in framework.score_rows(evs[db], cmps[db], KEYS, methods, "all",
                                                                       twins[db])]
    head = headline(scores)
    md = framework.header(TITLE, MODULE, prov, None)
    md += ["## Summary", "", (f"{len(methods)} methods scored on every record of both databases (data use: validation, "
                               "records seen during development)."), ""]
    md += report.headline_md(head) + [""]
    md += ["## Data", "", DATA.format(b=data.db_info("butpdb"), p=data.db_info("pwave"), nb_marks=marks["butpdb"],
                                      np_marks=marks["pwave"]), ""]
    for db in DBS:
        md += [f"> {DB_LABEL[db]}: {sls[db]['disclosure']}", ""]
    md += ["### Counts (from the data)", "", framework.consort(
        [(f"{DB_LABEL[db]} records", nrec[db], "RECORDS file") for db in DBS]
        + [(f"{DB_LABEL[db]} P marks", marks[db], "every one ends as TP or FN") for db in DBS]
        + [(f"{DB_LABEL[db]} records scored", len(sls[db]["records"]), f"{sls[db]['split']} / {sls[db]['list']}")
           for db in DBS]
        + [(f"records failed: {k}", len(v), ", ".join(v[:5])) for k, v in failed.items()]), "",
        "## Methods", "", framework.methods_table(methods, folder), "", "## Protocol", "",
        framework.metrics_text(MATCHING.format(tol=p["pwave_match_ms"], tmin=min(p["tolerance_curve_ms"]),
                                               tmax=max(p["tolerance_curve_ms"]))), "",
        "## Results", "", REFERENCE.format(tol=p["pwave_match_ms"]), ""] + res
    md += ["## Limitations", "", LIMITS, "", "## References", ""]
    md += report.references(DBS, ()) + [""]
    md += ["## How to reproduce", ""] + report.reproduce(MODULE, sys.argv[1:], framework.elapsed(), DBS) + [""]
    meta = metadata.build("ecg-fiducial-points", "pwave", DBS, M.parameter_record(methods),
                          split={db: {k: v for k, v in sls[db].items()} for db in DBS},
                          extra={"failed": failed, "skipped_external": dict(framework.SKIPPED)})
    report.finish("ecg-fiducial-points", "pwave", folder, "\n".join(md), scores, meta, TITLE, head,
                  "validation (records seen during development)")
    print("pwave: done", file=sys.stderr)
    return rows


if __name__ == "__main__":
    main()
