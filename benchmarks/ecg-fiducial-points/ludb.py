"""The LUDB delineation benchmarks (lead by lead, and across leads): one reference beat set, two conventions.

The reference beats are built from the cardiologists' marks alone (``scoring.ludb_reference``: the QRS marks of the
12 leads clustered by their peaks), and both benchmarks score exactly these beats (review item 75). The across-lead
floor (how far the extreme over the leads lies from the median lead mark) is computed on the same beats with the same
inclusion rule.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import sys

from benchmarks.common import archive, config, data, metadata
from benchmarks.common.external import records as external
from benchmarks.ecg_fiducial_points import export, framework, raw
from benchmarks.ecg_fiducial_points import methods as M
from benchmarks.ecg_fiducial_points.scoring import (
    KEYS,
    LUDB_LEADS,
    Rows,
    ludb_reference,
    ludb_rows,
    ludb_spread_rows,
)

LUDB_FS = 500.0                 # Hz: the LUDB sampling rate
DATA = """**Lobachevsky University Electrocardiography Database (LUDB)** {version} ({licence}; {page}): {nrec} records,
12 leads, 10 s, 500 Hz, with the cardiologists' P, QRS and T onsets, peaks and ends marked **lead by lead**
(annotation files `i` ... `v6`). Record lists: config/splits/ludb.json (tuning list {ntune}, validation list {nval}).
Each record is delineated once as a 12-lead record. **Data use**: LUDB has no unseen test data. Every record was used
for tuning or selection during development (the methods' defaults were tuned and selected on these records), so every
score here is validation (records seen during development), and the tuning list is an appendix, never bold. The
12SL-trained fusion's calibration was fitted on PTB-XL, not on LUDB; the cardiologist-trained fusion is scored with
5-fold cross-fitting in ludb_crossfit."""
REF_BEATS = """Reference beats (the same for both LUDB benchmarks, built from the marks alone): the QRS marks of all 12
leads grouped by overlap in time (sorted by onset, a mark joins the current group when its onset lies before the
group's latest end: the QRS complexes of one beat overlap across leads); a beat's id is the median of its QRS peaks.
A lead with two marks in one group keeps the first. In each marking lead, the lead's P wave is its
last P mark peaking up to 0.4 s before the lead's QRS onset, and its T wave its first T mark peaking up to 0.6 s after
the lead's QRS end."""
LIMITS = """- 10 s records: about 11 beats each; the record is the unit of the bootstrap ({nscored} records scored).
- The cardiologists of LUDB marked each lead once; there is no second annotator, hence no inter-observer floor.
- Lead by lead, OSET's methods give lead points on their dominant beats only (the template points shifted to the
  beat); the leads of other beats are counted as misses. The external methods (ecg-kit, NeuroKit2) are scored with
  their own per-beat lead points on every matched beat (``beat_leads``), so the two conventions differ there.
- The bound flags use the search limits of ecg_delineate_avg_beat for every method (indicative for wavedet and LSIM).
- LSIM draws from numpy's global random state, reset to seed 0 before every record."""


def consort(sl, tune, failed):
    """The counts from the database to the scored beats, taken from the data."""
    scored = [str(r) for r in sl["records"]]
    n_beats = sum(len(ludb_reference(r)) for r in scored)
    recs = data.records("ludb")
    marks = sum(sum(1 for s in data.ann("ludb", r, ld)[1] if s == "N") for r in recs for ld in LUDB_LEADS)
    out = [("LUDB records", len(recs), "RECORDS file"),
           ("QRS marks, all leads and records", marks, "annotation files i ... v6"),
           ("records in the scored list", len(scored), f"{sl['split']} / {sl['list']}"),
           ("reference beats in the scored list", n_beats, "clusters of QRS marks; every one is scored"),
           ("records in the tuning list", len(tune), "appendix")]
    out += [(f"records failed: {M.label(m)}", len(v), ", ".join(v[:5])) for m, v in failed.items()]
    return out


def load(args, scenario=None):
    """(prov, methods, sl, tune, across rows, lead rows, spread rows, failed) of the LUDB benchmarks; None (after
    the skip message) when LUDB is missing. `scenario` ('lead' or 'across'): the rows the run's archive keeps
    (export.delineation)."""
    msg = data.require("ludb")
    if msg:
        print(f"ludb: {msg}")
        return None
    prov = metadata.require_clean(args.allow_dirty)
    # The fusion calibrated against Uni-G (config/methods.json, unig_calibration_methods), once its calibration
    # exists: out of sample here (the calibration x reference grid).
    M.register_cross("ludb")
    methods = framework.select_methods(args)
    sl, tune = framework.scored_and_tune("ludb", args)
    items = sorted(set(sl["records"]) | set(tune), key=lambda r: int(r))
    # One delineation per record serves both benchmarks, so the across-lead and the lead-wise scores share their beats
    # (review 8538c64, item 75).
    out = framework.raw_outputs("delin", "ludb", raw.ludb_record, [str(r) for r in items], methods, args,
                                ext_fn=external.ludb_record, prefetch=framework.prefetcher("ludb", args))
    across, lead, failed = {}, {}, {}
    for m in methods:
        a, ld = Rows(), Rows()
        for rec in items:
            o = out[m][str(rec)]
            # A failed record keeps its reference beats: every point is a miss.
            if "error" in o:
                failed.setdefault(m, []).append(str(rec))
                o = {"fs": LUDB_FS, "windows": [], "failure": archive.failure_kind(o)}
            ra, rl = ludb_rows(o, str(rec))
            a.extend(ra)
            ld.extend(rl)
        across[m], lead[m] = a.arrays(), ld.arrays()
    # The spread of the cardiologists' marks across leads, on the same reference beats, is the across-lead floor.
    spread = Rows()
    for rec in items:
        spread.extend(ludb_spread_rows(str(rec)))
    print(f"ludb: {len(items)} records scored", file=sys.stderr)
    if scenario:
        export.ludb_record_info([str(r) for r in items], LUDB_FS)
        export.delineation(scenario, "ludb", lead if scenario == "lead" else across, LUDB_FS, out,
                           reference="cardiologists (LUDB, " + ("same lead)" if scenario == "lead" else
                                                                "across-lead extremes)"),
                           ref_ctx={str(r): export.ludb_ref_context(ludb_reference(str(r)), LUDB_FS) for r in items},
                           params={"condition": "lead by lead" if scenario == "lead" else "across leads"},
                           lists=export.list_membership(["ludb", "ludb_crossfit"]))
    return prov, methods, sl, tune, across, lead, spread.arrays(), failed


#: the points and intervals of the LUDB strata pages (benchmarks.ecg_fiducial_points.extras.strata)
STRATA_KEYS = ("p_onset", "p_offset", "qrs_onset", "qrs_offset", "t_offset", "QT")


def appendices(rows, methods, sl, title, use_iec):
    """The appendix pages of a LUDB benchmark (extras): the secondary metrics (the IEC tolerances across leads only,
    where the intervals are global) and the strata of the scored records."""
    from benchmarks.ecg_fiducial_points import extras
    scored = [str(r) for r in sl["records"]]
    groups, no_p = extras.ludb_strata(scored)
    return [lambda ev, folder: extras.secondary(ev, KEYS, methods, folder, use_iec),
            lambda ev, folder: extras.strata(rows, STRATA_KEYS, methods, scored, groups, no_p, folder, title)]


def spec_common(sl, tune, failed):
    sp = config.split("ludb")["lists"]
    return {"application": "ecg-fiducial-points", "dbs": ("ludb",), "keys": KEYS,
            "data": DATA.format(nrec=len(data.records("ludb")), ntune=len(sp["tune"]), nval=len(sp["validation"]),
                                **data.db_info("ludb")) + "\n\n" + REF_BEATS,
            "limitations": LIMITS.format(nscored=len(sl["records"])), "consort": consort(sl, tune, failed),
            "meta": {"failed": failed}}
