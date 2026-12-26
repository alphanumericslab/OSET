"""LUDB, across leads: the global points of every reference beat against the earliest onset and latest end of the
cardiologists' marks over the 12 leads, with the across-lead floor on the same beats.

    python -m benchmarks.ecg_fiducial_points.ludb_across [--methods all] [--workers N] [--limit N] [--no-cache] [--out DIR]
                                                 [--allow-dirty]

Reference: the cardiologists (first in the reference order), across leads. The reference beats are those of the
lead-by-lead benchmark (benchmarks.ecg_fiducial_points.ludb): the same beats, a different convention.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import sys

from benchmarks.common import config
from benchmarks.ecg_fiducial_points import framework, ludb
from benchmarks.ecg_fiducial_points import methods as M
from benchmarks.ecg_fiducial_points.scoring import (
    FIDS,
    LUDB_ACROSS_RULE,
    LUDB_T_GROUP_MS,
    ludb_t_end_guard,
)

TITLE = "Delineation: LUDB, across leads (cardiologists)"
HEADLINE_KEYS = ("qrs_onset", "qrs_offset", "t_offset", "QT")
HEADLINE_LABEL = "LUDB across"
REFERENCE = ("""Reference: **the cardiologists, across leads**: per reference beat, the earliest onset and the latest
end over the leads that mark the beat (peaks: the median over those leads). An extreme over 12 leads lies before
(onsets) or after (ends) the typical lead mark; the floor below each table gives that offset (the extreme minus the
median lead mark) on exactly the scored beats, all marking leads counted (no minimum lead count).

**The convention, precisely.** """ + LUDB_ACROSS_RULE + """. A method's global point follows the method's own rule,
which need not be an extreme over the leads: OSET's global T end is the latest lead T end after stepping past a lead
T end that lies more than 40 ms after the next latest (``t_off_lead_outlier_ms`` of ecg_delineate_avg_beat), taken
per beat and then as the median over the beats. Against an unguarded latest-of-12 reference such a T end, and the QT
with it, reads early even when the lead-by-lead T ends agree (benchmarks.ecg_fiducial_points.ludb_lead). A
reference with an outlier rule gives another number on the same delineations: {guard} The numbers of this benchmark
are those of the unguarded convention stated here.""")


def guard_text(recs):
    """The sentence on what an outlier rule would do to the reference T end of the scored records `recs`
    (scoring.ludb_t_end_guard: from the cardiologists' marks alone)."""
    g = ludb_t_end_guard(recs, ludb.LUDB_FS)
    return (f"keeping, in each beat, only the leads whose T peak lies within {LUDB_T_GROUP_MS:g} ms of the earliest "
            "lead T peak before taking the latest T end (the rule of the ecg-diagnosis development study) moves the "
            f"reference T end of {g['moved']} of the {g['beats']} scored reference beats with a T mark, by "
            f"{g['guard_ms']:+.1f} ms on average over all of them (negative: earlier), and the median lead T end "
            f"lies {g['median_ms']:+.1f} ms from the latest; a method's T-end and QT bias against such a reference "
            "is less negative by about that amount.")


def main(argv=None):
    try:
        return _main(argv)
    finally:
        M.unregister_cross()


def _main(argv):
    args = framework.parser(__doc__).parse_args(argv)
    got = ludb.load(args, "across")
    if got is None:
        return None
    prov, methods, sl, tune, across, _, spread, failed = got
    scored = [str(r) for r in sl["records"]]
    floors, floors_plot = {}, {}
    for k in (k for k in FIDS if not k.endswith("peak")):
        r = framework.point_eval(spread, k, config.protocol()["point_tolerance_ms"][k], scored, boot=False)
        e = r["err"]
        if e and abs(e["mean"]) > 0:
            floors[k] = [("across-lead offset of the reference", e["mean"], e["n"],
                          "mean of the extreme minus the median lead mark, same beats")]
            floors_plot[k] = {"spread": e["mean"]}
    spec = {**ludb.spec_common(sl, tune, failed), "benchmark": "ludb_across",
            "module": "benchmarks.ecg_fiducial_points.ludb_across", "title": TITLE, "ref_label": "cardiologists, across leads (LUDB)",
            "convention": "LUDB across leads: one row per (reference beat, point), the method's global beat points",
            "reference": REFERENCE.format(guard=guard_text(scored)), "floors": floors, "floors_plot": floors_plot,
            "headline_keys": HEADLINE_KEYS, "headline_label": HEADLINE_LABEL,
            "appendices": ludb.appendices(across, methods, sl, TITLE, True)}
    framework.write_report(spec, args, prov, methods, across, sl, tune, ludb.LUDB_FS)
    print("ludb_across: done", file=sys.stderr)
    return across


if __name__ == "__main__":
    main()
