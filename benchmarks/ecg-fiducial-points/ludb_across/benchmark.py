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
from benchmarks.ecg_fiducial_points.scoring import FIDS

TITLE = "Delineation: LUDB, across leads (cardiologists)"
HEADLINE_KEYS = ("qrs_onset", "qrs_offset", "t_offset", "QT")
HEADLINE_LABEL = "LUDB across"
REFERENCE = """Reference: **the cardiologists, across leads**: per reference beat, the earliest onset and the latest
end over the leads that mark the beat (peaks: the median over those leads). An extreme over 12 leads lies before
(onsets) or after (ends) the typical lead mark; the floor below each table gives that offset (the extreme minus the
median lead mark) on exactly the scored beats, all marking leads counted (no minimum lead count)."""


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
            "reference": REFERENCE, "floors": floors, "floors_plot": floors_plot,
            "headline_keys": HEADLINE_KEYS, "headline_label": HEADLINE_LABEL,
            "appendices": ludb.appendices(across, methods, sl, TITLE, True)}
    framework.write_report(spec, args, prov, methods, across, sl, tune, ludb.LUDB_FS)
    print("ludb_across: done", file=sys.stderr)
    return across


if __name__ == "__main__":
    main()
