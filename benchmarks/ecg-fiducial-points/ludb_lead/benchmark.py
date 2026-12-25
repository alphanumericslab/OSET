"""LUDB, lead by lead: each lead's points of every reference beat against the cardiologist's marks in that lead.

    python -m benchmarks.ecg_fiducial_points.ludb_lead [--methods all] [--workers N] [--limit N] [--no-cache] [--out DIR]
                                               [--allow-dirty]

Reference: the cardiologists (first in the reference order), lead by lead. The reference beats are those of the
across-lead benchmark (benchmarks.ecg_fiducial_points.ludb): the same beats, a different convention.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import sys

from benchmarks.ecg_fiducial_points import framework, ludb
from benchmarks.ecg_fiducial_points import methods as M

TITLE = "Delineation: LUDB, lead by lead (cardiologists)"
HEADLINE_KEYS = ("qrs_onset", "qrs_offset", "t_offset", "QT")
HEADLINE_LABEL = "LUDB lead"
REFERENCE = """Reference: **the cardiologists, lead by lead**: for every reference beat and every lead that marks its
QRS, the lead's own P, QRS and T marks. The method's lead point is the lead's template point shifted to the beat by
the beat's QRS-onset shift, on the method's dominant beats; every lead mark of a beat the method does not give is a
miss. Methods that keep the lead points of Per-beat median (OSET) (the Bayesian fusion replaces only the global points) score close to it
here."""


def main(argv=None):
    try:
        return _main(argv)
    finally:
        M.unregister_cross()


def _main(argv):
    args = framework.parser(__doc__).parse_args(argv)
    got = ludb.load(args, "lead")
    if got is None:
        return None
    prov, methods, sl, tune, _, lead, _, failed = got
    spec = {**ludb.spec_common(sl, tune, failed), "benchmark": "ludb_lead", "module": "benchmarks.ecg_fiducial_points.ludb_lead",
            "title": TITLE, "ref_label": "cardiologists, same lead (LUDB)",
            "convention": "LUDB lead by lead: one row per (reference beat, lead, point)", "reference": REFERENCE,
            "headline_keys": HEADLINE_KEYS, "headline_label": HEADLINE_LABEL,
            "appendices": ludb.appendices(lead, methods, sl, TITLE, False)}
    framework.write_report(spec, args, prov, methods, lead, sl, tune, ludb.LUDB_FS)
    print("ludb_lead: done", file=sys.stderr)
    return lead


if __name__ == "__main__":
    main()
