"""Time per record of every delineator, in one process, on 10 s 12-lead PTB-XL records.

    python -m benchmarks.ecg_fiducial_points.timing [--methods all] [--records N] [--out DIR]

The first N + 1 records (default N = 30) of the validation list of the configured PTB-XL split (config/protocol.json,
ptbxl_split; by default config/splits/ptbxl_patient_v2.json) are read once; each method then delineates each record
in this process (the first record a warm-up, not timed); the wall-clock time of the ecg_delineate_12lead call is
measured (time.perf_counter). Run it on an otherwise idle machine. No time is bold: the bold rule ranks accuracy
against a reference (benchmarks/PROTOCOL.md), and times depend on the machine.

Revision History:
    2026: protocol_version 2: no bold; the validation list of the PTB-XL split by patient v2

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import argparse
import sys
import time

import numpy as np

from benchmarks.common import archive, config, data, metadata, report, stats, style
from benchmarks.ecg_fiducial_points import framework
from benchmarks.ecg_fiducial_points import methods as M

TITLE = "Delineation: time per record (PTB-XL, 10 s, 12 leads)"
N_RECORDS = 30                  # count: records timed per method
IQR_PCT = (25, 75)              # percent: the quartiles reported


def headline(scores):
    """The leaderboard line from the rows of scores.csv: every method by its median time per record (s), in
    increasing order; none bold (times are not ranked by the bold rule)."""
    rows = sorted(scores, key=lambda r: r["median_s"])
    return ["Median time per record (s; one machine, compared within this run only): "
            + ", ".join(f"{M.label(r['method'])} {r['median_s']:.2f} s" for r in rows)]


@archive.taped("timing.measure")
def measure(methods, ids):
    """{method: seconds per record (array)} of ecg_delineate_12lead on the PTB-XL records `ids`, the first record a
    warm-up (the experiment of this benchmark: taped, so a report regenerated from the archive keeps its times)."""
    recs = []
    for eid in ids:
        path = str(data.db_dir("ptbxl") / "records500" / f"{eid // 1000 * 1000:05d}" / f"{eid:05d}_hr")
        x, fs, names = data.read_signals(path)
        recs.append((x * data.UV_PER_MV, fs, names))
    t = {}
    for m in methods:
        M.delineate(*recs[0], m)         # warm-up
        v = []
        for x, fs, names in recs[1:]:
            t1 = time.perf_counter()
            M.delineate(x, fs, names, m)
            v.append(time.perf_counter() - t1)
        t[m] = np.asarray(v)
        print(f"  timing {m}: median {np.median(v):.3f} s", file=sys.stderr, flush=True)
    return t


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--methods", default="all")
    ap.add_argument("--records", type=int, default=N_RECORDS, help="records timed per method")
    ap.add_argument("--out", default="")
    ap.add_argument("--allow-dirty", action="store_true", help="run on a tree with uncommitted changes (marked)")
    args = ap.parse_args(argv)
    t0 = time.time()
    msg = data.require("ptbxl")
    if msg:
        print(f"timing: {msg}")
        return
    prov = metadata.require_clean(args.allow_dirty)
    # OSET's methods only: the external comparison methods run through other programs (MATLAB, NeuroKit2) and their
    # times are not those of one ecg_delineate_12lead call.
    methods = [m for m in M.selected(args.methods) if not M.is_external(m)]
    # The validation list of the configured PTB-XL split; its first record only warms the caches up.
    name = config.ptbxl_split_name()
    ids = [int(r) for r in config.split(name)["lists"]["validation"]][:args.records + 1]
    t = measure(methods, ids)
    tv = archive.table("values")
    if tv is not None:
        sid = archive.scenario(archive.bench_tag(), "ptbxl", "timing", "", warm_up_record=str(ids[0]),
                               threads=archive.threads_env(), clock="time.perf_counter (wall)")
        for m in methods:
            for eid, sec in zip(ids[1:], t[m]):
                tv.add(scenario_id=sid, record=str(eid), lead="global", method=m, entry="delineate_12lead_wall",
                       unit="s", method_value=float(sec))
    folder = report.run_dir("ecg-fiducial-points", "timing", args.out or None)
    dflt = float(np.median(t[M.DEFAULT])) if M.DEFAULT in t else None
    rows, scores = [], []
    p = config.protocol()
    for m in sorted(methods, key=lambda m: np.median(t[m])):
        q = np.percentile(t[m], IQR_PCT)
        med = float(np.median(t[m]))
        # One time per record: the record bootstrap gives the intervals of the median and the mean.
        c = stats.boot_error_ci(t[m], [str(i) for i in range(t[m].size)], p["bootstrap"]["resamples"],
                                p["bootstrap"]["seed"])
        rows.append([M.label(m), f"{med:.3f} [{c['median'][0]:.3f}, {c['median'][1]:.3f}]", float(q[0]), float(q[1]),
                     f"{t[m].mean():.3f} [{c['mean'][0]:.3f}, {c['mean'][1]:.3f}]", med / dflt if dflt else None,
                     med])
        scores.append({"benchmark": "timing", "method": m, "records": int(t[m].size), "median_s": med,
                       "q25_s": float(q[0]), "q75_s": float(q[1]), "mean_s": float(t[m].mean()),
                       "relative_to_default": med / dflt if dflt else None})
    order = [m for m in sorted(methods, key=lambda m: np.median(t[m]))]
    fig = style.bar_panel([M.label(m) for m in order], [M.index(m) for m in order],
                          [np.median(t[m]) for m in order],
                          [[np.median(t[m]) - np.percentile(t[m], IQR_PCT[0]),
                            np.percentile(t[m], IQR_PCT[1]) - np.median(t[m])] for m in order],
                          "time per record (s, log scale; median and interquartile range)")
    _pdf, png = style.save(fig, folder / "figures", "time_per_record")
    env = metadata.environment()
    head = headline(scores)
    md = [f"# {TITLE}", "", (f"OSET commit {prov}, run {metadata.today()}. Generated by "
          f"`python -m benchmarks.ecg_fiducial_points.timing` ({' '.join(sys.argv[1:]) or 'default arguments'})."), "",
          "## Summary", "", head[0], "", "## Data", "", (f"The first {len(ids) - 1} records of the validation list of `config/splits/{name}.json` (PTB-XL "
          f"{data.DATABASES['ptbxl'][1]}, {data.DATABASES['ptbxl'][2]}; 10 s, 12 leads, 500 Hz), after one "
          "warm-up record."), "", "## Methods", "",
          framework.methods_table(methods, folder), "",
          "## Protocol", "", ("Wall-clock time of one `ecg_delineate_12lead` call per record, in one process "
          f"(hardware: {env['cpu']}, {env['cpu_count']} logical CPUs; {env['platform']}; numpy {env['numpy']}, scipy "
          f"{env['scipy']}): median, quartiles and mean (s), and the median relative to {M.default_label()}. The median "
          f"and the mean "
          f"have 95 % {stats.CI_METHOD} intervals (B = {p['bootstrap']['resamples']}, seed "
          f"{p['bootstrap']['seed']}; one time per record)."), "",
          "## Results", "", "Ordered by the median; no value is bold (times are not ranked by the bold rule).", "",
          report.table(["Method", "Median (s) [95 % CI]", "Q25 (s)", "Q75 (s)", "Mean (s) [95 % CI]",
                        f"× {M.label(M.DEFAULT)}"],
                       [r[:6] for r in rows], [None, None, ".3f", ".3f", None, ".2f"]), "",
          "### Figures", "", (f"**Figure 1.** Time per record (s, log scale), median (marker) and interquartile range "
          f"(bar) per method, {len(ids) - 1} records. ![time per record](figures/{png})"), "",
          "## Limitations", "", ("- Times depend on the machine, the BLAS and the load; compare methods within one "
          "run only.\n- The Bayesian fusion runs its component delineators on the same record, so its time is "
          "about their sum.\n- 10 s records only; longer records use other R-peak detectors."), "", "## References", ""]
    md += report.references(("ptbxl",)) + ["", "## How to reproduce", ""]
    md += report.reproduce("benchmarks.ecg_fiducial_points.timing", sys.argv[1:], time.time() - t0, ("ptbxl",)) + [""]
    meta = metadata.build("ecg-fiducial-points", "timing", ["ptbxl"], M.parameter_record(methods), None,
                          {"records": ids[1:]})
    report.finish("ecg-fiducial-points", "timing", folder, "\n".join(md), scores, meta, TITLE, head,
                  config.data_use(name, "validation"))


if __name__ == "__main__":
    main()
