r"""The PTB-XL unseen test set (fold 10) beside the validation set (fold 9): the pre-registered presentation.

The locked test is scored once, by a sealed run that holds the PTB-XL benchmarks only (PROTOCOL.md, "The locked
test"). This module reads the scores of that run and of the validation run the pages are built from, and writes, per
reference (GE 12SL, Uni-G, each scored apart and never pooled), the pre-registered rows under two headings,
**Validation** (fold 9) and **Unseen test set** (fold 10): a table of the mean ± SD of the interval errors and the
found rate, and one figure of the SD of the error with its 95 % interval, both sets side by side. Nothing is fitted,
tuned or chosen on the test numbers: the rows, the measures and the presentation were fixed before the test was
scored.

Reza Sameni, 2026
The Open-Source Electrophysiological Toolbox (OSET): https://github.com/alphanumericslab/OSET
"""
import csv
import json
import math
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from benchmarks.common import pagestyle as S

#: the scenarios of the locked test: (benchmark, reference name, reference row of the paired comparisons)
REFS = (("ptbxl_12sl", "GE 12SL", "bayes"), ("ptbxl_unig", "Uni-G (PTB-XL+)", "bayes_unig"))
#: the pre-registered rows beside the reference row (PROTOCOL.md, "The locked test"), in display order
ROWS = ("per_beat_median", "wavedet", "lsim", "average", "ecgkit_wavedet", "ecgdeli", "neurokit_dwt", "neurokit_cwt")
#: the measures (the intervals both references give), in display order
POINTS = (("PR", "PR interval"), ("Pdur", "P duration"), ("QRSdur", "QRS duration"), ("QT", "QT interval"))
#: the parts of a scores file that hold the scored list's rows
PARTS = ("test", "validation")
APPS = ("ecg-fiducial-points", "ecg-delineation")   # the application folder, under its old name too
HEIGHT_ROW_IN = 0.2     # in: the height of one method row of the figure
OFFSET = 0.17           # rows: the vertical offset of the validation and test markers of one row


def _read(p):
    rows = list(csv.DictReader(p.open()))
    for part in PARTS:
        got = {(r["method"], r["point"]): r for r in rows if r["part"] == part}
        if got:
            return got
    return {}


def scores(run, bench, stored="TEST"):
    """{(method, point): row} of the scored list of `bench` in `run` (empty if it is not there): a run folder of the
    archive, with the rows of its additions (``<bench>+<addition>``, e.g. the Uni-G fusion) that the benchmark lacks,
    or the benchmarks folder, whose ``<app>/<bench>/results/<stored>/`` holds the report regenerated from the
    archive: ``TEST`` the sealed run's (once the test list was unlocked), ``LATEST`` the validation run's."""
    run = Path(run)
    mains = [run / "results" / app / bench / "scores.csv" for app in APPS]
    # the reports kept in the repository: benchmarks/<app>/<bench>/results/TEST/ (the test), LATEST/ (validation)
    mains += [run / app / bench / "results" / stored / "scores.csv" for app in APPS]
    out = next((_read(p) for p in mains if p.is_file()), {})
    for app in APPS:
        for q in sorted((run / "results" / app).glob(f"{bench}+*/scores.csv")):
            for k, r in _read(q).items():
                out.setdefault(k, r)
    return out


def run_id(run):
    """The archive run that scored the test (the run folder's name, or the run_id of a TEST report's metadata)."""
    for app in APPS:
        for bench, _n, _r in REFS:
            m = Path(run) / app / bench / "results" / "TEST" / "metadata.json"
            if m.is_file():
                return json.loads(m.read_text()).get("run_id") or Path(run).name
    return Path(run).name


def num(r, k):
    try:
        v = float(r.get(k, "nan"))
    except (TypeError, ValueError):
        return math.nan
    return v


def methods_of(ref_row, val, tst):
    """The reference row, then the pre-registered rows, those that both sets hold."""
    return [m for m in (ref_row, *ROWS) if any((m, p) in val and (m, p) in tst for p, _ in POINTS)]


def _cell(r):
    if r is None:
        return "–"
    mu, sd, se = num(r, "err_mean"), num(r, "err_sd"), num(r, "se")
    if not math.isfinite(sd):
        return "–"
    return f"{mu:+.1f} ± {sd:.1f}" + (f" ({100 * se:.1f} %)" if math.isfinite(se) else "")


def table_md(ref_name, ref_row, val, tst):
    """The table of one reference: per row and measure, mean ± SD (found rate) on validation and on the test."""
    ms = methods_of(ref_row, val, tst)
    head = ["Method"] + [f"{lab}, {s}" for _, lab in POINTS for s in ("validation", "unseen test")]
    out = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for m in ms:
        name = S.DELIN[m].short + (" (reference row)" if m == ref_row else "")
        cells = [c for p, _ in POINTS for c in (_cell(val.get((m, p))), _cell(tst.get((m, p))))]
        out.append("| " + " | ".join([name] + cells) + " |")
    return "\n".join(out)


def shifts(val, tst, ms):
    """Per (method, point): the SD of the test minus that of validation (ms)."""
    out = {}
    for m in ms:
        for p, _ in POINTS:
            a, b = val.get((m, p)), tst.get((m, p))
            if a and b and math.isfinite(num(a, "err_sd")) and math.isfinite(num(b, "err_sd")):
                out[(m, p)] = num(b, "err_sd") - num(a, "err_sd")
    return out


def lowest(rows, ms, p):
    """The method of lowest SD at point p, or None."""
    sd = {m: num(rows[(m, p)], "err_sd") for m in ms if (m, p) in rows}
    sd = {m: v for m, v in sd.items() if math.isfinite(v)}
    return min(sd, key=sd.get) if sd else None


def claim(sets):
    """The title of the figure, from the numbers: how far the SDs move and whether the lowest-SD row stays the same.
    `sets`: [(ref_name, ref_row, val, tst)]."""
    moves, same, n = [], 0, 0
    for _name, ref_row, val, tst in sets:
        ms = methods_of(ref_row, val, tst)
        moves += list(shifts(val, tst, ms).values())
        for p, _ in POINTS:
            a, b = lowest(val, ms, p), lowest(tst, ms, p)
            if a and b:
                n += 1
                same += a == b
    if not moves:
        return None
    big = max(abs(x) for x in moves)
    return (f"On the unseen test set, the SD of every row's error lies within {big:.1f} ms of its validation value, "
            f"and the row of lowest SD is the same at {same} of {n} reference-measure pairs")


def figure(path, sets):
    """The SD of the error (95 % interval) per row, validation (half-filled) and unseen test (the method's marker)
    side by side;
    rows of panels: the references, columns: the measures."""
    nref = len(sets)
    nm = max(len(methods_of(r, v, t)) for _, r, v, t in sets)
    fig = plt.figure(figsize=(S.DOUBLE_IN, 0.9 + nref * (nm * HEIGHT_ROW_IN + 0.8)), layout="constrained")
    subs = fig.subfigures(nref, 1, squeeze=False)[:, 0]
    used = []
    for i, (name, ref_row, val, tst) in enumerate(sets):
        ms = methods_of(ref_row, val, tst)
        subs[i].suptitle(f"Against {name}", x=0.0, ha="left", fontsize=S.FS_TITLE, color=S.INK, fontweight="bold")
        axes_i = subs[i].subplots(1, len(POINTS), sharey=True)
        for j, (p, lab) in enumerate(POINTS):
            ax = axes_i[j]
            for k, m in enumerate(ms):
                y = len(ms) - 1 - k
                meth = S.DELIN[m]
                for rows, dy, half in ((val, OFFSET, True), (tst, -OFFSET, False)):
                    r = rows.get((m, p))
                    if r is None:
                        continue
                    sd, lo, hi = num(r, "err_sd"), num(r, "ci_sd_low"), num(r, "ci_sd_high")
                    if not math.isfinite(sd):
                        continue
                    kw = S.mstyle(meth, half=half)
                    if math.isfinite(lo) and math.isfinite(hi):
                        ax.plot([lo, hi], [y + dy] * 2, color=kw["color"], lw=S.LW_ERR, zorder=2,
                                alpha=0.6 if half else 1.0)
                    ax.plot([sd], [y + dy], ls="", zorder=3, **kw)
                if m not in used:
                    used.append(m)
            ax.set_yticks(range(len(ms)))
            ax.set_yticklabels([S.DELIN[m].short for m in reversed(ms)], fontsize=S.FS_NOTE)
            ax.set_ylim(-0.6, len(ms) - 0.4)
            ax.grid(axis="x", color=S.GRID, lw=0.6)
            ax.set_axisbelow(True)
            ax.set_xlim(left=0)
            ax.set_xlabel("SD of the error (ms)", fontsize=S.FS_NOTE)
            S.panel_title(ax, lab, S.LETTERS[i * len(POINTS) + j])
    keys = [Line2D([], [], ls="", marker="o", ms=6, mfc="#777777", mfcalt="white", fillstyle="left", mec="#777777",
                   label="validation (fold 9)"),
            Line2D([], [], ls="", marker="o", ms=6, mfc="#777777", mec="white",
                   label="unseen test set (fold 10), OSET"),
            Line2D([], [], ls="", marker="o", ms=6, mfc="white", mec="#777777", mew=1.3,
                   label="unseen test set (fold 10), external"),
            Line2D([], [], color="#777777", lw=S.LW_ERR, label="95 % interval (record bootstrap)")]
    S.bottom_legend(fig, keys, ncol=4)
    S.save(fig, path, title=claim(sets))
    return claim(sets)


def section(val_run, test_run, fig_path, rel):
    """The Markdown of the side-by-side section, and its figure at `fig_path` (linked as `rel`); None when the test
    run holds no PTB-XL scores."""
    sets = []
    for bench, name, ref_row in REFS:
        val, tst = scores(val_run, bench, "LATEST"), scores(test_run, bench)
        if val and tst:
            sets.append((name, ref_row, val, tst))
    if not sets:
        return None
    title = figure(fig_path, sets)
    out = [("The pre-registered rows of the PTB-XL test, scored once on the unseen test set (fold 10), beside the "
            "same rows on the validation set (fold 9). The two sets are patient-disjoint and neither was used to fit "
            "or tune any method; the rows, measures and this presentation were fixed before the test was scored "
            "([the protocol](../PROTOCOL.md#the-locked-test-pre-registered)). A row whose test value lies close to its "
            "validation value generalizes; a reader comparing methods should read the test columns."), "",
           f"**{title}.**", "", f"![{title}]({rel})", "",
           ("*How to read it.* One panel per reference and measure; each row is one method, with two markers: "
            "half-filled for validation, the method's own marker (filled for OSET, hollow for the external methods) for "
            "the unseen test set, each with its 95 % interval. A small SD is "
            "better. If the validation numbers carried no optimism, each pair of markers would sit at about the same "
            "x; the test interval is the one to quote."), ""]
    for name, ref_row, val, tst in sets:
        out += [f"**Against {name}: mean ± SD of the error in ms (found rate), validation and unseen test set.**", "",
                table_md(name, ref_row, val, tst), ""]
    return "\n".join(out)
