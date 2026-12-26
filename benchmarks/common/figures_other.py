"""Figures and tables of the R-peak, 12-lead measurement and ST-level pages, from one run (benchmarks.common.pagedata).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""
import math

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from benchmarks.common import pagedata as D
from benchmarks.common import pagestyle as S

Q = S.QRS
QRS_LISTS = {
    "ds1": ("mitdb", "group", "DS1 (development", "MIT-BIH DS1", "pipeline"),
    "paced": ("mitdb", "group", "The paced records", "MIT-BIH paced", "pipeline"),
    "ludb": ("ludb", "unit", "Scored list `ludb` / validation", "LUDB", "likelihood"),
}


def f1(v, d=1, sign=False):
    if not D.finite(v):
        return "–"
    return f"{v:+.{d}f}" if sign else f"{v:.{d}f}"


def bold(t, flag):
    return f"**{t}**" if flag and t != "–" else t


def qrs_rows(lst):
    """Rows {detector: row} of one record set of an R-peak benchmark (its group or unit label starts with the
    QRS_LISTS prefix; the label carries the run's record count)."""
    db, col, val, label, _ = QRS_LISTS[lst]
    out = D.Rows(what=label)
    for r in D.qrs_scores(db):
        if r.get(col, "").startswith(val) and r.get("part", "") == "":
            out[r["detector"]] = {k: (D.num(v) if k not in (col, "data_use", "detector", "unit", "group", "part",
                                                             "class", "bold_se", "bold_ppv") else v)
                                  for k, v in r.items()}
    return out


#: the columns of an R-peak scores row that are not numbers of the detector's output
QRS_TEXT_COLUMNS = ("detector", "bold_se", "bold_ppv", "identical_to")


def same_detections(a, b):
    """Two R-peak score rows of one record set with the same detections: every stored number equal (counts, Se,
    PPV, the timing statistics, their intervals and the paired differences), not a few summaries, which the sample
    period quantizes (five detectors of LUDB share tp, fp, fn, robust bias and robust SD with different outputs)."""
    keys = (set(a) | set(b)) - set(QRS_TEXT_COLUMNS)
    same = lambda x, y: x == y or (isinstance(x, float) and isinstance(y, float) and math.isnan(x) and math.isnan(y))
    return all(same(a.get(k), b.get(k)) for k in keys)


def qrs_twin(rows, k, seen):
    """The earlier detector of `seen` whose detections `k` repeats, or None: the benchmark's own ``identical_to``
    column where it is filled, else ``same_detections``."""
    named = rows[k].get("identical_to")
    if isinstance(named, str) and named:
        return named if named in seen else None
    return next((j for j in seen if same_detections(rows[j], rows[k])), None)


def qrs_table():
    head = ["Detector", "Se (%) [95 % CI]", "PPV (%) [95 % CI]", "R robust bias (ms) [95 % CI]", "R robust SD (ms)"]
    lines = []
    for lst, (_, _, _, label, ref) in QRS_LISTS.items():
        rows = _rows_or_none(lst)
        if not rows:
            lines.append(f"\n*{label}*: not available in this run.\n")
            continue
        lines += [(f"\n*{label}* (data use: {next(iter(rows.values()))['data_use']}; reference row: "
                  f"{Q[ref].short})\n"), "| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
        seen = []
        for k, m in Q.items():
            r = rows.get(k)
            if r is None:
                continue
            twin = qrs_twin(rows, k, seen)
            if twin is not None:
                lines.append(f"| {m.short} | identical to {Q[twin].short} (merged) | | | |")
                continue
            seen.append(k)
            bs, bp = D.marked(r, "d_se", higher=True), D.marked(r, "d_ppv", higher=True)   # the bold rule
            lines.append(
                f"| {m.short}{' (ref.)' if k == ref else ''} | {bold(f1(100 * r['se'], 2), bs)} "
                f"[{f1(100 * r['se_low'], 2)}, {f1(100 * r['se_high'], 2)}] | {bold(f1(100 * r['ppv'], 2), bp)} "
                f"[{f1(100 * r['ppv_low'], 2)}, {f1(100 * r['ppv_high'], 2)}] | {f1(r['r_robust_bias'], 1, True)} "
                f"[{f1(r['r_robust_bias_low'], 1, True)}, {f1(r['r_robust_bias_high'], 1, True)}] | "
                f"{f1(r['r_robust_sd'])} |")
    return "\n".join(lines)


def _rows_or_none(lst):
    try:
        return qrs_rows(lst)
    except D.NotAvailable:
        return None


def qrs_sets_note():
    """The detector sets and reference rows of the record sets the run scored: say how they differ."""
    sets = {lst: set(r) for lst in QRS_LISTS if (r := _rows_or_none(lst))}
    if not sets:
        raise D.NotAvailable("R-peak detection")
    allk = set().union(*sets.values())
    parts = []
    for lst, (_, _, _, label, ref) in QRS_LISTS.items():
        if lst not in sets:
            continue
        miss = sorted(Q[k].short for k in allk - sets[lst])
        parts.append(f"{label}: reference row {Q[ref].short}" + (f"; not scored: {', '.join(miss)}" if miss else ""))
    return "The record sets differ in their detector sets and reference rows (" + "; ".join(parts) + ")."


# ---------------------------------------------------------------------------------------------- measurements
def meas_rows():
    out = {}
    for r in D.meas_scores():
        out[(r["entry"], r["method"])] = r
    return out


MEAS_CENTRAL = ["PR_Int_Global", "P_Dur_Global", "QRS_Dur_Global", "QT_Int_Global", "QT_IntBazett_Global"]
MEAS_NAME = {"PR_Int_Global": "PR interval", "P_Dur_Global": "P duration", "QRS_Dur_Global": "QRS duration",
             "QT_Int_Global": "QT interval", "QT_IntBazett_Global": "QTc (Bazett)"}
UNIG_POINT = S.Method("unig", "Uni-G − 12SL, same records", "#555555", "X")
#: the measurement entries that ptbxl_unig scores as Uni-G against 12SL (its intervals)
UNIG_OF_ENTRY = {"PR_Int_Global": "PR", "P_Dur_Global": "Pdur", "QRS_Dur_Global": "QRSdur", "QT_Int_Global": "QT"}


def unig_entry(e):
    """The run's Uni-G − 12SL row of a measurement entry, or None."""
    k = UNIG_OF_ENTRY.get(e)
    ug = D.unig_vs_12sl()
    return ug.get(k)


def meas_native_table(entries=None):
    """One row per measure, one column per method: mean ± SD of the error against 12SL in the measure's own unit
    (n records), and Uni-G − 12SL where both programs report the measure."""
    rows = meas_rows()
    ents = entries or list(dict.fromkeys(e for (e, _) in rows if not e.startswith("family:")))
    head = ["Measure (unit)"] + [m.short for m in S.MEAS.values()] + ["Uni-G − 12SL"]
    lines = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for e in ents:
        unit = next(r["unit"] for (ee, _), r in rows.items() if ee == e)
        cells = []
        for k in S.MEAS:
            r = rows.get((e, k))
            if r is None or not D.finite(D.num(r["err_mean"])):
                cells.append("–")
                continue
            n = D.num(r["err_records"])
            cells.append(f"{D.num(r['err_mean']):+.1f} ± {D.num(r['err_sd']):.1f} (n {int(n) if D.finite(n) else '–'})")
        u = unig_entry(e)
        cells.append(f"{u['mean']:+.1f} ± {u['sd']:.1f} (n {int(u['n'])})" if u else "not in this run")
        lines.append(f"| {MEAS_NAME.get(e, e)} ({unit}) | " + " | ".join(cells) + " |")
    return "\n".join(lines)


def common_entries(fam=None):
    """The entries both OSET default and ECGDeli give (exact entries, family optional)."""
    rows = meas_rows()
    out = []
    for (e, m), r in rows.items():
        if m != "ecgdeli" or e.startswith("family:") or (fam and r["family"] != fam):
            continue
        a = rows.get((e, "oset_default"))
        if a is not None and D.finite(D.num(a["mae_sd"]), D.num(r["mae_sd"])):
            out.append(e)
    return out


# ---------------------------------------------------------------------------------------------------- ST level
ST_FLOOR = D.json_file("config/protocol.json")["st_level"]["reference_step_uv"] / math.sqrt(12)
ST_BASELINE = "base"


def st_rows(baseline="base"):
    return {r["method"]: r for r in D.st_scores() if r["baseline"] == baseline}


def st_table():
    rows = st_rows("base")
    head = ["Method (reading)", "Data use", "Mean (µV) [95 % CI]", "SD over peaks (µV) [95 % CI]", "Robust bias (µV) [95 % CI]",
            "Robust SD (µV) [95 % CI]", "RMS over peaks (µV)", "MAE (µV)", "Peaks / records"]
    lines = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    for k, r in rows.items():
        if r["identical_to"]:
            continue  # merged into the row it repeats
        g = lambda c, r=r: D.num(r[c])
        reading = r["label"].replace(" (OSET)", "").split(": ", 1)[1]
        reading = reading.replace("EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS "
                                  "onset", "EDB reading")
        lab = f"{S.ST[k].short if k in S.ST else 'OSET per-beat median'}: {reading}"
        twins = [S.ST[j].short for j, rr in rows.items() if rr["identical_to"] == k and j in S.ST]
        ident = f" = {', '.join(twins)} (identical outputs, merged)" if twins else ""
        lines.append(f"| {lab}{' (ref.)' if k == 'pbm_st_edb' else ''}{ident} | val. (seen) | {g('err_mean'):+.1f} "
                     f"[{g('ci_mean_low'):+.1f}, {g('ci_mean_high'):+.1f}] | {g('err_sd'):.1f} "
                     f"[{g('ci_sd_low'):.1f}, {g('ci_sd_high'):.1f}] | {g('err_robust_bias'):+.1f} "
                     f"[{g('ci_robust_bias_low'):+.1f}, {g('ci_robust_bias_high'):+.1f}] | "
                     f"{g('err_robust_sd'):.1f} [{g('ci_robust_sd_low'):.1f}, {g('ci_robust_sd_high'):.1f}] | "
                     f"{g('err_rms'):.1f} | {g('err_mae'):.1f} | {int(g('err_n'))} / {int(g('err_records'))} |")
    return "\n".join(lines)


# -------------------------------------------------------------------------------------------- round-6 figures
MISS_XLIM = (0.01, 30)   # % of beats, log axis: a larger value is drawn as an arrow on the edge and returned


def fig_qrs_misses(path, title=None):
    """Missed beats and false detections in two panels (two quantities, two axes); rows: the beat lists. A marker
    is faded when the paired 95 % CI against the list's reference row includes 0 or the detector has no paired test
    (three states in the scores, two styles, both named in the legend). Returns the values beyond the axis,
    [(quantity, beat list, detector key, value %)], for the caption."""
    clipped = []
    # about 0.13 in per detector and beat list (the legend below): the detectors of a list stay apart
    fig, axes = plt.subplots(1, 2, figsize=(S.DOUBLE_IN, 1.9 + 0.13 * len(Q) * len(QRS_LISTS)))
    drawn = set()
    for i, (ax, (what, key)) in enumerate(zip(axes, (("missed beats (100 − Se)", "se"),
                                                     ("false detections (100 − PPV)", "ppv")))):
        labels, vals = [], {}
        for lst, (_, _, _, label, ref) in QRS_LISTS.items():
            labels.append(label)
            for k, r in qrs_rows(lst).items():
                v = max(100 * (1 - r[key]), 0.0)
                lo, hi = 100 * (1 - r[f"{key}_high"]), 100 * (1 - r[f"{key}_low"])
                tie = k != ref and D.paired_side(r, f"d_{key}") in (0, None)   # includes 0, or not compared
                vals[(label, k)] = (max(v, 0.012), max(lo, 0.012), max(hi, 0.012), not tie)
                drawn.add(k)
        out = S.dodged_rows(ax, labels, list(Q.values()), vals, MISS_XLIM, log=True,
                            ref_lines=[(0.1, "0.1 %"), (1, "1 %"), (10, "10 %")], show_labels=i == 0,
                            xlabel=f"{what}, % of beats (log; 0 at 0.012)", title=what[0].upper() + what[1:],
                            letter=S.LETTERS[i], spread=0.42)
        clipped += [(what.split(" (")[0], row, k, v) for row, k, v in out]
    handles = [S.handle(m) for k, m in Q.items() if k in drawn]  # the detectors drawn only
    handles.append(Line2D([], [], ls="", marker="o", ms=S.MS, color=S.INK, mec="white", alpha=0.35,
                          label="faded: the paired 95 % CI includes 0, or no paired test"))
    handles.append(Line2D([], [], ls="", marker=">", ms=S.MS, color=S.INK, mec="white",
                          label=f"arrow: beyond the axis ({MISS_XLIM[1]:g} %)"))
    S.bottom_legend(fig, handles, ncol=3)
    S.save(fig, path, title)
    return clipped


def clipped_note(clipped):
    """The caption sentence naming the values ``fig_qrs_misses`` drew as arrows ("" when none)."""
    if not clipped:
        return ""
    return (" Beyond the axis (drawn as an arrow on the edge): "
            + "; ".join(f"{Q[k].short} on {row}, {v:.1f} % {what}" for what, row, k, v in clipped) + ".")


SNR_HEADLINE = ("pipeline", "likelihood", "likelihood_eig_env_k1", "modified_pan_tompkins")
SNR_PER_PANEL = 4   # detectors in one panel of the every-detector figure


def snr_scored(rows=None):
    """The detectors of the registry the run scored on the noise stress test, in the registry's order."""
    rows = D.qrs_scores("nstdb") if rows is None else rows
    have = {r["detector"] for r in rows}
    return [k for k in Q if k in have]


def snr_groups(rows=None):
    """The detectors of the every-detector figure, in panels of SNR_PER_PANEL: every scored detector of the
    registry (the list is built from the run, so a detector added to the registry is drawn)."""
    keys = snr_scored(rows)
    return [keys[i:i + SNR_PER_PANEL] for i in range(0, len(keys), SNR_PER_PANEL)]


def _snr_series(rows, keys, key):
    series = []
    for k in keys:
        rr = [r for r in rows if r["detector"] == k]
        if rr:
            series.append((Q[k], [None if r["snr"] == "clean" else float(r["snr"]) for r in rr],
                           [100 * D.num(r[key]) for r in rr], [100 * D.num(r[f"{key}_low"]) for r in rr],
                           [100 * D.num(r[f"{key}_high"]) for r in rr]))
    return series


def fig_qrs_snr(path, title=None, keys=SNR_HEADLINE, also=()):
    """Se and PPV against the SNR for the headline detectors and those of `also` (a detector the title names is
    drawn); the full set: fig_qrs_snr_all, LEADERBOARD. Returns the keys drawn."""
    rows = D.qrs_scores("nstdb")
    keys = [k for k in list(keys) + [k for k in also if k not in keys] if any(r["detector"] == k for r in rows)]
    fig, axes = plt.subplots(1, 2, figsize=(S.DOUBLE_IN, 4.2))  # tall: the curves near 100 % stay apart
    for i, (ax, key, name) in enumerate(zip(axes, ("se", "ppv"), ("Se", "PPV"))):
        S.curves_vs_snr(ax, _snr_series(rows, keys, key), f"{name} (%)", f"{name} against the beat labels",
                        letter=S.LETTERS[i])
    S.bottom_legend(fig, [S.handle(Q[k], ls="-") for k in keys], ncol=4)
    S.save(fig, path, title)
    return keys


def fig_qrs_snr_all(path, title=None):
    """LEADERBOARD: every detector the run scored, in small multiples of at most four (Se top, PPV bottom).
    Returns the keys drawn."""
    rows = D.qrs_scores("nstdb")
    groups = snr_groups(rows)
    first = [1 + sum(len(g) for g in groups[:j]) for j in range(len(groups))]   # running count of the detectors
    fig, axes = plt.subplots(2, len(groups), figsize=(S.DOUBLE_IN, 5.2), squeeze=False, sharey="row")
    for j, g in enumerate(groups):
        for i, (key, name) in enumerate((("se", "Se"), ("ppv", "PPV"))):
            ax = axes[i, j]
            S.curves_vs_snr(ax, _snr_series(rows, g, key), f"{name} (%)" if j == 0 else "",
                            f"{name}, detectors {first[j]}–{first[j] + len(g) - 1}",
                            letter=S.LETTERS[i * len(groups) + j])
    S.bottom_legend(fig, [S.handle(Q[k], ls="-") for g in groups for k in g], ncol=4)
    S.save(fig, path, title)
    return [k for g in groups for k in g]


def paced_row():
    """The one timing row the R-peak page keeps: the pipeline's R peak on the paced records (robust statistics)."""
    r = qrs_rows("paced")["pipeline"]
    return ("| Detector | Records | R robust bias (ms) [95 % CI] | R robust SD (ms) |\n|---|---|---|---|\n"
            f"| {Q['pipeline'].short} | {int(r['records'])} paced | {f1(r['r_robust_bias'], 1, True)} "
            f"[{f1(r['r_robust_bias_low'], 1, True)}, {f1(r['r_robust_bias_high'], 1, True)}] | "
            f"{f1(r['r_robust_sd'])} |")


def _meas_row(m, label, r):
    g = lambda c: D.num(r[c])
    return {"m": m, "label": label, "mean": g("err_mean"), "sd": g("err_sd"), "lo": g("ci_mean_low"),
            "hi": g("ci_mean_high"), "big": m.group == "fusion"}


def fig_meas_forest(path, title=None):
    """One error-interval panel per central measure, in its own unit: OSET default, OSET per-beat median and
    ECGDeli where it gives the measure; the run's Uni-G − 12SL mean ± SD as the shaded band."""
    rows = meas_rows()
    fig, axes = plt.subplots(2, 3, figsize=(S.DOUBLE_IN, 3.4))
    axes = list(axes.flat)
    for i, (ax, e) in enumerate(zip(axes, MEAS_CENTRAL)):
        unit = next(r["unit"] for (ee, _), r in rows.items() if ee == e)
        rr = []
        for k in ("oset_default", "oset_pbm", "ecgdeli"):
            r = rows.get((e, k))
            m = S.MEAS[k]
            rr.append(_meas_row(m, m.short.replace("OSET features ", "OSET "), r) if r is not None and
                      D.finite(D.num(r["err_mean"])) else {"m": m, "label": m.short.replace("OSET features ", "OSET "),
                                                           "mean": math.nan, "sd": math.nan,
                                                           "missing": "not given"})
        u = unig_entry(e)
        S.error_interval(ax, rr, band=(u["mean"] - u["sd"], u["mean"] + u["sd"]) if u else None,
                         show_labels=i % 3 == 0, xlabel=f"method − 12SL ({unit})", title=MEAS_NAME[e],
                         letter=S.LETTERS[i])
    S.legend_cell(axes[-1], S.interval_keys("Uni-G − 12SL: mean ± SD (same records)", calibrated=False))
    S.save(fig, path, title)


def fig_meas_planes(path, title=None):
    """LEADERBOARD: one bias-SD plane per central measure, in its own unit, with the run's Uni-G − 12SL point."""
    rows = meas_rows()
    fig, axes = plt.subplots(2, 3, figsize=(S.DOUBLE_IN, 4.9))
    axes = list(axes.flat)
    for i, (ax, e) in enumerate(zip(axes, MEAS_CENTRAL)):
        pts = {}
        for k, m in S.MEAS.items():
            r = rows.get((e, k))
            if r is not None and D.finite(D.num(r["err_mean"])):
                pts[m] = tuple(D.num(r[c]) for c in ("err_mean", "ci_mean_low", "ci_mean_high", "err_sd", "ci_sd_low",
                                                       "ci_sd_high")) + (False,)
        u = unig_entry(e)
        if u is not None:
            pts[UNIG_POINT] = (u["mean"], u["mean_low"], u["mean_high"], u["sd"], u["sd_low"], u["sd_high"], False)
        unit = next(r["unit"] for (ee, _), r in rows.items() if ee == e)
        S.bias_spread(ax, pts, [], title=MEAS_NAME[e], unit=unit, letter=S.LETTERS[i])
        ax.set_ylabel(f"SD over records ({unit})")
    handles = [S.handle(m) for m in S.MEAS.values()] + [S.handle(UNIG_POINT)]
    handles.append(Line2D([], [], color="#bdbdbd", lw=0.5, ls=":", label="iso-RMS"))
    S.legend_cell(axes[-1], handles)
    S.save(fig, path, title)


def fig_meas_agreement(path, e, title=None):
    """Scatter against 12SL and Bland-Altman per method (translucent dots) of one interval of ecg_features_12lead:
    one value per record, from the run's values table."""
    cols = []
    for k in ("oset_default", "oset_pbm", "ecgdeli"):
        try:
            ref, val = D.value_pairs(D.APP_MS, "ptbxl_12sl", k, e)
        except D.NotAvailable:
            continue
        d = val - ref
        cols.append((S.MEAS[k], "", ref, val, (float(d.mean()), float(d.std(ddof=1)) if d.size > 1 else math.nan)))
    if not cols:
        raise D.NotAvailable(f"the per-record values of {MEAS_NAME.get(e, e)}")
    S.agreement_grid(path, MEAS_NAME[e], "12SL", cols, title=title, level="over records")
    return max(c[2].size for c in cols), [c[0].short for c in cols]


ST_AGREE = ("pbm_st_edb", "avg_st_edb", "wd_st_edb")  # at most three columns inline


def fig_st_agreement(path, title=None):
    """Scatter against the EDB human ST annotations and Bland-Altman of the ST deviation (µV) per delineator, EDB
    reading: one point per annotated episode peak, from the run's values table."""
    cols = []
    for k in ST_AGREE:
        try:
            ref, val = D.value_pairs(D.APP_ST, "edb", k, "peak_", cond=f"baseline_{ST_BASELINE}", prefix=True)
        except D.NotAvailable:
            continue
        d = val - ref
        cols.append((S.ST[k], "", ref, val, (float(d.mean()), float(d.std(ddof=1)) if d.size > 1 else math.nan)))
    if not cols:
        raise D.NotAvailable("the ST values of the episode peaks")
    S.agreement_grid(path, "ST deviation", "human annotations", cols, unit="µV", title=title, level="over peaks")
    return max(c[2].size for c in cols), [c[0].short for c in cols]


def st_label(k, r):
    reading = r["label"].replace(" (OSET)", "").split(": ", 1)[1]
    reading = reading.replace("EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset",
                              "EDB reading")
    return S.ST[k].short if k in S.ST else "OSET per-beat median", reading


ST_SHORT = {"EDB reading": "EDB reading", "J + 80/60 ms, line on the ST segment, 10 ms before the QRS onset": "ST line",
            "J + 80/60 ms, quadratic on the ST segment, 10 ms before the QRS onset": "ST quadratic",
            "J + 80/60 ms, one sample, line on the PR segment": "PR-line baseline",
            "J + 80/60 ms, line on the ST segment, line on the PR segment": "ST line, PR-line baseline",
            "J + 80/60 ms, quadratic on the ST segment, line on the PR segment": "ST quadratic, PR-line baseline",
            "ecg_features_12lead ST80_uV, J + 80 ms at every rate": "ST80_uV (J + 80 ms)",
            "ecg_features_12lead ST_J40_uV, J + 40 ms": "ST_J40_uV (J + 40 ms)",
            "ecg_features_12lead STJ_uV, J point": "STJ_uV (J point)",
            "ecg_features_12lead STJ_iso_uV, J point, PQ and TP level": "STJ_iso_uV (J, PQ/TP level)"}


#: the markers of the readings that are not in the registry, in order of appearance: one shape class each
#: (S.marker_shape: no "H" beside "h", no "D" beside "d") and none of the gray registry rows' shapes
READING_MARKERS = ("o", "^", "v", "<", ">", "p", "h", "8", "X", "P", "d", "*")


def fig_st(path, title=None):
    """One row per delineator and reading (identical outputs merged): mean ± SD of the ST error (µV) with the 95 %
    CI of the mean, against the EDB human ST annotations."""
    rows = st_rows("base")
    rr = []
    for k, r in rows.items():
        if r["identical_to"]:
            continue
        who, reading = st_label(k, r)
        short = who.replace("OSET ", "") if reading == "EDB reading" else ST_SHORT.get(reading, reading)
        if k in S.ST:
            m = S.ST[k]
        else:  # another reading of OSET per-beat median: neutral gray, told apart by marker and name
            other = sum(1 for x in rr if x["m"].key not in S.ST)      # the readings drawn so far
            m = S.Method(f"st_reading_{len(rr)}", short, S.METHOD_GREY,
                         READING_MARKERS[other % len(READING_MARKERS)])
        rr.append({"m": m,
                   "label": (f"OSET {short}, EDB reading" if reading == "EDB reading"
                             else f"OSET per-beat median, {short}"),
                   "mean": D.num(r["err_mean"]), "sd": D.num(r["err_sd"]), "lo": D.num(r["ci_mean_low"]),
                   "hi": D.num(r["ci_mean_high"]), "big": False})
    fig, ax = plt.subplots(figsize=(S.DOUBLE_IN, 0.17 * len(rr) + 1.1))
    S.error_interval(ax, rr, xlabel="ST deviation, method − human annotations (µV)")
    S.bottom_legend(fig, S.interval_keys(calibrated=False), ncol=3)
    S.save(fig, path, title)
    return len(rr)
