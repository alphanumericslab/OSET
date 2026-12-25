"""ST level against the cardiologists: the ST deviation at the peak of every ST episode of the European ST-T database
(EDB), OSET's readings against the cardiologists' manual measurements (µV).

    python -m benchmarks.ecg_st_level.edb [--methods all] [--workers N] [--limit N] [--no-cache] [--out DIR]
                                          [--allow-dirty]

Protocol (benchmarks/PROTOCOL.md, protocol_version 2; the parameters in config/protocol.json, st_level):
- Records: every EDB record (config/splits/edb.json, list "validation": 90 two-hour, two-lead records at 250 Hz).
  The ecg-diagnosis project chose its baseline filter and its ST reading on these very peaks (its delineation
  results, Section 4.6 and Table 11), so the numbers are "validation (records seen during development)"; no fresh
  EDB records exist.
- Reference (the cardiologists; benchmarks.ecg_st_level.reference): each "AST<s><±><uV>" annotation of the .atr
  file, the peak of an ST episode in signal s: the signed ST deviation (µV) the annotators measured on the beat after
  the annotation, J + 80 ms after the J point (J + 60 ms above 120 bpm), against the record's reference waveform
  (usually from its first 30 s). Every value is a multiple of 50 µV of magnitude 100 µV or more. The axis-shift
  annotations ("ast...", six records) are not ST changes and are not scored (counted).
- Methods (config/methods.json, st_level_methods): an OSET delineator (the delineators of config/methods.json, run
  by ecg_delineate_12lead on both leads) gives each lead's QRS onset, J point (its QRS end), T onset and P end on the
  average beat of a window; a reading gives the ST level there: oset.ecg.features.st_level_model at J + 80 ms
  (J + 60 ms when the window's ventricular rate exceeds 120 bpm, the EDB rule) with its models ("sample", "line",
  "quad") and references ("mean": the 10 ms before the QRS onset; "pr_line": a line fitted on the PR segment), or
  a per-lead ST feature of oset.ecg.features.ecg_features_12lead on the same delineation (ST80_uV: J + 80 ms at
  every rate; STJ_uV, ST_J40_uV and STJ_iso_uV, other instants: context rows). benchmarks.ecg_st_level.raw.
- The method's ST deviation of a peak: the reading of the annotated lead in the 10 s window centred on the peak
  annotation minus its reading in the record's baseline window, the first 30 s (the headline; the database's
  reference interval) or the first 10 s (the ecg-diagnosis test; an appendix), at the same instant after J.
- Error: method deviation − reference deviation (µV), one per peak. A peak whose window fails or whose reading is
  not defined is a counted miss (coverage), never an exclusion.
- Statistics (benchmarks.common.measure): the robust bias (median of the per-record median errors) and robust SD
  (1.4826 × MAD of the record medians), the pooled mean, SD and RMS, the trimmed SD (central 90 %, the statistic of
  the ecg-diagnosis test), Pearson's r and the coverage, each with its 95 % record-bootstrap interval (4000
  resamples, seed 0; the record, not the episode, is resampled). Paired comparisons with the reference row
  (config/protocol.json, st_level.reference_row: the per-beat median with the EDB reading) on the peaks both give;
  Holm within each table, Benjamini-Hochberg across the report's tables; bold only when the paired 95 % interval
  excludes 0 after Holm adjustment within its table. Two rows with identical errors on every peak are reported as
  one.
- Floor: the reference resolution, 50 µV steps (a rounding error of SD 50 / √12 = 14.4 µV).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import argparse
import sys
import time

import numpy as np

from benchmarks.common import (
    archive,
    config,
    data,
    measure,
    metadata,
    models,
    report,
    runner,
    style,
)
from benchmarks.ecg_fiducial_points import methods as M
from benchmarks.ecg_st_level import raw
from benchmarks.ecg_st_level import reference as R

APP, BENCH = "ecg-st-level", "edb"
MODULE = "benchmarks.ecg_st_level.edb"
TITLE = "ST level: European ST-T database against the cardiologists"
UNIT = "µV"
#: key -> the row's entry of config/methods.json (st_level_methods)
SPECS = {m["key"]: m for m in config.methods()["st_level_methods"]}
BASELINES = {"base": "the record's first 30 s (the database's reference interval)",
             "base_alt": "the record's first 10 s (the ecg-diagnosis test)"}
#: the rows of the agreement figure (the reference row, the feature reading, another delineator)
FIG_ROWS = ("pbm_st_edb", "pbm_feat_st80", "wd_st_edb")
ECDF_XMAX_UV = 300.0            # µV: the right end of the ECDF axes (3 x the 100 µV episode threshold)
BA_MIN_UV = 150.0               # µV: the least half-range of the Bland-Altman axes
SQRT12 = np.sqrt(12.0)          # the SD of a uniform rounding error is step / sqrt(12)
DATA_USE = "validation (records seen during development)"


def reference_row():
    return config.protocol()["st_level"]["reference_row"]


def parser():
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--methods", default="all", help="comma-separated rows (default all): " + ", ".join(SPECS))
    ap.add_argument("--workers", type=int, default=runner.DEFAULT_WORKERS)
    ap.add_argument("--limit", type=int, default=0, help="only the first N records (0: all; reported)")
    ap.add_argument("--no-cache", action="store_true")
    ap.add_argument("--out", default="")
    ap.add_argument("--allow-dirty", action="store_true")
    return ap


def selected(names):
    """The rows of --methods (the reference row always included), in config order."""
    if not names or names == "all":
        return list(SPECS)
    want = {n.strip() for n in names.split(",") if n.strip()} | {reference_row()}
    bad = sorted(want - set(SPECS))
    if bad:
        raise SystemExit(f"unknown row(s) {bad}; known: {list(SPECS)}")
    return [k for k in SPECS if k in want]


def reading(win, signal, spec, at):
    """The reading of row `spec` in window `win` (raw output) for `signal` at `at` ms after J (None: a miss)."""
    if not win or "error" in win:
        return None
    ld = win["leads"][signal] if signal < len(win["leads"]) else None
    if not ld:
        return None
    r = spec["reading"]
    if r["source"] == "st_level_model":
        return ld["slm"].get(f"{r['model']}/{r['reference']}/{at:g}")
    return ld.get(r["feature"])


def at_ms(win):
    """The EDB reading instant after J (ms) of a peak window: at_fast_ms above fast_rate_bpm, else at_ms (also when
    the window gives no rate)."""
    p = config.protocol()["st_level"]
    rate = (win or {}).get("rate_bpm")
    return p["at_fast_ms"] if rate is not None and rate > p["fast_rate_bpm"] else p["at_ms"]


def peak_values(raws, peaks, spec, base):
    """{key: (record, reference µV, method deviation µV or NaN)} of row `spec` with baseline window `base`, and the
    reference {key: (record, reference µV)}; key (edb, record, peak k, signal, "st")."""
    vals, ref = {}, {}
    for rec, pks in peaks.items():
        out = raws[spec["delineator"]].get(rec) or {}
        wins = out.get("windows", {})
        for p in pks:
            key = (R.DB, rec, p["k"], p["signal"], "st")
            ref[key] = (rec, p["uv"])
            w = wins.get(f"peak_{p['k']}")
            at = at_ms(w)
            a, b = reading(w, p["signal"], spec, at), reading(wins.get(base), p["signal"], spec, at)
            vals[key] = (rec, p["uv"], a - b if a is not None and b is not None else float("nan"))
    return vals, ref


def archive_values(raws, peaks, rows, base):
    """The values rows (benchmarks/common/archive.py) of baseline `base`: per ST-episode peak and row, the
    reference and the method deviation (µV; NaN when the method gave no reading), as peak_values scores them."""
    t = archive.table("values")
    if t is None:
        return
    sid = archive.scenario(archive.bench_tag(), R.DB, f"baseline_{base}", "EDB ST-episode peaks (cardiologists)",
                           baseline=base, baseline_text=BASELINES[base])
    for m in rows:
        v, _ = peak_values(raws, peaks, SPECS[m], base)
        for (_, rec, k, sig, _), (_, ref, val) in v.items():
            t.add(scenario_id=sid, record=rec, lead=str(sig), method=m, entry=f"peak_{k}", unit="uV",
                  ref_value=ref, method_value=val, error=val - ref,
                  extra_json={"delineator": SPECS[m]["delineator"], "scored": bool(np.isfinite(val))})
    for rec in peaks:
        archive.record_info(R.DB, rec, lists=["edb"])


def evaluate(raws, peaks, rows, base):
    """{row: evaluate_row output with 'cmp'} for one baseline, the identical rows, and the comparison table."""
    out = {}
    for m in rows:
        v, ref = peak_values(raws, peaks, SPECS[m], base)
        out[m] = measure.evaluate_row({k: x for k, x in v.items() if np.isfinite(x[2])}, ref)
    # The reference row first, so that a row identical to it is reported under the reference row's label.
    twins = measure.identical(out, [reference_row()] + [m for m in rows if m != reference_row()])
    cmp = measure.compare_table(out, reference_row(), twins) if reference_row() in out else {}
    for m, q in cmp.items():
        out[m]["cmp"] = q
    return out, twins, cmp


def label(m, twins=None):
    t = (twins or {}).get(m)
    return SPECS[m]["label"] + (f" (identical to {SPECS[t]['label']})" if t else "")


#: the long reading descriptions a figure label shortens (the tables keep the full labels)
SHORT = (("EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset", "EDB reading"),
         ("J + 80/60 ms, ", ""), ("ecg_features_12lead ", ""), (" (OSET)", ""), ("Bayesian fusion, 12SL-trained",
                                                                               "Bayesian fusion"))


def short(m):
    """The figure label of row m."""
    s = SPECS[m]["label"]
    for a, b in SHORT:
        s = s.replace(a, b)
    return s


def style_key(m):
    return M.index(SPECS[m]["delineator"])


HEAD = ["Method", "Peaks / records", f"Robust bias ({UNIT}) [95 % CI]", f"Robust SD ({UNIT}) [95 % CI]",
        f"SD pooled ({UNIT}) [95 % CI]", f"Trimmed SD 90 % ({UNIT})", "r [95 % CI]", "Coverage % [95 % CI]"]


def headline_rows(ev, twins, rows):
    """The cells of the headline table (HEAD), bold by the bold rule."""
    out = []
    for m in rows:
        r = ev[m]
        if m in twins:
            continue
        e = r["err"]
        b = measure.bold_marks(r.get("cmp"))
        name = label(m) + (" (reference row)" if m == reference_row() else "")
        out.append([name, f"{e['n']} / {e['records']}" if e else "0 / 0",
                    report.bold(measure.stat_cell(r, "robust_bias"), b["robust_bias"]),
                    report.bold(measure.stat_cell(r, "robust_sd", ".1f"), b["robust_sd"]),
                    report.bold(measure.stat_cell(r, "sd", ".1f"), b["sd"]),
                    measure.cell(e["sd_trim90"], None, ".1f") if e else "–",
                    measure.cell(r["r"], r["r_ci"], ".3f"), measure.pct(r["coverage"], r["coverage_ci"])])
    return out


def appendix_rows(ev, twins, rows):
    """The cells of the full table: the pooled statistics and the paired differences with the reference row."""
    out = []
    for m in rows:
        r = ev[m]
        q = r.get("cmp") or {}
        out.append([label(m, twins), measure.stat_cell(r, "mean"), measure.stat_cell(r, "rms", ".1f"),
                    measure.stat_cell(r, "mae", ".1f"), measure.cell(r["median_abs"], None, ".1f"),
                    measure.cell(q.get("d_rbias"), q.get("d_rbias_ci")), measure.cell(q.get("d_rsd"), q.get("d_rsd_ci")),
                    measure.cell(q.get("d_sd"), q.get("d_sd_ci")), measure.cell(q.get("d_rms"), q.get("d_rms_ci")),
                    measure.cell(q.get("p_holm"), None, ".4f"), measure.cell(q.get("q_bh"), None, ".4f")])
    return out


APPX_HEAD = ["Method", f"Mean ({UNIT}) [95 % CI]", f"RMS ({UNIT}) [95 % CI]", f"MAE ({UNIT}) [95 % CI]",
             f"Median absolute error ({UNIT})", f"Δ absolute robust bias ({UNIT}) [95 % CI]", f"Δrobust SD ({UNIT}) [95 % CI]",
             f"ΔSD ({UNIT}) [95 % CI]", f"ΔRMS ({UNIT}) [95 % CI]", "p Holm (ΔRMS)", "q BH (ΔRMS)"]


def by_direction(raws, peaks, m, base):
    """The reference row's statistics by the direction of the deviation (elevation, depression): never bold."""
    out = []
    for name, sel in (("ST elevation (reference > 0)", lambda u: u > 0), ("ST depression (reference < 0)",
                                                                          lambda u: u < 0)):
        sub = {r: [p for p in v if sel(p["uv"])] for r, v in peaks.items()}
        v, ref = peak_values(raws, sub, SPECS[m], base)
        r = measure.evaluate_row({k: x for k, x in v.items() if np.isfinite(x[2])}, ref)
        e = r["err"]
        out.append([name, f"{e['n']} / {e['records']}" if e else "0 / 0", measure.stat_cell(r, "robust_bias"),
                    measure.stat_cell(r, "robust_sd", ".1f"), measure.stat_cell(r, "sd", ".1f"),
                    measure.cell(r["r"], r["r_ci"], ".3f")])
    return out


def diagnostics(raws, peaks, rows, recs):
    """Counts of the run: windows failed per delineator, peak windows above the fast rate, windows with warnings."""
    out = []
    for d in dict.fromkeys(SPECS[m]["delineator"] for m in rows):
        wins = [w for r in recs for w in (raws[d].get(r) or {}).get("windows", {}).values()]
        fails = [r for r in recs if "error" in (raws[d].get(r) or {})]
        out.append([M.label(d), len(wins), sum(1 for w in wins if "error" in w),
                    sum(1 for r in recs for k, w in (raws[d].get(r) or {}).get("windows", {}).items()
                        if k.startswith("peak_") and at_ms(w) != config.protocol()["st_level"]["at_ms"]),
                    len(fails)])
    return out


def figures(folder, ev, twins, rows):
    """agreement, forest and ecdf (figures/: the PNG embedded, the vector PDF beside it); returns their (name,
    caption) list."""
    fd = folder / "figures"
    step = config.protocol()["st_level"]["reference_step_uv"]
    out = []
    grid = [(short(m), style_key(m), ev[m]["pairs"], ev[m]["ci"]) for m in FIG_ROWS
            if m in ev and m not in twins and len(ev[m]["pairs"])]
    if grid:
        fig = style.agreement_grid(grid, f"ST deviation at the episode peak ({UNIT})", "cardiologists (EDB)",
                                   floors={"sampling": step / SQRT12,
                                           "sampling_name": f"reference resolution ({step:g} {UNIT} steps)"},
                                   title="EDB", unit=UNIT, ba_min=BA_MIN_UV)
        style.save(fig, fd, "agreement")
        out.append(("agreement", ("ST deviation at the peaks of the EDB ST episodes against the cardiologists' "
                                  "(baseline: the first 30 s): scatter (left) and Bland-Altman (right) per method; "
                                  "bias and 95 % limits of agreement with their record-bootstrap intervals; grey "
                                  f"band ±1.96 × the reference resolution floor ({step / SQRT12:.1f} {UNIT}).")))
    show = [m for m in rows if m not in twins and ev[m]["err"]]
    if show:
        rb = [ev[m]["err"]["robust_bias"] for m in show]
        rbc = [ev[m]["ci"]["robust_bias"] for m in show]
        rs = [ev[m]["err"]["robust_sd"] for m in show]
        rsc = [ev[m]["ci"]["robust_sd"] for m in show]
        fig = style.forest([("", style.forest_rows(rb, rbc), f"robust bias ({UNIT})", 0.0),
                            ("", style.forest_rows(rs, rsc), f"robust SD ({UNIT})", None)],
                           [short(m) for m in show], row_styles=[style_key(m) for m in show],
                           title="EDB ST deviation: robust bias and robust SD with 95 % record-bootstrap intervals")
        style.save(fig, fd, "forest")
        out.append(("forest", ("Robust bias (median of the per-record median errors) and robust SD (1.4826 × MAD "
                               "of the record medians) of every method, with their 95 % record-bootstrap intervals; "
                               "colour: the delineator (the same in every section of the benchmarks).")))
        dl = [m for m in show if SPECS[m]["reading"].get("source") == "st_level_model"
              and SPECS[m]["reading"]["model"] == "sample" and SPECS[m]["reading"]["reference"] == "mean"]
        fig = style.ecdf_grid([("|error| of the ST deviation, EDB reading", [
            (M.label(SPECS[m]["delineator"]), style_key(m), np.abs([e for _, e in ev[m]["errors"].values()]))
            for m in dl])], xmax_ms=ECDF_XMAX_UV, unit=UNIT)
        style.save(fig, fd, "ecdf")
        out.append(("ecdf", ("Empirical distribution of the absolute error of the ST deviation (EDB reading: J + 80 "
                             "ms, 60 ms above 120 bpm, one sample, against the 10 ms before the QRS onset), one "
                             "curve per delineator.")))
    return out


def methods_section(folder):
    """The Methods section: every row's label, its OSET function (linked from `folder`), the delineator and the
    reading (config/methods.json, st_level_methods)."""
    p = config.protocol()["st_level"]
    rows = [[s["label"], models.function_cell(s["function"], folder, s.get("points_by")),
             f"delineator `{models.kwargs_text(M.METHODS[s['delineator']][1])}`; reading "
             + (f"`{models.kwargs_text(s['kwargs'])}`, at_ms {p['at_ms']:g} ({p['at_fast_ms']:g} above "
                f"{p['fast_rate_bpm']:g} bpm)" if s["reading"]["source"] == "st_level_model"
                else f"`{s['reading']['feature']}[<lead>]`"), s["note"]] for s in SPECS.values()]
    return ["## Methods", "", ("Every row: an OSET delineator run by `ecg_delineate_12lead` on both leads of each "
            "window (`benchmarks/ecg-fiducial-points/methods.py`, `delineate`), and an ST reading of the annotated lead's "
            "average beat (`benchmarks/ecg-st-level/raw.py`): `st_level_model` at the lead's J point (its QRS end) or "
            "a per-lead feature of `ecg_features_12lead` on the same delineation. The rows are compared methods "
            "against the cardiologists; there is no other reference. OSET's delineators only: the external "
            "delineators of the delineation section give points, not the average beat an ST reading needs."), "",
            report.table(["Method", "OSET function", "Delineator and reading", "Note"], rows, [None] * 4), ""]


def chapter(folder, ev, twins, rows, figs, n_recs, n_peaks, n_axis, limit):
    """The generated blocks of the chapter (ecg-st-level/README.md) and its key figures."""
    rel = report.rel(folder, folder.parents[2])     # LATEST from <application>/
    head = report.table(["Method", "Peaks / records", f"Robust bias ({UNIT}) [95 % CI]",
                         f"Robust SD ({UNIT}) [95 % CI]", "r [95 % CI]", "Coverage %"],
                        [[r[0], r[1], r[2], r[3], r[6], r[7].split(" [")[0]]
                         for r in headline_rows(ev, twins, rows)], [None] * 6)
    note = (f" **Development run** (`--limit {limit}`): {n_recs} records only; not the benchmark's result."
            if limit else "")
    blocks = {
        "headline": "\n".join([(f"Data use: {DATA_USE}. Baseline: the record's first 30 s. Bold: the paired 95 % "
                               "interval against the reference row excludes 0 after Holm adjustment within its table "
                               f"(benchmarks/PROTOCOL.md).{note}"), "", head, "", *twin_note(twins),
                               (f"Full tables: [report]({rel}/report.md), [appendix]({rel}/appendix.md), "
                               f"[scores.csv]({rel}/scores.csv), LaTeX: [headline]({rel}/tables/headline.tex).")]),
        "figures": "\n".join(line for name, cap in figs if name in ("forest", "agreement")
                             for line in report.figure_md(name, cap)),
        "datasets": report.table(
            ["Database", "Version, terms of use", "DOI", "fs, leads", "Scored", "Annotator", "Split"],
            [["European ST-T database (PhysioNet)", (f"{data.db_info('edb')['version']}, "
              f"{data.db_info('edb')['licence']}"), "[10.13026/C2D59Z](https://doi.org/10.13026/C2D59Z)",
              "250 Hz, 2 leads (of V1-V5, I, III)",
              f"{n_recs} records, {n_peaks} ST-episode peaks ({n_axis} axis-shift peaks not scored)",
              "two cardiologists per record, differences resolved by a third",
              f"every record (`config/splits/edb.json`): {DATA_USE}"]], [None] * 7),
    }
    return {"blocks": blocks, "figures": [n for n, _ in figs if n in ("forest", "agreement")]}


def main(argv=None):
    t0 = time.time()
    args = parser().parse_args(argv)
    msg = data.require(R.DB)
    if msg:
        print(f"{BENCH}: {msg}")
        return None
    prov = metadata.require_clean(args.allow_dirty)
    rows = selected(args.methods)
    sp = config.split(R.DB)
    recs = [str(r) for r in sp["lists"]["validation"]][:args.limit or None]
    peaks_all = {r: R.st_peaks(r) for r in recs}
    peaks = {r: [p for p in v if not p["axis_shift"]] for r, v in peaks_all.items()}
    n_axis = sum(1 for v in peaks_all.values() for p in v if p["axis_shift"])
    vals = sorted({abs(p["uv"]) for v in peaks.values() for p in v})
    step = config.protocol()["st_level"]["reference_step_uv"]
    off_grid = sum(1 for v in peaks.values() for p in v if p["uv"] % step)
    raws = {}
    for d in dict.fromkeys(SPECS[m]["delineator"] for m in rows):
        res = runner.pmap(raw.task, recs, (d, not args.no_cache), args.workers, f"{raw.STAGE} {d}")
        raws[d] = dict(zip(recs, res))
    results, tables = {}, []
    for base in BASELINES:
        ev, twins, cmp = evaluate(raws, peaks, rows, base)
        archive_values(raws, peaks, rows, base)
        results[base] = (ev, twins)
        tables.append(cmp)
    n_tests, chance = measure.bh_across(tables)
    folder = report.run_dir(APP, BENCH, args.out or None)
    ev, twins = results["base"]
    figs = figures(folder, ev, twins, rows)
    scores = []
    for base, (e, tw) in results.items():
        for m in rows:
            scores.append({"baseline": base, "method": m, "label": SPECS[m]["label"], "identical_to": tw.get(m),
                           **measure.flat(e[m])})
    n_peaks = sum(len(v) for v in peaks.values())
    tex = report.write_latex(folder / "tables" / "headline.tex", HEAD, headline_rows(ev, twins, rows),
                             "ST deviation at the EDB episode peaks against the cardiologists (baseline: first 30 s)",
                             "tab:st-edb")
    md = _report(prov, args, rows, results, raws, peaks, recs, n_axis, vals, off_grid, figs, n_tests, chance,
                 time.time() - t0, folder, tex)
    appendix = _appendix(results, rows)
    (folder / "appendix.md").write_text(appendix)
    meta = metadata.build(APP, BENCH, [R.DB], rows, split={"edb": "edb/validation"}, argv=argv,
                          extra={"st_level": config.protocol()["st_level"], "limit": args.limit,
                                 "peaks": n_peaks, "axis_shift_peaks": n_axis,
                                 "methods_detail": {m: SPECS[m] for m in rows},
                                 "chapter": chapter(folder, ev, twins, rows, figs, len(recs), n_peaks, n_axis,
                                                    args.limit)})
    report.finish(APP, BENCH, folder, md, scores, meta, TITLE, headline(ev, twins, rows, args.limit), DATA_USE)
    print(f"{BENCH}: done", file=sys.stderr)
    return results


def twin_note(twins):
    """The line naming the rows reported once (identical errors on every peak), or none."""
    if not twins:
        return []
    return ["Identical outputs, reported once: " + "; ".join(f"{label(m)} = {label(t)}" for m, t in twins.items())
            + ".", ""]


def headline(ev, twins, rows, limit=0):
    """The leaderboard lines: the headline table (baseline 30 s) with at most six columns."""
    cells = [[r[0], r[1], r[2], r[3], r[6], r[7]] for r in headline_rows(ev, twins, rows)]
    lines = ["**Cardiologists, EDB, ST deviation at the episode peaks** (µV; baseline the first 30 s; one value per "
             "peak, the record the bootstrap unit)." + (f" Development run, --limit {limit}." if limit else ""), "",
             report.table(["Method", "Peaks / records", f"Robust bias ({UNIT}) [95 % CI]",
                           f"Robust SD ({UNIT}) [95 % CI]", "r [95 % CI]", "Coverage % [95 % CI]"], cells,
                          [None] * 6), "", *twin_note(twins)]
    return lines


def _report(prov, args, rows, results, raws, peaks, recs, n_axis, vals, off_grid, figs, n_tests, chance, seconds,
            folder, tex):
    p = config.protocol()["st_level"]
    ev, twins = results["base"]
    ref = reference_row()
    info = data.db_info(R.DB)
    n_peaks = sum(len(v) for v in peaks.values())
    lines = [f"# {TITLE}", "", (f"OSET {prov}, {metadata.today()}. Protocol: benchmarks/PROTOCOL.md (protocol_version "
             f"{config.protocol()['protocol_version']}); {config.REVIEW}; this benchmark's protocol is in the module "
             "docstring of `benchmarks/ecg-st-level/edb/benchmark.py`."), ""]
    lines += ["## Summary", "", (f"The ST deviation at the peak of every ST episode of the European ST-T database "
              f"({n_peaks} peaks in {sum(1 for v in peaks.values() if v)} of {len(recs)} records), as OSET reads it "
              "from the average beats of its delineators, against the cardiologists' manual measurements (µV). The "
              "error is the method's deviation (peak window minus the record's first 30 s) minus the cardiologists'. "
              f"Reference row: {SPECS[ref]['label']}. Data use: {DATA_USE}."
              + (f" **Development run**: only the first {args.limit} records (--limit); not the benchmark's result."
                 if args.limit else "")), ""]
    lines += headline(ev, twins, rows, args.limit)
    lines += ["## Data", "", (f"**European ST-T database** {info['version']} ({info['licence']}; {info['page']}; "
              "doi:10.13026/C2D59Z; Taddei et al. 1992): 90 two-hour ambulatory records of 79 subjects, two leads "
              "(of V1-V5, MLI and MLIII/D3) at 250 Hz, 12-bit, 200 ADC units per mV. Scored list: `config/splits/"
              f"edb.json` / validation ({len(recs)} records); history: {config.split(R.DB)['history']['validation']}"),
              "", report.table(["Count", "Value"],
                               [["records scored", len(recs)],
                                ["records with an ST-episode peak", sum(1 for v in peaks.values() if v)],
                                ["ST-episode peaks (AST annotations), the reference values", n_peaks],
                                ["axis-shift peaks (ast comment annotations), not scored", n_axis],
                                [f"reference values not a multiple of {p['reference_step_uv']:g} µV", off_grid],
                                ["distinct reference magnitudes (µV)", ", ".join(f"{v:g}" for v in vals[:12])
                                 + (" …" if len(vals) > 12 else "")]], [None, None]), ""]
    lines += ["## Reference standard", "", ("**The cardiologists' peak ST deviations** (EDB `annotations.shtml`, "
              "\"Definition of ST and T episodes\"; first in the reference order). Each ST episode of each signal has "
              "three ST-change annotations (mnemonic `s`) with the auxiliary texts `(ST<s><±>` (beginning), "
              "`AST<s><±><µV>` (peak) and `ST<s><±>)` (end). The peak annotation is placed before the beat with the "
              "greatest deviation and holds the annotators' manual measurement of it: the signed deviation in µV, "
              "measured 80 ms after the J point (60 ms after it above 120 bpm), against the record's reference "
              "waveform, usually from its first 30 s. Episodes need at least 30 s with |deviation| ≥ 100 µV, so every "
              "reference value has a magnitude of 100 µV or more; the values are multiples of 50 µV (the floor of "
              f"its rounding: {p['reference_step_uv'] / SQRT12:.1f} µV SD). Two cardiologists annotated each record "
              "independently and a third resolved their differences. The six records with axis shifts carry "
              "lower-case comment annotations (`ast...`): positional changes, not ST changes; they are not scored. "
              "The reference has values only at the episode peaks (no negatives: a method's false ST episodes are "
              "not measured here)."), ""]
    lines += methods_section(folder)
    lines += ["## Results", "", (f"Errors: method − cardiologists (µV), one per peak; the record is the bootstrap "
              f"unit (B = {config.protocol()['bootstrap']['resamples']}, seed {config.protocol()['bootstrap']['seed']}). "
              f"Paired comparisons with {SPECS[ref]['label']} on the peaks both give; Holm within each table, "
              f"Benjamini-Hochberg across the two baseline tables ({n_tests} tests, {chance:.1f} expected below α = "
              f"{config.protocol()['alpha']} by chance). Bold: the paired 95 % interval excludes 0 after Holm "
              "adjustment within its table (Δ abs. robust bias, Δrobust SD, ΔSD pooled). LaTeX: "
              f"[tables/{tex}](tables/{tex})."), ""]
    notes = [f"**Identical outputs**: {label(m)} = {label(t)} on every peak (reported once)." for m, t in twins.items()]
    for base, desc in BASELINES.items():
        e, tw = results[base]
        lines += [f"### Baseline: {desc}", "", report.table(HEAD, headline_rows(e, tw, rows), [None] * len(HEAD)), ""]
    lines += notes + ([""] if notes else [])
    lines += ["### The reference row by direction of the deviation (never bold)", "",
              report.table(["Episodes", "Peaks / records", f"Robust bias ({UNIT}) [95 % CI]",
                            f"Robust SD ({UNIT}) [95 % CI]", f"SD pooled ({UNIT}) [95 % CI]", "r [95 % CI]"],
                           by_direction(raws, peaks, ref, "base"), [None] * 6), ""]
    lines += ["### Diagnostics", "", report.table(["Delineator", "Windows", "Windows failed",
                                                   "Peak windows read at J + 60 ms (rate > 120 bpm)",
                                                   "Records failed"], diagnostics(raws, peaks, rows, recs),
                                                  [None, "d", "d", "d", "d"]), "",
              ("The full tables (mean, RMS, MAE and every paired difference with its Holm and BH values): "
              "[appendix.md](appendix.md)."), ""]
    lines += ["## Figures", ""]
    for name, cap in figs:
        lines += report.figure_md(name, cap)
    lines += ["## Comparison with the ecg-diagnosis test", "", ("The ecg-diagnosis project scored the same 368 peaks "
              "(its delineation results, Section 4.6 and Table 11): its delineation tool, a 10 s window centred on "
              "each peak against the record's first 10 s, each window read at J + 80 ms (J + 60 ms above 120 bpm) by "
              "its own rate, reported as pooled mean ± SD, trimmed SD (central 90 %) and r (0.5 Hz high-pass, one "
              "sample against the 10 ms before the QRS onset: +13 ± 74 µV, trimmed SD 49 µV, r 0.958, n 368). Here "
              "the same test is the 'first 10 s' table above, with OSET's delineators, one reading instant for "
              "both windows (from the peak window's rate) and the protocol_version 2 statistics; the headline uses "
              "the first 30 s, the database's reference interval."), ""]
    lines += ["## Limitations", "",
              ("- Every EDB record was seen during development (the ecg-diagnosis test chose the baseline filter and "
              "the ST reading on these peaks): validation numbers, not test numbers."),
              ("- The reference holds only the episode peaks (|deviation| ≥ 100 µV): no agreement on small "
              "deviations or on records without episodes is measured, and no false episodes."),
              ("- The annotators' reference waveform is 'usually' from the first 30 s; its exact interval per record "
              "is not published, so the baseline window is an assumption (the 10 s variant shows its effect)."),
              "- The reference values are rounded to 50 µV (floor 14.4 µV SD).",
              ("- The method reads the average beat of a 10 s window, the annotators one beat: beat-to-beat changes "
              "near the peak add to the error."),
              ("- The delineators' calibrations (the Bayesian fusion) were fitted at 500 Hz on 12-lead records; EDB "
              "is at 250 Hz with two leads (the fusion warns; its lead points are the per-beat median's)."), ""]
    lines += ["## References", ""] + report.references([R.DB]) + [""]
    lines += ["## How to reproduce", ""] + report.reproduce(MODULE, sys.argv[1:], seconds, [R.DB])
    return "\n".join(lines)


def _appendix(results, rows):
    lines = [f"# {TITLE}: appendix", "", ("The full statistics of every row (µV), per baseline, and the paired "
             "differences with the reference row (Δ = row − reference row on the peaks both give; Δ abs. robust bias "
             "compares magnitudes). Back to the [report](report.md)."), ""]
    for base, desc in BASELINES.items():
        e, tw = results[base]
        lines += [f"## Baseline: {desc}", "", report.table(APPX_HEAD, appendix_rows(e, tw, rows),
                                                            [None] * len(APPX_HEAD)), ""]
    return "\n".join(lines).rstrip() + "\n"


if __name__ == "__main__":
    main()
