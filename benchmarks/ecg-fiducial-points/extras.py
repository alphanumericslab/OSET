"""The appendix pages of the delineation benchmarks: the secondary metrics (for comparison with the ecg-diagnosis
reports), the record strata (heart rate, wide QRS and bundle branch block, atrial fibrillation or flutter, paced,
the size of the reference QT) and the training errors of the shipped calibrations.

Every page is a markdown file of the run folder (``report.write_page``), linked from report.md, so that the report's
own tables stay narrow; a .tex copy of each table is written beside it for papers. Nothing here is bold and nothing
enters a headline: the strata and the secondary metrics describe, they do not rank.

* ``secondary``: per point and method, the trimmed SD (the central 90 % of the errors), Pearson's r of the
  (reference, method) pairs, the median |error| and, for the global intervals, the share of pairs within the
  IEC 60601-2-25 SD tolerance and the IEC-style check (benchmarks/PROTOCOL.md, Secondary metrics).
* ``strata``: per stratum of records (labels only group records) and main method, the records n, the robust bias,
  the robust SD and the RMS with their 95 % record-bootstrap intervals; P-wave metrics are not reported on records
  with atrial fibrillation or flutter (no P wave), which form their own stratum; the error against the size of the
  reference QT in equal-count bins, with a figure.
* ``calibration``: per reference and point, each component method's training bias, robust SD, trimmed SD, weight
  and the fused SD of the calibrations (ecg-diagnosis Table 19's layout), read from the calibration files as shipped
  (or as refitted by a benchmark-only refit); never refitted here.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import csv
import inspect
import json
import math
import re

import numpy as np

from benchmarks.common import archive, config, data, report, stats, style
from benchmarks.ecg_fiducial_points import framework
from benchmarks.ecg_fiducial_points import methods as M
from benchmarks.ecg_fiducial_points.scoring import INTERVALS, LABELS, ludb_reference

#: the main methods of the strata tables (those present in a run), in this order
MAIN = ("per_beat_median", "bayes", "wavedet", "ecgkit_wavedet", "neurokit_dwt", "ecgdeli")
#: the P-wave points and intervals (not reported on records without a P wave)
P_KEYS = ("p_onset", "p_peak", "p_offset", "PR", "Pdur")
MS_PER_MIN = 60000.0            # ms per minute (a heart rate in bpm from an RR in ms)


def _ci(v, c, spec="+.1f"):
    return framework.ci(v, c, spec)


def tex_name(name):
    return name.rsplit(".", 1)[0] + ".tex"


def write_tex(folder, name, header, rows, caption):
    """The .tex copy of a table (report.write_latex), written as `name` in `folder`; returns its link."""
    return report.write_latex(folder / name, header, rows, caption)


# --------------------------------------------------------------------------- secondary metrics

def iec():
    """(tolerances {interval: (|mean|, SD) ms}, trim fraction) of IEC 60601-2-25 (config/protocol.json)."""
    p = config.protocol()["iec_60601_2_25"]
    return {k: tuple(v) for k, v in p["tolerance_ms"].items()}, float(p["trim_fraction"])


def iec_check(err, tol, trim):
    """'pass' / 'fail' of the IEC-style check of errors `err` (ms): with the share `trim` of the deviations farthest
    from the mean left out, |mean| <= tol[0] and SD <= tol[1]; '–' without errors."""
    e = np.asarray(err, float)
    if not e.size:
        return "–"
    k = round(trim * e.size)
    keep = np.argsort(np.abs(e - e.mean()), kind="stable")[:e.size - k] if k else np.arange(e.size)
    m, s = float(e[keep].mean()), float(e[keep].std())
    return f"{'pass' if abs(m) <= tol[0] and s <= tol[1] else 'fail'} ({m:+.1f}, {s:.1f})"


def secondary(ev, keys, methods, folder, use_iec=True, name="secondary.md", title="Secondary metrics"):
    """The secondary-metrics page (module text): (report lines linking it, scores rows)."""
    tol, trim = iec()
    p = config.protocol()
    nb, seed = p["bootstrap"]["resamples"], p["bootstrap"]["seed"]
    rows, tex, scores = [], [], []
    for k in keys:
        for m in methods:
            r = ev[k][m]
            e, c = r["err"], r.get("ci", {})
            if not e:
                continue
            xy, d, rec = r["pairs_xy"], r["pairs_err"], r["pairs_rec"]
            pr = stats.pearson(xy[:, 0], xy[:, 1]) if len(xy) else float("nan")
            mad = float(np.median(np.abs(d))) if d.size else float("nan")
            within, check = "–", "–"
            row = {"part": "secondary", "point": k, "method": m, "sd_trim90": e["sd_trim90"], "pearson_r": pr,
                   "median_abs_err": mad}
            if use_iec and k in tol:
                ok = (np.abs(d) <= tol[k][1]).astype(float)
                ru, inv = np.unique(rec, return_inverse=True)
                num, den = np.bincount(inv, ok, ru.size), np.bincount(inv, minlength=ru.size).astype(float)
                share, sci = float(ok.mean()), stats.boot_ratio_ci(num, den, nb, seed)
                within = framework.pct_ci(share, sci)
                check = iec_check(d, tol[k], trim)
                row.update({"iec_within_sd_tol": share, "iec_within_low": sci[0], "iec_within_high": sci[1],
                            "iec_check": check})
            cells = [LABELS[k], M.label(m), _ci(e["sd_trim90"], c.get("sd_trim90"), ".1f"), report.fmt(pr, ".3f"),
                     report.fmt(mad, ".1f"), within, check]
            rows.append(cells)
            tex.append(cells)
            scores.append(row)
    head = ["Point", "Method", "Trimmed SD, central 90 % (ms) [95 % CI]", "Pearson r", "Median abs. error (ms)",
            "Within the IEC SD tolerance (%) [95 % CI]", "IEC-style check (8 %-trimmed mean, SD; ms)"]
    lim = "; ".join(f"{LABELS[k]} |mean| ≤ {v[0]:g} ms, SD ≤ {v[1]:g} ms" for k, v in tol.items())
    text = [("Secondary metrics, for comparison with the ecg-diagnosis reports (never bold, never in a headline; "
             "benchmarks/PROTOCOL.md, Secondary metrics). On the pairs within the pairing tolerance: the trimmed "
             "SD (the SD of the central 90 % of the errors, with its 95 % record-bootstrap interval), Pearson's r "
             "of the (reference, method) values, the median absolute error"
             + (f", and for the global intervals the IEC 60601-2-25 tolerances ({lim}; Table 201.105, biological "
                "ECGs; values unverified against the standard's text, PROTOCOL.md): the share of pairs whose |error| "
                f"is within the SD tolerance, and the IEC-style check, the mean and SD after leaving out the "
                f"{100 * trim:g} % of the deviations farthest from the mean (as ecg-diagnosis applied it). The "
                "reference here is not the CSE expert set: this is not a compliance test." if use_iec else ".")),
            "", report.table(head, rows, [None] * len(head)), "",
            f"LaTeX: [{tex_name(name)}]({tex_name(name)})."]
    report.write_page(folder, name, title, text)
    write_tex(folder, tex_name(name), head, tex, title)
    return [f"### {title}", "", ("Trimmed SD (central 90 %), Pearson r, median |error|"
            + (" and the share within the IEC 60601-2-25 tolerances" if use_iec else "")
            + f" per point and method, never bold: [{name}]({name})."), ""], scores


# --------------------------------------------------------------------------- strata

def bpm_window():
    """The heart rate (bpm) above which ecg_delineate_12lead's default window after the R peak (avg_post_ms)
    reaches the next beat: 60000 / avg_post_ms (avg_post_rr_margin_ms help)."""
    from oset.ecg.delineation import ecg_delineate_12lead
    post = inspect.signature(ecg_delineate_12lead).parameters["avg_post_ms"].default
    return MS_PER_MIN / post


def rate_strata(hr):
    """[(label, records)] of the heart-rate strata of {record: bpm} (config/protocol.json, strata)."""
    lo, hi = config.protocol()["strata"]["heart_rate_bpm"]
    w = bpm_window()
    ok = {r: v for r, v in hr.items() if v is not None and np.isfinite(v)}
    return [(f"heart rate < {lo:g} bpm", {r for r, v in ok.items() if v < lo}),
            (f"heart rate {lo:g}–{hi:g} bpm", {r for r, v in ok.items() if lo <= v <= hi}),
            (f"heart rate > {hi:g} bpm", {r for r, v in ok.items() if v > hi}),
            (f"heart rate ≤ {w:.1f} bpm (avg_post_ms window clear of the next beat)",
             {r for r, v in ok.items() if v <= w}),
            (f"heart rate > {w:.1f} bpm (the window capped by avg_post_rr_margin_ms)",
             {r for r, v in ok.items() if v > w})]


@archive.taped("extras.scp_codes")
def scp_codes():
    """{ecg_id (str): set of SCP codes} of PTB-XL (ptbxl_database.csv)."""
    import ast
    with open(data.db_dir("ptbxl") / "ptbxl_database.csv", newline="") as f:
        return {str(int(float(r["ecg_id"]))): set(ast.literal_eval(r["scp_codes"]))
                for r in csv.DictReader(f)}


#: the SCP codes of the PTB-XL strata
PTBXL_WIDE = ("CLBBB", "CRBBB", "IVCD")
PTBXL_NO_P = ("AFIB", "AFLT")
PTBXL_PACED = ("PACE",)


def ptbxl_strata(scored):
    """(groups [(group title, [(label, records)])], records without a P wave) of the PTB-XL records `scored`, from
    GE 12SL's heart rate and QRS duration (the reference) and PTB-XL's SCP codes."""
    from benchmarks.ecg_fiducial_points.scoring import sl_table
    codes = scp_codes()
    sl = sl_table()
    rr = sl_rr()
    wide = config.protocol()["strata"]["wide_qrs_ms"]
    hr = {r: (MS_PER_MIN / rr[r] if rr.get(r) else None) for r in scored}
    has = lambda r, cc: bool(codes.get(r, set()) & set(cc))
    qrs = {r: sl.get(int(r), {}).get("QRSdur") for r in scored}
    no_p = {r for r in scored if has(r, PTBXL_NO_P)}
    groups = [("Heart rate (12SL's ventricular rate, from its mean RR)", rate_strata(hr)),
              ("Wide QRS and bundle branch block", [
                  ("SCP CLBBB, CRBBB or IVCD", {r for r in scored if has(r, PTBXL_WIDE)}),
                  (f"12SL QRS ≥ {wide:g} ms", {r for r in scored if qrs[r] is not None and qrs[r] >= wide}),
                  (f"neither (12SL QRS < {wide:g} ms, no such code)",
                   {r for r in scored if not has(r, PTBXL_WIDE) and qrs[r] is not None and qrs[r] < wide})]),
              ("Rhythm and pacing", [("SCP AFIB or AFLT (P-wave metrics not reported)", no_p),
                                     ("SCP PACE (paced)", {r for r in scored if has(r, PTBXL_PACED)}),
                                     ("all scored records", set(scored))])]
    return groups, no_p


_RR = {}


@archive.taped("extras.sl_rr")
def sl_rr():
    """{ecg_id (str): 12SL's mean RR (ms)} (PTB-XL+ 12sl_features.csv, RR_Mean_Global; a 0 is not measured)."""
    if "t" not in _RR:
        out = {}
        with open(data.db_dir("ptbxl_plus") / "features" / "12sl_features.csv", newline="",
                  encoding="utf-8-sig") as f:
            for row in csv.DictReader(f):
                try:
                    v = float(row.get("RR_Mean_Global", ""))
                except (TypeError, ValueError):
                    v = float("nan")
                out[str(int(float(row["ecg_id"])))] = v if np.isfinite(v) and v > 0 else None
        _RR["t"] = out
    return _RR["t"]


@archive.taped("extras.ludb_diagnoses")
def ludb_diagnoses(rec):
    """The diagnosis lines of LUDB record `rec` (its header comments after '<diagnoses>:')."""
    hea = data.record_path("ludb", rec).with_suffix(".hea").read_text().splitlines()
    return [ln.lstrip("#").strip() for ln in hea if ln.startswith("#") and "<" not in ln]


#: LUDB diagnosis texts of the strata (whole words of one diagnosis line, case ignored; ludb_has). The database
#: spells the conduction delay "intravintricular"; "incomplete ... bundle branch block" is a different diagnosis
LUDB_WIDE = ("complete right bundle branch block", "complete left bundle branch block",
             "intravintricular conduction delay")
LUDB_NO_P = ("rhythm: atrial fibrillation", "rhythm: atrial flutter")
LUDB_PACED = ("ventricular pacing", "atrial pacing", "biventricular pacing")


def ludb_has(diagnoses, terms):
    """True when one of the LUDB diagnosis lines `diagnoses` (ludb_diagnoses: one statement per entry) holds one of
    the texts `terms` as whole words, case ignored: a term matches only where no letter precedes or follows it, so
    "complete right bundle branch block" is not found in "Incomplete right bundle branch block." (the substring
    test did find it: finding 13-01), while "Non-specific intravintricular conduction delay." still holds
    "intravintricular conduction delay" and "Rhythm: Atrial flutter, typical." holds "rhythm: atrial flutter"."""
    low = [str(d).lower() for d in diagnoses]
    return any(re.search(rf"(?<![a-z]){re.escape(t.lower())}(?![a-z])", d) for d in low for t in terms)


def ludb_strata(scored, fs=500.0):
    """(groups, records without a P wave) of the LUDB records `scored`: the heart rate from the reference beats
    (60000 / the median RR of the beat ids, ms), the reference QRS duration across leads (the median over the beats
    of the latest end minus the earliest onset), and the cardiologists' diagnoses (the header)."""
    ms = 1000.0 / fs
    hr, qrs, dx = {}, {}, {}
    wide = config.protocol()["strata"]["wide_qrs_ms"]
    for r in scored:
        b = ludb_reference(r, fs)
        ids = np.asarray([x["id"] for x in b], float)
        hr[r] = MS_PER_MIN / (np.median(np.diff(ids)) * ms) if ids.size > 1 else None
        q = [(x["across"]["qrs_offset"] - x["across"]["qrs_onset"]) * ms for x in b
             if "qrs_onset" in x["across"] and "qrs_offset" in x["across"]]
        qrs[r] = float(np.median(q)) if q else None
        dx[r] = ludb_diagnoses(r)
    has = lambda r, cc: ludb_has(dx[r], cc)
    no_p = {r for r in scored if has(r, LUDB_NO_P)}
    groups = [("Heart rate (from the reference beats)", rate_strata(hr)),
              ("Wide QRS and bundle branch block", [
                  ("diagnosis: complete LBBB or RBBB, or intraventricular conduction delay",
                   {r for r in scored if has(r, LUDB_WIDE)}),
                  (f"reference QRS ≥ {wide:g} ms (across leads)",
                   {r for r in scored if qrs[r] is not None and qrs[r] >= wide}),
                  (f"neither (reference QRS < {wide:g} ms, no such diagnosis)",
                   {r for r in scored if not has(r, LUDB_WIDE) and qrs[r] is not None and qrs[r] < wide})]),
              ("Rhythm and pacing", [("diagnosis: atrial fibrillation or flutter (P-wave metrics not reported)", no_p),
                                     ("diagnosis: pacing (paced)", {r for r in scored if has(r, LUDB_PACED)}),
                                     ("all scored records", set(scored))])]
    return groups, no_p


def _n(n):
    return f"{n} record" + ("" if n == 1 else "s")


def _cell_eval(a, k, recs):
    tol = config.protocol()["point_tolerance_ms"][k]
    return framework.point_eval(a, k, tol, recs)


def reference_qt(rows, recs):
    """{record: the median reference QT (ms)} over the QT rows of the reference row's method (the reference values
    are the same for every method)."""
    a = rows[M.DEFAULT] if M.DEFAULT in rows else next(iter(rows.values()))
    s = (a["point"] == "QT") & np.isfinite(a["ref"]) & np.isin(a["rec"], list(recs))
    out = {}
    for r, v in zip(a["rec"][s], a["ref"][s]):
        out.setdefault(str(r), []).append(v)
    return {r: float(np.median(v)) for r, v in out.items()}


def qt_bins(qt):
    """[(label, records, median reference QT)] of the equal-count bins of {record: reference QT (ms)}
    (config/protocol.json, strata.qt_bins; edges the quantiles of the records' values)."""
    n = config.protocol()["strata"]["qt_bins"]
    if len(qt) < n:
        return []
    v = np.asarray(list(qt.values()))
    edges = np.quantile(v, np.linspace(0, 1, n + 1))
    out = []
    for i in range(n):
        lo, hi = edges[i], edges[i + 1]
        recs = {r for r, x in qt.items() if (lo <= x < hi) or (i == n - 1 and x == hi)}
        if recs:
            out.append((f"reference QT {lo:.0f}–{hi:.0f} ms", recs, float(np.median([qt[r] for r in recs]))))
    return out


def _stratum_rows(rows, keys, methods, label, recs, no_p, scores, part):
    out = []
    for k in keys:
        rr = set(recs) - (no_p if k in P_KEYS else set())
        if k in P_KEYS and not rr:
            continue
        for m in methods:
            ev = _cell_eval(rows[m], k, rr)
            e, c = ev["err"], ev.get("ci", {})
            if not e:
                out.append((k, [label, len(rr), M.label(m), 0, "–", "–", "–"]))
                continue
            out.append((k, [label, len(rr), M.label(m), e["records"], _ci(e["robust_bias"], c.get("robust_bias")),
                            _ci(e["robust_sd"], c.get("robust_sd"), ".1f"), _ci(e["rms"], c.get("rms"), ".1f")]))
            scores.append({"part": part, "stratum": label, "point": k, "method": m, "records": e["records"],
                           "err_robust_bias": e["robust_bias"], "err_robust_sd": e["robust_sd"], "err_rms": e["rms"],
                           **{f"ci_{s}_{w}": c.get(s, (math.nan, math.nan))[i] for s in ("robust_bias", "robust_sd",
                                                                                         "rms")
                              for i, w in enumerate(("low", "high"))}})
    return out


def strata(rows, keys, methods, scored, groups, no_p, folder, title, name="strata.md"):
    """The strata page (module text) of `rows` on the scored records: (report lines, scores rows). `groups`
    [(group title, [(label, records)])] and `no_p` (records without a P wave) come from ptbxl_strata or
    ludb_strata."""
    ms = [m for m in MAIN if m in methods] or [methods[0]]
    scored = [str(r) for r in scored]
    qt = reference_qt(rows, scored) if "QT" in keys else {}
    bins = qt_bins(qt)
    all_groups = list(groups) + ([("Size of the reference QT (equal-count bins of the records' reference QT)",
                                   [(lb, rs) for lb, rs, _ in bins])] if bins else [])
    scores, by_key = [], {k: [] for k in keys}
    for g, strata_ in all_groups:
        for label, recs in strata_:
            recs = set(recs) & set(scored)
            if not recs:
                continue
            for k, cells in _stratum_rows(rows, keys, ms, label, recs, no_p, scores, "strata"):
                by_key[k].append([g.split(" (")[0]] + cells)
    head = ["Group", "Stratum", "Records in it", "Method", "Records scored", "Robust bias (ms) [95 % CI]",
            "Robust SD (ms) [95 % CI]", "RMS (pooled) (ms) [95 % CI]"]
    lines = [("Per stratum of records and main method: the records of the stratum and those scored, the robust bias "
              "and robust SD of the per-record median errors and the pooled RMS, each with its 95 % record-bootstrap "
              f"interval (B = {config.protocol()['bootstrap']['resamples']}). The labels (diagnoses, SCP codes) "
              "and the reference's own heart rate and QRS duration only group the records; they select or tune "
              "nothing. A record can be in several strata. P-wave metrics (P onset, P peak, P end, PR, P duration) "
              f"leave out the {len(no_p & set(scored))} records with atrial fibrillation or flutter (no P wave), "
              "and that stratum shows the other points only. Small strata are indicative only. Never bold."), ""]
    for g, strata_ in all_groups:
        lines += [f"- {g}: " + "; ".join(f"{lb} ({_n(len(set(rs) & set(scored)))})" for lb, rs in strata_)]
    lines.append("")
    tex = []
    for k in keys:
        if by_key[k]:
            lines += [f"## {LABELS[k]}", "", report.table(head, by_key[k], [None] * len(head)), ""]
            tex += [[LABELS[k]] + r for r in by_key[k]]
    fig_md = []
    if bins:
        curves = {"rb": [], "rms": []}
        for m in ms:
            x, rb, rbl, rbh, rm, rml, rmh = [], [], [], [], [], [], []
            for _, recs, center in bins:
                ev = _cell_eval(rows[m], "QT", recs)
                e, c = ev["err"], ev.get("ci", {})
                if not e:
                    continue
                x.append(center)
                rb.append(e["robust_bias"])
                rbl.append(c.get("robust_bias", (np.nan, np.nan))[0])
                rbh.append(c.get("robust_bias", (np.nan, np.nan))[1])
                rm.append(e["rms"])
                rml.append(c.get("rms", (np.nan, np.nan))[0])
                rmh.append(c.get("rms", (np.nan, np.nan))[1])
            curves["rb"].append((M.label(m), M.index(m), x, rb, rbl, rbh))
            curves["rms"].append((M.label(m), M.index(m), x, rm, rml, rmh))
        fig = style.binned_panels([("QT error: robust bias", "robust bias (ms)", curves["rb"]),
                                   ("QT error: RMS (pooled)", "RMS (ms)", curves["rms"])],
                                  "median reference QT of the bin (ms)", f"{title}: QT error against the reference QT")
        style.save(fig, folder / "figures", "strata_qt")
        fig_md = [(f"**Figure.** The QT error against the size of the reference QT: the records in "
                   f"{len(bins)} equal-count bins of their reference QT (x: the bin's median), per main method the "
                   "robust bias (left) and the pooled RMS (right) of the QT error (ms; method − reference) with "
                   "their 95 % record-bootstrap intervals (bars). ![QT error against the reference QT]"
                   "(figures/strata_qt.png)"), ""]
    report.write_page(folder, name, f"{title}: strata", lines + fig_md + [f"LaTeX: [{tex_name(name)}]({tex_name(name)})."])
    write_tex(folder, tex_name(name), ["Point"] + head, tex, f"{title}: strata")
    return ["### Strata", "", (f"Heart rate, wide QRS and bundle branch block, atrial fibrillation or flutter, paced "
            f"and the size of the reference QT, for the main methods ({', '.join(M.label(m) for m in ms)}), never "
            f"bold: [{name}]({name})."), ""] + fig_md, scores


# --------------------------------------------------------------------------- calibration training errors

def calibration_rows(cal, ref):
    """Table rows of reference `ref` of calibration `cal` (a dict): per point and component method, the training
    bias, robust SD, trimmed SD (the square root of the covariance diagonal), the weight, n and form, the fused SD."""
    r = cal["references"][ref]
    out = []
    for k, pt in r["points"].items():
        cov = np.asarray(pt.get("cov_ms2") or [[math.nan] * len(pt["methods"])] * len(pt["methods"]), float)
        for i, m in enumerate(pt["methods"]):
            name = r["configs"].get(m, m)
            out.append([LABELS.get(k, k) if i == 0 else "", f"{m} ({name})" if name != m else m,
                        report.fmt(pt["bias_ms"].get(m), "+.1f"), report.fmt(pt["sd_ms"].get(m), ".1f"),
                        report.fmt(float(np.sqrt(cov[i, i])) if cov.shape[0] > i else math.nan, ".1f"),
                        report.fmt(pt["weights"].get(m), ".2f"),
                        f"{pt['n_all_methods']} ({pt['mode']})" if i == 0 else "",
                        report.fmt(pt.get("fused_sd_ms"), ".1f") if i == 0 else ""])
    return out


def calibration(paths, folder, name="calibration.md"):
    """The calibration page: [(heading, path)] of calibration files (the shipped ones, and a benchmark-only refit
    when present), each reference's table. Returns the report lines."""
    head = ["Point", "Method (ecg-diagnosis name)", "Bias (ms)", "Robust SD (ms)", "SD, trimmed (ms)", "Weight",
            "n (form)", "Fused SD (ms)"]
    lines = [("Per reference and point, each component method's error on its **training records** (method − "
              "reference, ms) as stored in the calibration: the bias (the median), the robust SD (1.4826 × MAD), "
              "the classical SD on the records within 3 robust SDs of the medians (the square root of the "
              "covariance's diagonal), the weight of the fusion (non-negative minimum variance), n (records where "
              "every method gives the point) with the form (covariance or diagonal), and the fused estimate's "
              "expected SD; the layout of ecg-diagnosis's Table 19 (docs/delineation-results/delineation_results.md). "
              "Training errors are in sample: they describe the fit, never the accuracy on new records. The shipped "
              "calibrations are read as shipped and never refitted here."), ""]
    tex = []
    for heading, path in paths:
        cal = json.loads(path.read_text())
        rel = report.rel(path, data.NEW)
        for ref, r in cal["references"].items():
            third = "; ".join(f"{w}: {v['config']} (tuning RMS {v['tune_rms_ms']:g} ms)"
                              for w, v in r.get("third_methods", {}).items())
            rows = calibration_rows(cal, ref)
            lines += [f"## {heading}: reference {ref}", "", (f"`{rel}`; training: {r.get('training')} ({r.get('n_records')} "
                      f"records). Third methods: {third}."), "", report.table(head, rows, [None] * len(head)), ""]
            tex += [[heading, ref] + x for x in rows]
    report.write_page(folder, name, "Training errors of the Bayesian fusion's calibrations",
                      lines + [f"LaTeX: [{tex_name(name)}]({tex_name(name)})."])
    write_tex(folder, tex_name(name), ["Calibration", "Reference"] + head, tex, "Calibration training errors")
    return ["### Calibration training errors", "", ("Each component method's training bias, robust SD, weight and "
            "the fused SD of the Bayesian fusion's calibrations (in sample; ecg-diagnosis Table 19's layout): "
            f"[{name}]({name})."), ""]


def interval_keys(keys):
    return [k for k in keys if k in INTERVALS]
