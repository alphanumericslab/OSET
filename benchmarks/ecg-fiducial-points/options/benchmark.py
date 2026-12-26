"""Options sensitivity: one documented option of ecg_delineate_12lead changed from its default at a time, each
variant paired against the fiducial source it modifies, on the validation lists of LUDB (across leads and lead by
lead), QTDB and PTB-XL (against GE 12SL).

    python -m benchmarks.ecg_fiducial_points.options [--variants all] [--datasets ludb,qtdb,ptbxl] [--workers N]
                                             [--limit N] [--no-cache] [--out DIR] [--allow-dirty]

The variants are the ``option_variants`` of config/methods.json: each names its option, its value and its base (the
fiducial_source whose points the option changes: per_beat_median for the average-beat delineator's rules, the
baseline and the global-point options; average for avg_kind; wavedet for wavedet_slr_leads). A variant differs from
its base by that one keyword only. The Bayesian fusion is never a base: with an explicit fiducial_source 'bayes',
ecg_delineate_12lead refuses (ParamError) every option here but wavedet_slr_leads, because the fusion's 'ours'
component was calibrated with the defaults.

Per dataset, point and variant: the paired record-bootstrap difference variant − base of the pooled RMS (ΔRMS, ms),
of the |robust bias| and of the robust SD, on the pairs both score (stats.paired; B and seed of
config/protocol.json), each with its 95 % interval, not adjusted for the number of comparisons.
Sensitivity is not a ranking: no value is bold; a ΔRMS whose interval excludes 0 is marked †. The references are the
cardiologists (LUDB, QTDB q1c) and GE 12SL (PTB-XL); the PTB-XL test list is never scored here. The data-use
label of each list is the one its split file states (config.data_use): the LUDB and QTDB lists were seen during
development, the PTB-XL validation list (fold 9 of the by-patient split) was not.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import sys
import time

import numpy as np

from benchmarks.common import archive, config, data, metadata, report, stats, style
from benchmarks.ecg_fiducial_points import framework, raw
from benchmarks.ecg_fiducial_points import methods as M
from benchmarks.ecg_fiducial_points.extras import write_tex
from benchmarks.ecg_fiducial_points.scoring import (
    INTERVALS,
    LABELS,
    Rows,
    ludb_rows,
    ptbxl_rows,
    qtdb_rows,
)

APP, BENCH = "ecg-fiducial-points", "options"
MODULE = "benchmarks.ecg_fiducial_points.options"
TITLE = "Delineation: options sensitivity (one option at a time, paired against its base)"
DATASETS = ("ludb", "qtdb", "ptbxl")
#: (table key, title, the database's sampling rate (Hz) of a failed record's empty output)
TABLES = (("ludb_across", "LUDB, across leads (cardiologists)"), ("ludb_lead", "LUDB, lead by lead (cardiologists)"),
          ("qtdb", "QTDB (first cardiologist, q1c)"), ("ptbxl", "PTB-XL (GE 12SL)"))
FS = {"ludb": 500.0, "qtdb": 250.0, "ptbxl": 500.0}   # Hz: the sampling rates of the three databases
POINTS = ("p_onset", "p_offset", "qrs_onset", "qrs_offset", "t_offset")
FIG_KEYS = tuple(INTERVALS)       # the intervals of the summary figure (every table scores them)
DAGGER = "†"
#: the short panel titles of the summary figure
PANEL = {"ludb_across": "LUDB, across leads", "ludb_lead": "LUDB, lead by lead", "qtdb": "QTDB (q1c)",
         "ptbxl": "PTB-XL (12SL)"}
FULL_PAGE = "options_full"
ECG_DIAGNOSIS_TABLE = ("ecg-diagnosis repository, docs/delineation-results/delineation_results.md, Table 1 (the "
                       "variant names of its delineation study; read-only, not part of this repository)")

#: {option: (the fiducial sources it changes, from the help of ecg_delineate_12lead and a check on two LUDB records,
#: the reason of the base)}
SOURCE_MAP = {
    "delineator_params: t_end_rule, p_reference, p_end_edge_rule, p_onset_edge_rule":
        ("per_beat_median and average (the average-beat delineator's rules); not wavedet or LSIM; bayes: refused",
         "per_beat_median, OSET's default source"),
    "avg_kind": ("average; per_beat_median (its template) and, on some records, wavedet; bayes: refused",
                 "average: the average beat is that source's own output"),
    "baseline_method": ("every source (it changes the signal); bayes: refused", "per_beat_median"),
    "global_points": ("per_beat_median, average, wavedet; bayes: refused", "per_beat_median"),
    "global_curve_leads": ("per_beat_median, average; not wavedet; bayes: refused", "per_beat_median"),
    "t_end_global": ("per_beat_median, wavedet (on some records); bayes: refused", "per_beat_median"),
    "wavedet_slr_leads": ("wavedet only; bayes accepts it, but it never reaches the fusion's components",
                          "wavedet"),
}

#: the variants of ecg-diagnosis's Table 1 this benchmark does not run, in two kinds
OSET_SETTING_NOT_LISTED = (
    "OSET settings outside this benchmark's option list (other keys of delineator_params, e.g. hg_shape, hg_fit, "
    "hg_segment, tan_baseline, t_end_fusion, p_bound_rule, p_slope_sides, curve_stat, or wavedet_params): the "
    "variants T_hann, T_tanhann, P_hann, P_tanhann, T_hg_nls, T_hg_res, T_hg_k2, T_hg_k4, T_tan_ref, T_tan_seg, "
    "T_tanhg*, T_tanpoly*, T_fuse5, P_hg*, P_slope2, P_tan*, P_search500, C_std8, C_std12, C_stdsig8, C_stdsig12 may "
    "be reachable through them; their equivalence is not checked and they are not run here")
NOT_AN_OSET_OPTION = (
    "Not reproduced (not an OSET option): the PiCA and NSCA lead combinations and the subspace curves (C_pica*, "
    "C_nsca*, C_nsub*, E_*_pica*, E_*_nsca*, E_*_nsub*), the sigmoid fits (T_sig*, P_sig), the Bazett-scaled windows "
    "(T_bazett, T_fuse3_bazett, C_pb_bazett, C_pb_fuse3_bazett), T_u150, T_rms, C_tedge_bound, C_hybrid, "
    "C_fuse_global, the other fusions (E_fuse_*), the tuned wavedet thresholds (E_wd_K*, E_wd_tuned, "
    "E_fuse_wd_tuned, E_fuse_wd_slr8: wavedet_params is an OSET option, the tuned values are not shipped). The "
    "fiducial sources themselves (A_perbeat, E_lsim, E_wavedet, C_bayes_12sl, C_bayes_card) are the methods of the "
    "other delineation benchmarks, not options")


def parser():
    ap = framework.parser(__doc__)
    ap.add_argument("--variants", default="all", help="comma-separated option variants (default all): "
                    + ", ".join(M.VARIANTS))
    ap.add_argument("--datasets", default=",".join(DATASETS), help="comma-separated datasets: "
                    + ", ".join(DATASETS))
    return ap


def variants(names):
    """The variant keys of a comma-separated list ('all': every one), in config order."""
    if not names or names == "all":
        return list(M.VARIANTS)
    want = [n.strip() for n in names.split(",") if n.strip()]
    bad = [n for n in want if n not in M.VARIANTS]
    if bad:
        raise SystemExit(f"unknown option variant(s) {bad}; known: {list(M.VARIANTS)}")
    return [v for v in M.VARIANTS if v in want]


def short(v):
    """'t_end_rule = zhang' of variant `v`."""
    s = M.VARIANTS[v]
    return f"{s['option']} = {s['value'] if s['value'] is not None else 'None'}"


def _empty(fs):
    return {"fs": fs, "windows": []}


def _scored(name, args):
    """(scored list, records) of split `name`, or (scored list, None) when its scores are withheld (a locked list,
    or not a validation list: the test lists are never scored here)."""
    sl, _ = framework.scored_and_tune(name, args)
    if sl["locked"] or sl["list"] != "validation":
        return sl, None
    return sl, [str(r) for r in sl["records"]]


def ludb_tables(methods, args):
    """{'ludb_across' | 'ludb_lead': (rows by method, records, scored list, failed)} on LUDB's validation list."""
    sl, recs = _scored("ludb", args)
    if recs is None:
        return {t: ({}, [], sl, {}) for t in ("ludb_across", "ludb_lead")}
    out = framework.raw_outputs("delin", "ludb", raw.ludb_record, recs, methods, args)
    across, lead, failed = {}, {}, {}
    for m in methods:
        a, ld = Rows(), Rows()
        for rec in recs:
            o = out[m][rec]
            if "error" in o:
                failed.setdefault(m, []).append(rec)
                o = dict(_empty(FS["ludb"]), failure=archive.failure_kind(o))
            ra, rl = ludb_rows(o, rec)
            a.extend(ra)
            ld.extend(rl)
        across[m], lead[m] = a.arrays(), ld.arrays()
    return {"ludb_across": (across, recs, sl, failed), "ludb_lead": (lead, recs, sl, failed)}


def qtdb_tables(methods, args):
    """{'qtdb': (rows by method, records, scored list, failed)} on QTDB's validation list, against q1c."""
    sl, recs = _scored("qtdb", args)
    if recs is None:
        return {"qtdb": ({}, [], sl, {})}
    out = framework.raw_outputs("delin", "qtdb", raw.qtdb_record, recs, methods, args)
    rows, failed = {}, {}
    for m in methods:
        r = Rows()
        for rec in recs:
            o = out[m][rec]
            if "error" in o:
                failed.setdefault(m, []).append(rec)
                o = dict(_empty(FS["qtdb"]), failure=archive.failure_kind(o))
            r.extend(qtdb_rows(o, rec, "q1c"))
        rows[m] = r.arrays()
    return {"qtdb": (rows, recs, sl, failed)}


def ptbxl_tables(methods, args):
    """{'ptbxl': (rows by method, records, scored list, failed)} on the validation list of the frozen by-patient
    split, against GE 12SL; the test list is never delineated."""
    sl, recs = _scored(config.ptbxl_split_name(), args)
    if recs is None:
        return {"ptbxl": ({}, [], sl, {})}
    out = framework.raw_outputs("delin", "ptbxl", raw.ptbxl_record, recs, methods, args)
    rows, failed = {}, {}
    for m in methods:
        r = Rows()
        for eid in recs:
            bad = archive.failure_kind(out[m][eid]) if "error" in out[m][eid] else False
            if bad:
                failed.setdefault(m, []).append(eid)
            r.extend(ptbxl_rows(out[m][eid], eid, bad))
        rows[m] = r.arrays()
    return {"ptbxl": (rows, recs, sl, failed)}


LOADERS = {"ludb": ludb_tables, "qtdb": qtdb_tables, "ptbxl": ptbxl_tables}
REQUIRES = {"ludb": ("ludb",), "qtdb": ("qtdb",), "ptbxl": ("ptbxl", "ptbxl_plus")}
#: the printed name of each dataset of --datasets
DATASET_NAMES = {"ludb": "LUDB", "qtdb": "QTDB", "ptbxl": "PTB-XL"}
#: the phrase of a split file's data-use label that says its records were seen during development
SEEN = "records seen during development"


def data_uses():
    """{dataset: the data-use label of its validation list}, read from the split files (config.data_use), so the
    report cannot state a use the split file does not."""
    names = {"ludb": "ludb", "qtdb": "qtdb", "ptbxl": config.ptbxl_split_name()}
    return {d: config.data_use(s, "validation") for d, s in names.items()}


def limits_data_use(dsets, use):
    """The Limitations sentence on the data use of the lists scored: which were seen during development and which
    were not, from the split files' labels (`use`: data_uses())."""
    seen = [DATASET_NAMES[d] for d in dsets if SEEN in use[d] and "not seen" not in use[d]]
    fresh = [DATASET_NAMES[d] for d in dsets if DATASET_NAMES[d] not in seen]
    parts = []
    if seen:
        parts.append(f"The {' and '.join(seen)} list{'s were' if len(seen) > 1 else ' was'} seen during development "
                     "(the defaults were chosen on records of these databases)")
    if fresh:
        parts.append(f"the {' and '.join(fresh)} validation list{'s were' if len(fresh) > 1 else ' was'} not, but the "
                     "defaults were chosen with results on other records of that database in view (the withdrawn "
                     "lists of PROTOCOL.md)")
    text = "; ".join(parts) + "."
    return text[0].upper() + text[1:]


def table_keys(rows):
    """The points and intervals present in a table's rows, in scoring order."""
    have = set()
    for a in rows.values():
        have |= {str(k) for k in np.unique(a["point"])}
    return [k for k in POINTS + tuple(INTERVALS) if k in have]


def compare(rows, recs, var):
    """({(variant, key): stats.paired}, {variant: True when its outputs repeat its base's}) of one table."""
    p = config.protocol()
    nb, seed = p["bootstrap"]["resamples"], p["bootstrap"]["seed"]
    keys = table_keys(rows)
    cells, same = {}, {}
    for v in var:
        b = M.VARIANTS[v]["base"]
        if v not in rows or b not in rows:
            continue
        same[v] = bool(framework.identical({b: rows[b], v: rows[v]}, [b, v], recs))
        for k in keys:
            cells[(v, k)] = stats.paired(framework.keyed(rows[b], k, recs), framework.keyed(rows[v], k, recs), nb,
                                         seed)
    return cells, same


def significant(c):
    """True when the 95 % interval of the ΔRMS of paired comparison `c` excludes 0 (either side; not adjusted for
    the number of comparisons)."""
    return stats.excludes_zero(c["d_rms_ci"])


def d_cell(d, c, mark=False):
    """'+1.2 [+0.3, +2.0]' (ms) with † when marked."""
    return framework.ci(d, c) + (f" {DAGGER}" if mark else "")


def headline_cell(cells, same, v, keys):
    """The headline cell of variant `v` in one table: the point with the largest |ΔRMS| (its interval, † when it
    excludes 0) and the count of points marked †; 'identical to the base' or '–'."""
    if v not in same:
        return "–"
    if same[v]:
        return "identical to the base"
    have = [(k, cells[(v, k)]) for k in keys if (v, k) in cells and np.isfinite(cells[(v, k)]["d_rms"])]
    if not have:
        return "–"
    sig = [k for k, c in have if significant(c)]
    # The largest change among the points marked †, else among all.
    pool = [(k, c) for k, c in have if k in sig] or have
    k, c = max(pool, key=lambda kc: abs(kc[1]["d_rms"]))
    return f"{LABELS[k]} {d_cell(c['d_rms'], c['d_rms_ci'], k in sig)}; {len(sig)} of {len(have)} points {DAGGER}"


def full_rows(cells, same, var, keys, rows, recs):
    """The appendix rows of one table: per variant and point, records, the base's RMS and the three paired
    differences with their intervals."""
    out = []
    for v in var:
        if same.get(v):
            out.append([short(v), "every point", "–", "–", "identical to the base", "–", "–"])
            continue
        for k in keys:
            c = cells.get((v, k))
            if c is None or not c["n"]:
                continue
            out.append([short(v), LABELS[k], c["records"], f"{c['rms_a']:.1f}",
                        d_cell(c["d_rms"], c["d_rms_ci"], significant(c)), framework.ci(c["d_rbias"], c["d_rbias_ci"]),
                        framework.ci(c["d_rsd"], c["d_rsd_ci"])])
    return out


FULL_HEADER = ["Variant", "Point", "Records", "Base RMS (ms)", "ΔRMS (ms) [95 % CI]", "Δ abs. robust bias (ms) [95 % CI]",
               "Δ robust SD (ms) [95 % CI]"]


def score_rows(tables, var):
    """scores.csv rows: one per table, variant and point."""
    out = []
    for t, (cells, same, *_rest) in tables.items():
        for (v, k), c in cells.items():
            out.append({"part": t, "method": v, "base": M.VARIANTS[v]["base"], "option": M.VARIANTS[v]["option"],
                        "value": M.VARIANTS[v]["value"], "point": k, "identical": same.get(v, False),
                        "pairs": c["n"], "records": c["records"], "rms_base": c["rms_a"], "rms_variant": c["rms_b"],
                        "d_rms": c["d_rms"], "d_rms_lo": c["d_rms_ci"][0], "d_rms_hi": c["d_rms_ci"][1],
                        "d_rbias": c["d_rbias"], "d_rbias_lo": c["d_rbias_ci"][0], "d_rbias_hi": c["d_rbias_ci"][1],
                        "d_rsd": c["d_rsd"], "d_rsd_lo": c["d_rsd_ci"][0], "d_rsd_hi": c["d_rsd_ci"][1],
                        "p": c["p"], "ci_excludes_zero": significant(c)})
    return out


def figure(tables, var, folder):
    """The summary forest plot: ΔRMS of the four intervals per variant, one panel per table; a filled marker: the
    interval excludes 0. Returns the markdown lines ([] when nothing is scored)."""
    panels = []
    for t, title in TABLES:
        if t not in tables or not tables[t][0]:
            continue
        cells = tables[t][0]
        vals = {}
        for i, v in enumerate(var):
            for j, k in enumerate(FIG_KEYS):
                c = cells.get((v, k))
                if c is not None:
                    vals[(i, j)] = (c["d_rms"], c["d_rms_ci"][0], c["d_rms_ci"][1], significant(c))
        panels.append((PANEL[t], vals))
    if not panels:
        return []
    fig = style.forest(panels, [short(v) for v in var], [LABELS[k] for k in FIG_KEYS],
                       "ΔRMS, variant − base (ms)", cols=2)
    _pdf, png = style.save(fig, folder / "figures", "options_forest")
    return [(f"**Figure 1.** ΔRMS (variant − base, ms) of PR, P duration, QRS duration and QT per option variant "
             f"(rows) and table (panels), with paired 95 % record-bootstrap intervals; a filled marker: the interval "
             f"excludes 0; a hollow one: it includes 0. ![options forest plot](figures/{png})"), ""]


def map_table(var):
    """The option → fiducial source table and the ecg-diagnosis names of the variants run."""
    rows = [[opt, src, base] for opt, (src, base) in SOURCE_MAP.items()]
    names = [[short(v), M.VARIANTS[v]["base"], ", ".join(M.VARIANTS[v]["ecg_diagnosis"]) or "none"] for v in var]
    return ["### Options, the fiducial sources they change, and the base", "",
            report.table(["Option", "Fiducial sources it changes", "Base here"], rows, [None] * 3), "",
            "### The variants and their ecg-diagnosis names", "",
            f"The names are those of the {ECG_DIAGNOSIS_TABLE}.", "",
            report.table(["Variant", "Base", "ecg-diagnosis Table 1"], names, [None] * 3), "",
            f"- {OSET_SETTING_NOT_LISTED}.", f"- {NOT_AN_OSET_OPTION}.", ""]


def headline(tables, var):
    """The leaderboard lines: the variants whose ΔRMS interval excludes 0 on a headline interval (QT, QRS duration),
    per table."""
    out = []
    for t, title in TABLES:
        if t not in tables or not tables[t][0]:
            continue
        cells = tables[t][0]
        hits = [f"{short(v)} ({LABELS[k]} {cells[(v, k)]['d_rms']:+.1f} ms)" for v in var for k in ("QRSdur", "QT")
                if (v, k) in cells and significant(cells[(v, k)])]
        out.append(f"{title}: ΔRMS of QRS duration or QT whose 95 % interval excludes 0: " + ("; ".join(hits) if hits else "none")
                   + ".")
    return out


def main(argv=None):
    args = parser().parse_args(argv)
    t0 = time.time()
    dsets = [d.strip() for d in args.datasets.split(",") if d.strip()]
    bad = [d for d in dsets if d not in DATASETS]
    if bad:
        raise SystemExit(f"unknown dataset(s) {bad}; known: {list(DATASETS)}")
    missing = {d: m for d in dsets for m in [next((data.require(db) for db in REQUIRES[d] if data.require(db)), "")]
               if m}
    for d, msg in missing.items():
        print(f"options: {d}: {msg}")
    dsets = [d for d in dsets if d not in missing]
    if not dsets:
        return None
    prov = metadata.require_clean(args.allow_dirty)
    var = variants(args.variants)
    for v in var:
        M.register(v)
    try:
        return _main(args, prov, var, dsets, t0)
    finally:
        for v in var:
            M.unregister(v)


#: (database, scenario condition, reference, time base) of each table (the archive's scenarios)
SCENARIOS = {"ludb_across": ("ludb", "across", "cardiologists (LUDB, across-lead extremes)", "beat"),
             "ludb_lead": ("ludb", "lead", "cardiologists (LUDB, same lead)", "beat"),
             "qtdb": ("qtdb", "q1c", "first cardiologist (QTDB q1c)", "beat"),
             "ptbxl": ("ptbxl", "12sl", "GE 12SL (PTB-XL+ fiducials)", "none")}


def archive_tables(loaded):
    """The per_beat and per_record tables of every scored table (benchmarks/common/archive.py), every variant and
    base. The variants' raw outputs are archived (raw/); their method_points and annotation files are not written
    (the per_beat rows hold every scored point)."""
    if not archive.recording():
        return
    from benchmarks.ecg_fiducial_points import export
    for t, (rows, recs, _, _) in loaded.items():
        if recs and t in SCENARIOS:
            db, cond, ref, tb = SCENARIOS[t]
            export.delineation(cond, db, rows, FS[db], reference=ref, time_base=tb)


def _main(args, prov, var, dsets, t0):
    bases = [b for b in M.METHODS if b in {M.VARIANTS[v]["base"] for v in var}]
    methods = bases + var
    loaded = {}
    for d in dsets:
        loaded.update(LOADERS[d](methods, args))
    archive_tables(loaded)
    tables, withheld = {}, []
    for t, title in TABLES:
        if t not in loaded:
            continue
        rows, recs, sl, failed = loaded[t]
        if not recs:
            withheld.append(f"{title}: scores withheld ({sl['disclosure']})")
            continue
        cells, same = compare(rows, recs, var)
        tables[t] = (cells, same, rows, recs, sl, failed)
    n_tests = sum(1 for t in tables for c in tables[t][0] if np.isfinite(tables[t][0][c]["p"]))
    folder = report.run_dir(APP, BENCH, args.out or None)
    # The headline table: one row per variant, one column per table (7 columns at most).
    present = [(t, title) for t, title in TABLES if t in tables]
    head_rows = [[short(v), M.VARIANTS[v]["base"]] + [headline_cell(tables[t][0], tables[t][1], v,
                                                                     table_keys(tables[t][2])) for t, _ in present]
                 for v in var]
    head_tab = report.table(["Variant", "Base"] + [title for _, title in present], head_rows,
                            [None] * (2 + len(present)))
    # The appendix page: the full tables, one section per table, each also as LaTeX.
    full = []
    for t, title in present:
        cells, same, rows, recs, sl, failed = tables[t]
        fr = full_rows(cells, same, var, table_keys(rows), rows, recs)
        full += [f"## {title}", "", (f"Records: {len(recs)} of the list `{sl['split']}` / {sl['list']} (data use: "
                 f"{sl['data_use']}). Failed records (all their points misses): "
                 + (", ".join(f"{M.label(m)} {len(f)}" for m, f in failed.items()) or "none") + "."), "",
                 report.table(FULL_HEADER, fr, [None] * len(FULL_HEADER)), ""]
        write_tex(folder, f"{FULL_PAGE}_{t}.tex", FULL_HEADER, fr, f"Options sensitivity, {title}: variant − base")
    report.write_page(folder, f"{FULL_PAGE}.md", f"{TITLE}: full tables", full)
    p = config.protocol()
    head = headline(tables, var)
    use = data_uses()
    ds_text = {"ludb": f"LUDB validation list (data use: {use['ludb']}), across leads and lead by lead, against the "
                       "cardiologists",
               "qtdb": f"QTDB validation list (data use: {use['qtdb']}), against the first cardiologist (q1c)",
               "ptbxl": (f"PTB-XL validation list of the frozen by-patient split `config/splits/"
                         f"{config.ptbxl_split_name()}.json` (data use: {use['ptbxl']}; the test list is never "
                         "scored here), against GE 12SL")}
    md = framework.header(TITLE, MODULE, prov, None)
    md += ["## Summary", "", (f"{len(var)} option variants of ecg_delineate_12lead, each paired against the fiducial "
           f"source it modifies, on {len(present)} tables. A cell gives the point with the largest |ΔRMS| (variant − "
           f"base, ms, paired 95 % record-bootstrap interval; {DAGGER} when the interval excludes 0) and how "
           f"many of the table's points are marked {DAGGER}; 'identical to the base': the option changes no scored "
           f"point of the table. Sensitivity, not ranking: nothing is bold."), "",
           head_tab, ""] + [f"- {w}" for w in withheld] + ([""] if withheld else [])
    md += ["## Data", ""] + [f"- {ds_text[d]}." for d in dsets] + ["", "## Methods", "", __doc__.split("\n\n")[2]
                                                                     .replace("\n", " "), ""]
    md += map_table(var)
    md += ["## Protocol", "", (f"Pairs: the (record, beat, lead, point) keys both the variant and its base score "
           f"within the pairing tolerance (framework.keyed). ΔRMS: pooled RMS of the variant − of the base; "
           f"Δ abs. robust bias: |median of the per-record medians| of the variant − of the base; Δ robust SD: 1.4826 × "
           f"MAD of the per-record medians, variant − base; 95 % intervals over the same resampled records (B = "
           f"{p['bootstrap']['resamples']}, seed {p['bootstrap']['seed']}). † marks a ΔRMS whose 95 % interval excludes "
           f"0. The intervals are not adjusted for the number of comparisons: of the {n_tests} ΔRMS of this report, "
           f"about {stats.expected_by_chance(n_tests):.0f} are expected to be marked by chance alone when no option "
           f"changes anything. A variant whose outputs equal "
           f"its base's on every scored row is reported as identical."), "",
           "## Results", "", f"Full tables (every point, the three differences with their intervals): "
           f"[{FULL_PAGE}.md]({FULL_PAGE}.md); LaTeX: " + ", ".join(f"[{t}]({FULL_PAGE}_{t}.tex)" for t, _ in present)
           + ".", "", "### Figures", ""] + figure(tables, var, folder)
    md += ["## Limitations", "", ("- One option at a time: interactions are not explored.\n- "
           + limits_data_use(dsets, use) + " A change here is a sensitivity, not a validated improvement.\n- The "
           "base is the option's own fiducial source, not the Bayesian fusion (which refuses these options).\n- The source map is from the help of ecg_delineate_12lead and a "
           "check on two LUDB records, not an exhaustive test."), "", "## References", ""]
    md += report.references(tuple(sorted({db for d in dsets for db in REQUIRES[d]}))) + ["", "## How to reproduce", ""]
    md += report.reproduce(MODULE, sys.argv[1:], time.time() - t0, dsets) + [""]
    meta = metadata.build(APP, BENCH, list(dsets), M.parameter_record(methods), None,
                          {"tables": {t: {"records": len(v[3]), "failed": v[5]} for t, v in tables.items()},
                           "variants": var})
    report.finish(APP, BENCH, folder, "\n".join(md), score_rows(tables, var), meta, TITLE, head,
                  "validation: " + "; ".join(f"{DATASET_NAMES[d]}: {use[d]}" for d in dsets))
    print("options: done", file=sys.stderr)
    return tables


if __name__ == "__main__":
    main()
