"""Rebuild the report text and the leaderboards of the OSET benchmarks from their stored results, without running
any benchmark: the labels, the bold marks, the Methods sections and the stated wording of the current generators
applied to each <application>/<benchmark>/results/LATEST/ (report.md, scores.csv, metadata.json).

    python -m benchmarks.run_all --report-only [--only name,name] [--out DIR]

Every number of a report comes from the run: the tables of report.md are kept cell by cell (labels renamed), and the
Methods section is rebuilt from config/methods.json with the run's method set and calibration hash (metadata.json).
The bold marks: a run of the current protocol_version keeps its own (set by the bold rule when it ran); in an older
run every bold mark is removed, since it was set by an earlier rule (the best printed value in version 1, an
adjusted test in version 2; benchmarks/PROTOCOL.md). Its leaderboard lines are kept, relabeled and without bold,
and the leaderboard withholds them until the run is repeated or replayed from its archive
(``run_all --from-archive``). The run's metadata (commit, date) is kept; the report says when its text
was regenerated. The figures are those of the run (they cannot be redrawn without the delineations) and keep the
labels of the run. ``verify`` checks that no number moved; a rebuild that fails it is not written. A benchmark whose
report is generated from a run archive and holds no stored text to relabel (``NOT_REBUILT``) is skipped and listed
with the reason.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import csv
import difflib
import importlib
import json
import re
from collections import Counter
from pathlib import Path

from benchmarks.common import config, metadata, report, stats

#: the labels of the runs before 2026-12-22 (method key -> label), renamed to those of config/methods.json; the labels
#: of 2026-12-22 to 2026-12-23 are in PREVIOUS_LABELS
OLD_LABELS = {
    "delineators": {"bayes": "Bayesian fusion, 12SL-trained", "per_beat_median": "Per-beat median (ours)",
                    "average": "Average beat", "wavedet": "wavedet (ecg-kit port, in the pipeline)", "lsim": "LSIM"},
    "peak_detectors": {"pipeline": "ecg_delineate_12lead R peaks", "likelihood": "peak_det_likelihood, ENV (default)",
                       "likelihood_eig": "peak_det_likelihood, EIG",
                       "likelihood_eig_env_k1": "peak_det_likelihood, EIG-ENV, k = 1",
                       "likelihood_eig_env_k2": "peak_det_likelihood, EIG-ENV, k = 2",
                       "likelihood_eig_env_k3": "peak_det_likelihood, EIG-ENV, k = 3",
                       "likelihood_lead_ii": "peak_det_likelihood, lead II alone (reference-offset check)",
                       "modified_pan_tompkins": "peak_det_modified_pan_tompkins",
                       "modified_pan_tompkins_no_refractory": "modified Pan-Tompkins without refractory (pre-2026)"},
    "wavedet_variants": {"faithful_raw": "wavedet, faithful, raw signal (as in the paper)",
                         "faithful": "wavedet, faithful, after the median baseline removal",
                         "port": "wavedet, port defaults (with fixes), after the median baseline removal"},
}
#: the labels of the runs of 2026-12-22 to 2026-12-23 (already ending in " (OSET)"), renamed to those of
#: config/methods.json (protocol_version 2: the wavedet reimplementation wording)
PREVIOUS_LABELS = {
    "delineators": {"wavedet": "wavedet, ecg-kit port (OSET)"},
    "wavedet_variants": {"faithful_raw": "wavedet faithful, raw signal as in the paper (OSET)",
                         "faithful": "wavedet faithful, median baseline removed (OSET)",
                         "port": "wavedet port defaults with fixes, median baseline removed (OSET)"},
}
#: per benchmark: (old label, new label) renamed in that benchmark's reports only (a label shared with other
#: benchmarks there names another method)
BENCH_LABELS = {"features_fusion": (("Per-beat median (OSET)",
                                     "Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET)"),)}
#: old labels renamed only inside table cells (in prose the same words are not labels)
TABLE_ONLY = ("Average beat", "LSIM", "peak_det_modified_pan_tompkins")
#: the 'ours' text of the runs before 2026-12-22 and its replacement (the current generators' text)
PROSE = (
    ("**Comparisons.** The paired comparisons with ours join",
     "**Comparisons.** The paired comparisons with the OSET default, Per-beat median (OSET), join"),
    ("Paired with ours (joined on the keys; ΔRMS = RMS(method) − RMS(ours) over the common pairs, record bootstrap): ",
     ("Paired with the OSET default, Per-beat median (OSET), joined on the keys (ΔRMS = RMS(method) − RMS(default) "
      "over the common pairs, record bootstrap): ")),
    ("Methods that keep ours' lead points", "Methods that keep the lead points of Per-beat median (OSET)"),
    ("score close to ours", "score close to it"),
    ("the search limits of our delineator for every method",
     "the search limits of ecg_delineate_avg_beat for every method"),
    ("gives our methods' global two-lead points", "gives the OSET methods' global two-lead points"),
    ("Ours: global two-lead points on every record", "OSET methods: global two-lead points on every record"),
    ("and the median relative to ours. The median and the mean",
     "and the median relative to the OSET default, Per-beat median (OSET). The median and the mean"),
    ("'Ours' (no fusion) is given for context", "Per-beat median (OSET) (no fusion) is given for context"),
    ("  points; ours is given per point.", "  points; here P+ is given per point."),
    ("Ours: the pooled group of this report", "OSET detectors: the pooled group of this report"),
    ("false detections of peak_det_modified_pan_tompkins (", "false detections of Modified Pan-Tompkins (OSET) ("),
    # protocol_version 2 (review findings (d) and the data-use statements): a protocol switch that no longer exists,
    # and claims of untrained methods that the development history contradicts
    (", qtdb_strata_split = all_records_flagged", ""),
    ("Each record is delineated once as a 12-lead record. None of the methods was trained on LUDB.",
     ("Each record is delineated once as a 12-lead record. Data use: LUDB has no unseen test data; every record "
      "was seen during development, so every score here is validation (records seen during development).")),
    ("and ends marked lead by lead. No R-peak detector was tuned on LUDB.",
     ("and ends marked lead by lead. Data use: every record was seen during the development of the pipeline "
      "(validation, records seen during development).")),
    ("  No R-peak detector was tuned on LUDB.", ""),
    ("wavedet, ecg-kit port", "wavedet reimplementation"),
)
#: module and path names of the layout before protocol_version 2, renamed everywhere (code blocks included), so the
#: commands of a stored report run in the current layout
RENAMES = (("benchmarks.delineation.", "benchmarks.ecg_fiducial_points."),
           ("benchmarks.peak_detection.", "benchmarks.ecg_r_peak_detection."),
           ("benchmarks/delineation/", "benchmarks/ecg-fiducial-points/"),
           ("benchmarks/peak_detection/", "benchmarks/ecg-r-peak-detection/"))
#: table header cells renamed (the current generators' headers)
HEADERS = {"Ours only": "Default only", "× ours": "× Per-beat median (OSET)",
           "RMS fused points": "RMS, Fused points (OSET)", "RMS fused features": "RMS, Fused features (OSET)",
           "RMS ours": "RMS, Per-beat median (OSET)",
           "Misses (points / features / ours)": "Misses (fused points / fused features / per-beat median)"}
#: scores.csv columns renamed (the current generators' columns); the values are kept byte for byte
COLUMNS = {"d_rms_vs_ours": "d_rms_vs_default", "relative_to_ours": "relative_to_default",
           "n_ours": "n_per_beat_median", "rms_ours": "rms_per_beat_median",
           "rms_fused_points_on_ours": "rms_fused_points_on_per_beat_median", "miss_ours": "miss_per_beat_median"}
#: the method keys renamed in metadata.json
KEYS = {"ours": "per_beat_median"}


def _num(v):
    """A CSV value: int, float or the string itself."""
    for f in (int, float):
        try:
            return f(v)
        except ValueError:
            pass
    return v


def read_scores(path):
    """The rows of scores.csv as dicts, numbers converted (an empty cell is None)."""
    with open(path, newline="") as f:
        return [{k: (None if v == "" else _num(v)) for k, v in r.items()} for r in csv.DictReader(f)]


def new_labels():
    """{group: {key: label}} of config/methods.json."""
    mj = config.methods()
    return {g: {m["key"]: m["label"] for m in mj[g]} for g in OLD_LABELS}


#: the applications whose labels were never renamed (their runs postdate every rename): no relabeling; their
#: benchmarks are keyed "<application>/<benchmark>" here (a benchmark name, e.g. ptbxl_12sl, can recur across
#: applications)
OWN_LABEL_APPS = ("ecg-st-level", "ecg-12lead-measurements")


def label_map(bench=None):
    """[(old label, new label)], longest first (with the renames of benchmark `bench`; none for a benchmark of
    OWN_LABEL_APPS, keyed "<application>/<benchmark>")."""
    if bench and "/" in bench:
        return []
    new = new_labels()
    pairs = [(old, new[g][k]) for src in (OLD_LABELS, PREVIOUS_LABELS) for g, d in src.items() for k, old in d.items()]
    pairs += list(BENCH_LABELS.get(bench, ()))
    return sorted(pairs, key=lambda p: -len(p[0]))


def _relabel(text, pairs):
    """`text` with every old label of `pairs` renamed (whole label only; a label already renamed is kept)."""
    if not pairs:
        return text
    olds = {o: n for o, n in pairs}
    pat = re.compile(r"(?<![\w-])(" + "|".join(re.escape(o) for o, _ in pairs) + r")(?![\w-])(?! \(OSET\))"
                     r"(?!, delineator t_end_rule)")
    return pat.sub(lambda m: olds[m.group(1)], text)


def _cells(line):
    return [c.strip() for c in line.strip()[1:-1].split("|")]


def _row(cells):
    return "| " + " | ".join(cells) + " |"


def _sections(lines):
    """[(heading or None, [lines])] split at the '## ' headings."""
    out = [(None, [])]
    for ln in lines:
        if ln.startswith("## "):
            out.append((ln, [ln]))
        else:
            out[-1][1].append(ln)
    return out


def transform(md, head, methods_lines, regen, bench=None, strip_bold=False):
    """The report text of `md` with the current labels, Methods section (`methods_lines`, from '## Methods'), summary
    lines (`head`) and the regeneration line `regen` after the run-record line; `strip_bold`: every bold mark removed
    (a run older than protocol_version 2)."""
    pairs = label_map(bench)
    prose_pairs = [p for p in pairs if p[0] not in TABLE_ONLY]
    lines = md.rstrip("\n").split("\n")
    out = []
    secs = _sections(lines)
    has_methods = any(h == "## Methods" for h, _ in secs)
    for h, body in secs:
        if h == "## Methods":
            out += methods_lines
            continue
        if h == "## Results" and not has_methods:
            out += methods_lines
        if h == "## Summary":
            body = _summary(body, head)
        out += _body(body, pairs, prose_pairs, strip_bold)
    # The regeneration line after the run-record paragraph (the first paragraph after the title); the line of an
    # earlier rebuild is replaced, so a rebuild of a rebuilt report changes nothing.
    j = next((j for j, ln in enumerate(out) if ln.startswith("Report text regenerated on")), None)
    if j is not None:
        del out[j - 1 if j and not out[j - 1] else j:j + 1]
    i = next(i for i, ln in enumerate(out) if ln.startswith("OSET "))
    out[i + 1:i + 1] = ["", regen]
    return "\n".join(out).rstrip() + "\n"


def _summary(body, head):
    """The summary section with its leaderboard lines replaced by `head` (bullets, or the timing line); a summary
    whose leaderboard lines are tables (protocol_version 2) is kept."""
    if any(ln.startswith("|") for ln in body):
        return body
    bullets = [i for i, ln in enumerate(body) if ln.startswith("- ")]
    if bullets:
        return body[:bullets[0]] + [h if h.startswith("- ") else f"- {h}" for h in head] + body[bullets[-1] + 1:]
    return [head[0] if ln.startswith("Fastest:") and head else ln for ln in body]


def _body(body, pairs, prose_pairs, strip_bold=False):
    out, i = [], 0
    in_code = False
    while i < len(body):
        ln = body[i]
        for a, b in RENAMES:
            ln = ln.replace(a, b)
        if ln.startswith("```"):
            in_code = not in_code
        if not in_code and ln.startswith("|") and i + 1 < len(body) and body[i + 1].startswith("|---"):
            j = i + 2
            while j < len(body) and body[j].startswith("|"):
                j += 1
            header = [HEADERS.get(c, _relabel(c, pairs)) for c in _cells(ln)]
            rows = [[_relabel(c, pairs) for c in _cells(r)] for r in body[i + 2:j]]
            if strip_bold:
                rows = [[report.strip_bold(c) for c in r] for r in rows]
            out += [_row(header), body[i + 1]] + [_row(r) for r in rows]
            i = j
            continue
        if not in_code:
            for a, b in PROSE:
                ln = ln.replace(a, b)
            ln = _relabel(ln, prose_pairs)
        out.append(ln)
        i += 1
    return out


def _numbers(text):
    return re.findall(r"(?<![\w.])[-+]?\d+(?:\.\d+)?", text)


def _strip(md, pairs):
    """The numbers of a report's tables and prose, labels, bold, the Methods and Summary sections and the
    regeneration line left out: what must not move."""
    keep = []
    for h, body in _sections(md.rstrip("\n").split("\n")):
        if h in ("## Methods", "## Summary"):
            continue
        for ln in body:
            if ln.startswith("Report text regenerated on"):
                continue
            ln = ln.replace("**", "")
            for a, b in RENAMES:
                ln = ln.replace(a, b)
            for o, n in pairs:
                ln = ln.replace(n, "<m>")
            for o, n in pairs:
                ln = ln.replace(o, "<m>")
            for a, b in PROSE:
                ln = ln.replace(b, "<p>").replace(a, "<p>")
            keep.append(ln)
    return _numbers("\n".join(keep))


def verify(old_md, new_md, old_head, new_head, bench=None):
    """Raise when a number of the report or of its leaderboard lines moved: the numbers of every table and paragraph
    (Methods and Summary aside) are the same, in the same order, and every number of the old leaderboard lines is in
    the new ones."""
    pairs = label_map(bench) + [(k, v) for k, v in HEADERS.items()]
    a, b = _strip(old_md, pairs), _strip(new_md, pairs)
    if a != b:
        k = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
        raise ValueError(f"numbers moved at #{k}: {a[k - 3:k + 3]} -> {b[k - 3:k + 3]} ({len(a)} vs {len(b)})")
    lab = {n for _, n in label_map(bench)}
    strip = lambda h: Counter(x for x in _numbers(_relabel(" ".join(h), label_map(bench)).replace("**", ""))
                              if not any(x in n for n in lab))
    # Counted per line when the lines pair up (one per key), so a number that moved but also appears in another
    # line (e.g. Se 95.8 -> 95.9 next to another 95.8) is still caught.
    pairs_h = list(zip(old_head, new_head)) if len(old_head) == len(new_head) else [(old_head, new_head)]
    lost = []
    for o, n in pairs_h:
        o, n = ([o], [n]) if isinstance(o, str) else (o, n)
        lost += list((strip(o) - strip(n)).elements())
    if lost:
        raise ValueError(f"leaderboard numbers lost: {lost}")


def _methods_keys(md, group):
    """The method keys listed in the Methods table of a stored report (its first column; old or new labels)."""
    olds = {v: k for k, v in OLD_LABELS[group].items()}
    news = {v: k for k, v in new_labels()[group].items()}
    sec = next((b for h, b in _sections(md.split("\n")) if h == "## Methods"), [])
    out = []
    for ln in sec:
        if ln.startswith("|") and not ln.startswith("|---"):
            c = _cells(ln)[0]
            if c in olds or c in news:
                out.append(olds.get(c) or news[c])
    return out


#: {application: why its reports are not rebuilt here}
NOT_REBUILT = {
    "ecg-wavedet-variants": ("its report is written from a run archive by "
                             "benchmarks.ecg_wavedet_variants.implementations (run_all --from-archive RUN_DIR "
                             "regenerates it); it has no Methods section or labels of the method registry to rebuild"),
}


class Skipped(Exception):
    """A stored report that --report-only does not rebuild, by design (the message is the reason)."""


def lines_changed(old_md, new_md):
    """The number of lines a rebuild changed: inserted, deleted or replaced lines of the aligned texts (difflib), so
    one inserted line counts once and does not shift every line after it."""
    sm = difflib.SequenceMatcher(None, old_md.split("\n"), new_md.split("\n"), autojunk=False)
    return sum(max(i2 - i1, j2 - j1) for tag, i1, i2, j1, j2 in sm.get_opcodes() if tag != "equal")


def build(app, bench, meta, md, folder):
    """(leaderboard lines, Methods section lines) of a stored run: the run's own leaderboard lines (relabeled and
    without bold for a run older than protocol_version 2), and the Methods section of the current generators."""
    from benchmarks.ecg_fiducial_points import framework
    from benchmarks.ecg_fiducial_points import methods as M
    from benchmarks.ecg_fiducial_points.features_fusion import benchmark as ff
    from benchmarks.ecg_fiducial_points.ludb_crossfit import benchmark as lc
    from benchmarks.ecg_fiducial_points.ptbxl_12sl import benchmark as px
    from benchmarks.ecg_fiducial_points.wavedet_martinez import benchmark as wm
    from benchmarks.ecg_r_peak_detection import detectors as D
    old = list(meta.get("headline", []))
    head = old if meta.get("protocol_version", 1) >= report.PROTOCOL_VERSION else [
        report.strip_bold(_relabel(h, label_map(bench))) for h in old]
    if app == "ecg-r-peak-detection":
        return head, ["## Methods", "", D.methods_table(_methods_keys(md, "peak_detectors"), folder), ""]
    if app in ("ecg-st-level", "ecg-12lead-measurements"):
        # the section's own Methods section (its module's methods_section)
        mod = importlib.import_module(report.module(app, bench) + ".benchmark")
        return head, mod.methods_section(folder)
    if bench == "wavedet_martinez":
        mm = meta.get("methods") or {}
        return head, wm.methods_section(folder, [k for k in (mm.get("external") or {}) if k in wm.EXTERNAL_SPECS],
                                        mm.get("skipped") or {})
    if bench == "features_fusion":
        return head, ff.methods_section(folder)
    if bench == "ludb_crossfit":
        lc.register()
        keys = list(lc.SPECS)
    else:
        # the methods of the run's parameter record (the external ones and the 12SL refit included), else the
        # labels of its Methods table (a run older than the parameter record)
        keys = list((meta.get("methods") or {}).get("methods") or {}) or _methods_keys(md, "delineators")
    cal = (meta.get("methods", {}).get("methods", {}).get("bayes", {}).get("calibration") or {}).get("sha256")
    note = px.IN_SAMPLE_NOTE if bench == "ptbxl_12sl" else ""
    if bench == "ptbxl_12sl" and px.REFIT in keys:
        px.register_refit()
    framework.SKIPPED.clear()
    framework.SKIPPED.update(meta.get("skipped_external") or {})
    try:
        keys = [k for k in keys if k in M.METHODS]
        return head, ["## Methods", "", framework.methods_table(keys, folder, note, cal[:12] if cal else None), ""]
    finally:
        framework.SKIPPED.clear()
        px.unregister_refit()


def _rename_columns(path):
    """scores.csv with its header renamed (COLUMNS); the data lines are kept byte for byte."""
    text = path.read_text()
    first, rest = text.split("\n", 1)
    cols = next(csv.reader([first]))
    new = [COLUMNS.get(c, c) for c in cols]
    if new != cols:
        path.write_text(",".join(new) + "\n" + rest)


def _relabel_meta(meta, head, today):
    """metadata.json with the current labels and leaderboard lines, and the date of the regeneration; the run's own
    fields (commit, date, environment, parameters) are kept."""
    labels = {k: v for g in new_labels().values() for k, v in g.items()}
    fn = {m["key"]: m for g in ("delineators", "peak_detectors") for m in config.methods()[g]}
    ms = meta.get("methods")
    if isinstance(ms, dict) and isinstance(ms.get("methods"), dict):
        for k, rec in ms["methods"].items():
            rec["label"] = labels.get(k, rec.get("label"))
            if k in fn and fn[k].get("points_by"):
                rec["points_by"] = fn[k]["points_by"]
    elif isinstance(ms, dict) and isinstance(ms.get("variants"), dict):
        ms["variants"] = {k: new_labels()["wavedet_variants"].get(k, v) for k, v in ms["variants"].items()}
    elif isinstance(ms, dict):
        for k, rec in ms.items():
            if isinstance(rec, dict) and "label" in rec:
                rec["label"] = labels.get(k, rec["label"])
    elif isinstance(ms, list):
        meta["methods"] = [KEYS.get(k, k) for k in ms]
    meta["headline"] = head
    meta["report_text_regenerated"] = {"date": today, "note": ("labels, wording, bold marks and Methods only; numbers "
                                                               "from the run")}
    return meta


def rebuild(folder, today=None, write=True):
    """Rebuild one LATEST folder; returns (benchmark, number of lines changed). Raises Skipped for an application
    of NOT_REBUILT."""
    folder = Path(folder)
    # <application>/<benchmark>/results/LATEST
    app, bench = folder.parents[2].name, folder.parents[1].name
    if app in NOT_REBUILT:
        raise Skipped(NOT_REBUILT[app])
    meta = json.loads((folder / "metadata.json").read_text())
    old_md = (folder / "report.md").read_text()
    old_head = list(meta.get("headline", []))
    today = today or metadata.today()
    head, methods_lines = build(app, bench, meta, old_md, folder)
    old_run = meta.get("protocol_version", 1) < report.PROTOCOL_VERSION
    regen = (f"Report text regenerated on {today} (labels and wording only; numbers from the run of {meta['date']})"
             + ("; the figures are those of the run and keep its method labels" if "figures/" in old_md else "")
             + (f". This run predates protocol_version {report.PROTOCOL_VERSION}: its bold marks (set by an earlier "
                "rule) are removed, and its leaderboard entry is withheld until it is rerun or replayed."
                if old_run else "."))
    key = f"{app}/{bench}" if app in OWN_LABEL_APPS else bench
    new_md = transform(old_md, head, methods_lines, regen, key, old_run)
    verify(old_md, new_md, old_head, head, key)
    if write:
        _rename_columns(folder / "scores.csv")
        (folder / "report.md").write_text(report.define_unig(stats.unsigned_zero(new_md)))
        metadata.write(folder / "metadata.json", _relabel_meta(meta, head, today))
    return bench, lines_changed(old_md, new_md)


def main(only=(), root=None):
    """Rebuild every stored report (or the modules named in `only`, e.g. 'ecg_fiducial_points.qtdb'), then the
    leaderboards; a report whose numbers would move is left as it is and listed."""
    root = Path(root or report.RESULTS)
    done, failed, skipped = [], [], []
    for app, b, f in report.latest_runs(root):
        if only and report.module(app, b).split(".", 1)[1] not in only:
            continue
        try:
            done.append(rebuild(f))
        except Skipped as e:
            skipped.append((f"{app}.{b}", str(e)))
        except Exception as e:      # noqa: BLE001 - a report that cannot be rebuilt is left and listed
            failed.append((f"{app}.{b}", repr(e)))
    report.write_leaderboards(root)
    for b, n in done:
        print(f"report-only: {b}: {n} lines changed")
    for b, e in skipped:
        print(f"report-only: {b}: skipped ({e})")
    for b, e in failed:
        print(f"report-only: {b}: NOT rebuilt ({e})")
    return done, failed
