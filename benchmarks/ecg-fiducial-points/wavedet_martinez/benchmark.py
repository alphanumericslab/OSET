"""A literature check: OSET's wavedet reimplementation run with the protocol of Martinez et al. 2004 on QTDB,
compared with their table.

OSET's wavedet code is a reimplementation for OSET inspired by the ecg-kit code and the authors' published papers; it
is not the reference design and not a reference implementation of wavedet, and its scores are not those of
wavedet.

    python -m benchmarks.ecg_fiducial_points.wavedet_martinez [--workers N] [--limit N] [--no-cache] [--out DIR]
                                                      [--allow-dirty]

Protocol (Martinez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG delineator: evaluation on
standard databases. IEEE Trans Biomed Eng 2004;51(4):570-581, section IV):
- Records and beats: every QTDB record with q1c and every beat q1c labels (3623), not a split: this is a check of the
  implementation against a published result, not a ranking.
- Delineator: oset.ecg.delineation.ecg_delineate_wavedet, single lead, beat by beat over the whole record, on each of
  the two leads; variants 'faithful_raw' (the ecg-kit behaviour, params.faithful, on the signal as recorded),
  'faithful' (the same after the benchmark's median baseline removal) and 'port' (the reimplementation's defaults
  with the OSET corrections, after the baseline removal).
  The R peaks are given (the record's reference beat annotations), since wavedet's QRS detector is not
  reimplemented. Beside them, the original ecg-kit 1.0 wavedet (MATLAB; benchmarks/common/external), run the same
  way (single lead, every lead, the same reference R peaks), on the signal as recorded and after the same baseline
  removal: compared methods, never references; skipped with a message when ECGKIT_ROOT or MATLAB is missing.
- Matching: each q1c beat to a given R peak one to one within beat_match_ms; per point and beat, the channel with
  less error (the lead with the smaller absolute error), as in the paper (section II-E).
- Statistics, the paper's convention (section II-E): error = automatic − cardiologist; m the mean of the errors over
  every paired annotation (no pairing tolerance), s the average over records of the within-record SD; the pooled SD
  beside it (each with its record-bootstrap interval); for the better lead and for each lead alone. Se: the share of annotations the delineator gives a value
  for; P+: the share of its values that have an annotation. The Se within the protocol's pairing tolerance and the
  count of pairs beyond it are reported beside. Percentile intervals of the record bootstrap.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import sys

import numpy as np

from benchmarks.common import (
    archive,
    config,
    data,
    matching,
    metadata,
    models,
    report,
    stats,
    style,
)
from benchmarks.common.external import records as external
from benchmarks.ecg_fiducial_points import framework, raw
from benchmarks.ecg_fiducial_points import methods as M
from benchmarks.ecg_fiducial_points.literature import (
    CSE_REF,
    MARTINEZ_2004,
    MARTINEZ_2004_ANNOTATIONS,
    MARTINEZ_2004_PPV,
    MARTINEZ_2004_REF,
    MARTINEZ_2004_SE,
)
from benchmarks.ecg_fiducial_points.qtdb.benchmark import QTDB_FS
from benchmarks.ecg_fiducial_points.scoring import FIDS, LABELS, Rows, qtdb_reference

MODULE = "benchmarks.ecg_fiducial_points.wavedet_martinez"
TITLE = "Delineation: wavedet against Martinez et al. 2004 on QTDB (literature check)"
#: variant -> its entry of config/methods.json (wavedet_variants: label, function, kwargs, baseline_removal); the
#: call is benchmarks.ecg_fiducial_points.raw.qtdb_wavedet
SPECS = {v["key"]: v for v in config.methods()["wavedet_variants"]}
#: the external ecg-kit methods scored beside the variants (config/methods.json, external_delineators), each paired
#: with the variant of the same input (the signal as recorded; the median baseline removed)
ECGKIT = {"ecgkit_wavedet": "faithful_raw", "ecgkit_wavedet_baseline": "faithful"}
EXTERNAL_SPECS = {m["key"]: m for m in config.methods()["external_delineators"] if m["key"] in ECGKIT}
VARIANTS = {k: v["label"] for k, v in SPECS.items()}
REPRODUCING = "faithful_raw"    # the variant compared with the paper: the ecg-kit behaviour on the signal as recorded
LEADS = ("best", "lead 1", "lead 2")
LEAD_LABEL = {"best": "best of two", "lead 1": "lead 1", "lead 2": "lead 2"}
MARTINEZ = MARTINEZ_2004
PAPER_TOL = np.inf              # ms: the paper's m and s use every paired annotation (no pairing tolerance)
WAVE = {"p_onset": "P", "p_peak": "P", "p_offset": "P", "qrs_onset": "QRS", "qrs_offset": "QRS", "t_peak": "T",
        "t_offset": "T"}
LIMITS = """- The R peaks are the database's beat annotations, not wavedet's own detector (not ported): the detection
  stage of the paper is not reproduced, so missed beats are only those the given R peaks lack.
- Best of two picks the lead with the reference ("we chose for each point the channel with less error",
  section II-E, p. 575): an oracle, so it is optimistic; the single-lead columns are the honest view of one lead.
- The paper's values are those of its Table III (checked against Table III). Its P+ is the smallest over a wave's
  points; here P+ is given per point.
- The paper's own detector finds the beats; here the R peaks are given, so Se and P+ measure the delineation of the
  given beats only.
- The P points are earlier than the paper's on both leads, with or without the baseline removal (variants
  `faithful_raw` and `faithful`), so the median baseline is not the cause. The shift is a tail of whole records: on a
  few records (sel853, sele0411, sele0122, sel42, sele0110, sele0405 on lead 1) wavedet places the P wave 40 to
  140 ms early on most beats, while the beats within ±40 ms of q1c have a mean P onset error near 0 ms. The P offset
  is also early by about two samples in the core (median −8 ms). The scale delays of the reimplementation match ecg-kit's
  `wavedet_3D.m`; why those records fail is open.
- The QRS onset is unbiased here (m about −0.4 ms) where the paper reports +4.6 ms; the difference exceeds s_CSE and
  its cause is open.
- The comparison with Table III is tested (python/tests/test_benchmarks_smoke.py, slow): |m − m_paper| and
  |s − s_paper| within one s_CSE, per point with a CSE tolerance (10 checks). On the stored run, 6 of the 10 are
  within one s_CSE (P end s, QRS onset s, QRS end m and s, T end m and s) and 4 are not (P onset m and s, P end m,
  QRS onset m); those 4 are strict expected failures. The P and T peaks have no CSE tolerance and are not checked.
  The reimplementation therefore does not reproduce Table III as a whole."""


def rows_of(o, rec):
    """Rows of one record: per q1c beat and point, the error in each lead ('lead 1', 'lead 2') and the better of the
    two ('best'); a point wavedet gives where q1c marks none is a row without a reference (a false detection)."""
    rows = Rows()
    ref = qtdb_reference(rec, "q1c")
    fs = o["fs"]
    ms = 1000.0 / fs
    pairs, _, _ = matching.match([b["r"] for b in ref], o["r"], config.protocol()["beat_match_ms"] * fs / 1000.0)
    m = dict(pairs)
    for i, b in enumerate(ref):
        j = m.get(i)
        for k in FIDS:
            if k not in b:
                # A value where q1c marks no such point is a false detection (the paper's P+); its error is undefined.
                if j is not None:
                    has = [bool(ld) and ld[k][j] is not None for ld in o["leads"]]
                    for li, h in enumerate(has):
                        rows.add(rec, b["r"], f"lead {li + 1}", k, b["stratum"], np.nan, 0.0 if h else np.nan, True, -1)
                    rows.add(rec, b["r"], "best", k, b["stratum"], np.nan, 0.0 if any(has) else np.nan, True, -1)
                continue
            vals = []
            for li, ld in enumerate(o["leads"]):
                v = ld[k][j] if (ld and j is not None) else None
                e = (v - b[k]) * ms if v is not None else np.nan
                rows.add(rec, b["r"], f"lead {li + 1}", k, b["stratum"], 0.0, e, j is not None, -1)
                vals.append(e)
            fin = [e for e in vals if np.isfinite(e)]
            # The paper scores each point on the lead with the smaller error.
            best = min(fin, key=abs) if fin else np.nan
            rows.add(rec, b["r"], "best", k, b["stratum"], 0.0, best, j is not None, -1)
    return rows


def lead_rows(a, lead):
    """The rows of one lead ('lead 1', 'lead 2' or 'best')."""
    s = a["lead"] == lead
    return {c: v[s] for c, v in a.items()}


def cell(r):
    """'m ± s' of one point_eval, s the mean within-record SD (the paper's statistic)."""
    e = r["err"]
    if not e:
        return "–"
    return f"{e['mean']:+.1f} ± {e['mean_within_sd']:.1f}"


def headline(scores):
    """The leaderboard lines from the rows of scores.csv: m and s of the variant compared with the paper (better
    lead), each with its record-bootstrap interval, beside the paper's. Not bold: a signed bias against a published
    value ranks nothing."""
    out = []
    for k in ("p_onset", "qrs_onset", "t_offset"):
        r = next((x for x in scores if x["variant"] == REPRODUCING and x["lead"] == "best" and x["point"] == k), None)
        if r is not None and isinstance(r.get("err_mean"), float):
            def lo(st, r=r):
                sign = "+" if st == "mean" else ""  # a bias carries a sign, an SD does not
                return (f"[{r.get(f'err_{st}_ci_lo', float('nan')):{sign}.1f}, "
                        f"{r.get(f'err_{st}_ci_hi', float('nan')):{sign}.1f}]")
            out.append(f"{LABELS[k]}, {VARIANTS[REPRODUCING]} (`{REPRODUCING}`): m {r['err_mean']:+.1f} "
                       f"{lo('mean')} ms, s {r['err_mean_within_sd']:.1f} {lo('mean_within_sd')} ms, pooled SD "
                       f"{r['err_sd']:.1f} {lo('sd')} ms (Martinez et al. 2004: {MARTINEZ[k][0]:+.1f} ± "
                       f"{MARTINEZ[k][1]:.1f}); {r['err_records']} records / {r['err_n']} pairs")
    return out


def agreement(raws, a, b, recs):
    """{point: (identical marks, compared marks, mean |difference| in samples over the marks both give)} of the
    per-lead marks of methods `a` and `b` on every R peak of `recs` (both None counts as identical)."""
    out = {}
    for k in FIDS:
        same = tot = 0
        diffs = []
        for rec in recs:
            oa, ob = raws[a].get(rec, {}), raws[b].get(rec, {})
            if "error" in oa or "error" in ob or oa.get("r") != ob.get("r"):
                continue
            for la, lb in zip(oa["leads"], ob["leads"]):
                if not la or not lb:
                    continue
                for va, vb in zip(la[k], lb[k]):
                    tot += 1
                    same += int(va == vb)
                    if va is not None and vb is not None:
                        diffs.append(abs(va - vb))
        out[k] = (same, tot, float(np.mean(diffs)) if diffs else float("nan"))
    return out


def agreement_section(raws, ext, recs):
    """The Results paragraph and table of ecg-kit's marks against the OSET variant of the same input."""
    rows = []
    for k in ext:
        v = ECGKIT[k]
        ag = agreement(raws, k, v, recs)
        for pt in FIDS:
            same, tot, d = ag[pt]
            rows.append([EXTERNAL_SPECS[k]["label"], VARIANTS[v], LABELS[pt], tot,
                         f"{100 * same / tot:.2f}" if tot else "–", report.fmt(d, ".2f")])
    return ["### ecg-kit 1.0 against the reimplementation (the same input and R peaks)", "",
            ("Per lead and given R peak, the share of identical marks (both absent counts as identical) of the "
             "original ecg-kit 1.0 wavedet (MATLAB) and OSET's reimplementation in faithful mode on the same input, "
             "and the mean absolute difference (samples, 4 ms at 250 Hz) where both give the mark; every lead of "
             "every QTDB record with q1c. A check of the reimplementation, not a score."), "",
            report.table(["ecg-kit method", "OSET variant", "Point", "Marks compared", "Identical (%)",
                          "Mean |difference| (samples)"], rows, [None, None, None, "d", None, None]), ""]


def methods_section(folder, ext=(), skipped=None):
    """The Methods section: every variant's label, OSET function (linked from the report's `folder`), keyword
    arguments and input (config/methods.json, wavedet_variants), then the external ecg-kit methods `ext` (compared
    methods, never references) and those `skipped` ({key: reason})."""
    rows = [[r["label"], models.function_cell(r["function"], folder), r["kwargs"], "–"]
            for r in models.catalogue("ecg-fiducial-points") if r["group"] == "wavedet_variants"]
    for k in ext:
        sp = EXTERNAL_SPECS[k]
        rows.append([sp["label"], models.external_cell(sp["function"], folder),
                     models.external_kwargs(dict(sp, r_source="reference")).replace(
                         "; 'reference' in wavedet_martinez", "") + "; single lead, every lead, as the variants",
                     framework.EXTERNAL_TRAINING])
    skipped = skipped or {}
    ext_text = ""
    if ext or skipped:
        ext_text = (" **Compared methods that are not OSET's**: the original ecg-kit 1.0 wavedet in MATLAB "
                    "(`wavedet_interface`, benchmarks/common/external/README.md), single lead on each lead with the "
                    "same reference R peaks, on the signal as recorded and after the same median baseline removal; "
                    "external, never references. They show how close the reimplementation is to the authors' code "
                    "on this protocol.")
        if skipped:
            ext_text += (" **Skipped here** (a missing dependency, stated, not a failure): "
                         + "; ".join(f"{EXTERNAL_SPECS[k]['label']} ({why})" for k, why in skipped.items()) + ".")
    return ["## Methods", "", ("OSET's wavedet reimplementation (inspired by the ecg-kit code and the authors' "
            "published papers; not the reference design and not a reference implementation of wavedet) on the "
            "whole record, single lead, beat by beat, each lead apart (`benchmarks.ecg_fiducial_points.raw."
            "qtdb_wavedet`). The baseline removal, where applied, is two median filters (200 ms, then 600 ms) of the "
            "benchmark pipeline, not part of wavedet; ecg-kit's wavedet reads the signal as given. Martinez et al. "
            "2004 (Table III) is the published reference, not an OSET tool." + ext_text), "",
            report.table(["Method", "OSET function", "Keyword arguments", "Training"], rows, [None] * 4), ""]


def main(argv=None):
    args = framework.parser(__doc__).parse_args(argv)
    msg = data.require("qtdb")
    if msg:
        print(f"wavedet_martinez: {msg}")
        return None
    prov = metadata.require_clean(args.allow_dirty)
    p = config.protocol()
    # Every annotated record: this benchmark reproduces a published protocol, so it is not a ranking on a split.
    all_recs = data.records("qtdb")
    recs = [r for r in all_recs if data.has_ann("qtdb", r, "q1c")]
    recs = recs[:args.limit] if args.limit else recs
    rows, failed, srcs = {}, {}, {}
    # The ecg-kit methods that can run here (a missing ECGKIT_ROOT or MATLAB skips them with a message).
    ext, skipped = [], {}
    if args.methods in ("all", "") or any(k in args.methods.split(",") for k in ECGKIT):
        for k in ECGKIT:
            ok, why = external.available(k)
            if ok:
                ext.append(k)
            else:
                skipped[k] = why
                print(f"  {EXTERNAL_SPECS[k]['label']}: skipped: {why}", file=sys.stderr)
    variants = dict(VARIANTS)
    for k in ext:
        variants[k] = EXTERNAL_SPECS[k]["label"]
    raws = {}
    for v in variants:
        out = framework.raw_outputs(
            "wavedet_martinez", "qtdb", raw.qtdb_wavedet, recs, [v], args, ext_fn=external.qtdb_wavedet,
            prefetch=lambda m, todo: external.prefetch_qtdb_wavedet(todo, m, not args.no_cache,
                                                                    lambda t: print(t, file=sys.stderr)))[v]
        raws[v] = out
        rr = Rows()
        for rec in recs:
            o = out[rec]
            # A failed record keeps its reference beats: every point is a miss (review 8538c64, item 70).
            if "error" in o:
                failed.setdefault(v, []).append(rec)
                o = {"fs": QTDB_FS, "r": [], "leads": []}
            else:
                srcs[rec] = o["r_source"]
            rr.extend(rows_of(o, rec))
        rows[v] = rr.arrays()
    if archive.recording():
        # rows_of keeps the error only: ref_ms 0 and method_ms = method - q1c (ms); lead 'lead 1', 'lead 2', 'best'
        from benchmarks.ecg_fiducial_points import export
        export.delineation("q1c_martinez", "qtdb", rows, QTDB_FS, reference="first cardiologist (QTDB q1c)",
                           time_base="none", params={"error_only": True, "r_source": srcs},
                           ref_ctx={str(r): export.qtdb_ref_context(str(r), "q1c", qtdb_reference(str(r), "q1c"), QTDB_FS)
                                    for r in recs})
    tol = p["point_tolerance_ms"]
    # The paper's convention: every paired annotation, each lead alone and the channel with less error per beat.
    ev = {v: {ld: {k: framework.point_eval(lead_rows(rows[v], ld), k, PAPER_TOL) for k in FIDS} for ld in LEADS}
          for v in variants}
    # The protocol's pairing tolerance, on the better lead: Se within it and the pairs beyond it.
    evt = {v: {k: framework.point_eval(lead_rows(rows[v], "best"), k, tol[k]) for k in FIDS} for v in variants}
    refs = {r: qtdb_reference(r, "q1c") for r in recs}
    n_beats = sum(len(b) for b in refs.values())
    n_points = {k: sum(1 for b in refs.values() for x in b if k in x) for k in FIDS}
    # One table per variant: the paper beside the better lead and each lead alone (item 127).
    res = []
    for v, vlab in variants.items():
        tab = []
        for k in FIDS:
            b, bt = ev[v]["best"][k], evt[v][k]
            ppv0 = MARTINEZ_2004_PPV.get(WAVE[k])
            bc = b.get("ci", {})
            tab.append([LABELS[k], f"{MARTINEZ[k][0]:+.1f} ± {MARTINEZ[k][1]:.1f}"]
                       + ([framework.ci(b["err"]["mean"], bc.get("mean")),
                           framework.ci(b["err"]["mean_within_sd"], bc.get("mean_within_sd"), ".1f")]
                          if b["err"] else ["–", "–"])
                       + [cell(ev[v][ld][k]) for ld in LEADS[1:]]
                       + [framework.ci(b["err"]["sd"], bc.get("sd"), ".1f") if b["err"] else "–",
                          f"{MARTINEZ_2004_SE[k]:.2f}", framework.pct_ci(b["se"], b.get("se_ci")),
                          f"{ppv0:.2f} (min)" if ppv0 else "–", framework.pct_ci(b["ppv"], b.get("ppv_ci")),
                          framework.pct_ci(bt["se"], bt.get("se_ci")), bt["beyond"],
                          b["err"]["n"] if b["err"] else 0])
        res += [f"### {vlab} (`{v}`)", "", report.table(
            ["Point", "Martinez 2004 m ± s (ms)", "Best of two: m (ms) [95 % CI]",
             "Best of two: s, mean within-record SD (ms) [95 % CI]"]
            + [f"{LEAD_LABEL[ld]}: m ± s (ms)" for ld in LEADS[1:]]
            + ["Best of two: SD (pooled) (ms) [95 % CI]", "Martinez 2004 Se (%)", "Se best (%) [95 % CI]",
               "Martinez 2004 P+ (%)", "P+ best (%) [95 % CI]",
               "Se at the pairing tol., best (%) [95 % CI] (not a performance claim)", "Beyond the pairing tol.",
               "Pairs n, best"],
            tab, [None] * 12 + ["d", "d"]), ""]
    folder = report.run_dir("ecg-fiducial-points", "wavedet_martinez", args.out or None)
    panels = [(LABELS[k], [(variants[v], v, ev[v]["best"][k]["abs_err"]) for v in variants])
              for k in FIDS]
    style.save(style.ecdf_grid(panels, f"{TITLE}: |error|, better lead"), folder / "figures", "ecdf")
    scores = []
    for v in variants:
        for ld in LEADS:
            for k in FIDS:
                r = ev[v][ld][k]
                row = {"variant": v, "lead": ld, "point": k, "se": r["se"], "tp": r["tp"], "fn": r["fn"]}
                if r["err"]:
                    row.update({f"err_{s}": x for s, x in r["err"].items()})
                    row.update({f"err_{s}_ci_lo": c[0] for s, c in r.get("ci", {}).items()})
                    row.update({f"err_{s}_ci_hi": c[1] for s, c in r.get("ci", {}).items()})
                row["ppv"] = r["ppv"]
                if ld == "best":
                    row.update({"martinez_mean": MARTINEZ[k][0], "martinez_s": MARTINEZ[k][1],
                                "martinez_se": MARTINEZ_2004_SE[k], "se_within_tolerance": evt[v][k]["se"],
                                "beyond_tolerance": evt[v][k]["beyond"]})
                scores.append(row)
    head = headline(scores)
    nb, seed = p["bootstrap"]["resamples"], p["bootstrap"]["seed"]
    md = framework.header(TITLE, MODULE, prov, None, "> Not a ranking and not a split: every annotated QTDB beat, "
                          "to check the implementation against the published result.")
    md += framework.summary(head, None, len(variants), "Three runs of OSET's wavedet reimplementation against the "
                            "published table, with the paper's protocol (every q1c beat, the channel with less error); "
                            "the first uses the ecg-kit behaviour (params.faithful) on the signal as recorded. The "
                            "reference design and implementation of wavedet are those of its authors and of ecg-kit "
                            "(https://github.com/marianux/ecg-kit): these are the scores of a reimplementation for "
                            "OSET inspired by the ecg-kit code and the authors' published papers, not of wavedet, and "
                            "not a reference benchmark of wavedet. Within one s_CSE of Table III: P end s, QRS onset "
                            "s, QRS end m and s, T end m and s; not within: P onset m and s, P end m, QRS onset m "
                            "(the stored run; the test checks it on every run).")
    nominal = data.nominal_gain_note("qtdb", recs, "QTDB")
    md += ["## Data", "", (f"QTDB {data.db_info('qtdb')['version']} ({data.db_info('qtdb')['licence']}), 250 Hz, two "
           f"leads. R peaks given: the `atr` annotations ({sum(1 for s in srcs.values() if s == 'atr')} records), "
           f"else `man` ({sum(1 for s in srcs.values() if s == 'man')}).") + (" " + nominal if nominal else ""), "",
           "### Counts (from the data)", "", framework.consort(
               [("records in the database", len(all_recs), "RECORDS file"),
                ("records with q1c", len(recs), "all scored"),
                ("q1c beats", n_beats, f"the paper: {MARTINEZ_2004_ANNOTATIONS['QRS']} QRS annotations")]
               + [(f"q1c {LABELS[k]} marks", n_points[k], (f"the paper: {MARTINEZ_2004_ANNOTATIONS[WAVE[k]]} "
                   f"{WAVE[k]} annotations")) for k in FIDS]
               + [(f"records failed: {k}", len(v), ", ".join(v[:5])) for k, v in failed.items()]), "",
           ] + methods_section(folder, ext, skipped) + [
           "## Protocol", "", (f"The paper's convention (Martinez et al. 2004, section II-E). **Error** = automatic "
           f"− cardiologist (wavedet − q1c, ms), the paper's \"time differences between automatic and cardiologist "
           f"annotations\". **Pairs**: each q1c beat is paired one to one with a given R peak within "
           f"{p['beat_match_ms']:g} ms; wavedet returns one value per point for each R peak, so a q1c point is "
           f"paired with the same point of the same beat (the nearest, and only, candidate in that beat); there is "
           f"no matching tolerance on the point, as in the paper. **Best of two**: per point and beat, the channel "
           f"with less error (the lead with the smaller absolute error), as the paper does: \"we chose for each "
           f"point the channel with less error\" (section II-E, p. 575). This choice uses the reference, so it is "
           f"an oracle and optimistic; the single-lead columns beside it are what a user of one lead gets. "
           f"**m**: the mean of the errors over every paired annotation; **s**: the average over records of the "
           f"within-record SD (records with at least 2 errors, ddof 1); the pooled SD is reported beside them. "
           f"**Se**: the share of q1c annotations wavedet gives a value for; **P+**: the share of wavedet's values "
           f"on the paired beats that have a q1c annotation (the paper's P+ is the smallest over the wave's "
           f"points). Beside them, on the better lead, the protocol's pairing tolerance "
           f"({', '.join(f'{LABELS[k]} {tol[k]:g}' for k in FIDS)} ms): the Se within it and the count of pairs "
           f"beyond it. 95 % intervals: {stats.CI_METHOD}, B = {nb} resamples of records (seed {seed})."), "",
           "## Results", ""] + res
    if ext:
        md += agreement_section(raws, ext, recs)
    md += ["## Figures", "", ("- ![ECDF](figures/ecdf.png) **Figure 1.** Empirical cumulative distribution of the "
           "absolute error of the better lead per point (one panel per point, one curve per variant), every paired "
           "annotation; QTDB, every q1c beat. Vector PDF beside it."), "",
           "## Limitations", "", LIMITS, "", "## References", ""]
    md += report.references(["qtdb"], (MARTINEZ_2004_REF, CSE_REF)) + [""]
    md += ["## How to reproduce", ""] + report.reproduce(MODULE, sys.argv[1:], framework.elapsed(), ["qtdb"]) + [""]
    meta = metadata.build("ecg-fiducial-points", "wavedet_martinez", ["qtdb"],
                          {"variants": variants, "external": {k: M.external_record(k) for k in ext},
                           "skipped": skipped}, {"records": recs},
                          {"failed": failed, "r_source": srcs, "martinez_2004": MARTINEZ})
    report.finish("ecg-fiducial-points", "wavedet_martinez", folder, "\n".join(md), scores, meta, TITLE, head,
                  "every QTDB q1c beat (records seen during development); a comparison with published values, never bold")
    print("wavedet_martinez: done", file=sys.stderr)
    return ev


if __name__ == "__main__":
    main()
