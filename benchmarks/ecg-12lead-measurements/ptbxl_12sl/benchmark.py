"""12-lead measurements against GE 12SL: the measurements of oset.ecg.features.ecg_features_12lead on the PTB-XL
validation list against GE 12SL's (PTB-XL+), ECGDeli's beside them as a compared method.

    python -m benchmarks.ecg_12lead_measurements.ptbxl_12sl [--methods all] [--workers N] [--limit N] [--no-cache]
                                                     [--out DIR] [--allow-dirty]

Protocol (benchmarks/PROTOCOL.md, protocol_version 2; the parameters in config/protocol.json, measurements):
- Records: the validation list of config/splits/ptbxl_patient_v2.json (1420 records of strat_fold 9, every patient
  of a list used during development left out). Only the validation list is read: the rows of other records in the
  PTB-XL+ files are skipped unread, and the locked test list is never scored.
- Reference: GE 12SL's measurements (PTB-XL+ 1.0.1 features/12sl_features.csv; second in the reference order:
  concordance with a program, not truth). The entries (benchmarks.ecg_12lead_measurements.entries): every 12SL
  measurement that OSET's ecg_features_12lead or ECGDeli gives under one definition, in one unit and sign
  convention (µV, ms, deg, bpm, count), by family: global intervals, wave durations per lead, wave amplitudes per
  lead, ST levels per lead, frontal axes, rates; and the P wave presence (agreement). A 12SL 0 that means "not
  measured" is no reference value (measurements.zero_not_measured).
- Methods (config/methods.json, measurement_methods): ecg_features_12lead with its defaults (the reference row of
  the paired comparisons, measurements.reference_row) and with the per-beat median delineation
  (benchmarks.ecg_12lead_measurements.raw); ECGDeli, precomputed by PTB-XL+ (external, not OSET: a compared method,
  never a reference), read in the way that matches 12SL's definitions best, the choice made on training records
  only: its four global intervals from its own global (multilead) points, the median over the beats, with the
  loader and definition of ecg-fiducial-points/ptbxl_12sl (benchmarks/common/external/ecgdeli.py, chosen on 300
  records of the PTB-XL v2 training pool), not PTB-XL+'s "Global" feature columns (the maxima over the leads); its
  per-lead entries and RR from features/ecgdeli_features.csv through PTB-XL+'s ids, where the definitions match
  (benchmarks.ecg_12lead_measurements.entries). The appendix shows the other ECGDeli definitions against 12SL (never
  bold).
- Per entry and method: error = method − 12SL on every (record, lead) both give; the per-lead entries pool their
  twelve leads; a reference value the method does not give is a counted miss (coverage). Statistics
  (benchmarks.common.measure): the mean (bias), robust bias, SD, robust SD, MAE, median |error|, MAE / SD(12SL)
  (the MAE over the SD of 12SL's values on the scored keys: 0 identical, 1 an error as large as the spread of the
  reference), Pearson's r and the coverage, each with its 95 % record-bootstrap interval (4000 resamples, seed 0;
  the record is the resampling unit, however many leads it holds). Angles: differences wrapped to (−180, 180].
- Family score: the median over a family's exact entries (entries.ENTRIES, exact) of MAE / SD(12SL), with its
  record-bootstrap interval (every entry resampled by the same records); the approximate entries (ST at J + 40 and
  J + 80 ms against STM and STE) are in the appendix only.
- Paired comparisons with the reference row: per entry ΔMAE / SD on the keys both give; per family Δ family score
  on the entries both give; Holm within each table, Benjamini-Hochberg across the report's two tables; bold only
  when the paired 95 % interval excludes 0 below after Holm adjustment within its table. The P wave presence:
  agreement and Cohen's kappa with their record-bootstrap intervals (never bold).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import argparse
import csv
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
    stats,
    style,
)
from benchmarks.common.external import ecgdeli
from benchmarks.ecg_12lead_measurements import entries as EN
from benchmarks.ecg_12lead_measurements import raw
from benchmarks.ecg_fiducial_points import methods as M

APP, BENCH = "ecg-12lead-measurements", "ptbxl_12sl"
MODULE = "benchmarks.ecg_12lead_measurements.ptbxl_12sl"
TITLE = "12-lead measurements: PTB-XL against GE 12SL"
SPLIT, LIST = "ptbxl_patient_v2", "validation"
EXT = "ecgdeli"
#: key -> the row's entry of config/methods.json (measurement_methods)
SPECS = {m["key"]: m for m in config.methods()["measurement_methods"]}
SL_FILE, DELI_FILE, DESC_FILE = "12sl_features.csv", "ecgdeli_features.csv", "feature_description.csv"
UNIT_CHECK_LEAD = "V2"          # the lead of the per-lead columns of the unit check (large ST and T values)
#: the entries of the agreement figures: (entry, quantity label, unit, Bland-Altman least half-range)
AGREEMENT = (("QT_Int_Global", "QT interval", "ms", 40.0), ("ST_Amp", "ST level at the J point", "µV", 100.0))


def reference_row():
    return config.protocol()["measurements"]["reference_row"]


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


def label(m):
    return SPECS[m]["label"]


def style_key(m):
    return EXT if m == EXT else M.index(SPECS[m]["delineator"])


@archive.taped("measurements.read_table")
def read_table(name, ids):
    """{ecg_id: {column: text}} of the PTB-XL+ features file `name` for the records `ids` only (the rows of every
    other record are skipped without being kept)."""
    out = {}
    with open(data.db_dir("ptbxl_plus") / "features" / name, newline="", encoding="utf-8-sig") as f:
        rd = csv.reader(f)
        head = next(rd)
        i = head.index("ecg_id")
        for row in rd:
            try:
                eid = int(float(row[i]))
            except (ValueError, IndexError):
                continue
            if eid in ids:
                out[eid] = dict(zip(head, row))
    return out


@archive.taped("measurements.descriptions")
def descriptions():
    """{id: row} of PTB-XL+ feature_description.csv."""
    with open(data.db_dir("ptbxl_plus") / "features" / DESC_FILE, newline="", encoding="utf-8-sig") as f:
        return {r["id"]: r for r in csv.DictReader(f) if r.get("id")}


def values(recs, sl, deli, raws, rows, deli_defs=None):
    """Per entry: (reference {key: (record, value)}, {method: {key: (record, reference, value)}}), key (record,
    entry, lead or 'global'); and the P wave presence ({record: 0/1} of 12SL, {method: {record: 0/1}}). ECGDeli:
    its global intervals from `deli_defs` ({ecg_id: {definition: {interval: ms}}}, the scored definition
    ecgdeli.SCORED), its other entries from its feature rows `deli`."""
    deli_defs = deli_defs or {}
    zero = set(config.protocol()["measurements"]["zero_not_measured"])
    out = {}
    for e in EN.ENTRIES:
        ref, vals = {}, {m: {} for m in rows}
        for r in recs:
            srow = sl.get(int(r))
            if srow is None:
                continue
            feats = None
            for ld, _ in EN.columns(e):
                a = EN.sl_value(e, srow, ld, zero)
                if a is None:
                    continue
                k = (r, e["key"], ld or "global")
                ref[k] = (r, a)
                for m in rows:
                    if m == EXT:
                        v = EN.deli_value(e, deli.get(int(r)), ld,
                                          (deli_defs.get(int(r)) or {}).get(ecgdeli.SCORED))
                    else:
                        feats = (raws[m].get(r) or {}).get("features")
                        v = EN.oset_value(e, feats, ld)
                    if v is not None:
                        vals[m][k] = (r, a, v)
        out[e["key"]] = (ref, {m: v for m, v in vals.items() if given(m, e)})
    pref = {}
    for r in recs:
        v = EN._f((sl.get(int(r)) or {}).get(EN.P_PRESENT["key"]))
        if v is not None:
            pref[r] = float(v != 0)
    pvals = {m: {r: p for r in recs if (p := EN.oset_p_present((raws[m].get(r) or {}).get("features"))) is not None}
             for m in rows if m != EXT}
    return out, (pref, pvals)


def archive_values(vals, pres, rows):
    """The values rows (benchmarks/common/archive.py): per record, entry, lead and method, the 12SL reference and
    the method value (NaN: the method gave none for a reference value), the error as the scoring takes it
    (angles wrapped); and the P wave presence (0/1) per record."""
    t = archive.table("values")
    if t is None:
        return
    sid = archive.scenario(archive.bench_tag(), "ptbxl", "validation", "GE 12SL (PTB-XL+ 12sl_features)",
                           split=SPLIT, list=LIST)
    for e in EN.ENTRIES:
        ref, v = vals[e["key"]]
        unit = str(e["unit"]).replace("\u00b5", "u")
        angle = e["kind"] == "angle"
        for m in rows:
            if m not in v:
                continue
            for k, (rec, a) in ref.items():
                got = v[m].get(k)
                x = got[2] if got is not None else float("nan")
                d = x - a
                t.add(scenario_id=sid, record=rec, lead=k[2], method=m, entry=e["key"], unit=unit, ref_value=a,
                      method_value=x, error=float(stats.wrap_deg(d)) if angle and np.isfinite(d) else d,
                      extra_json={"family": e["family"], "exact": e["exact"]})
    pref, pvals = pres
    for m, pv in pvals.items():
        for rec, a in pref.items():
            x = pv.get(rec, float("nan"))
            t.add(scenario_id=sid, record=rec, lead="global", method=m, entry=EN.P_PRESENT["key"], unit="0/1",
                  ref_value=a, method_value=x, error=x - a, extra_json={"family": "presence"})


def given(m, e):
    """True when method `m` gives entry `e` at all (OSET: an OSET feature; ECGDeli: its global points or an id of
    its feature file)."""
    return EN.deli_given(e) if m == EXT else bool(e["oset"])


def evaluate(vals, rows):
    """{entry: {method: evaluate_row output with 'cmp' (the paired comparison with the reference row)}}, Holm of
    p_mae_sd within the table."""
    ev = {}
    for e in EN.ENTRIES:
        ref, v = vals[e["key"]]
        ev[e["key"]] = {m: measure.evaluate_row(v[m], ref, angle=e["kind"] == "angle") for m in rows if m in v}
    flat = []
    for d in ev.values():
        a = d.get(reference_row())
        for m, r in d.items():
            if m != reference_row() and a is not None:
                r["cmp"] = measure.compare(a, r)
                flat.append(r["cmp"])
    for q, h in zip(flat, stats.holm([q["p_mae_sd"] for q in flat])):
        q["p_holm"] = float(h)
    return ev, flat


def families(ev, rows):
    """{family: {"entries": {method: count}, "score": {method: (value, ci)}, "cmp": {method: family_paired}}} over
    the exact entries; Holm of the Δ p within the table."""
    out, flat = {}, []
    for fam, _ in EN.FAMILIES:
        keys = [e["key"] for e in EN.ENTRIES if e["family"] == fam and e["exact"]]
        f = {"entries": {}, "score": {}, "cmp": {}}
        for m in rows:
            got = [ev[k][m] for k in keys if m in ev[k] and ev[k][m]["errors"]]
            f["entries"][m] = len(got)
            f["score"][m] = measure.family_score(got)
        a = {k: ev[k][reference_row()] for k in keys if reference_row() in ev[k]}
        for m in rows:
            if m != reference_row():
                f["cmp"][m] = measure.family_paired(a, {k: ev[k][m] for k in keys if m in ev[k]})
                flat.append(f["cmp"][m])
        out[fam] = f
    for q, h in zip(flat, stats.holm([q["p"] for q in flat])):
        q["p_holm"] = float(h)
    return out, flat


def bh(*tables):
    """Benjamini-Hochberg q (q_bh) across the comparisons of the tables (lists of comparison dicts with 'p' or
    'p_mae_sd'), written into them; returns (tests, expected below alpha by chance)."""
    flat = [q for t in tables for q in t]
    p = [q.get("p_mae_sd", q.get("p")) for q in flat]
    for q, v in zip(flat, stats.bh(p)):
        q["q_bh"] = float(v)
    n = sum(1 for v in p if v is not None and np.isfinite(v))
    return n, n * config.protocol()["alpha"]


def score_cell(v, ci, bold=False):
    return report.bold(measure.cell(v, ci, ".2f"), bold)


FAM_HEAD = ["Family", "Entries (OSET / ECGDeli)", "OSET default: MAE/SD(12SL) [95 % CI]",
            "OSET per-beat median [95 % CI]", "ECGDeli (its entries) [95 % CI]",
            "Δ per-beat median − default [95 % CI]", "Δ ECGDeli − default (common entries) [95 % CI]"]


def family_rows(fams, rows):
    """The cells of the headline table (FAM_HEAD); a compared method's score is bold when its paired Δ excludes 0
    below after Holm adjustment within the family table (stats.highlight)."""
    ref = reference_row()
    out = []
    for fam, name in EN.FAMILIES:
        f = fams[fam]
        cells = [name, f"{f['entries'].get(ref, 0)} / {f['entries'].get(EXT, 0)}"]
        for m in (ref, "oset_pbm", EXT):
            if m not in rows:
                cells.append("–")
                continue
            q = f["cmp"].get(m)
            cells.append(score_cell(*f["score"][m], bool(q and stats.highlight(q["ci"], q.get("p_holm")))))
        for m in ("oset_pbm", EXT):
            q = f["cmp"].get(m)
            cells.append(measure.cell(q["d"], q["ci"], "+.2f") + (f" ({q['entries']})" if m == EXT else "")
                         if q and q["entries"] else "–")
        out.append(cells)
    return out


ENTRY_HEAD = ["Entry", "Unit", "Method", "Values / records", "Coverage %", "Bias [95 % CI]",
              "Robust bias [95 % CI]", "SD [95 % CI]", "MAE", "Median absolute error", "MAE/SD(12SL) [95 % CI]", "r",
              "ΔMAE/SD vs default [95 % CI]", "p Holm", "q BH"]


def entry_rows(ev, rows, exact=True):
    """The cells of the per-entry table (ENTRY_HEAD) of the exact (or the approximate) entries."""
    out = []
    for e in EN.ENTRIES:
        if e["exact"] != exact:
            continue
        for m in rows:
            r = ev[e["key"]].get(m)
            if r is None:
                continue
            err, q = r["err"], r.get("cmp") or {}
            bold = bool(q and stats.highlight(q.get("d_mae_sd_ci"), q.get("p_holm")))
            out.append([e["key"] + (" (per lead)" if e["per_lead"] else ""), e["unit"], label(m),
                        f"{err['n']} / {err['records']}" if err else "0 / 0", measure.pct(r["coverage"]),
                        measure.stat_cell(r, "mean"), measure.stat_cell(r, "robust_bias"),
                        measure.stat_cell(r, "sd", ".1f"), measure.stat_cell(r, "mae", ".1f").split(" [")[0],
                        measure.cell(r["median_abs"], None, ".1f"),
                        report.bold(measure.cell(r["mae_sd"], r["mae_sd_ci"], ".2f"), bold),
                        measure.cell(r["r"], None, ".3f"),
                        measure.cell(q.get("d_mae_sd"), q.get("d_mae_sd_ci"), "+.2f") if q else "–",
                        measure.cell(q.get("p_holm"), None, ".4f"), measure.cell(q.get("q_bh"), None, ".4f")])
    return out


def unit_check(sl):
    """Rows of the unit check: per entry its 12SL column (the global one, or lead UNIT_CHECK_LEAD), PTB-XL+'s unit
    and consistent_units_12sl, the median |value| of the file (non-zero values) and the unit it is read in."""
    desc = descriptions()
    out = []
    for e in EN.ENTRIES:
        did = e["key"] + ("_X" if e["per_lead"] else "")
        col = f"{e['key']}_{UNIT_CHECK_LEAD}" if e["per_lead"] else e["key"]
        v = np.asarray([x for r in sl.values() if (x := EN._f(r.get(col))) is not None and x != 0], float)
        d = desc.get(did, {})
        read = {"mv": "mV, × 1000 → µV", "mv_size": "mV, size × 1000 → µV", "mv_depth": "mV, depth × 1000 → µV",
                "uv": "µV as given", "id": e["unit"] + " as given"}[e["sl"]]
        out.append([e["key"], col, d.get("unit", "–"), d.get("consistent_units_12sl", "–"),
                    f"{np.median(np.abs(v)):.4g}" if v.size else "–", read])
    return out


#: the other PTB-XL+ columns of ECGDeli read against a 12SL global interval in the definitions check: (12SL id,
#: ECGDeli column, note); the global points' definitions (ecgdeli.DEFINITIONS) come first
DELI_CHECK = (("PR_Int_Global", "PQ_Int_Global", "PTB-XL+ PQi_max"),
              ("PR_Int_Global", "PR_Int_II", "PTB-XL+ PRi of lead II"),
              ("PR_Int_Global", "PQ_Int_II", "PTB-XL+ PQi of lead II"),
              ("QRS_Dur_Global", "QRS_Dur_II", "PTB-XL+ QRSd of lead II"),
              ("QT_Int_Global", "QT_Int_II", "PTB-XL+ QTi of lead II"))
#: 12SL global interval id -> the interval key of benchmarks.common.external.ecgdeli
SL_GLOBAL = {e["key"]: e["deli_global"] for e in EN.ENTRIES if e.get("deli_global")}
MAD_SD = 1.4826                 # the robust SD of a normal distribution from its MAD


def _check_row(a, b, note, pairs):
    if len(pairs) < 2:
        return [a, b, note, len(pairs), "–", "–", "–"]
    x, y = np.asarray(pairs, float).T
    d = y - x
    med = float(np.median(d))
    return [a, b, note, len(pairs), f"{med:+.1f}", f"{MAD_SD * np.median(np.abs(d - med)):.1f}",
            f"{np.corrcoef(x, y)[0, 1]:.3f}" if np.std(x) > 0 and np.std(y) > 0 else "–"]


def deli_definitions(sl, deli, deli_defs):
    """Rows of the ECGDeli definitions check (never bold, no interval, not a choice made on these records): per 12SL
    global interval, each definition of ecgdeli.DEFINITIONS (the scored one marked) and the other PTB-XL+ columns of
    DELI_CHECK: the count, the median difference ECGDeli − 12SL (ms), its robust SD (1.4826 × MAD, ms) and r, on
    the records both give (a 12SL 0 not measured)."""
    out = []
    for a, k in SL_GLOBAL.items():
        for d in ecgdeli.DEFINITIONS:
            pairs = [(x, y) for i in sl if (x := EN._f(sl[i].get(a))) is not None and x != 0
                     and (y := ((deli_defs.get(i) or {}).get(d) or {}).get(k)) is not None]
            out.append(_check_row(a, d + (" (scored)" if d == ecgdeli.SCORED else ""),
                                  ecgdeli.DEFINITIONS[d], pairs))
        for a2, b, note in DELI_CHECK:
            if a2 == a:
                pairs = [(x, y) for i in sl if (x := EN._f(sl[i].get(a))) is not None and x != 0
                         and (y := EN._f((deli.get(i) or {}).get(b))) is not None]
                out.append(_check_row(a, b, note, pairs))
    return out


DEF_HEAD = ["12SL", "ECGDeli definition or column", "Definition", "Records", "Median d (ms)", "Robust SD (ms)", "r"]


def deli_read(recs, args):
    """{ecg_id: {definition: {interval: ms}}} of ECGDeli on the records `recs` (every definition of
    ecgdeli.DEFINITIONS; the same loader as ecg-fiducial-points/ptbxl_12sl), and the records that could not be read."""
    res = runner.pmap(ecgdeli.task, recs, (True,), args.workers, "ecgdeli: read")
    out, failed = {}, []
    for r, o in zip(recs, res):
        if "error" in o:
            failed.append(r)
            o = {}
        out[int(r)] = ecgdeli.definitions(int(r), o)
    return out, failed


def p_rows(pres, rows):
    """The P wave presence rows: agreement and kappa against 12SL's P_Found_Global."""
    pref, pvals = pres
    out = []
    for m in rows:
        if m == EXT:
            continue
        a = measure.agreement(pvals[m], pref)
        out.append([label(m), f"{a['n']} / {a['n_ref']}", measure.pct(a["coverage"]),
                    measure.pct(a["agree"], a["agree_ci"]), measure.cell(a["kappa"], a["kappa_ci"], ".3f"),
                    f"{100 * a['method_pos']:.1f} / {100 * a['ref_pos']:.1f}" if a["n"] else "–"])
    return out


P_HEAD = ["Method", "Records / 12SL records", "Coverage %", "Agreement % [95 % CI]", "Cohen's kappa [95 % CI]",
          "P found %: method / 12SL"]


def figures(folder, ev, fams, rows):
    """family (the headline forest), entries_global, entries_lead (per-entry forests) and the agreement figures;
    returns their (name, caption) list."""
    fd = folder / "figures"
    out = []
    fr, vals, cis = [], [], []
    for fam, name in EN.FAMILIES:
        for m in rows:
            v, ci = fams[fam]["score"][m]
            if np.isfinite(v):
                fr.append((f"{name.split(' (')[0]}: {short(m)}", style_key(m)))
                vals.append(v)
                cis.append(ci)
    if fr:
        fig = style.forest([("", style.forest_rows(vals, cis), "median MAE / SD(12SL) of the family's entries",
                             None)], [f for f, _ in fr], row_styles=[s for _, s in fr],
                           title="PTB-XL validation: measurement families against GE 12SL")
        style.save(fig, fd, "family")
        out.append(("family", ("Family score (the median over the family's entries of MAE / SD(12SL), the mean "
                               "absolute error over the spread of 12SL's values: 0 identical, 1 an error as large "
                               "as the spread) per method, with its 95 % record-bootstrap interval; colour: the "
                               "method (the same in every section).")))
    for name, fams_sel, cap in (("entries_global", ("intervals", "axes", "rates"), "global entries"),
                                ("entries_lead", ("durations", "amplitudes", "st"), "per-lead entries (pooled)")):
        fr, vals, cis = [], [], []
        for e in EN.ENTRIES:
            if e["family"] not in fams_sel:
                continue
            for m in rows:
                r = ev[e["key"]].get(m)
                if r is None or not r["errors"]:
                    continue
                fr.append((f"{e['key']}{'' if e['exact'] else ' (≈)'}: {short(m)}", style_key(m)))
                vals.append(r["mae_sd"])
                cis.append(r["mae_sd_ci"])
        if fr:
            fig = style.forest([("", style.forest_rows(vals, cis), "MAE / SD(12SL)", None)], [f for f, _ in fr],
                               row_styles=[s for _, s in fr], title=f"PTB-XL validation against GE 12SL: {cap}",
                               note="(≈): approximate correspondence, not in the family scores")
            style.save(fig, fd, name)
            out.append((name, (f"MAE / SD(12SL) of the {cap} per method, with its 95 % record-bootstrap "
                              "interval; (≈): an approximate correspondence, not in the family scores.")))
    for key, qty, unit, ba in AGREEMENT:
        grid = [(short(m), style_key(m), ev[key][m]["pairs"], ev[key][m]["ci"]) for m in rows
                if m in ev[key] and len(ev[key][m]["pairs"])]
        if grid:
            fig = style.agreement_grid(grid, f"{qty} ({unit})", "GE 12SL (PTB-XL+)", title="PTB-XL validation",
                                       unit=unit, ba_min=ba)
            nm = f"agreement_{key.lower()}"
            style.save(fig, fd, nm)
            out.append((nm, (f"{qty} against GE 12SL: scatter (left) and Bland-Altman (right) per method; bias and "
                             "95 % limits of agreement with their record-bootstrap intervals"
                             + ("; the twelve leads pooled." if EN.BY_KEY[key]["per_lead"] else "."))))
    return out


def identical_entries(ev, rows):
    """{(method, earlier method): [entries]} of the entries on which two rows give identical errors on every key."""
    out = {}
    for e in EN.ENTRIES:
        for m, t in measure.identical(ev[e["key"]], rows).items():
            out.setdefault((m, t), []).append(e["key"])
    return out


def short(m):
    """The figure label of row m."""
    return {"oset_default": "OSET default", "oset_pbm": "OSET per-beat median", EXT: "ECGDeli"}.get(m, label(m))


def methods_section(folder):
    """The Methods section: every row's label, its function (linked from `folder`), its call and note."""
    rows = []
    for s in SPECS.values():
        if s.get("external"):
            fn, call = s["function"], models.external_kwargs(s)
        else:
            fn = models.function_cell(s["function"], folder, s.get("points_by"))
            call = f"`ecg_features_12lead(x, fs, leads, {models.kwargs_text(s['kwargs'])})`"
        rows.append([s["label"], fn, call, s["note"] + (f"; training: {s['training']}" if s.get("training") else "")])
    return ["## Methods", "", ("Every OSET row: `ecg_features_12lead` on each 500 Hz PTB-XL record (µV, its twelve "
            "leads), numpy's random state reset first (`benchmarks/ecg-12lead-measurements/raw.py`). Measurements OSET does "
            "not give are listed in the appendix (entry definitions)."), "",
            ("**ECGDeli** is a compared method (external, not OSET, never a reference), precomputed by the PTB-XL+ "
             "authors and read, never run. It is read in the way that matches 12SL's definitions best, the choice "
             "made on training records only: (1) its four global intervals (PR, P duration, QRS duration, QT) come "
             "from ECGDeli's own global (multilead) points, `fiducial_points/ecgdeli/<id>_points_global.atr`, the "
             "record's interval the median over its beats, with the same loader and definition as "
             "ecg-fiducial-points/ptbxl_12sl (`benchmarks/common/external/ecgdeli.py`; chosen on "
             f"{ecgdeli.SELECTION_RECORDS} records of the PTB-XL v2 training pool, never on a scored record). "
             "12SL's global intervals are multilead measurements, and ECGDeli's global points are their "
             "counterpart; PTB-XL+'s \"Global\" feature columns of ECGDeli (PRi_max, PWd_max, QRSd_max, "
             "QTi_max) are the largest per-lead interval over the leads, a different definition that agreed far "
             "worse with 12SL on the training pool, and are not scored. (2) Its per-lead entries (amplitudes, the "
             "per-lead P duration) and its RR come from `features/ecgdeli_features.csv` through the ids of "
             "`feature_description.csv`, where PTB-XL+ gives ECGDeli the same definition as 12SL "
             "(`benchmarks/ecg-12lead-measurements/entries.py`). ECGDeli gives no Framingham-corrected QT from its global "
             "points. The other definitions, against 12SL on the scored records: the appendix, \"ECGDeli "
             "definitions check\" (never bold, not a choice)."), "",
            report.table(["Method", "Function", "Call", "Note"], rows, [None] * 4), ""]


def entry_definitions():
    """The entry table of the appendix: id, family, unit, OSET feature, ECGDeli id, transforms, note."""
    rows = []
    for e in EN.ENTRIES:
        o = " + ".join(e["oset"]) if isinstance(e["oset"], tuple) else (e["oset"] or "– (not given)")
        rows.append([f"`{e['key']}" + ("_<lead>`" if e["per_lead"] else "`"), EN.FAMILY[e["family"]], e["unit"],
                     f"`{o}" + ("[<lead>]`" if e["per_lead"] and e["oset"] else "`"),
                     (f"global points: {e['deli_global']} (`common/external/ecgdeli.py`)" if e.get("deli_global")
                      else e["ecgdeli"] or "–"),
                     f"12SL {e['sl']}, ECGDeli {e['deli'] if EN.deli_given(e) else '–'}", "yes" if e["exact"] else
                     "approximate", e["note"]])
    rows.append([EN.P_PRESENT["key"], "P wave presence", "flag", f"`{EN.P_PRESENT['oset']}`", "–", "–", "yes",
                 EN.P_PRESENT["note"]])
    return report.table(["Entry (12SL id)", "Family", "Unit", "OSET", "ECGDeli", "Transforms", "Exact", "Note"],
                        rows, [None] * 8)


def main(argv=None):
    t0 = time.time()
    args = parser().parse_args(argv)
    msg = data.require("ptbxl", "ptbxl_plus")
    if msg:
        print(f"{BENCH}: {msg}")
        return None
    prov = metadata.require_clean(args.allow_dirty)
    rows = selected(args.methods)
    sp = config.split(SPLIT)
    recs = [str(r) for r in sp["lists"][LIST]][:args.limit or None]      # the validation list only
    ids = {int(r) for r in recs}
    sl, deli = read_table(SL_FILE, ids), read_table(DELI_FILE, ids) if EXT in rows else {}
    deli_defs, deli_failed = deli_read(recs, args) if EXT in rows else ({}, [])
    raws = {}
    for m in rows:
        if m != EXT:
            res = runner.pmap(raw.task, recs, (m, not args.no_cache), args.workers, f"{raw.STAGE} {m}")
            raws[m] = dict(zip(recs, res))
    vals, pres = values(recs, sl, deli, raws, rows, deli_defs)
    archive_values(vals, pres, rows)
    if archive.recording():
        from benchmarks.ecg_fiducial_points import export
        export.ptbxl_record_info(recs)
    ev, t_entries = evaluate(vals, rows)
    fams, t_fams = families(ev, rows)
    n_tests, chance = bh(t_fams, t_entries)
    folder = report.run_dir(APP, BENCH, args.out or None)
    figs = figures(folder, ev, fams, rows)
    scores = []
    for e in EN.ENTRIES:
        for m, r in ev[e["key"]].items():
            scores.append({"entry": e["key"], "family": e["family"], "unit": e["unit"], "exact": e["exact"],
                           "method": m, "label": label(m), **measure.flat(r)})
    for fam, f in fams.items():
        for m in rows:
            v, ci = f["score"][m]
            q = f["cmp"].get(m) or {}
            scores.append({"entry": f"family:{fam}", "family": fam, "method": m, "label": label(m),
                           "family_score": v, "family_score_low": ci[0], "family_score_high": ci[1],
                           "entries": f["entries"][m], "d_family": q.get("d"), "p_holm": q.get("p_holm"),
                           "q_bh": q.get("q_bh")})
    tex = report.write_latex(folder / "tables" / "headline.tex", FAM_HEAD, family_rows(fams, rows),
                             "12-lead measurement families against GE 12SL, PTB-XL validation list (MAE / SD(12SL))",
                             "tab:measurements-12sl")
    failed = {m: sum(1 for o in raws[m].values() if "error" in o) for m in raws}
    if EXT in rows:
        failed[EXT] = len(deli_failed)
    secs = {m: float(np.mean([o["seconds"] for o in raws[m].values() if "seconds" in o] or [np.nan])) for m in raws}
    if EXT in rows:
        secs[EXT] = float("nan")            # precomputed: read, never run
    use = config.data_use(SPLIT, LIST)
    md = _report(prov, args, rows, recs, sl, deli, ev, fams, pres, figs, n_tests, chance, failed, secs, use,
                 time.time() - t0, folder, tex)
    (folder / "appendix.md").write_text(_appendix(ev, rows, sl, deli, deli_defs))
    meta = metadata.build(APP, BENCH, ["ptbxl", "ptbxl_plus"], rows, split={"ptbxl": f"{SPLIT}/{LIST}"}, argv=argv,
                          extra={"measurements": config.protocol()["measurements"], "limit": args.limit,
                                 "methods_detail": {m: SPECS[m] for m in rows}, "seconds_per_record": secs,
                                 "failed_records": failed,
                                 "chapter": chapter(folder, fams, rows, figs, len(recs), use, args.limit)})
    report.finish(APP, BENCH, folder, md, scores, meta, TITLE, headline(fams, rows, use, args.limit), use)
    print(f"{BENCH}: done", file=sys.stderr)
    return ev, fams


def headline(fams, rows, use, limit=0):
    """The leaderboard lines: the family table."""
    return [f"**GE 12SL, PTB-XL validation list, measurement families** (MAE / SD(12SL): the mean absolute error "
            "over the SD of 12SL's values, median over the family's entries; lower is a smaller error; the record "
            f"the bootstrap unit). Data use: {use}." + (f" Development run, --limit {limit}." if limit else ""), "",
            report.table(FAM_HEAD, family_rows(fams, rows), [None] * len(FAM_HEAD)), ""]


def chapter(folder, fams, rows, figs, n_recs, use, limit):
    """The generated blocks of the chapter (ecg-12lead-measurements/README.md) and its key figures."""
    rel = report.rel(folder, folder.parents[2])     # LATEST from <application>/
    note = (f" **Development run** (`--limit {limit}`): {n_recs} records only; not the benchmark's result."
            if limit else "")
    key = [n for n, _ in figs if n in ("family", "agreement_qt_int_global", "agreement_st_amp")]
    plus = data.db_info("ptbxl_plus")
    info = data.db_info("ptbxl")
    blocks = {
        "headline": "\n".join([(f"Data use: {use}. MAE/SD(12SL): the mean absolute error over the SD of 12SL's "
                               "values, the median over the family's exact entries; lower is a smaller error. Bold: "
                               "the paired 95 % interval against OSET's default excludes 0 after Holm adjustment "
                               "within its table "
                               f"(benchmarks/PROTOCOL.md).{note}"), "",
                               report.table(FAM_HEAD, family_rows(fams, rows), [None] * len(FAM_HEAD)), "",
                               (f"Full tables: [report]({rel}/report.md), [per-entry appendix]({rel}/appendix.md), "
                               f"[scores.csv]({rel}/scores.csv), LaTeX: [headline]({rel}/tables/headline.tex).")]),
        "figures": "\n".join(line for name, cap in figs if name in key for line in report.figure_md(name, cap)),
        "datasets": report.table(
            ["Database", "Version, terms of use", "DOI", "fs, leads", "Scored", "Annotator", "Split"],
            [["PTB-XL (PhysioNet)", f"{info['version']}, {info['licence']}",
              "[10.13026/kfzx-aw45](https://doi.org/10.13026/kfzx-aw45)", "500 Hz, 12 leads",
              f"{n_recs} records", "– (signals)", f"`{SPLIT}` / {LIST}: {use}"],
             ["PTB-XL+ (PhysioNet)", f"{plus['version']}, {plus['licence']}",
              "[10.13026/g6h6-7g88](https://doi.org/10.13026/g6h6-7g88)", "features of the 500 Hz records",
              f"the same {n_recs} records", "GE 12SL (reference); ECGDeli (compared method)",
              "the same list (rows of other records not read)"]], [None] * 7),
    }
    return {"blocks": blocks, "figures": key}


def _report(prov, args, rows, recs, sl, deli, ev, fams, pres, figs, n_tests, chance, failed, secs, use, seconds,
            folder, tex):
    ref = reference_row()
    info, plus = data.db_info("ptbxl"), data.db_info("ptbxl_plus")
    lines = [f"# {TITLE}", "", (f"OSET {prov}, {metadata.today()}. Protocol: benchmarks/PROTOCOL.md (protocol_version "
             f"{config.protocol()['protocol_version']}); {config.REVIEW}; this benchmark's protocol is in the module "
             "docstring of `benchmarks/ecg-12lead-measurements/ptbxl_12sl/benchmark.py`."), ""]
    lines += ["## Summary", "", ("OSET's 12-lead measurements (`ecg_features_12lead`) against GE 12SL's on the PTB-XL "
              f"validation list ({len(recs)} records), with ECGDeli's precomputed measurements as a compared method. "
              "Each entry is a 12SL measurement under one definition and unit; the per-lead entries pool their "
              "twelve leads. The headline is one score per family: the median over its entries of MAE / SD(12SL). "
              f"Reference row: {label(ref)}. Data use: {use}."
              + (f" **Development run**: only the first {args.limit} records (--limit); not the benchmark's result."
                 if args.limit else "")), ""]
    lines += headline(fams, rows, use, args.limit)
    lines += ["### P wave presence (agreement with 12SL's P_Found_Global; never bold)", "",
              report.table(P_HEAD, p_rows(pres, rows), [None] * len(P_HEAD)), ""]
    lines += ["## Data", "", (f"**PTB-XL** {info['version']} ({info['licence']}; {info['page']}): 12-lead records "
              f"of 10 s at 500 Hz (`records500`), read in µV. **PTB-XL+** {plus['version']} ({plus['licence']}; "
              f"{plus['page']}): `features/{SL_FILE}` (GE 12SL), `features/{DELI_FILE}`, "
              f"`{'/'.join(ecgdeli.FOLDER)}/` (ECGDeli: its per-lead features and its global points) and "
              f"`features/{DESC_FILE}` (the harmonized ids and units). Scored list: `config/splits/{SPLIT}.json` / "
              f"{LIST} ({len(recs)} records; 12SL rows {len(sl)}, ECGDeli rows {len(deli)}). History: "
              f"{config.split(SPLIT)['history'].get(LIST, '')}"), ""]
    lines += ["## Reference standard", "", ("**GE 12SL's measurements** (second in the reference order: "
              "concordance with a commercial program, not truth; there is no cardiologist measurement of these "
              "quantities on PTB-XL). 12SL measures each lead on its own median beat; the global intervals are "
              "12SL's global ones. Units, as PTB-XL+ harmonized them: amplitudes mV (Q, S and S' negative), "
              "durations ms, axes degrees (−89 to 269), rates bpm; ST_Amp116 (STM), ST_Amp18 (STE) and Tp_Amp are "
              "µV in the file although feature_description.csv names mV (their consistent_units_12sl is 1): the "
              "unit check below shows their medians beside those of the mV entries. A 12SL value 0 of "
              f"{', '.join(config.protocol()['measurements']['zero_not_measured'])} means \"not measured\" and is "
              "no reference value; elsewhere 0 is the size of an absent wave and is scored."), "",
              "### Unit check (validation rows, non-zero values)", "",
              report.table(["Entry", "12SL column", "PTB-XL+ unit", "consistent_units_12sl", "Median absolute value",
                            "Read as"], unit_check(sl), [None] * 6), ""]
    lines += methods_section(folder)
    lines += ["## Results", "", (f"Errors: method − 12SL in the entry's unit; the record is the bootstrap unit "
              f"(B = {config.protocol()['bootstrap']['resamples']}, seed {config.protocol()['bootstrap']['seed']}). "
              f"Paired comparisons with {label(ref)}: per entry ΔMAE / SD(12SL) on the keys both give, per family "
              "Δ family score on the entries both give; Holm within each table, Benjamini-Hochberg across both "
              f"({n_tests} tests, {chance:.1f} expected below α = {config.protocol()['alpha']} by chance). Bold: "
              "the paired 95 % interval excludes 0 after Holm adjustment within its table. Per-entry tables: "
              "[appendix.md](appendix.md); "
              f"LaTeX: [tables/{tex}](tables/{tex})."), ""]
    twins = identical_entries(ev, rows)
    if twins:
        lines += [("**Identical outputs**: " + "; ".join(f"{label(m)} = {label(t)} on {', '.join(ks)}"
                                                       for (m, t), ks in twins.items())
                   + ". The default delineation fuses the global points only; its per-lead points are the "
                     "per-beat median's, so the per-lead entries of the two OSET rows agree exactly."), ""]
    lines += ["### Diagnostics", "", report.table(
        ["Method", "Records failed", "Mean run time per record (s)"],
        [[label(m), failed[m], f"{secs[m]:.2f}" if np.isfinite(secs[m]) else "–"] for m in failed],
        [None, "d", None]), ""]
    lines += ["## Figures", ""]
    for name, cap in figs:
        lines += report.figure_md(name, cap)
    lines += ["## Comparison with the ecg-diagnosis test", "", ("The ecg-diagnosis project compared its GE "
              "measurement dictionary, computed from its own delineation, with the 12SL export (its "
              "tools/ptbxl_review_analyze.py, section b): per entry n, bias, SD of the difference, MAE, median "
              "|d|, MAE / SD of the reference and r, the per-lead entries pooled, on a sample of PTB-XL records, "
              "entries with at least 30 pairs ranked by MAE / SD. Here the same statistics per entry (the "
              "appendix) on the frozen by-patient validation list, with the record bootstrap, the coverage (misses "
              "counted), paired comparisons and the family scores of protocol_version 2. Its STM and STE entries "
              "(QRS offset + RR/16 and + RR/8) have no OSET feature; the nearest ones (J + 40 and J + 80 ms) are "
              "the approximate entries."), ""]
    lines += ["## Limitations", "",
              "- 12SL is an algorithm: these numbers are concordance with it, not accuracy.",
              ("- The definitions differ in details the entries cannot remove: 12SL's waves are cut at its own "
              "baseline on its median beat, OSET's at the level of its QRS onset on its average beat (amplitudes), "
              "12SL's global intervals are its own combination of the leads, ECGDeli's those of its own global "
              "points (the median over the beats)."),
              ("- ECGDeli's features are the PTB-XL+ authors' run, not reproduced here; their ids carry PTB-XL+'s "
              "mapping, which can join quantities measured differently (its amplitudes are the signed levels of its "
              "fiducial points)."),
              ("- MAE / SD(12SL) depends on the spread of 12SL's values on the scored keys: a quantity with little "
              "spread (a rate, a QRS count) scores poorly for a small error; read the per-entry errors in their "
              "units beside it."),
              ("- The default delineation (the 12SL-trained Bayesian fusion) was fitted on PTB-XL records against 12SL "
              "(no patient of the scored list): its agreement with 12SL is not independent of 12SL."), ""]
    lines += ["## References", ""] + report.references(
        ["ptbxl", "ptbxl_plus"], [report.EXTRA_REFERENCES["ptbxl_plus_doi"], report.EXTRA_REFERENCES["ecgdeli"]]) + [""]
    lines += ["## How to reproduce", ""] + report.reproduce(MODULE, sys.argv[1:], seconds, ["ptbxl", "ptbxl_plus"])
    return "\n".join(lines)


def _appendix(ev, rows, sl=None, deli=None, deli_defs=None):
    lines = [f"# {TITLE}: appendix", "", ("Every entry and method: the errors in the entry's unit (µV, ms, deg, bpm "
             "or count), MAE / SD(12SL) and the paired difference with the reference row (Δ = row − "
             "reference row on the keys both give). Back to the [report](report.md)."), "",
             "## Exact entries (the family scores)", "",
             report.table(ENTRY_HEAD, entry_rows(ev, rows, True), [None] * len(ENTRY_HEAD)), "",
             "## Approximate entries (not in the family scores)", "",
             report.table(ENTRY_HEAD, entry_rows(ev, rows, False), [None] * len(ENTRY_HEAD)), "",
             "## Entry definitions", "", ("Transforms: id (the entry's unit as given), uv (µV as given), mv (signed "
             "mV × 1000), mv_size (max(0, value) × 1000), mv_depth (max(0, −value) × 1000). 12SL measurements "
             "that OSET's ecg_features_12lead does not give, besides those marked '–' below: the P, P', QRS and "
             "T areas, P' and T' amplitudes and durations, S' duration, the per-lead P onset amplitude, the STM "
             "and STE levels (QRS offset + RR/16 and + RR/8), the T axis and the vectorcardiographic loops' "
             "12SL entries."), "", entry_definitions(), ""]
    if deli_defs:
        lines += ["## ECGDeli definitions check (never bold, not a choice)", "", ("How ECGDeli's global intervals "
                  "are read changes their agreement with 12SL. The scored definition (its own global points, the "
                  f"median over the beats; `benchmarks/common/external/ecgdeli.py`) was chosen on "
                  f"{ecgdeli.SELECTION_RECORDS} records of the PTB-XL v2 training pool, never on a scored record "
                  "(the same definition as ecg-fiducial-points/ptbxl_12sl). The table shows it beside the other "
                  "definitions and PTB-XL+ columns on the scored records, for transparency only: the median "
                  "difference ECGDeli − 12SL, its robust SD (1.4826 × MAD) and r, in ms, on the records both give. "
                  "PTB-XL+'s \"Global\" columns (ptbxl_plus_global) are the maxima over the leads, and its PR "
                  "columns need not end at the QRS onset (its PQ columns are the P onset to QRS onset interval of "
                  "12SL's PR)."), "",
                  report.table(DEF_HEAD, deli_definitions(sl or {}, deli or {}, deli_defs), [None] * len(DEF_HEAD)),
                  ""]
    return "\n".join(lines).rstrip() + "\n"


if __name__ == "__main__":
    main()
