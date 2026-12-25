"""The archive tables of the delineation benchmarks (benchmarks/common/archive.py; benchmarks/PROTOCOL.md, "Stored
results"), written from the rows a benchmark scores and the raw outputs it scored them from. Nothing here is scored:
the scores are computed by framework from the same rows, so a table rescored by its own columns gives the report's
numbers.

Per scenario (``delineation``):

* per_beat: every scored row (reference beat, lead or 'global', point or interval, method) with its reference and
  method values, the error, the matched / within-CSE / on-bound flags, the search window, the absolute times, the
  method's beat index and the reason of a missing value;
* per_record: per (record, lead, method, point or interval) the counts, the error statistics of the pairs and the
  record's reference and method values (medians over its beats);
* method_points: every beat of every method (matched or not: the unmatched ones are the false detections of a fully
  annotated record), its global points, its own lead points (external methods) or the window's template lead points
  and the beat's shift (OSET's methods: a beat's lead points are the template's, shifted);
* ref_beats: the reference beats with their RR intervals, AAMI class and labels;
* fusion: the Bayesian fusion's internals per window and point (raw.fusion_trace);
* annotations/<db>/<scenario>/<record>.oset: every method's points, the reference points scored (method id 0) and
  the input R peaks (method id 1) in one WFDB annotation file per record (archive.write_wfdb);
* rep_beats/<db>/<record>.npz: the default method's average beat (uV) and its R sample;
* records.csv: the record's lists, fs, leads, duration, reference beats and noise context.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import io

import numpy as np

from benchmarks.common import archive, config
from benchmarks.common.stats import MS_PER_S
from benchmarks.ecg_fiducial_points import methods as M
from benchmarks.ecg_fiducial_points.raw import FIDS
from benchmarks.ecg_fiducial_points.scoring import method_beats

#: WFDB symbol of a point: onsets '(', ends ')', peaks the wave's own code
POINT_SYMBOL = {"p_onset": "(", "p_peak": "p", "p_offset": ")", "qrs_onset": "(", "qrs_offset": ")", "t_peak": "t",
                "t_offset": ")"}
TIME_BASES = ("beat", "none")   # "beat": a row's beat is its reference R sample; "none": no absolute time


def _f(v):
    try:
        v = float(v)
    except (TypeError, ValueError):
        return float("nan")
    return v


def _ok(v):
    return v is not None and np.isfinite(_f(v))


def wave(k):
    return k.split("_")[0]


def lead_index(names):
    """{lead name: chan} in the record's lead order (archive.GLOBAL_CHAN is the global points'); at most 127 leads."""
    out = {str(n): i for i, n in enumerate(names)}
    if len(out) >= archive.GLOBAL_CHAN:
        raise OverflowError(f"{len(out)} leads: a WFDB chan below {archive.GLOBAL_CHAN} is needed for each")
    return out


def _lead_chan(chans, nm):
    if nm == "global":
        return archive.GLOBAL_CHAN
    if nm not in chans:
        chans[nm] = len(chans)
        lead_index(chans)
    return chans[nm]


def beat_lead_points(raw, mb=None):
    """{beat index: {lead: {point: samples}}} of a raw output, as the lead-by-lead scoring takes them
    (scoring.ludb_rows): the method's own per-beat lead points (``beat_leads``, the external methods), else the
    window's template lead points shifted by the beat's QRS-onset shift (dominant beats only)."""
    r, pts, dom, win = mb or method_beats(raw)
    out = {}
    for j in range(len(r)):
        w = raw["windows"][win[j]]
        if w.get("beat_leads") is not None:
            bl = w["beat_leads"][w["r"].index(r[j])]
            out[j] = {nm: {k: v for k, v in (lp or {}).items() if _ok(v)} for nm, lp in bl.items()}
            continue
        gq, bq = w["global"].get("qrs_onset"), pts[j].get("qrs_onset")
        if not (dom[j] and _ok(gq) and _ok(bq)):
            continue
        sh = bq - gq
        out[j] = {nm: {k: v + sh for k, v in lp.items() if _ok(v)} for nm, lp in w["lead_points"].items()}
    return out


def delineation(cond, db, rows, fs, out=None, reference="", time_base="beat", ref_ctx=None, params=None,
                lists=None, annotate=True):
    """Write the archive tables of one scenario: `rows` {method: numpy columns} (with scoring.EXTRA_COLUMNS),
    `out` {method: {record: raw output}} (None: no method tables), `ref_ctx` {record: [reference beat context]}
    (``qtdb_ref_context``, ``ludb_ref_context``), `lists` {record: [split/list]}. Returns the scenario id (None when
    the run keeps no archive)."""
    if not archive.recording():
        return None
    sid = archive.scenario(archive.bench_tag(), db, cond, reference, fs_Hz=fs, time_base=time_base,
                           **(params or {}))
    p = config.protocol()
    tol, cse = p["point_tolerance_ms"], p["cse_tolerance_ms"]
    ms = MS_PER_S / fs
    pb, pr = archive.table("per_beat"), archive.table("per_record")
    ref_pts = {}                    # record -> {(beat, lead, point): reference sample}
    for m, a in rows.items():
        mid = archive.method_id(m)
        n = a["rec"].size
        groups = {}
        for i in range(n):
            k, rec, ld = a["point"][i], str(a["rec"][i]), str(a["lead"][i])
            ref, val, det, err = a["ref"][i], a["val"][i], bool(a["detected"][i]), a["err"][i]
            pair = np.isfinite(ref) and np.isfinite(val) and det
            matched = bool(pair and abs(err) <= tol[k])
            within = bool(pair and k in cse and abs(err) <= cse[k])
            why = str(a["why"][i]) if "why" in a else ""
            if pair and not matched:
                why = "beyond_tolerance"
            elif np.isfinite(val) and not np.isfinite(ref):
                why = "no_reference"
            beat = a["beat"][i]
            point = k in FIDS and time_base == "beat"
            r_t = beat * ms if time_base == "beat" else np.nan
            pb.add(scenario_id=sid, record=rec, lead=ld, ref_beat=int(beat), method=m, method_id=mid, fiducial=k,
                   stratum=a["stratum"][i], ref_ms=ref, method_ms=val if det else np.nan,
                   error_ms=err if pair else np.nan, ref_time_ms=r_t + ref if point else np.nan,
                   method_time_ms=r_t + val if point and det else np.nan, r_time_ms=r_t, detected=det,
                   matched=matched, within_cse=within, on_bound=int(a["bound"][i]),
                   bound_lo_ms=a["bnd_lo"][i] if "bnd_lo" in a else np.nan,
                   bound_hi_ms=a["bnd_hi"][i] if "bnd_hi" in a else np.nan,
                   method_beat=int(a["mbeat"][i]) if "mbeat" in a else -1, missing_reason=why)
            if point and np.isfinite(ref):
                ref_pts.setdefault(rec, {})[(int(beat), ld, k)] = beat + ref / ms
            groups.setdefault((rec, ld, k), []).append(i)
        for (rec, ld, k), ix in groups.items():
            ix = np.asarray(ix)
            ref, val, det, err = a["ref"][ix], a["val"][ix], a["detected"][ix], a["err"][ix]
            pair = np.isfinite(ref) & np.isfinite(val) & det
            e = err[pair & (np.abs(np.where(pair, err, np.inf)) <= tol[k])]
            pr.add(scenario_id=sid, record=rec, lead=ld, method=m, fiducial=k, n_ref=int(np.isfinite(ref).sum()),
                   n_found=int((np.isfinite(val) & det).sum()), n_matched=int(e.size),
                   n_within_cse=int((np.abs(err[pair]) <= cse[k]).sum()) if k in cse else None,
                   mean_err_ms=float(e.mean()) if e.size else np.nan,
                   sd_err_ms=float(e.std(ddof=1)) if e.size > 1 else np.nan,
                   median_err_ms=float(np.median(e)) if e.size else np.nan,
                   mae_ms=float(np.abs(e).mean()) if e.size else np.nan, sum_err_ms=float(e.sum()),
                   sum_sq_err_ms2=float((e ** 2).sum()),
                   ref_median_ms=float(np.median(ref[np.isfinite(ref)])) if np.isfinite(ref).any() else np.nan,
                   method_median_ms=(float(np.median(val[np.isfinite(val) & det]))
                                     if (np.isfinite(val) & det).any() else np.nan))
    for rec, ctx in (ref_ctx or {}).items():
        t = archive.table("ref_beats")
        for c in ctx:
            t.add(scenario_id=sid, record=rec, **c)
    if out:
        method_tables(sid, db, out, rows, fs, ref_pts if annotate and time_base == "beat" else None)
    recs = sorted({str(r) for a in rows.values() for r in a["rec"]})
    for rec in recs:
        archive.record_info(db, rec, lists=(lists or {}).get(rec, []), fs_Hz=fs,
                            ref_beats_n=len(ref_ctx[rec]) if ref_ctx and rec in ref_ctx else None)
    return sid


def method_tables(sid, db, out, rows, fs, ref_pts=None):
    """method_points, fusion, the annotation files and the representative beats of the raw outputs `out`."""
    mp, fu = archive.table("method_points"), archive.table("fusion")
    ms = MS_PER_S / fs
    match = {}                      # (method, record, beat index) -> reference beat
    for m, a in rows.items():
        for rec, b, j in zip(a["rec"], a["beat"], a.get("mbeat", ())):
            if j >= 0:
                match[(m, str(rec), int(j))] = int(b)
    recs = sorted({r for m in out for r in out[m]}, key=str)
    for rec in recs:
        events, chans, names = [], {}, None
        for m in out:
            raw = out[m].get(rec)
            if not isinstance(raw, dict) or "error" in raw or not raw.get("windows"):
                continue
            mid = archive.method_id(m)
            # the record's leads in the delineator's spelling (the lead names of the scored rows)
            names = names or list(raw["windows"][0].get("lead_points") or {}) or raw.get("names")
            if names and not chans:
                chans.update(lead_index([str(n) for n in names]))
            mb = method_beats(raw)
            r, pts, dom, win = mb
            leads = beat_lead_points(raw, mb)
            for j in range(len(r)):
                w = raw["windows"][win[j]]
                kk = w["r"].index(r[j])
                cc = (w.get("cluster_corr") or [None] * (kk + 1))[kk] if w.get("cluster_corr") else None
                code = ((w.get("codes") or {}).get("beats") or [""] * (kk + 1))[kk] if w.get("codes") else ""
                rb = match.get((m, str(rec), j), -1)
                base = {"scenario_id": sid, "record": str(rec), "method": m, "method_id": mid, "method_beat": j,
                        "window": win[j], "r_sample": r[j], "dominant": bool(dom[j]), "cluster_corr": cc,
                        "ref_beat": rb}
                gated = {wave(p) for p in (w.get("fusion") or {}).get("gated_out", [])}
                for ci, k in enumerate(FIDS):
                    v = pts[j].get(k)
                    ch = code[ci] if ci < len(code) else ""
                    why = "" if _ok(v) else ("gated" if ch == "x" and wave(k) in gated
                                             else {"a": "absent", "x": "not_delineated"}.get(ch, "absent"))
                    mp.add(**base, lead="global", fiducial=k, time_samples=v if _ok(v) else None,
                           time_ms=v * ms if _ok(v) else None, missing_reason=why)
                    if _ok(v):
                        events.append((float(v), POINT_SYMBOL[k], mid, archive.GLOBAL_CHAN,
                                       archive.WAVE_NUM[wave(k)], str(j)))
                for nm, lp in leads.get(j, {}).items():
                    ch = _lead_chan(chans, nm)
                    for k, v in lp.items():
                        if k in POINT_SYMBOL and _ok(v):
                            events.append((float(v), POINT_SYMBOL[k], mid, ch, archive.WAVE_NUM[wave(k)], str(j)))
                    if w.get("beat_leads") is not None:
                        for k in FIDS:
                            v = lp.get(k)
                            mp.add(**base, lead=nm, fiducial=k, time_samples=v if _ok(v) else None,
                                   time_ms=v * ms if _ok(v) else None, missing_reason="" if _ok(v) else "absent")
                if m == M.DEFAULT:
                    events.append((float(r[j]), "N", archive.METHOD_ID_RPEAKS, archive.GLOBAL_CHAN,
                                   archive.WAVE_NUM["qrs"], str(j)))
            for wi, w in enumerate(raw["windows"]):
                # The window's template points (OSET's methods: every dominant beat's lead points are these, shifted)
                for nm, lp in (w.get("lead_points") or {}).items():
                    for k in FIDS:
                        v = lp.get(k)
                        mp.add(scenario_id=sid, record=str(rec), method=m, method_id=mid, method_beat=-1, window=wi,
                               r_sample=w.get("avg_center"), lead=nm, fiducial=k, ref_beat=-1,
                               time_samples=v if _ok(v) else None, time_ms=v * ms if _ok(v) else None,
                               missing_reason="" if _ok(v) else "absent")
                fusion_rows(fu, sid, str(rec), m, wi, w)
            rep_beat(db, str(rec), m, raw)
        if ref_pts is not None:
            for (beat, ld, k), v in (ref_pts.get(str(rec)) or {}).items():
                events.append((float(v), POINT_SYMBOL[k], archive.METHOD_ID_REFERENCE, _lead_chan(chans, ld),
                               archive.WAVE_NUM[wave(k)], str(beat)))
            if events:
                archive.write_wfdb(archive.run_dir() / "annotations" / db / _sid_dir(sid) / str(rec), events, fs)


def _sid_dir(sid):
    return sid.split("/", 1)[0] + "~" + sid.rsplit("/", 1)[-1]


def fusion_rows(t, sid, rec, m, wi, w):
    """The fusion table's rows of window `w` (its raw.fusion_trace and the fusion's info)."""
    tr, info = w.get("fusion_trace"), w.get("fusion") or {}
    if not tr and not info:
        return
    applied = set(info.get("weights") or {})
    for e in tr or []:
        k = e.get("point")
        var = e.get("variance_ms2")
        all_gated = bool(e.get("events")) and not any((e.get("used") or {}).values())
        t.add(scenario_id=sid, record=rec, method=m, window=wi, fiducial=k, components_json=e.get("components"),
              corrected_json=e.get("corrected"), present_json=e.get("present"), gated_json=e.get("gated"),
              weights_json=e.get("weights"), fused_ms=e.get("fused_ms"),
              predicted_sd_ms=float(np.sqrt(var)) if var is not None and var >= 0 else None, all_gated=all_gated,
              applied=k in applied, order_rule=bool(e.get("fused_ms") is not None and k not in applied
                                                    and not all_gated),
              fallback=info.get("fallback") or w.get("fallback") or "", failed_json=info.get("failed") or {},
              excluded=";".join(info.get("excluded") or []))
    if not tr and info.get("fallback"):
        t.add(scenario_id=sid, record=rec, method=m, window=wi, fallback=info.get("fallback"),
              failed_json=info.get("failed") or {}, excluded=";".join(info.get("excluded") or []))


def rep_beat(db, rec, m, raw):
    """rep_beats/<db>/<rec>.npz from the default method's raw output (its stored average beat, uV) and the
    record's noise context (records.csv: medians over windows and leads)."""
    if m != M.DEFAULT:
        return
    ctx = [w.get("context") or {} for w in raw["windows"]]
    sq = [c.get("sqi") or {} for c in ctx]

    def med(key, src):
        v = [x for c in src for x in (c.get(key) or []) if x is not None and np.isfinite(x)]
        return float(np.median(v)) if v else None
    archive.record_info(db, rec, n_leads=len(raw.get("names") or []), leads=";".join(map(str, raw.get("names") or [])),
                        duration_s=raw["n"] / raw["fs"] if raw.get("n") else None,
                        noise_wander_uV_per_s=med("max_baseline_slope_uv_s", sq),
                        noise_artifact_frac=med("artifact_frac", sq), noise_sqi_dB=med("signal_quality_index", sq),
                        noise_powerline_uV=med("powerline_uv", ctx))
    for wi, c in enumerate(ctx):
        if c.get("avg_beat_uv"):
            p = archive.run_dir() / "rep_beats" / db / f"{rec}.npz"
            if p.exists():
                return
            leads = list(raw["windows"][wi].get("lead_points") or raw.get("names") or [])
            if db == "ptbxl":
                off, corr = sl12_alignment(rec, c["avg_beat_uv"], c.get("avg_center"), leads, raw["fs"])
                archive.record_info(db, rec, sl12_align_ms=off, sl12_align_corr=corr)
            buf = io.BytesIO()
            np.savez_compressed(buf, avg_beat_uV=np.asarray(c["avg_beat_uv"], np.float32),
                                avg_center=np.asarray(c.get("avg_center") if c.get("avg_center") is not None else -1),
                                window=np.asarray(wi), window_start=np.asarray(raw["windows"][wi]["start"]),
                                fs_Hz=np.asarray(raw["fs"]), leads=np.asarray([str(n) for n in leads]),
                                beats_used=np.asarray(c.get("avg_beats_used") or 0), method=np.asarray(m))
            archive.atomic_bytes(p, buf.getvalue())
            return


def rr_context(r_all, r):
    """(RR before, RR after) in samples of the beat at sample r among the beat samples r_all (sorted; NaN at the
    ends or when r is not among them)."""
    i = int(np.searchsorted(r_all, r))
    if i >= len(r_all) or r_all[i] != r:
        # a reference beat not in the beat track: its neighbours by position
        prev = r - r_all[i - 1] if i > 0 else np.nan
        nxt = r_all[i] - r if i < len(r_all) else np.nan
        return prev, nxt
    return (r - r_all[i - 1] if i > 0 else np.nan), (r_all[i + 1] - r if i + 1 < len(r_all) else np.nan)


def qtdb_ref_context(rec, annotator, beats, fs):
    """The ref_beats rows of the QTDB reference beats `beats` (scoring.qtdb_reference): RR from the source
    database's beat labels (.atr) when the record has them, else from the annotator's own beats."""
    from benchmarks.common import data
    if data.has_ann("qtdb", rec, "atr"):
        s, y = data.ann("qtdb", rec, "atr")
        track = np.unique([int(v) for v, c in zip(s, y) if c in data.BEAT_CODES])
    else:
        track = np.unique([b["r"] for b in beats])
    ms = MS_PER_S / fs
    out = []
    for b in beats:
        p, n = rr_context(track, b["r"])
        out.append({"ref_beat": b["r"], "r_time_ms": b["r"] * ms, "rr_prev_ms": p * ms, "rr_next_ms": n * ms,
                    "aami_class": b["stratum"], "label": b["label"], "type_source": b["type_source"],
                    "annotator": annotator})
    return out


def ludb_ref_context(beats, fs):
    """The ref_beats rows of the LUDB reference beats `beats` (scoring.ludb_reference; RR between them: LUDB marks
    every beat of its 10 s)."""
    track = np.asarray(sorted(b["id"] for b in beats))
    ms = MS_PER_S / fs
    out = []
    for b in beats:
        p, n = rr_context(track, b["id"])
        out.append({"ref_beat": b["id"], "r_time_ms": b["id"] * ms, "rr_prev_ms": p * ms, "rr_next_ms": n * ms,
                    "aami_class": "", "label": "", "type_source": "", "annotator": "ludb",
                    "n_leads_marked": b["n_leads"]})
    return out


def list_membership(split_names):
    """{record: [split/list]} of the split files `split_names`."""
    out = {}
    for name in split_names:
        for lst, recs in config.split(name)["lists"].items():
            for r in recs:
                out.setdefault(str(r), []).append(f"{name}/{lst}")
    return out



def _band(hr):
    lo, hi = config.protocol()["strata"]["heart_rate_bpm"]
    if hr is None or not np.isfinite(hr):
        return None
    return f"<{lo:g}" if hr < lo else f">{hi:g}" if hr > hi else f"{lo:g}-{hi:g}"


def _hr_from(samples, fs):
    s = np.unique(np.asarray(samples, float))
    return float(MS_PER_S * 60.0 / (np.median(np.diff(s)) * MS_PER_S / fs)) if s.size > 1 else None


def ludb_record_info(recs, fs):
    """records.csv fields of LUDB records (taped reads only): the heart rate from the reference beats, the
    reference QRS across leads, the header diagnoses (the database's statement lines; never its age and sex lines)
    and the strata flags the reports use (extras.LUDB_*)."""
    from benchmarks.ecg_fiducial_points import extras
    from benchmarks.ecg_fiducial_points.scoring import ludb_reference
    wide = config.protocol()["strata"]["wide_qrs_ms"]
    for r in recs:
        b = ludb_reference(str(r), fs)
        hr = _hr_from([x["id"] for x in b], fs)
        q = [(x["across"]["qrs_offset"] - x["across"]["qrs_onset"]) * MS_PER_S / fs for x in b
             if "qrs_onset" in x["across"] and "qrs_offset" in x["across"]]
        qrs = float(np.median(q)) if q else None
        dx = extras.ludb_diagnoses(str(r))
        low = " ".join(dx).lower()
        rhythm = next((d.split(":", 1)[1].strip() for d in dx if d.lower().startswith("rhythm:")), None)
        archive.record_info("ludb", r, hr_bpm=hr, hr_band=_band(hr), ref_qrs_ms=qrs,
                            wide_qrs=None if qrs is None else qrs >= wide,
                            paced=any(c in low for c in extras.LUDB_PACED),
                            af_flutter=any(c in low for c in extras.LUDB_NO_P),
                            lvh="left ventricular hypertrophy" in low, ludb_diagnoses=";".join(dx),
                            ludb_rhythm=rhythm)


@archive.taped("export.sl12_statements")
def sl12_statements(ids):
    """{ecg_id: [12SL statement codes]} of PTB-XL+ labels/12sl_statements.csv for the records `ids` (codes only)."""
    import ast
    import csv

    from benchmarks.common import data
    want = {int(i) for i in ids}
    out = {}
    with open(data.db_dir("ptbxl_plus") / "labels" / "12sl_statements.csv", newline="", encoding="utf-8-sig") as f:
        for row in csv.DictReader(f):
            try:
                eid = int(float(row["ecg_id"]))
            except (KeyError, ValueError):
                continue
            if eid in want:
                out[eid] = [str(c) for c in ast.literal_eval(row.get("statements") or "[]")]
    return out


def ptbxl_record_info(recs):
    """records.csv fields of PTB-XL records: the patient id, the SCP and 12SL statement codes, 12SL's heart rate
    and QRS duration and the strata flags (extras.PTBXL_*). No date, age, sex or report text is read into the
    archive."""
    from benchmarks.ecg_fiducial_points import extras
    from benchmarks.ecg_fiducial_points.ptbxl_12sl.benchmark import patients
    from benchmarks.ecg_fiducial_points.scoring import sl_table
    codes, rr, sl, pat = extras.scp_codes(), extras.sl_rr(), sl_table(), patients()
    st = sl12_statements(sorted(int(r) for r in recs))
    wide = config.protocol()["strata"]["wide_qrs_ms"]
    for r in recs:
        r = str(r)
        c = codes.get(r, set())
        hr = 60.0 * MS_PER_S / rr[r] if rr.get(r) else None
        qrs = sl.get(int(r), {}).get("QRSdur")
        pid = pat.get(r) or pat.get(str(int(r)))
        try:
            pid = str(int(float(pid)))
        except (TypeError, ValueError):
            pass
        archive.record_info("ptbxl", r, patient_id=pid, scp_codes=";".join(sorted(c)),
                            sl12_statements=";".join(st.get(int(r), [])), hr_bpm=hr, hr_band=_band(hr),
                            ref_qrs_ms=qrs, wide_qrs=None if qrs is None else qrs >= wide,
                            paced=bool(c & set(extras.PTBXL_PACED)), af_flutter=bool(c & set(extras.PTBXL_NO_P)),
                            lvh="LVH" in c)


def mitdb_record_info(recs, db="mitdb"):
    """records.csv fields of MIT-BIH-format records: the heart rate from the beat labels (.atr), the DS1 / DS2
    group (config/splits/mitdb.json), the paced records and the AF / flutter rhythm annotations."""
    from benchmarks.common import data
    sp = config.split("mitdb")["lists"] if db == "mitdb" else {}
    for r in recs:
        r = str(r)
        if not data.has_ann(db, r, "atr"):
            continue
        s, y, aux = data.ann(db, r, "atr", True)
        fs = data.record_shape(db, r)[0]
        hr = _hr_from([v for v, c in zip(s, y) if c in data.BEAT_CODES], fs)
        grp = ("DS1" if r in sp.get("tune", []) or r in sp.get("validation", []) else
               "DS2" if r in sp.get("test", []) else "paced" if r in sp.get("paced", []) else None)
        archive.record_info(db, r, hr_bpm=hr, hr_band=_band(hr), mitdb_group=grp,
                            paced=(r in sp.get("paced", [])) if sp else any(c == "/" for c in y),
                            af_flutter=any(a.startswith(("(AFIB", "(AFL")) for a in aux))


@archive.taped("export.sl12_median_beat")
def sl12_median_beat(eid):
    """(leads x samples in uV, fs, lead names) of the 12SL median beat of PTB-XL record `eid` (PTB-XL+
    median_beats/12sl), or None when it is not there."""
    from benchmarks.common import data
    p = data.db_dir("ptbxl_plus") / "median_beats" / "12sl" / f"{int(eid) // 1000 * 1000:05d}" / f"{int(eid):05d}_medians"
    if not p.with_suffix(".hea").exists():
        return None
    import wfdbx
    wfdbx.wfdbquiet()
    try:
        x, fs, names = data.read_signals(p)
    except OSError:
        # PTB-XL+ names these records "ge_median_beats_wfdb/<id>_medians" in their own headers, which WFDB-x
        # refuses; their signals are 32-bit samples with a gain and a baseline per signal (format 32)
        x, fs, names = _format32(p)
    finally:
        wfdbx.wfdbverbose()
    return np.round(np.asarray(x, float) * data.UV_PER_MV, 1), fs, names


def _format32(p):
    """(x in mV, signals x samples; fs; names) of a WFDB record of format-32 signals in one file, from its header."""
    lines = [ln for ln in p.with_suffix(".hea").read_text().splitlines() if ln.strip() and not ln.startswith("#")]
    head = lines[0].split()
    nsig, fs = int(head[1]), float(head[2].split("/")[0])
    gains, bases, names = [], [], []
    for ln in lines[1:1 + nsig]:
        f = ln.split()
        if f[1] != "32":
            raise OSError(f"{p}: format {f[1]}, not 32")
        g = f[2].split("/")[0]
        gain, base = (float(g.split("(")[0]), float(g.split("(")[1].rstrip(")"))) if "(" in g else (float(g), 0.0)
        gains.append(gain)
        bases.append(base)
        names.append(f[8] if len(f) > 8 else f"ECG{len(names) + 1}")
    d = np.fromfile(p.with_suffix(".dat"), dtype="<i4").reshape(-1, nsig).astype(float)
    return ((d - np.asarray(bases)) / np.asarray(gains)).T, fs, names


def sl12_alignment(eid, avg, center, names, fs):
    """(offset in ms, correlation) that aligns OSET's average beat `avg` (leads x samples, uV, R at sample `center`)
    with the 12SL median beat of the record (median_alignment). None when unavailable."""
    try:
        got = sl12_median_beat(eid)
    except (OSError, ValueError) as e:
        print(f"  12SL median beat of {eid}: {e!r}")
        return None, None
    return median_alignment(got, avg, center, names, fs)


@archive.taped("export.unig_median_beat")
def unig_median_beat(eid):
    """(leads x samples in uV, fs, lead names) of the Uni-G median beat of PTB-XL record `eid` (PTB-XL+
    median_beats/unig, 500 Hz, 1.2 s), or None when it is not there."""
    from benchmarks.common import data
    sub = config.protocol()["commercial_references"]["unig"]["median_beats"]
    p = data.db_dir("ptbxl_plus") / sub / f"{int(eid) // 1000 * 1000:05d}" / f"{int(eid):06d}_medians"
    if not p.with_suffix(".hea").exists():
        return None
    x, fs, names = data.read_signals(p)
    return np.round(np.asarray(x, float) * data.UV_PER_MV, 1), fs, names


def unig_alignment(eid, avg, center, names, fs):
    """(offset in ms, correlation) that aligns OSET's average beat with the Uni-G median beat of the record
    (median_alignment). None when unavailable."""
    try:
        got = unig_median_beat(eid)
    except (OSError, ValueError) as e:
        print(f"  Uni-G median beat of {eid}: {e!r}")
        return None, None
    return median_alignment(got, avg, center, names, fs)


def median_alignment(got, avg, center, names, fs):
    """(offset in ms, correlation) that aligns OSET's average beat `avg` (leads x samples, uV, R at sample `center`)
    with a reference's median beat `got` (leads x samples, fs, names): the lag maximising the correlation summed over
    the common leads; the offset is the position of OSET's R on the median beat's axis, from its first sample (ms).
    (None, None) when either beat is missing, the rates differ or no lead is common."""
    if got is None or avg is None or not np.size(avg):
        return None, None
    sl, fs2, nm2 = got
    if float(fs2) != float(fs):
        return None, None
    common = [(names.index(n), nm2.index(n)) for n in names if n in nm2]
    if not common:
        return None, None
    a = np.nan_to_num(np.asarray(avg, float)[[i for i, _ in common]])
    b = np.nan_to_num(np.asarray(sl, float)[[j for _, j in common]])
    a -= a.mean(axis=1, keepdims=True)
    b -= b.mean(axis=1, keepdims=True)
    best, lag = -np.inf, 0
    for k in range(-a.shape[1] + 1, b.shape[1]):
        # a sample i of OSET's beat sits at i + k on the median beat's axis
        i0, i1 = max(0, -k), min(a.shape[1], b.shape[1] - k)
        if i1 - i0 < a.shape[1] // 2:
            continue
        x, y = a[:, i0:i1].ravel(), b[:, i0 + k:i1 + k].ravel()
        d = np.linalg.norm(x) * np.linalg.norm(y)
        c = float(x @ y / d) if d else -np.inf
        if c > best:
            best, lag = c, k
    return (center + lag) * MS_PER_S / fs, best
