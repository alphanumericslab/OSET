"""The R-peak detectors compared, their raw detections on a record, and the AAMI EC57 beat-by-beat scoring.

Detectors (config/methods.json, peak_detectors: label, function, kwargs, params), each run by ``detect`` on
overlap-and-discard 10 s windows (leads x samples, uV). Model (label) -> the call:

* "ecg_delineate_12lead R peaks (OSET)" (``pipeline``): oset.ecg.delineation.ecg_delineate_12lead(x, fs, leads,
  fiducial_source='average')['r_peaks'] (pace-spike removal, diagnostic prefilter, peak_det_likelihood on all leads,
  peak_det_refine_multilead, peak_det_reject_low_energy, peak_det_gap_search; the R peaks do not depend on
  fiducial_source);
* "peak_det_likelihood ENV (OSET)" (``likelihood``): oset.ecg.peak_detection.peak_det_likelihood(y, fs, None)[2] on
  all leads of y = oset.ecg.denoising.ecg_prefilter_diagnostic(x, fs, hp_cutoff=HP_CUTOFF_HZ)[0] (its consensus
  peaks: the first stage of the pipeline alone), with its default multilead mode ENV (the power envelope of all
  leads);
* "peak_det_likelihood EIG (OSET)", "peak_det_likelihood EIG-ENV, k = 1 / 2 / 3 (OSET)" (``likelihood_eig``,
  ``likelihood_eig_env_k*``): the same with params {'MULTILEAD_MODE': 'EIG'} or {'MULTILEAD_MODE': 'EIG-ENV',
  'NUM_EIG_COMPONENTS': k}, run only where the installed oset documents MULTILEAD_MODE and on the databases each one
  lists;
* "peak_det_likelihood ENV, lead II alone, reference-offset check (OSET)" (``likelihood_lead_ii``): the same on lead
  II alone (LUDB only), a check of the reference convention, not ranked;
* "Modified Pan-Tompkins (OSET)" (``modified_pan_tompkins``):
  oset.ecg.peak_detection.peak_det_modified_pan_tompkins(y[0], fs)[1] on the first lead of the same prefiltered y,
  with its default refractory period and T-wave rejection;
* "Modified Pan-Tompkins without refractory period, pre-2026 (OSET)" (``modified_pan_tompkins_no_refractory``):
  peak_det_modified_pan_tompkins(y[0], fs, refractory=False)[1] (the detector before 2026).

External detectors, not OSET (config/methods.json, external_peak_detectors; benchmark-only, never references):

* "NeuroKit2 0.3.0 ecg_peaks, <method>" (``neurokit_peaks_<method>``: neurokit, hamilton2002, engzeemod2012,
  christov2004, elgendi2010, kalidas2017): nk.ecg_peaks(nk.ecg_clean(lead, fs, method), fs, method,
  correct_artifacts=False) on one lead in mV (MLII or II, else the first signal;
  benchmarks.common.external.neurokit_peaks), on the same windows; skipped (with a message) when neurokit2 is not
  installed.

Scoring (ANSI/AAMI EC57): the annotated beats (AAMI classes N: N L R e j; S: A a J S; V: V E; F: F; Q: / f Q) and the
detections of the scored span are matched one to one within peak_match_ms (150 ms, the EC57 match window); a
matched beat is a TP, an unmatched beat a FN (counted in its class: the class sensitivities include the missed beats),
an unmatched detection a FP. The windows overlap by window_overlap_s on each side and keep only the detections in
their core; the cores tile the record, so no beat is lost at a window edge, and every annotated beat ends as TP or FN
(a count check raises otherwise).

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import time
import traceback
import warnings

import numpy as np

from benchmarks.common import config, data, matching, windows
from benchmarks.common.stats import MS_PER_S

#: the groups of config/methods.json holding the detectors: OSET's, then the external ones (not OSET)
GROUPS = ("peak_detectors", "external_peak_detectors")
#: key -> label, from config/methods.json
DETECTORS = {d["key"]: d["label"] for g in GROUPS for d in config.methods().get(g, [])}
#: key -> the method entry of config/methods.json (params, databases, requires_param, external)
SPECS = {d["key"]: d for g in GROUPS for d in config.methods().get(g, [])}
AAMI = data.AAMI
CLASSES = ("N", "S", "V", "F", "Q")
TB_CHARS = 800                  # characters: the end of a traceback kept per failed record
HP_CUTOFF_HZ = 0.5              # Hz: the prefilter's high-pass (the pipeline's default)
#: the call of each detector (reported)
CALLS = {"pipeline": "ecg_delineate_12lead(x, fs, leads, fiducial_source='average')['r_peaks'] (the R peaks do not "
                     "depend on fiducial_source)",
         "likelihood": f"peak_det_likelihood(ecg_prefilter_diagnostic(x, fs, hp_cutoff={HP_CUTOFF_HZ:g})[0], fs)[2] "
                       "(default params; consensus peaks)",
         "modified_pan_tompkins": f"peak_det_modified_pan_tompkins(ecg_prefilter_diagnostic(x, fs, "
                                  f"hp_cutoff={HP_CUTOFF_HZ:g})[0][0], fs)[1] (defaults: wlen 0.150 s, 10-33.3 Hz, th "
                                  "0.2, refractory on: 200 ms lockout, T-wave rejection within 360 ms)"}


def external(det):
    """True for a detector that is not OSET's (external_peak_detectors)."""
    return bool(SPECS[det].get("external"))


def supported(det):
    """True when `det` can run: an external detector needs its package (neurokit2); an OSET one needs its
    requires_param documented by the installed peak_det_likelihood (an unknown param would be ignored silently and
    the variant would repeat the default)."""
    if external(det):
        from benchmarks.common.external import neurokit_peaks
        return neurokit_peaks.available()
    need = SPECS[det].get("requires_param")
    if not need:
        return True
    from oset.ecg.peak_detection import peak_det_likelihood
    return need in (peak_det_likelihood.__doc__ or "")


def selected(names=None, db=None):
    """The detectors to run on database `db`: the named ones (all by default) that list `db` (or no database) and that
    the installed oset supports; the ones left out are printed."""
    if not names or names == "all":
        want = list(DETECTORS)
    else:
        want = [n.strip() for n in names.split(",") if n.strip()]
        bad = [n for n in want if n not in DETECTORS]
        if bad:
            raise SystemExit(f"unknown detector(s) {bad}; known: {list(DETECTORS)}")
    out = [d for d in DETECTORS if d in want and (db is None or db in SPECS[d].get("databases", [db]))]
    skip = [d for d in out if not supported(d)]
    if skip:
        print(f"detectors skipped (the installed peak_det_likelihood lacks their parameter, or neurokit2 is not "
              f"installed for the external ones): {', '.join(skip)}")
    return [d for d in out if d not in skip]


def ranked(dets):
    """The detectors of `dets` ranked in the tables (a 'check' detector serves one named check only)."""
    return [d for d in dets if SPECS[d].get("role") != "check"]


def call(d):
    """The reported call of detector `d`."""
    if d in CALLS:
        return CALLS[d]
    if external(d):
        m = SPECS[d]["kwargs"]["method"]
        return (f"neurokit2.ecg_peaks(neurokit2.ecg_clean(x[lead] / 1000, sampling_rate=fs, method={m!r}), "
                f"sampling_rate=fs, method={m!r}, correct_artifacts=False)[1]['ECG_R_Peaks'] (NeuroKit2 "
                f"{SPECS[d]['function'].split('NeuroKit2 ')[-1].rstrip(')')}; lead: MLII or II, else the first "
                "signal)")
    if d.startswith("modified_pan_tompkins"):
        kw = ", ".join(f"{k}={v}" for k, v in SPECS[d].get("kwargs", {}).items())
        return (f"peak_det_modified_pan_tompkins(ecg_prefilter_diagnostic(x, fs, hp_cutoff={HP_CUTOFF_HZ:g})[0][0], "
                f"fs, {kw})[1]")
    x = f"x[[{SPECS[d]['lead']}]]" if SPECS[d].get("lead") else "x"
    par = f", params={SPECS[d]['params']}" if SPECS[d].get("params") else ""
    return f"peak_det_likelihood(ecg_prefilter_diagnostic({x}, fs, hp_cutoff={HP_CUTOFF_HZ:g})[0], fs{par})[2]"


def methods_table(dets, folder):
    """The Methods section's table: every detector's label, OSET function (linked from the report's `folder` to its
    Python source and MATLAB twin), keyword arguments and input, training and the exact call."""
    from benchmarks.common import models, report
    rows = [[label(d), models.function_cell(SPECS[d]["function"], folder, external=external(d)),
             models.peak_kwargs(SPECS[d], HP_CUTOFF_HZ), "–", "`" + call(d) + "`"] for d in dets]
    return report.table(["Method", "OSET function", "Keyword arguments", "Training", "Call"], rows, [None] * 5)


def label(d):
    return DETECTORS[d]


def rates(r):
    """(Se, PPV) in % of a scores.csv row with tp, fn and fp (None where undefined)."""
    tp, fn, fp = (int(r[k]) for k in ("tp", "fn", "fp"))
    return (100 * tp / (tp + fn) if tp + fn else None), (100 * tp / (tp + fp) if tp + fp else None)


def index(d):
    """The detector's style key in every figure: its key (benchmarks.common.style.METHOD_STYLES)."""
    return d


def detect(x, fs, names, det, dominant=None):
    """R peaks (0-based samples of x) of detector `det`; a detector with a 'lead' reads that lead alone. For the
    pipeline, `dominant` (a list) receives the R peaks of its dominant QRS-shape cluster."""
    if external(det):
        # "NeuroKit2 0.3.0 ecg_peaks, <method>" (external, not OSET): one lead, ecg_clean then ecg_peaks
        from benchmarks.common.external import neurokit_peaks
        return neurokit_peaks.detect(x, fs, names, SPECS[det]["kwargs"]["method"])
    lead = SPECS[det].get("lead")
    if lead:
        x = x[[[n.lower() for n in names].index(lead.lower())]]
    if det == "pipeline":
        # "ecg_delineate_12lead R peaks (OSET)": ecg_delineate_12lead(x, fs, leads, fiducial_source='average')
        from oset.ecg.delineation import ecg_delineate_12lead
        out = ecg_delineate_12lead(x, fs, names, **SPECS[det]["kwargs"])
        r = np.asarray(out["r_peaks"], int)
        if dominant is not None:
            dominant += [int(v) for v, d in zip(r, out["dominant"]) if d]
        return r
    from oset.ecg.denoising import ecg_prefilter_diagnostic
    y = ecg_prefilter_diagnostic(x, fs, hp_cutoff=HP_CUTOFF_HZ)[0]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if det == "likelihood" or det.startswith("likelihood_"):
            # "peak_det_likelihood ENV / EIG / EIG-ENV, k (OSET)": peak_det_likelihood(y, fs, params)[2]
            from oset.ecg.peak_detection import peak_det_likelihood
            return np.asarray(peak_det_likelihood(y, fs, SPECS[det].get("params"))[2], int)
        if det.startswith("modified_pan_tompkins"):
            # "Modified Pan-Tompkins (OSET)" and its pre-2026 variant: peak_det_modified_pan_tompkins(y[0], fs, **kwargs)
            from oset.ecg.peak_detection import peak_det_modified_pan_tompkins
            return np.asarray(peak_det_modified_pan_tompkins(y[0], fs, **SPECS[det].get("kwargs", {}))[1], int)
    raise ValueError(det)


def raw_detections(rec, det, db, spans=None):
    """The detections of `det` on record `rec` of `db` over `spans` ([(first, last + 1)] samples; the whole record when
    None), in overlap-and-discard windows; a window the detector fails on detects nothing (counted)."""
    try:
        x, fs, names = data.read_record(db, rec)
        p = config.protocol()
        spans = spans or [(0, x.shape[1])]
        peaks, dom, sec, failed, nwin = [], [], [], 0, 0
        for lo, hi in spans:
            for s, e, c0, c1 in windows.windows(x.shape[1], fs, p["window_s"], p["window_overlap_s"], lo, hi):
                nwin += 1
                t0 = time.perf_counter()
                dw = [] if det == "pipeline" else None
                try:
                    pk = detect(x[:, s:e], fs, names, det, dw) + s
                except Exception:       # noqa: BLE001 - a failed window detects nothing; it is counted
                    pk, failed, dw = np.zeros(0, int), failed + 1, None
                sec.append(time.perf_counter() - t0)
                peaks += [int(v) for v in pk if c0 <= v < c1]
                # The beats the window keeps as dominant (its own QRS-shape clustering, 10 s at a time).
                dom += [int(v) + s for v in dw or () if c0 <= v + s < c1]
        out = {"rec": rec, "db": db, "fs": fs, "spans": [list(s) for s in spans], "peaks": sorted(set(peaks)),
               "windows": nwin, "failed_windows": failed, "seconds": sec}
        if det == "pipeline":
            out["dominant"] = sorted(set(dom))
        return out
    except Exception as e:      # noqa: BLE001
        return {"error": repr(e), "tb": traceback.format_exc()[-TB_CHARS:]}


def reference_beats(rec, spans=None):
    """[(sample, AAMI class)] of the MIT-BIH beat labels of `rec` inside `spans` (all when None)."""
    s, y = data.ann("mitdb", rec, "atr")
    out = [(int(a), AAMI[b]) for a, b in zip(s, y) if b in AAMI]
    if spans:
        out = [(a, c) for a, c in out if any(lo <= a < hi for lo, hi in spans)]
    return out


def vf_episodes(rec, db="mitdb"):
    """[(first, last + 1) samples] of the ventricular flutter or fibrillation episodes of `rec`: from a '[' to the
    next ']' annotation, and from a rhythm annotation '(VFL' or '(VF' to the next rhythm annotation."""
    s, y, aux = data.ann(db, rec, "atr", with_aux=True)
    out, start, rhythm_start = [], None, None
    for t, c, a in zip(s, y, aux):
        if c == "[":
            start = int(t)
        elif c == "]" and start is not None:
            out.append((start, int(t) + 1))
            start = None
        elif c == "+":
            if rhythm_start is not None:
                out.append((rhythm_start, int(t)))
                rhythm_start = None
            if a.startswith(("(VFL", "(VF")):
                rhythm_start = int(t)
    if rhythm_start is not None:
        out.append((rhythm_start, int(s[-1]) + 1))
    return out


def ec57_spans(rec, n, fs, learning_s=None):
    """(scored spans, excluded spans) of MIT-BIH record `rec` of n samples, from the EC57 switches of
    config/protocol.json: ec57_learning_period_s (bxb's default: comparison starts 5 minutes into the record; the
    argument `learning_s`, in s, overrides it) and ec57_exclude_vf (ventricular flutter and fibrillation episodes are
    not scored)."""
    p = config.protocol()
    learn = p["ec57_learning_period_s"] if learning_s is None else learning_s
    excl = [(0, min(n, round(learn * fs)))] if learn > 0 else []
    if p["ec57_exclude_vf"]:
        excl += vf_episodes(rec)
    # The scored spans are the complement of the union of the excluded spans.
    spans, c = [], 0
    for lo, hi in sorted(excl):
        if lo > c:
            spans.append((c, lo))
        c = max(c, hi)
    if c < n:
        spans.append((c, n))
    return spans, sorted(excl)


def dominant_counts(raw, beats, spans=None):
    """{AAMI class: [matched beats, matched beats the pipeline kept as dominant]} of one record (the beats of the
    scored spans matched one to one to the detections, as ``score``); None when the output has no dominant flags."""
    if "dominant" not in raw:
        return None
    fs = raw["fs"]
    ref = [a for a, _ in beats]
    peaks = [v for v in raw["peaks"] if spans is None or any(lo <= v < hi for lo, hi in spans)]
    pairs, _, _ = matching.match(ref, peaks, config.protocol()["peak_match_ms"] * fs / MS_PER_S)
    dom = set(raw["dominant"])
    out = {c: [0, 0] for c in CLASSES}
    for i, j in pairs:
        out[beats[i][1]][0] += 1
        out[beats[i][1]][1] += int(peaks[j] in dom)
    return out


def score(raw, beats, spans=None):
    """EC57 counts of one record: tp, fn, fp, per class [tp, n], the R errors (ms) of the matched beats. With
    `spans`, only the detections inside them are scored (the beats are expected to be cut to the same spans)."""
    fs = raw["fs"]
    ref = [a for a, _ in beats]
    peaks = [v for v in raw["peaks"] if spans is None or any(lo <= v < hi for lo, hi in spans)]
    pairs, missed, false = matching.match(ref, peaks, config.protocol()["peak_match_ms"] * fs / MS_PER_S)
    matching.check_counts(len(ref), len(peaks), pairs, missed, false)
    cls = {c: [0, 0] for c in CLASSES}
    for _, c in beats:
        cls[c][1] += 1
    for i, _ in pairs:
        cls[beats[i][1]][0] += 1
    return {"tp": len(pairs), "fn": len(missed), "fp": len(false), "cls": cls,
            "r_err": [float((peaks[j] - ref[i]) * MS_PER_S / fs) for i, j in pairs]}
