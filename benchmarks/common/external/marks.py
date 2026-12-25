"""Marks of the external delineators and their layout in the raw outputs of the delineation benchmarks.

A **marks** dict is what an external delineator returns for one signal: the given R peaks ``r`` (0-based samples)
and, per lead, every point per R peak (``leads``: [ {point: [sample or None per R]} or None ]), with the multilead
(global) points per R peak (``multilead``) when the method has them.

The multilead rule of the single-lead methods (``median_over_leads``) is the one OSET applies to its single-lead
LSIM delineator in ecg_delineate_12lead (``external_outs``: "LSIM is single-lead, so a beat's global point is the
median of its lead points (rounded to a sample)"): per beat and point, the median over the leads that give the
point, rounded to a sample; None when no lead gives it. It is applied to every single-lead method here (NeuroKit2);
ecg-kit has its own multilead rules (SLR) and keeps them.

``raw_output`` lays the marks out as the raw output of a delineation benchmark (``delineation/raw.py``: ``record``
and ``window_output``), so the scoring of those benchmarks reads it unchanged:

    {"db", "rec", "method", "fs", "names", "n", "span", "seconds",
     "windows": [{"start", "core", "r", "beats", "dominant", "global", "lead_points", "avg_center",
                  "beat_leads"}]}

* the windows are those of ``raw.record`` (overlap-and-discard over the span, or one window when the span is short);
  the method runs once on the whole span (every beat sees its context, as ecg_delineate_12lead runs wavedet and LSIM
  on the record), and each beat goes to the window whose core holds its R peak;
* ``beats``: per beat its global points (record samples): ecg-kit's SLR marks, or the median over the leads;
* ``dominant``: the given dominant flags (those of the pipeline's beats), else every beat True;
* ``global`` and ``lead_points``: the window's "template" points, on an axis with the R peak at ``avg_center`` =
  ``start``: per wave, the median over the window's dominant beats of (point - R), when at least half of them give
  the whole wave (the merge rule of ecg_delineate_12lead, ``merge_beat_points``), else None. The lead-by-lead
  scoring of LUDB (``scoring.ludb_rows``) shifts a lead's template point by the beat's QRS-onset shift, as for OSET's
  methods;
* ``beat_leads`` (extra, ignored by today's scoring): per beat, {lead: {point: record sample or None}}, the
  method's own per-beat lead points, for a lead-by-lead scoring of the beats themselves.

``wavedet_martinez_output`` lays them out as ``raw.qtdb_wavedet`` does (per lead, every point per reference R peak,
under wavedet's field names), for the literature check wavedet_martinez.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import re

import numpy as np

#: the points of the delineation benchmarks (benchmarks.delineation.raw.FIDS)
FIDS = ("p_onset", "p_peak", "p_offset", "qrs_onset", "qrs_offset", "t_peak", "t_offset")
#: the waves of the merge rule (ecg_delineate_12lead, merge_beat_points)
WAVES = (("p_onset", "p_peak", "p_offset"), ("qrs_onset", "qrs_offset"), ("t_peak", "t_offset"))
#: wavedet's field names -> the point names (ecg-kit and OSET's reimplementation)
POINT_OF = {"Pon": "p_onset", "P": "p_peak", "Poff": "p_offset", "QRSon": "qrs_onset", "qrs": "qrs_fiducial",
            "Q": "q_peak", "R": "r_peak", "S": "s_peak", "QRSoff": "qrs_offset", "Ton": "t_onset", "T": "t_peak",
            "Tprima": "t_prime", "Toff": "t_offset"}
#: the fields of raw.qtdb_wavedet's output (raw.WAVEDET_FIELDS)
WAVEDET_FIELDS = {"Pon": "p_onset", "P": "p_peak", "Poff": "p_offset", "QRSon": "qrs_onset", "QRSoff": "qrs_offset",
                  "T": "t_peak", "Toff": "t_offset"}
STANDARD_LEADS = ("I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6")
_CANON = {re.sub(r"[^a-z0-9]", "", s.lower()): s for s in STANDARD_LEADS}
_CANON.update({"mlii": "II", "mli": "I", "mliii": "III"})


class Unavailable(RuntimeError):
    """An external method cannot run here (a missing package, program or source tree); the message says which."""


def lead_name(name):
    """The standard spelling of a lead name (I, II, aVR, V1 ...; case and punctuation ignored), as
    ecg_delineate_12lead normalises it; other names unchanged."""
    return _CANON.get(re.sub(r"[^a-z0-9]", "", str(name).lower()), str(name))


def _ok(v):
    return v is not None and np.isfinite(v)


def median_over_leads(leads, n_beats, points=FIDS):
    """The multilead rule of the single-lead methods: {point: [per beat: the median over the leads that give the
    point, rounded to a sample, or None]} (OSET's rule for its single-lead LSIM in ecg_delineate_12lead)."""
    out = {}
    for k in points:
        col = []
        for j in range(n_beats):
            v = [ld[k][j] for ld in leads if ld is not None and k in ld and _ok(ld[k][j])]
            col.append(round(float(np.median(v))) if v else None)
        out[k] = col
    return out


def merge_template(points, r):
    """Template points of a set of beats (``points``: [ {point: sample or None} ], ``r`` their R peaks): per wave,
    the median over the beats of (point - R), rounded, when at least half of the beats give the whole wave."""
    out = {k: None for k in FIDS}
    if not points:
        return out
    for wave in WAVES:
        have = [(p, rr) for p, rr in zip(points, r) if all(_ok(p.get(k)) for k in wave)]
        if 2 * len(have) >= len(points):
            for k in wave:
                out[k] = round(float(np.median([p[k] - rr for p, rr in have])))
    return out


def _windows(n, fs, span, protocol):
    from benchmarks.common import windows
    lo, hi = span
    if hi - lo <= protocol["window_s"] * fs * (1 + windows.TAIL_FRACTION):
        return [(lo, hi, lo, hi)]
    return windows.windows(n, fs, protocol["window_s"], protocol["window_overlap_s"], lo, hi)


def raw_output(marks, db, rec, method, fs, names, n, span=None, dominant=None, seconds=None, protocol=None,
               offset=0):
    """The raw output of a delineation benchmark (module text) from `marks` (R peaks and points in samples of the
    delineated signal, which starts at record sample `offset`)."""
    if protocol is None:
        from benchmarks.common import config
        protocol = config.protocol()
    span = [0, int(n)] if span is None else [int(span[0]), int(span[1])]
    names = [lead_name(s) for s in names]
    r = [int(v) + offset for v in marks["r"]]
    nb = len(r)
    ml = marks.get("multilead") or median_over_leads(marks["leads"], nb)

    def sh(v):
        return None if not _ok(v) else int(v) + offset

    glob = [{k: sh(ml.get(k, [None] * nb)[j]) for k in FIDS} for j in range(nb)]
    per = [{nm: {k: sh(ld[k][j]) if k in ld else None for k in FIDS}
            for nm, ld in zip(names, marks["leads"]) if ld is not None} for j in range(nb)]
    dom = [True] * nb if dominant is None else [bool(v) for v in dominant]
    wins = []
    for s, e, c0, c1 in _windows(int(n), fs, span, protocol):
        keep = [j for j in range(nb) if c0 <= r[j] < c1]
        dk = [j for j in keep if dom[j]] or keep
        tg = merge_template([glob[j] for j in dk], [r[j] for j in dk])
        lp = {}
        for nm in names:
            pts = [per[j].get(nm, {}) for j in dk]
            if any(pts):
                t = merge_template(pts, [r[j] for j in dk])
                lp[nm] = {k: (None if v is None else v + s) for k, v in t.items()}
        wins.append({"start": int(s), "core": [int(c0), int(c1)], "r": [r[j] for j in keep],
                     "beats": [glob[j] for j in keep], "dominant": [dom[j] for j in keep],
                     "global": {k: (None if v is None else v + s) for k, v in tg.items()},
                     "lead_points": lp, "avg_center": int(s), "beat_leads": [per[j] for j in keep]})
    return {"db": db, "rec": rec, "method": method, "fs": float(fs), "names": names, "n": int(n), "span": span,
            "windows": wins, "seconds": list(seconds) if seconds is not None else [],
            "multilead_rule": "method" if marks.get("multilead") else "median_over_leads"}


def wavedet_martinez_output(marks, rec, fs, names, r_source, seconds):
    """The layout of raw.qtdb_wavedet: {'rec', 'fs', 'names', 'r_source', 'r', 'leads': [ {point: [per R]} or None ],
    'seconds'}."""
    leads = [None if ld is None else {k: [None if not _ok(v) else int(v) for v in ld.get(k, [None] * len(marks["r"]))]
                                      for k in WAVEDET_FIELDS.values()} for ld in marks["leads"]]
    return {"rec": rec, "fs": float(fs), "names": list(names), "r_source": r_source,
            "r": [int(v) for v in marks["r"]], "leads": leads, "seconds": list(seconds)}
