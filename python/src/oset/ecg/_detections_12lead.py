"""
_detections_12lead - Shared private helpers of the 12-lead detectors: the delineation seen as one record, the QRS
windows of the average beats, the atrial-activity helpers and the common constants. Not part of the public API.

The detectors (beat_classify_12lead, ecg_morphology_p_12lead / _qrs / _st_t, pacing_analysis_12lead,
atrial_activity_12lead, rhythm_analysis_12lead, sqi_ecg_12lead) read the fiducial points in the delineator's naming
(``named_points`` of the result: p_onset ... t_offset, u_onset ...), where a point known to be absent is None and a
point not delineated is left out. The global points they read are the delineator's own (``named_points["own"]``,
before the Bayesian fusion), for two reasons: the fused points are calibrated to a reference's interval measurements
(12SL by default) and lose non-conducted P waves, and the detectors were tuned on the delineator's own points (the
P-wave template, the QRS and ST-T windows).

``DelineationView`` is the result of ecg_delineate_12lead seen as one record: leads, signals, beats with their
points, average beats with their points and the delineator's own global points. Two signals are kept:

- the filtered ECG of the delineation (baseline wander and mains removed, pace spikes blanked), on which the waves
  are measured;
- the recorded ECG (only the unit converted), on which the pace spikes and the signal quality are measured, since
  the delineation blanks the pace spikes before its filters.

The artifact helpers (artifact_input, artifact_windows) implement the Philips AFACT muscle-artifact criterion on the
recorded ECG, with mains interference notched first since Philips grades AC noise separately (LINE). The atrial
helpers (local_p_search, corr_at, atrial_state) work on the QRS-cancelled residual of atrial_activity_12lead, and the
RR helpers (rr_clusters, rr_patterned) recognize regularly irregular rhythms such as ventricular bigeminy.

References:
    Philips, DXL ECG Algorithm Physician's Guide, PN 453564106411, Revision J (PH110C), 12/2025 (the AFACT artifact
    criterion; AC noise graded apart, LINE).

Revision History:
    2026: First release in the ecg-diagnosis project (the record context of ecg_diagnosis/delineate/context.py).
    2026: Moved to OSET; corr_at takes its lag range from the caller (p_corr_lag_ms); mains_notched split out of
          artifact_input (also used by the flat-segment test of sqi_ecg_12lead).
    2026 (v5.1.0): morph also gives None when the wave window of the lead is missing or too short (it raised, so
          one lead with a P or T wave of fewer than 4 samples stopped the whole record); raw_rows accepts a
          samples x leads array, as the MATLAB helper and ecg_delineate_12lead do.

Authors:
    Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from itertools import pairwise

import numpy as np

from oset._compat import mround
from oset.ecg._lead_names import lead_name

#: The linearly independent leads of the 12-lead ECG (the limb leads III, aVR, aVL, aVF are derived from I and II).
INDEPENDENT = ("I", "II", "V1", "V2", "V3", "V4", "V5", "V6")
MS_PER_S = 1000.0           # ms per s
#: the paced kinds of a beat (oset.ecg.pacing.pace_spike_classify)
PACED_KINDS = ("atrial", "ventricular", "av", "biventricular")
#: count: fewest samples of a segment (a wave, an envelope window) for its extremes, area or onset: an interior
#: extreme needs a neighbor on each side. A guard against degenerate input, in samples (6 ms at 500 Hz), not a
#: physiological limit
MIN_SEGMENT_SAMPLES = 3
NOTCH_PAD_FACTOR = 3        # count: scipy filtfilt's default pad length over the longer coefficient vector


def nan_to_none(v):
    """None for a NaN or None value, else the float (the delineation's NaN-coded numbers as optional values)."""
    if v is None:
        return None
    v = float(v)
    return None if np.isnan(v) else v


def raw_rows(ecg, leads, lead_names=None):
    """The rows of the recorded ECG (uV) for the leads of a delineation, in their order.

    ``ecg`` is the array given to ecg_delineate_12lead (leads x samples, uV; a 1-D vector is one lead, and samples
    x leads is accepted when its column count, and not its row count, is the number of lead names, or of delineated
    leads without ``lead_names``, as ecg_delineate_12lead accepts it). With ``lead_names`` (the names given
    with it) the rows are selected by name, so a lead the delineation left out (all NaN or flat) is skipped; without
    them ``ecg`` must have one row per delineated lead, in the delineation's order. Every run of NaN samples, of any
    length, is linearly interpolated over the finite samples, as ecg_delineate_12lead does (a NaN would spread
    through every filter).
    """
    x = np.atleast_2d(np.asarray(ecg, dtype=float))
    # Map the given rows to the delineated leads: by name when names are given, else by position.
    if lead_names is None:
        if x.shape[0] != len(leads) and x.shape[1] == len(leads):
            x = x.T                                  # samples x leads
        if x.shape[0] != len(leads):
            raise ValueError(f"ecg has {x.shape[0]} rows for {len(leads)} delineated leads: give lead_names")
        rows = list(x)
    else:
        names = [lead_name(n) for n in lead_names]
        if x.shape[0] != len(names) and x.shape[1] == len(names):
            x = x.T                                  # samples x leads
        if len(names) != x.shape[0]:
            raise ValueError(f"{x.shape[0]} signals for {len(names)} lead names")
        missing = [lead for lead in leads if lead not in names]
        if missing:
            raise ValueError(f"leads {missing} of the delineation are not in lead_names")
        rows = [x[names.index(lead)] for lead in leads]
    # missing samples: every NaN run, of any length, linearly interpolated over the finite ones
    out = []
    for row in rows:
        finite = np.isfinite(row)
        if finite.any() and not finite.all():
            idx = np.arange(row.size)
            row = np.interp(idx, idx[finite], row[finite])
        out.append(row)
    return np.vstack(out) if out else np.zeros((0, x.shape[1]))


class DelineationView:
    """One record's delineation (see the module docstring).

    Built from the result of ecg_delineate_12lead and, for the detectors that read the recorded signal, the recorded
    ECG (mapped to the delineated leads by raw_rows). Without beat points (a failed delineation: ``named_points``
    empty) the view has no beats, no average beats and no average-beat points, so every detector returns its
    not-examined result.

    Attributes: ``fs``; ``leads`` (tuple); ``signals`` (leads x samples, the filtered ECG, uV); ``raw`` (leads x
    samples, the recorded ECG, uV, or None); ``r_peaks``; ``beats`` (list of {"r_peak", "normal", "points"});
    ``avg`` ({lead: average beat}); ``avg_points`` ({lead: point dict}); ``global_points``; ``detection_points`` (the
    delineator's own global points); ``labels``, ``lags``, ``cluster_corr`` (per beat); ``p_sync``; ``beat_p_corr``
    (per beat, None without a P match).
    """

    def __init__(self, delineation, fs, ecg=None, lead_names=None):
        # Signals: the filtered ECG of the delineation and, when given, the recorded ECG mapped to the same leads.
        d = delineation
        self.fs = float(fs)
        self.leads = tuple(d["leads"])
        self.signals = np.asarray(d["ecg_filtered"], dtype=float)
        self.raw = None if ecg is None else raw_rows(ecg, self.leads, lead_names)
        if self.raw is not None and self.raw.shape != self.signals.shape:
            raise ValueError(f"ecg rows {self.raw.shape} do not match the delineation's signals {self.signals.shape}")
        self.r_peaks = np.asarray(d["r_peaks"], dtype=int)
        # Beats and their points (none when the delineation failed and named_points is empty).
        named = d.get("named_points") or {}
        info = d.get("info") or {}
        nb = self.r_peaks.size if named else 0
        dom = np.asarray(d["dominant"], dtype=bool)
        beat_pts = named.get("beats") or []
        self.beats = [{"r_peak": int(self.r_peaks[i]), "normal": bool(dom[i]), "points": beat_pts[i]}
                      for i in range(nb)]
        avg = np.asarray(d["avg_beat"], dtype=float)
        self.avg = {lead: avg[i] for i, lead in enumerate(self.leads)} if nb else {}
        self.avg_points = {lead: (named.get("leads") or [{}] * len(self.leads))[i]
                           for i, lead in enumerate(self.leads)} if nb else {}
        # Global points: the fused ones, and the delineator's own ones that the detectors read (the fused ones when no
        # fusion ran).
        self.global_points = dict(named.get("global") or {})
        self.detection_points = dict(named.get("own") or {}) or self.global_points
        # Per-beat shape clusters, alignment lags and template correlations; the P-wave synchrony of the record.
        self.labels = np.asarray(d["beat_labels"], dtype=int)
        self.lags = np.asarray(d["beat_lags"], dtype=int)
        self.cluster_corr = np.asarray(d["cluster_corr"], dtype=float)
        self.p_sync = nan_to_none(info.get("p_sync"))
        self.beat_p_corr = [nan_to_none(v) for v in np.asarray(info.get("beat_p_corr", []), dtype=float)]

    def lead(self, name):
        """The filtered signal of a lead."""
        return self.signals[self.leads.index(name)]

    def ms(self, n_samples):
        """Samples to ms."""
        return MS_PER_S * n_samples / self.fs


def is_number(v):
    """True for a finite int or float that is not a bool."""
    return v is not None and not isinstance(v, (bool, np.bool_)) and isinstance(
        v, (int, float, np.integer, np.floating)) and bool(np.isfinite(float(v)))


def per_lead(leads, values, default=None):
    """A list over ``leads`` of ``values[lead]`` (``default`` where a lead has none): a per-lead output of flags or
    labels in the order of the delineated leads."""
    return [values.get(lead, default) for lead in leads]


def per_lead_float(leads, values):
    """A 1-D float array over ``leads`` of ``values[lead]`` (NaN where a lead has none): a per-lead output of
    numbers in the order of the delineated leads."""
    return np.asarray([float(values[lead]) if lead in values else np.nan for lead in leads], dtype=float)


def morph(fn, *args, **kw):
    """``fn(*args, **kw)`` (a morphology function of oset.ecg.morphology on one lead), or None when that lead cannot
    be measured: its beat contains NaN (the function then raises ValueError("beat contains NaN")), or its wave window
    is missing or too short (WaveWindowError: e.g. a P or T wave of fewer samples than p_min_samples /
    t_min_samples). Any other ValueError is raised."""
    # imported here: oset.ecg.morphology imports this module
    from oset.ecg.morphology._morphology_common import WaveWindowError

    try:
        return fn(*args, **kw)
    except WaveWindowError:
        return None
    except ValueError as e:
        if "beat contains NaN" not in str(e):
            raise
        return None


def mains_notched(raw, fs, mains_hz=(50.0, 60.0), mains_q=30.0):
    """The recorded ECG (leads x samples) with the mains frequencies ``mains_hz`` (Hz) below the Nyquist frequency
    notched: zero-phase iirnotch of quality factor ``mains_q``, each in turn."""
    from scipy.signal import filtfilt, iirnotch

    x = np.asarray(raw, float)
    for f0 in mains_hz:
        if f0 < fs / 2 and x.shape[1]:
            b, a = iirnotch(f0, mains_q, fs)
            # scipy's default pad length, at most the record less one sample (a record of a few samples).
            x = filtfilt(b, a, x, axis=1, padlen=min(NOTCH_PAD_FACTOR * max(len(a), len(b)), x.shape[1] - 1))
    return x


def artifact_input(raw, fs, pacing=None, mains_hz=(50.0, 60.0), mains_q=30.0):
    """The recorded ECG prepared for the artifact strokes: the pace spikes of ``pacing`` (a result of
    pacing_analysis_12lead) removed (oset.ecg.pacing.pace_spike_remove over their extent) and the mains frequencies
    ``mains_hz`` (Hz) below the Nyquist frequency notched (zero-phase iirnotch of quality factor ``mains_q``).

    Mains interference is notched because Philips grades AC noise apart from muscle artifact (LINE against
    AFACT). The pace spikes are removed because a spike (0.1-2 ms, hundreds of uV) is itself an up-and-down stroke
    above the stroke limit: every paced beat would count as artifact."""
    from oset.ecg.pacing.pace_spike_remove import pace_spike_remove

    # Remove the pace spikes over their measured extent, then notch the mains.
    x = np.asarray(raw, float)
    if pacing is not None and pacing.get("examined") and len(pacing.get("pace_spikes", ())):
        x = pace_spike_remove(x, pacing["pace_spikes"], fs, extent=pacing.get("spike_extent"))
    return mains_notched(x, fs, mains_hz, mains_q)


def artifact_windows(raw, fs, pacing, stroke_uv, strokes_per_s, stroke_counts_as, mains_hz, mains_q):
    """(artifact flags leads x 1-s windows, stroke counts, window starts) of the recorded ECG: a window has artifact
    when its strokes of more than ``stroke_uv`` (uV; oset.sqi.sqi_stroke_count) number more than ``strokes_per_s``;
    ``stroke_counts_as`` "cycle" counts an up and a down excursion as one stroke, "excursion" each.

    This is the Philips AFACT criterion, 'more than 16 up-and-down strokes exceeding 1mm in amplitude ... within 1
    second'; whether an 'up-and-down stroke' is one excursion or an up and a down one is not printed ("cycle" by
    default, the reading that flags fewer leads of clean records). The windows are 1 s, as the criterion counts.
    Raises ValueError for another ``stroke_counts_as``."""
    from oset.sqi.sqi_stroke_count import sqi_stroke_count

    if stroke_counts_as not in ("cycle", "excursion"):
        raise ValueError(f"stroke_counts_as: {stroke_counts_as!r} is not 'cycle' or 'excursion'")
    # Strokes above stroke_uv counted per lead in 1-s windows; a "cycle" is an up and a down excursion, so half of them.
    counts, starts = sqi_stroke_count(artifact_input(raw, fs, pacing, mains_hz, mains_q), fs, stroke_uv, 1.0)
    if stroke_counts_as == "cycle":
        counts = counts // 2
    return counts > strokes_per_s, counts, starts


def qrs_leads(v, window):
    """The QRS window of every lead whose QRS can be analyzed on the average beat.

    [(lead, beat, onset, offset)] for every lead with an average beat and numeric QRS points (offset after onset).
    ``window`` "union" widens the lead's own window to the record's (global) QRS points: a lead's own points can
    cut a slow terminal S wave or a delta wave (seen on PTB-XL RBBB and WPW records), and the global points bound
    every lead's QRS (earliest onset in any lead to the latest offset in any lead). "lead" keeps the lead's own
    points. Leads without numeric QRS points are left out; ValueError for an unknown ``window``.
    """
    if window not in ("union", "lead"):
        raise ValueError(f"qrs_window: {window!r} is not 'union' or 'lead'")
    # The record's QRS bounds (delineator's own global points), used to widen each lead's window in "union" mode.
    g = v.detection_points if v.detection_points else {}
    g_on, g_off = g.get("qrs_onset"), g.get("qrs_offset")
    out = []
    for lead in v.leads:
        x = v.avg.get(lead)
        pts = v.avg_points.get(lead) if v.avg_points.get(lead) else {}
        on, off = pts.get("qrs_onset"), pts.get("qrs_offset")
        # Keep only leads with an average beat and a well-ordered numeric QRS onset and offset.
        if x is not None and is_number(on) and is_number(off) and off > on:
            on, off = float(on), float(off)
            if window == "union" and is_number(g_on) and is_number(g_off) and g_off > g_on:
                on, off = min(on, float(g_on)), max(off, float(g_off))
            out.append((lead, np.asarray(x, dtype=float), on, off))
    return out


def local_p_search(a, lo, hi, fs, k=None):
    """A P wave the record-wide threshold missed, looked for in the samples [lo, hi) of the atrial envelope (e.g.
    before a premature beat): the largest envelope peak there, outside the QRS mask (``local_p_mask_guard_s``), at
    least ``k`` (``local_p_noise_k``) times the envelope noise and ``abs_th_uv`` in amplitude. Returns its onset (the
    envelope below ``local_p_onset_frac`` of the peak, at most ``local_p_onset_max_s`` before it, as
    atrial_peak_detect) or None: a window shorter than three samples, no envelope noise estimate, or no peak there
    passing both thresholds. ``a`` is the working analysis (``_analysis``), lo and hi are samples."""
    p = a["params"]
    k = p["local_p_noise_k"] if k is None else k
    env = a["info"]["envelope"]
    noise = a["info"]["noise"]
    mask = a["mask"]
    n = env.size
    # Keep one sample on each side inside the envelope so every candidate has two neighbors for the peak test.
    lo, hi = max(mround(lo), 1), min(mround(hi), n - 1)
    if hi - lo < MIN_SEGMENT_SAMPLES or not np.isfinite(noise):
        return None
    # Local maxima of the envelope, away from the masked QRS (the QRS cancellation residue is not a P wave).
    g = mround(p["local_p_mask_guard_s"] * fs)
    seg = env[lo:hi]
    pk = [lo + i for i in range(1, seg.size - 1) if seg[i] >= seg[i - 1] and seg[i] >= seg[i + 1]
          and not mask[max(lo + i - g, 0):lo + i + g + 1].any()]
    if not pk:
        return None
    # The largest one, accepted above the local noise threshold and the absolute amplitude floor.
    c = max(pk, key=lambda j: env[j])
    raw = a["info"].get("amplitude_envelope")
    if env[c] < k * noise or (raw is not None and raw[c] < p["abs_th_uv"]):
        return None
    # Onset: walk back from the peak until the envelope falls below a fraction of it (not into the QRS mask).
    lim = max(c - mround(p["local_p_onset_max_s"] * fs), 0)
    o = c
    while o > lim and env[o] > p["local_p_onset_frac"] * env[c] and not mask[o - 1]:
        o -= 1
    return int(o)


def corr_at(a, onset, fs, lag_ms):
    """Multilead correlation of the residual at a P onset with the P template of the average beat: the template's
    P onset to P offset in every atrial lead, both mean-removed per lead, the Pearson correlation over all leads at
    once, maximized over lags within lag_ms (ms) to absorb the onset error of the event. NaN without a template or
    when the template window does not fit in the record at any lag."""
    if a.get("tpl") is None:
        return np.nan
    # Template: the P wave of the average beat in every atrial lead, mean-removed per lead.
    t_on, _, t_off = a["tp"]
    seg = a["tpl"][:, t_on:t_off + 1]
    seg = seg - seg.mean(axis=1, keepdims=True)
    r = a["residual"]
    # Slide the template over +-lag_ms around the event onset; a lag whose window leaves the record is skipped.
    L = mround(lag_ms * fs / MS_PER_S)
    best = -np.inf
    for lag in range(-L, L + 1):
        s0 = mround(onset) + lag
        s1 = s0 + seg.shape[1]
        if s0 < 0 or s1 > r.shape[1]:
            continue
        # Pearson correlation over all leads at once (one correlation of the stacked, mean-removed segments).
        b = r[:, s0:s1] - r[:, s0:s1].mean(axis=1, keepdims=True)
        den = np.sqrt(np.sum(seg * seg) * np.sum(b * b))
        if den > 0:  # a flat segment has no defined correlation
            best = max(best, float(np.sum(seg * b) / den))
    return best if np.isfinite(best) else np.nan


def rr_clusters(vals, gap):
    """The sorted values split at gaps above ``gap`` (same unit as the values): a single-linkage clustering of 1-D
    values, returned as lists of values in increasing order; [] for no values."""
    vs = np.sort(np.asarray(vals, float))
    if vs.size == 0:
        return []
    # Walk the sorted values and start a new cluster at every gap wider than ``gap``.
    cl, cur = [], [vs[0]]
    for a, b in pairwise(vs):
        if b - a > gap:
            cl.append(cur)
            cur = []
        cur.append(b)
    cl.append(cur)
    return cl


def rr_patterned(rr, gap_ms, max_clusters, min_rr, min_share, share):
    """A repeating ('regularly irregular') RR pattern such as bigeminy or trigeminy: the RR intervals fall into 2 ..
    ``max_clusters`` clusters (split at gaps above ``gap_ms``), each holding at least ``min_share`` of the intervals,
    and the sequence of cluster labels repeats with a period of 2 or 3 at ``share`` of the positions or more; needs
    ``min_rr`` intervals. Such a pattern is ventricular ectopy at a fixed coupling, not the irregularity of atrial
    fibrillation.

    Parameters
    ----------
    rr : array_like
        RR intervals (ms), in time order.
    gap_ms : float
        Gap between sorted RR intervals that splits two clusters (ms).
    max_clusters : int
        Most clusters of a pattern (count).
    min_rr : int
        Fewest RR intervals (count).
    min_share : float
        Smallest share of the intervals in each cluster (unitless).
    share : float
        Smallest share of the positions where the cluster label repeats after the period (unitless).

    Returns
    -------
    bool
        A repeating RR pattern (False with too few intervals or not 2 .. max_clusters clusters).
    """
    # Two or more well-populated RR clusters are needed (one cluster is a regular rhythm, many are irregular).
    rr = np.asarray(rr, float)
    cl = rr_clusters(rr, gap_ms)
    if not (1 < len(cl) <= max_clusters) or rr.size < min_rr:
        return False
    if min(len(c) for c in cl) < min_share * rr.size:
        return False
    # Label each interval by its cluster (the upper edges split the sorted values), then test the label sequence for
    # a period of 2 or 3 beats.
    edges = [c[-1] for c in cl[:-1]]
    lab = np.searchsorted(edges, rr, side="left")
    for period in (2, 3):  # bigeminy and trigeminy
        if lab.size > period and np.mean(lab[period:] == lab[:-period]) >= share:
            return True
    return False


def events_list(ev):
    """The [(onset, corr, from_beat)] form of an ``events`` dict of atrial_activity_12lead."""
    return [(int(o), float(c), bool(f)) for o, c, f in zip(ev["onset"], ev["corr"], ev["from_beat"])]


def atrial_state(atrial):
    """The working form of an atrial_activity_12lead result for beat_classify_12lead and rhythm_analysis_12lead (the
    form their methods read, rebuilt from the output's fixed keys): a dict with
    ``rows``, ``residual``, ``mask``, ``info``, ``tpl``, ``tp``, ``params``, ``activity``, ``evidence``, ``march``,
    ``merged`` and ``core_p`` (the events as (onset, corr, from_beat) and the beats' P waves as (beat, onset,
    peak)); {} when the record was not examined."""
    if atrial is None or not atrial.get("examined"):
        return {}
    an = atrial["analysis"]
    bp = atrial["beat_p"]
    return {"rows": an["rows"], "residual": an["residual"], "mask": an["mask"], "info": an["info"],
            "tpl": an["template"], "tp": an["template_points"], "params": atrial["params"],
            "activity": atrial["atrial_activity"], "evidence": atrial["evidence"], "march": atrial["march"],
            "merged": events_list(atrial["events"]),
            "core_p": [(int(i), mround(o), mround(k)) for i, o, k in zip(bp["beat"], bp["onset"], bp["peak"])]}
