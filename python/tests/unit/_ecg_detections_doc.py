"""The 12-lead detectors run as a chain, and their outputs in the layout of the stored ecg-diagnosis references.

``run_chain(ecg, fs, leads)`` runs ecg_delineate_12lead and the detectors in their dependency order (pacing, signal
quality, atrial activity, beat classes, rhythm, morphology). ``as_document(out)`` writes the detections in the layout
of the delineation document of the ecg-diagnosis project (the stored references of
tests/reference/ecg_diagnosis_data/ecg_detections/): record detections, per-lead detections, beat classes and usable
flags, p_waves, atrial_activity, atrial_cycle_ms, pace_spikes and lead_status, a missing value left out.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset.ecg.beats import beat_classify_12lead
from oset.ecg.delineation import ecg_delineate_12lead
from oset.ecg.morphology import (
    ecg_morphology_p_12lead,
    ecg_morphology_qrs_12lead,
    ecg_morphology_st_t_12lead,
)
from oset.ecg.pacing import pacing_analysis_12lead
from oset.ecg.rhythm import atrial_activity_12lead, rhythm_analysis_12lead
from oset.sqi import sqi_ecg_12lead

#: detections that are counts (int in the document)
INT_NAMES = {"pace_spike_associated_count", "flutter_fib_indicator_count", "capture_beats", "blocked_APC_count",
             "delta_wave_beats_count", "r_notch_count", "delta_wave_polarity"}
ATRIAL_NAMES = ("flutter_waves", "organized_atrial_activity", "flutter_fib_indicator_count",
                "atrial_activity_irregular", "consistent_p_morphology", "p_axis_varies", "P_waves",
                "edge_beat_p_unobserved")
PACING_NAMES = ("RV_paced_rhythm", "enough_unpaced", "pace_spike_before_P", "pace_spike_before_QRS",
                "pace_spike_associated_count")


def run_chain(ecg, fs, leads, delineation=None):
    """{name: output} of ecg_delineate_12lead and every detector, with default parameters."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d = ecg_delineate_12lead(ecg, fs, leads) if delineation is None else delineation
        pacing = pacing_analysis_12lead(ecg, fs, d, leads)
        quality = sqi_ecg_12lead(ecg, fs, d, leads, pacing=pacing)
        atrial = atrial_activity_12lead(d, fs, pacing=pacing)
        beats = beat_classify_12lead(ecg, fs, d, leads, atrial=atrial, pacing=pacing, quality=quality)
        rhythm = rhythm_analysis_12lead(d, fs, atrial=atrial, beats=beats)
        return {"delineation": d, "pacing": pacing, "quality": quality, "atrial": atrial, "beats": beats,
                "rhythm": rhythm, "morph_p": ecg_morphology_p_12lead(d, fs), "morph_qrs": ecg_morphology_qrs_12lead(d, fs),
                "morph_st_t": ecg_morphology_st_t_12lead(d, fs)}


def _value(name, v):
    """A detection value as the document holds it, or None (left out)."""
    if v is None:
        return None
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, str):
        return v
    v = float(v)
    if np.isnan(v):
        return None
    return int(v) if name in INT_NAMES else v


def _put(target, name, v):
    v = _value(name, v)
    if v is not None:
        target[name] = v


def as_document(out):
    """The detections of ``run_chain`` in the layout of the stored references."""
    d = out["delineation"]
    leads = list(d["leads"])
    det, lead_det = {}, {}
    pa, q, a, rh = out["pacing"], out["quality"], out["atrial"], out["rhythm"]
    if pa["examined"]:
        det["pace_spike_count"] = {lead: int(c) for lead, c in zip(leads, pa["pace_spike_count"])}
        for k in PACING_NAMES:
            _put(det, k, pa[k])
    det["technical_problem"] = q["technical_problem"]
    sqi = {lead: float(s) for lead, s in zip(leads, q["signal_quality_index"]) if np.isfinite(s)}
    if sqi:
        det["signal_quality_index"] = sqi
    _put(det, "channels_1_2_3_identical", q["channels_1_2_3_identical"])
    for k in ATRIAL_NAMES:
        _put(det, k, a[k])
    for k in rh:
        if k in ("examined", "av", "p_polarity", "marched_p"):
            continue
        _put(det, k, rh[k])
    for m in ("morph_p", "morph_qrs", "morph_st_t"):
        for k, v in out[m].items():
            if k in ("leads", "waves"):
                continue
            if isinstance(v, (list, np.ndarray)) and len(v) == len(leads):
                for lead, x in zip(leads, v):
                    x = _value(k, x)
                    if x is not None:
                        lead_det.setdefault(lead, {})[k] = x
            else:
                _put(det, k, v)
    status = {}
    for i, lead in enumerate(leads):
        st = {"present": q["present"][i]}
        if q["present"][i]:
            st.update({"partial": q["partial"][i], "artifact_grade": q["artifact_grade"][i],
                       "wander_grade": q["wander_grade"][i]})
        status[lead] = st
    b = out["beats"]
    nb = len(d["r_peaks"])
    return {"leads": leads, "detections": det, "lead_detections": lead_det,
            "beat_class": list(b["beat_class"]) if b["beat_class"] else [None] * nb,
            "usable": list(b["usable"]) if b["usable"] else [None] * nb,
            "p_waves": [int(o) for o in a["p_waves"]] if a["examined"] else None,
            "atrial_activity": a["atrial_activity"],
            "atrial_cycle_ms": None if np.isnan(a["atrial_cycle_ms"]) else float(a["atrial_cycle_ms"]),
            "pace_spikes": [{"chamber": c, "sample": int(s)} for s, c in zip(pa["pace_spikes"], pa["spike_chamber"])]
            if pa["examined"] else None,
            "lead_status": status, "failed": []}


def differences(ours, ref, rtol=0.0, where=""):
    """The differences between two documents (a list of str; floats compared within ``rtol``)."""
    out = []
    if isinstance(ref, dict) and isinstance(ours, dict):
        for k in sorted(set(ref) | set(ours), key=str):
            if k not in ours:
                out.append(f"{where}/{k}: missing (ref {ref[k]!r})")
            elif k not in ref:
                out.append(f"{where}/{k}: extra ({ours[k]!r})")
            else:
                out += differences(ours[k], ref[k], rtol, f"{where}/{k}")
        return out
    if isinstance(ref, (list, tuple)) and isinstance(ours, (list, tuple)):
        if len(ref) != len(ours):
            return [f"{where}: length {len(ours)} != {len(ref)}"]
        for i, (x, y) in enumerate(zip(ours, ref)):
            out += differences(x, y, rtol, f"{where}[{i}]")
        return out
    if isinstance(ref, float) and isinstance(ours, (int, float)) and not isinstance(ours, bool):
        if not (ours == ref or abs(ours - ref) <= rtol * max(abs(ref), 1.0)):
            out.append(f"{where}: {ours!r} != {ref!r}")
        return out
    if type(ours) is not type(ref) or ours != ref:
        out.append(f"{where}: {ours!r} != {ref!r}")
    return out
