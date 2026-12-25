"""The archive tables of the R-peak detection benchmarks (benchmarks/common/archive.py; benchmarks/PROTOCOL.md,
"Stored results"): one row per reference beat (matched or not: its detection and time error) and one per unmatched
detection (a false detection), with the beat's AAMI class, whether it lies in the scored span and, on NSTDB, the
SNR and noise; and per (record, detector) the counts and the R-time errors (per_record, fiducial "R"). The matching
is the scoring's (common/matching, peak_match_ms), so the tables rescore to the report's counts. Nothing here is
scored.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from benchmarks.common import archive, config, matching
from benchmarks.common.stats import MS_PER_S


def _in(v, spans):
    return spans is None or any(lo <= v < hi for lo, hi in spans)


def record(sid, rec, det, raw, beats, spans=None, snr=None, noise=None, unit=None):
    """The detections rows and the per-record row of detector `det` on record `rec`: `beats` [(sample, AAMI
    class)] every reference beat of the record, `spans` the scored spans (None: all). The beats and detections
    inside the spans are matched as the scoring matches them; the others are written with in_scored_span 0."""
    t = archive.table("detections")
    if t is None:
        return
    fs = raw["fs"]
    ms = MS_PER_S / fs
    ref_in = [(a, c) for a, c in beats if _in(a, spans)]
    pk_in = [v for v in raw.get("peaks", []) if _in(v, spans)]
    pairs, _, false = matching.match([a for a, _ in ref_in], pk_in, config.protocol()["peak_match_ms"] / ms)
    rid = str(rec) if unit is None else f"{rec}:{unit}"
    paired = dict(pairs)
    for i, (a, c) in enumerate(ref_in):
        j = paired.get(i)
        t.add(scenario_id=sid, record=rid, method=det, kind="reference", ref_sample=a, ref_time_ms=a * ms,
              det_sample=pk_in[j] if j is not None else None, det_time_ms=pk_in[j] * ms if j is not None else None,
              error_ms=(pk_in[j] - a) * ms if j is not None else None, matched=j is not None, beat_class=c,
              in_scored_span=True, snr_dB=snr, noise=noise)
    for j in false:
        t.add(scenario_id=sid, record=rid, method=det, kind="detection", det_sample=pk_in[j],
              det_time_ms=pk_in[j] * ms, matched=False, in_scored_span=True, snr_dB=snr, noise=noise)
    if spans is not None:
        for a, c in beats:
            if not _in(a, spans):
                t.add(scenario_id=sid, record=rid, method=det, kind="reference", ref_sample=a, ref_time_ms=a * ms,
                      matched=False, beat_class=c, in_scored_span=False, snr_dB=snr, noise=noise)
        for v in raw.get("peaks", []):
            if not _in(v, spans):
                t.add(scenario_id=sid, record=rid, method=det, kind="detection", det_sample=v, det_time_ms=v * ms,
                      matched=False, in_scored_span=False, snr_dB=snr, noise=noise)
    e = np.asarray([(pk_in[j] - ref_in[i][0]) * ms for i, j in pairs], float)
    archive.table("per_record").add(
        scenario_id=sid, record=rid, lead="global", method=det, fiducial="R", n_ref=len(ref_in), n_found=len(pk_in),
        n_matched=len(pairs), mean_err_ms=float(e.mean()) if e.size else np.nan,
        sd_err_ms=float(e.std(ddof=1)) if e.size > 1 else np.nan,
        median_err_ms=float(np.median(e)) if e.size else np.nan, mae_ms=float(np.abs(e).mean()) if e.size else np.nan,
        sum_err_ms=float(e.sum()), sum_sq_err_ms2=float((e ** 2).sum()))
