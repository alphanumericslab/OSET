"""NeuroKit2's ECG delineators (ecg_delineate, methods "dwt", "cwt" and "peak"): external comparison methods.

Labels: "NeuroKit2 0.3.0 ecg_delineate, dwt", "..., cwt", "..., peak". They are compared methods, never references.
NeuroKit2 (terms: README.md) is a benchmark-only dependency: it is not a dependency of oset (never in
python/pyproject.toml) and is imported lazily; without it every call raises ``Unavailable`` naming the package
(``pip install neurokit2``). Written for NeuroKit2 0.3.0 (the version is recorded in each output).

Usage, as NeuroKit2 documents it (ecg_delineate: "ecg_cleaned: the cleaned ECG channel as returned by
ecg_clean()"), lead by lead:

    cleaned = nk.ecg_clean(lead_mV, sampling_rate=fs)                  # method "neurokit" (default)
    _, waves = nk.ecg_delineate(cleaned, rpeaks=r, sampling_rate=fs, method=m)

* the R peaks are GIVEN (``rpeaks``), so NeuroKit2's QRS detection is not part of the comparison; ``sampling_rate``
  is fs (Hz). Every other argument is NeuroKit2's default (show False, check False);
* ``ecg_clean`` "neurokit" (0.3.0): a 0.5 Hz high-pass Butterworth filter of order 5 (zero phase) and a 50 Hz
  powerline filter; NeuroKit2 states no unit, its examples are in mV, and its thresholds are relative to the signal,
  so the lead is passed in mV;
* method defaults (0.3.0): "dwt": the signal resampled to 2000 Hz, the discrete (a-trous) wavelet transform of 9
  scales, P and T peaks, onsets and ends and the QRS onset and end from the wavelet scales, the Q and S peaks from
  the "peak" method; "cwt": the continuous wavelet transform (gaus1, scales 1, 2, 4, 8, 16) for the P and T peaks
  (between consecutive R peaks) and the onsets and ends; "peak": the zero crossings of the derivatives in each
  heartbeat segment (``ecg_segment``): P, Q, S, T peaks, P onset and T end only.

Mapping of NeuroKit2's keys to the benchmark points (``KEYS``):

    ECG_P_Onsets  -> p_onset       ECG_P_Peaks -> p_peak      ECG_P_Offsets -> p_offset
    ECG_R_Onsets  -> qrs_onset     ECG_R_Offsets -> qrs_offset (the QRS onset and end: "dwt" and "cwt" only)
    ECG_T_Onsets  -> t_onset       ECG_T_Peaks -> t_peak      ECG_T_Offsets -> t_offset
    ECG_Q_Peaks   -> q_peak        ECG_S_Peaks -> s_peak      (kept, not scored)

"dwt" and "cwt" give the QRS onset and end as ECG_R_Onsets and ECG_R_Offsets. "peak" gives no QRS onset or end
(nor P end or T onset): its Q and S peaks are wave peaks, not QRS boundaries, and are not substituted, so the QRS
onset and end of "peak" are missing (counted as misses by the benchmarks).

Beat assignment: NeuroKit2's lists are not one value per given R peak. "cwt" finds the P and T peaks between
consecutive R peaks (its i-th P peak precedes R peak i + 1, and there are n - 1 of them), and ecg_delineate drops
every value <= 0 from its lists, which shifts the later values. So each mark is assigned to a beat by its position
relative to the given R peaks (``assign``): a P point to the first R peak after it, a T point to the last R peak at
or before it, a QRS onset, end, Q or S peak to the nearest R peak; a mark outside the record's beats (a P point after
the last R peak, a T point before the first) is dropped, and when two marks of one key fall on one beat the one
nearer to its R peak is kept (the count of such conflicts is returned).

Edges: "cwt" fails on a whole lead when an R peak lies within 0.1 s of an end of the signal (its QRS onset and end
search reads 0.1 s on each side), so such R peaks are not passed to it (``EDGE_S``) and their beats get no marks;
"dwt" and "peak" get every R peak.

Multilead (global) points: NeuroKit2 is single-lead; a beat's global point is the median over the leads
(``marks.median_over_leads``), the rule OSET applies to its own single-lead delineator (LSIM) in
ecg_delineate_12lead, and the one used for every single-lead method of the benchmarks.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import time
import warnings

import numpy as np

from benchmarks.common.external.marks import Unavailable, median_over_leads

METHODS = ("dwt", "cwt", "peak")
TESTED_VERSION = "0.3.0"
UV_PER_MV = 1000.0              # uV per mV
#: NeuroKit2 key -> (point, the side of its beat's R peak: "before", "after" or "nearest")
KEYS = {"ECG_P_Onsets": ("p_onset", "before"), "ECG_P_Peaks": ("p_peak", "before"),
        "ECG_P_Offsets": ("p_offset", "before"), "ECG_Q_Peaks": ("q_peak", "nearest"),
        "ECG_R_Onsets": ("qrs_onset", "nearest"), "ECG_R_Offsets": ("qrs_offset", "nearest"),
        "ECG_S_Peaks": ("s_peak", "nearest"), "ECG_T_Onsets": ("t_onset", "after"),
        "ECG_T_Peaks": ("t_peak", "after"), "ECG_T_Offsets": ("t_offset", "after")}
POINTS = tuple(p for p, _ in KEYS.values())
#: s: R peaks this close to either end of the signal are not passed to the method (their beats get no marks):
#: "cwt" reads 0.1 s on each side of an R peak for the QRS onset and end (half_wave_width = 0.1 * fs) and fails on
#: the whole lead (an empty window) for an R peak nearer to an end
EDGE_S = {"cwt": 0.1}


def label(method):
    return f"NeuroKit2 {TESTED_VERSION} ecg_delineate, {method}"


def nk():
    """The neurokit2 module; raises Unavailable naming the package when it is not installed, or when the installed
    version is not TESTED_VERSION (the rows are labeled with that version, so another one is not run under it)."""
    try:
        import neurokit2
    except ImportError as e:
        raise Unavailable(f"NeuroKit2 delineators: the package neurokit2 is not installed (pip install "
                          f"neurokit2=={TESTED_VERSION}; benchmark-only, not an oset dependency): {e}") from e
    if str(getattr(neurokit2, "__version__", "")) != TESTED_VERSION:
        raise Unavailable(f"NeuroKit2 delineators: neurokit2 {getattr(neurokit2, '__version__', '?')} is installed, the "
                          f"benchmark rows are those of neurokit2=={TESTED_VERSION} (pip install "
                          f"neurokit2=={TESTED_VERSION}, or change TESTED_VERSION and the labels together)")
    return neurokit2


def version():
    return nk().__version__


def assign(values, r, side):
    """Beat index of each mark of `values` (samples; NaN or None skipped) against the increasing R peaks `r`.

    Returns {beat index: (mark, distance to the beat's R)} and the number of marks dropped because another mark of
    the same key was nearer to that beat's R peak."""
    r = np.asarray(r, float)
    best, conflicts = {}, 0
    for v in values:
        if v is None or not np.isfinite(float(v)):
            continue
        v = float(v)
        if side == "before":          # the first R peak after the mark
            j = int(np.searchsorted(r, v, side="right"))
            if j >= r.size:
                continue
        elif side == "after":         # the last R peak at or before the mark
            j = int(np.searchsorted(r, v, side="right")) - 1
            if j < 0:
                continue
        else:                         # the nearest R peak
            j = int(np.argmin(np.abs(r - v)))
        d = abs(v - r[j])
        if j in best:
            conflicts += 1
            if d >= best[j][1]:
                continue
        best[j] = (round(v), d)
    return best, conflicts


def map_waves(waves, r):
    """{point: [sample or None per R peak]} of NeuroKit2's `waves` dict (KEYS; a key the method does not give is all
    None), and the number of assignment conflicts."""
    out, conflicts = {}, 0
    for key, (pt, side) in KEYS.items():
        col = [None] * len(r)
        if key in waves:
            best, c = assign(list(waves[key]), r, side)
            conflicts += c
            for j, (v, _) in best.items():
                col[j] = v
        out[pt] = col
    return out, conflicts


def delineate_lead(x_mv, fs, r, method):
    """(points per R peak, conflicts) of one lead (mV) by nk.ecg_clean then nk.ecg_delineate(method), R given (the
    R peaks within EDGE_S of an end left out for the methods that need it; their beats get no marks)."""
    k = nk()
    x = np.asarray(x_mv, float)
    r = np.asarray(r, int)
    m = int(np.ceil(EDGE_S.get(method, 0.0) * fs))
    use = (r >= m) & (r < x.size - m)
    clean = k.ecg_clean(x, sampling_rate=fs)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, waves = k.ecg_delineate(clean, rpeaks=r[use], sampling_rate=fs, method=method)
    pts, conflicts = map_waves(waves, r[use])
    idx = np.flatnonzero(use)
    full = {p: [None] * r.size for p in pts}
    for p, col in pts.items():
        for j, v in zip(idx, col):
            full[p][j] = v
    return full, conflicts


def run(x_uv, fs, r, method):
    """NeuroKit2's `method` on every lead of `x_uv` (leads x samples, uV), R peaks `r` given (0-based).

    Returns marks (``benchmarks.common.external.marks``): {'r', 'leads': [ {point: [...]} or None (a lead NeuroKit2
    failed on) ], 'multilead': the median over the leads, 'errors': [per lead the error or None], 'conflicts',
    'seconds', 'version', 'method'}."""
    if method not in METHODS:
        raise ValueError(f"NeuroKit2 method {method!r}: not one of {METHODS}")
    x = np.atleast_2d(np.asarray(x_uv, float)) / UV_PER_MV
    r = [int(v) for v in r]
    leads, errs, conflicts = [], [], 0
    t0 = time.perf_counter()
    for i in range(x.shape[0]):
        try:
            pts, c = delineate_lead(x[i], float(fs), r, method)
            leads.append(pts)
            errs.append(None)
            conflicts += c
        except Unavailable:
            raise
        except Exception as e:  # noqa: BLE001 - a lead NeuroKit2 fails on gives no points
            leads.append(None)
            errs.append(repr(e)[:300])
    sec = time.perf_counter() - t0
    return {"r": r, "leads": leads, "multilead": median_over_leads(leads, len(r), POINTS), "errors": errs,
            "conflicts": conflicts, "seconds": sec, "version": version(), "method": method}
