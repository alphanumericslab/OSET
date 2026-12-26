"""
ecg_qrs_wave_labels - Split of a QRS complex (or a P or T wave) of one ECG lead into its deflections by the
crossings of a reference level, and their labels Q, R, S, R', S', R'', S'' (or P, P', P''; T, T', ...), with
each wave's onset, peak, offset, signed amplitude, signed area and duration, and the polarity code of the
complex.

    w = ecg_qrs_wave_labels(ecg, fs, onset, offset, kind="qrs", ref=None, min_amp=0.0, min_dur_ms=0.0,
                            min_area=0.0, join=True, qs_as="QS", zero_tol=0.0, terminal_return=None,
                            j_level_ms=20.0, name="P", absent=False, small_below=None)

An absent complex (absent=True) has no wave and polarity code 0; a NaN onset, offset or level (not delineated) gives
no wave and code NaN.

How the split works:
1. The signal minus the level is cut at every crossing of zero between onset and offset; each piece is a
   deflection with a sign (+1 above, -1 below, 0 for a stretch on the level).
2. A deflection counts when its peak is at least `min_amp` from the level, it lasts at least `min_dur_ms` and its
   area is at least `min_area` (all default 0: every deflection counts). Which smallest deflection counts differs
   between manuals, so the caller sets these.
3. Neighboring deflections of one sign separated only by pieces that do not count are one wave (a notched R is
   one R).
4. join=True adds a piece that does not count to the wave before it (leading pieces to the first wave), so the
   waves tile the complex; join=False keeps each wave's own crossings.
5. terminal_return=a (QRS only): in a complex of more than one wave, the last wave counts only when its peak
   stands at least a beyond the J level (the mean of signal minus level over the j_level_ms after the offset).
   A last "wave" that does not turn back is the signal rising (or falling) into a deviated J point and ST segment
   that the QRS window ends on, not a wave; with join=True it joins the wave before it.
6. Naming (QRS): the first positive wave is R, a negative wave before it Q, after it S; later waves R', S', R'',
   S''. A complex without a positive wave is one negative wave, named `qs_as` ("QS", "Q" or "S"): the
   negative lobes of a notched QS are one wave by rule 3 (a notch that does not count as a positive wave does not
   split it), so such a complex has no S'.
R and R', S and S', P and P' are distinct waves and are never merged. Primes are the character U+2032.

Polarity code: 0 no component, +1 only positive, -1 only negative, +2 both signs with the first positive, -2 both
signs with the first negative.

Differs from oset.ecg.morphology.qrs_wave_segments (kept apart on purpose; on the stored cases, with its defaults
and ref = its level, both give the same names and amplitudes): here the reference level is given (any level or
line), the signal is read as a straight line between samples so onsets and offsets are the exact crossings of the
level and a wave's duration runs from crossing to crossing; there the level is the mean around the QRS onset, the
signal may be smoothed, a piece whose extreme lies on the window edge is dropped, a wave's duration is the time it
stays at least min_amp_uV from the level, and primes are written with an apostrophe (R') instead of U+2032 (R′).

Signal, level and amplitudes share one amplitude unit; onsets, peaks and offsets are 0-based fractional sample
indexes, durations ms and areas amplitude unit x ms.

Revision History:
    2026: First release (ecg-diagnosis project, ecg_diagnosis/measure/waves.py and more_polarity_code.py)
    2026: Comments and help text (code-comments guide)
    2026 (v5.1.0): Rule 6 of the help: a complex without a positive wave is one wave named `qs_as` (the help
        described a "QS", "S'" naming of a notched QS that rule 3 never produces); the unreachable naming branch
        removed, results unchanged

Authors:
    Reza Sameni, 2026

References:
    ecg-diagnosis project (2026), the neutral measurement layer, ecg_diagnosis/measure/waves.py and
    more_polarity_code.py.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mround

from ._piecewise import MS_PER_S, as_signal, breakpoints, inside, level, level_at, sample, window

PRIME = "′"
KINDS = ("qrs", "wave")
QS_NAMES = ("QS", "Q", "S")


def _pieces(x, t0, t1, lvl, zero_tol):
    """The stretches of constant sign of (signal - level) on [t0, t1]: [sign, onset, offset, peak, amp, area].

    Ties are broken by time order (the earlier knot), so that the result does not depend on the scan order or the
    platform."""
    # Signal minus level at the knots; a value within zero_tol of the level lies on it (sign 0).
    pts = breakpoints(t0, t1)
    d = [sample(x, t) - level_at(lvl, t) for t in pts]
    d = [0.0 if abs(v) <= zero_tol else v for v in d]
    sgn = [(v > 0) - (v < 0) for v in d]
    # Steps (sign, start, end, value at start, value at end) between knots; a step whose ends have opposite signs
    # is cut at its exact (linear) crossing of the level.
    steps = []
    for i in range(len(pts) - 1):
        ta, tb, da, db = pts[i], pts[i + 1], d[i], d[i + 1]
        if sgn[i] * sgn[i + 1] < 0:
            xc = ta + (tb - ta) * da / (da - db)
            steps.append((sgn[i], ta, xc, da, 0.0))
            steps.append((sgn[i + 1], xc, tb, 0.0, db))
        else:
            # A step that starts on the level takes the sign of its end.
            steps.append((sgn[i] if sgn[i] != 0 else sgn[i + 1], ta, tb, da, db))
    # Consecutive steps of one sign form one piece: areas (trapezoids, unit x samples) add up, the peak is the
    # knot farthest from the level (the earlier one on a tie).
    out = []
    for s, ta, tb, da, db in steps:
        a = (da + db) / 2.0 * (tb - ta)
        pk_t, pk_v = (ta, da) if abs(da) >= abs(db) else (tb, db)
        if out and out[-1][0] == s:
            p = out[-1]
            if abs(pk_v) > abs(p[4]):
                out[-1] = (s, p[1], tb, pk_t, pk_v, p[5] + a)
            else:
                out[-1] = (s, p[1], tb, p[3], p[4], p[5] + a)
        else:
            out.append((s, ta, tb, pk_t, pk_v, a))
    return out


def _split(x, fs, t0, t1, lvl, min_amp, min_dur_ms, min_area, join, zero_tol):
    """Unnamed waves (sign, onset, peak, offset, amp, area in unit x ms) on [t0, t1]."""
    k = MS_PER_S / fs  # ms per sample
    groups = []  # each: [sign, onset, offset, peak, amp, area]
    pending_start = None  # onset of the pieces that do not count, seen before the first wave
    for sign, onset, offset, peak, amp, area in _pieces(x, t0, t1, lvl, zero_tol):
        # A piece counts when it is off the level, meets the three minima and has a nonzero peak (so that with all
        # minima 0 a piece without any excursion is still not a wave).
        counts = (sign != 0 and abs(amp) >= min_amp and (offset - onset) * k >= min_dur_ms
                  and abs(area) * k >= min_area and abs(amp) > 0)
        # A piece that does not count is no wave: with join it extends the wave before it; before the first wave
        # its onset is kept for the first wave.
        if not counts:
            if groups and join:
                groups[-1][2] = offset
            elif not groups and pending_start is None:
                pending_start = onset
            continue
        # Same sign as the previous wave, with only pieces that do not count between: one wave (a notched R is one R).
        if groups and groups[-1][0] == sign:
            g = groups[-1]
            g[2] = offset
            g[5] += area
            if abs(amp) > abs(g[4]):
                g[3], g[4] = peak, amp
        else:
            # With join, the first wave starts at the first leading piece, so the waves tile the complex.
            start = pending_start if (join and not groups and pending_start is not None) else onset
            groups.append([sign, start, offset, peak, amp, area])
    # Reorder to (sign, onset, peak, offset, amp, area), area in unit x ms.
    return [(g[0], g[1], g[3], g[2], g[4], g[5] * k) for g in groups]


def _j_level(x, fs, t1, lvl, j_level_ms):
    """Mean of (signal - level) at t1 and the whole-sample steps after it up to j_level_ms (the J level of rule 5),
    over the samples that lie inside the record; None when none does."""
    n = max(1, mround(j_level_ms * fs / MS_PER_S))  # samples in j_level_ms (MATLAB rounding), at least one
    vals = [sample(x, t1 + i) - level_at(lvl, t1 + i) for i in range(n + 1) if inside(x, t1 + i)]
    return sum(vals) / len(vals) if vals else None


def _drop_unreturned_tail(parts, x, fs, t1, lvl, terminal_return, j_level_ms, join):
    """Rule 5 of the module help on the unnamed waves of _split: drop a last wave that does not turn back."""
    # Off, or a single wave: nothing to drop.
    if terminal_return is None or len(parts) < 2:
        return parts
    j = _j_level(x, fs, t1, lvl, j_level_ms)
    last = parts[-1]
    # The last wave is kept when its peak stands at least terminal_return beyond the J level on its own side
    # (sign x (amp - J)), or when the J level cannot be read.
    if j is None or last[0] * (last[4] - j) >= terminal_return:
        return parts
    out = list(parts[:-1])
    # With join, the wave before it takes its offset, so the waves still tile the complex.
    if join:
        p = out[-1]
        out[-1] = (p[0], p[1], p[2], last[3], p[4], p[5])
    return out


def _name_qrs(parts, qs_as):
    """QRS names in time order (rule 6 of the module help)."""
    # No positive wave: one negative wave (neighboring negative pieces are one wave, rule 3), named qs_as.
    if not any(p[0] > 0 for p in parts):
        return [qs_as] * len(parts)
    # The n-th positive wave is R with n - 1 primes; a negative wave before the first R is Q, after it S with as many
    # primes as S waves before it.
    names, r_seen, s_seen = [], 0, 0
    for p in parts:
        if p[0] > 0:
            names.append("R" + PRIME * r_seen)
            r_seen += 1
        elif r_seen == 0:
            names.append("Q")
        else:
            names.append("S" + PRIME * s_seen)
            s_seen += 1
    return names


def _result(names, parts, fs, polarity, small_below=None):
    """The output dict: per-wave vectors, the duration from onset to offset (ms), the pattern (names joined, lower
    case for the waves below `small_below`) and the polarity code."""
    col = [np.array([p[i] for p in parts], dtype=float) for i in range(6)]
    return {"names": list(names), "sign": col[0], "onset": col[1], "peak": col[2], "offset": col[3],
            "amp": col[4], "area": col[5], "dur": (col[3] - col[1]) * MS_PER_S / fs,
            "pattern": "".join(n.lower() if small_below is not None and abs(p[4]) < small_below else n
                               for n, p in zip(names, parts)),
            "polarity_code": polarity}


def ecg_qrs_wave_labels(ecg, fs, onset, offset, kind="qrs", ref=None, min_amp=0.0, min_dur_ms=0.0, min_area=0.0,
                        join=True, qs_as="QS", zero_tol=0.0, terminal_return=None, j_level_ms=20.0, name="P",
                        absent=False, small_below=None):
    """Waves of a QRS complex (or a P or T wave) and their labels.

    The complex is split into deflections at the crossings of the reference level, the deflections too small to
    count are joined to the wave before them (join=True) or left out, and the waves are named Q, R, S, R', ... (or P, P', ...); see the
    module help for the six rules and the polarity code.

    Parameters
    ----------
    ecg : array_like
        One lead (a vector; any amplitude unit), e.g. an average beat.
    fs : float
        Sampling frequency (Hz).
    onset, offset : float
        Sample indexes (0-based, may be fractional; NaN = not delineated) of the complex.
    kind : {"qrs", "wave"}
        A QRS complex (Q, R, S, R', ...) or a P or T wave (`name`, `name`', ...).
    ref : None, float or array_like, optional
        Reference level whose crossings delimit the waves: None (zero), a constant, or the line (v0, t0, slope)
        of ecg_reference_level(kind="line").
    min_amp : float
        Smallest peak (amplitude unit, against the level) of a deflection that counts. Default 0.
    min_dur_ms : float
        Smallest duration (ms) of a deflection that counts. Default 0.
    min_area : float
        Smallest area (amplitude unit x ms) of a deflection that counts. Default 0.
    join : bool
        Add pieces that do not count to the neighboring wave (True, default) or leave them out (rule 4 of the
        module help).
    qs_as : {"QS", "Q", "S"}
        Name of the single negative wave of a QRS without a positive wave.
    zero_tol : float
        Samples within this distance (amplitude unit of ecg) of the level lie on it (sign 0). Default 0.
    terminal_return : float, optional
        Threshold a of rule 5 of the module help (amplitude unit of ecg; QRS only); None: off.
    j_level_ms : float
        ms after the offset whose mean is the J level of rule 5 (default 20): one period of 50 Hz mains, so the mean
        cancels residual 50 Hz, and short enough to stay in the early ST segment before its slope matters.
    name : str
        Letter of the components for kind "wave" ("P" or "T").
    absent : bool
        True when the complex or wave is absent (looked for, not there): no wave, polarity code 0. Default False.
    small_below : float, optional
        Waves whose |amplitude| is below this (amplitude unit of ecg) are written in lower case in "pattern" (e.g. "qRs"); None: all upper
        case.

    Returns
    -------
    waves : dict
        "names" (list of str, in time order), and per wave the vectors "sign" (+1 or -1), "onset", "peak",
        "offset" (sample indexes), "amp" (signed, against the level), "area" (signed, amplitude unit x ms) and
        "dur" (ms); "pattern" (the names joined, e.g. "RSR'", or "qRs" with `small_below`) and "polarity_code" (0, +-1, +-2).
        An absent complex (absent=True) gives no wave (empty vectors, code 0); a NaN onset, offset or level, or a
        window outside the signal or reversed, gives empty vectors and code NaN.

    References
    ----------
    ecg-diagnosis project (2026), ecg_diagnosis/measure/waves.py (split_qrs, split_wave, Deflections) and
    more_polarity_code.py (polarity_code).

    See Also
    --------
    oset.ecg.morphology.qrs_wave_segments : QRS waves of an average beat.
    oset.ecg.features.ecg_wave_peaks : separate peaks inside one wave.
    """
    if kind not in KINDS:
        raise ValueError("kind must be 'qrs' or 'wave'")
    if qs_as not in QS_NAMES:
        raise ValueError("qs_as must be 'QS', 'Q' or 'S'")
    # An absent complex was looked for and is not there: no wave, polarity code 0.
    if absent:
        return _result([], [], fs, 0.0, small_below)
    x = as_signal(ecg)
    lvl = level(ref)
    w = window(x, onset, offset)
    # A missing bound or level, or an unusable window: not measured, polarity code NaN.
    if lvl is None or not isinstance(w, tuple):
        return _result([], [], fs, float("nan"), small_below)
    t0, t1 = w
    parts = _split(x, fs, t0, t1, lvl, min_amp, min_dur_ms, min_area, join, zero_tol)
    if kind == "qrs":
        parts = _drop_unreturned_tail(parts, x, fs, t1, lvl, terminal_return, j_level_ms, join)
        names = _name_qrs(parts, qs_as)
    else:
        names = [name + PRIME * i for i in range(len(parts))]
    # Polarity code: the sign of the first wave, doubled when both signs are present; 0 without a wave.
    if not parts:
        polarity = 0.0
    else:
        both = any(p[0] > 0 for p in parts) and any(p[0] < 0 for p in parts)
        polarity = float(parts[0][0] * (2 if both else 1))
    return _result(names, parts, fs, polarity, small_below)
