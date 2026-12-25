"""
epsilon_wave_detect - Epsilon wave: 'distinct low amplitude signal (small positive deflection or notch) between the
end of the QRS complex and onset of the T wave' (international criteria for ECG interpretation in athletes, Drezner
et al. 2017, p. 3; ESC 2022), in one lead of an average beat.

    res = epsilon_wave_detect(x, fs, qrs_offset, params, *, st_end=None)

In the segment from QRS offset to `st_end` (T onset; at most `window_ms` long) an epsilon wave is a distinct
deflection: a local maximum, away from the segment's ends by `edge_ms`, followed by a reversal (a local minimum
after it, so that a rise into the T wave does not count), standing at least `min_uV` and at most `max_uV` (low
amplitude) above the higher of the minima on its two sides. The tallest such deflection of the smoothed segment is
reported; smoothing (a short moving average, `smooth_ms`) removes sample-level ripples that would otherwise create
spurious extrema. The documents print no limits, and interobserver
variability is high (Drezner et al. 2017, p. 3), so all limits are choices of this implementation and parameters.

Revision History:
    2026: First release (ecg-diagnosis project)
    2026: qrs_offset None (or not finite) returns the "not applicable" result (present None) instead of a
        TypeError; height_uV is NaN (was None) when no deflection is found (fixed key set); a beat that contains
        NaN raises ValueError("beat contains NaN")
    2026: Signature matched to MATLAB: params is the 4th positional argument and st_end keyword-only (was
        st_end 4th, params 5th)
    2026: Comments and help text

Authors:
    Reza Sameni, 2026

References:
    J. A. Drezner et al., International criteria for electrocardiographic interpretation in athletes, Br J Sports
    Med 2017;51:704-731, doi:10.1136/bjsports-2016-097331.
    K. Zeppenfeld et al., 2022 ESC Guidelines for the management of patients with ventricular arrhythmias and the
    prevention of sudden cardiac death, Eur Heart J 2022;43:3997-4126, doi:10.1093/eurheartj/ehac262.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""


from oset.ecg.morphology._morphology_common import as_index, beat_array, local_extrema, n_of, smooth

DEFAULTS = {
    "window_ms": 80.0,   # ms; longest search segment after the QRS offset (chosen; no document prints it)
    "min_uV": 20.0,      # µV; smallest height of the deflection (chosen; no document prints it)
    "max_uV": 300.0,     # µV; largest height: the wave is of low amplitude (chosen; no document prints it)
    "edge_ms": 6.0,      # ms; the maximum must lie this far from both ends of the segment
    "smooth_ms": 4.0,    # ms; moving average before the search
    "min_inner_samples": 4,     # count: the segment needs this many samples beyond its two edges
}


def epsilon_wave_detect(x, fs, qrs_offset, params=None, *, st_end=None):
    """Search one lead for an epsilon wave between the QRS offset and the T onset.

    The largest local maximum of the smoothed segment that is followed by a reversal and stands between `min_uV`
    and `max_uV` above its surrounding minima is reported (see the module help).

    Parameters
    ----------
    x : array_like, shape (n_samples,)
        One lead of an average beat, in microvolts.
    fs : float
        Sampling frequency (Hz).
    qrs_offset : float or None
        QRS offset (sample index, 0-based); None or NaN: not applicable (present None).
    params : dict, optional
        Overrides of `DEFAULTS`: window_ms (80, ms), min_uV (20, µV), max_uV (300, µV), edge_ms (6, ms),
        smooth_ms (4, ms), min_inner_samples (4).
    st_end : float, optional, keyword-only
        T onset (sample index, 0-based); None or NaN (default): QRS offset + window_ms.

    Returns
    -------
    dict
        Always the keys present, index, height_uV. present: bool, None when not applicable (no QRS offset, or
        the segment is too short); index: sample of the deflection found (0-based), else None; height_uV: its
        height (µV), else NaN.

    Raises
    ------
    ValueError
        "beat contains NaN" when any sample of `x` is NaN, in the window or not (checked before the window).
    """
    p = dict(DEFAULTS, **(params or {}))
    x = beat_array(x)      # ValueError when a sample is NaN
    n = len(x)
    out = {"present": None, "index": None, "height_uV": float("nan")}
    a = as_index(qrs_offset, n)
    if a is None:
        return out
    # Search segment: QRS offset to the earliest of offset + window_ms, the T onset and the end of the beat.
    e = a + n_of(p["window_ms"], fs)
    s_end = as_index(st_end, n)
    if s_end is not None:
        e = min(e, s_end)
    e = min(e, n - 1)
    edge = n_of(p["edge_ms"], fs)
    # Too short to hold a maximum away from both edges: not applicable rather than absent.
    if e - a < 2 * edge + p["min_inner_samples"]:
        return out
    # Smooth the whole beat (reflected edges), then keep the segment; local extrema of the segment are the candidate
    # deflections and reversals.
    seg = smooth(x, fs, p["smooth_ms"])[a:e + 1]  # e inclusive
    maxima, minima = local_extrema(seg)
    best = None
    for m in maxima:
        # A maximum at the segment's edges is the end of the QRS or the start of the T wave, not a separate wave.
        if m < edge or len(seg) - 1 - m < edge:
            continue
        after = minima[minima > m]
        if after.size == 0:
            continue                              # no reversal after it: the rise into the T wave, not a wave
        # Height above the higher of the two flanking minima (the segment start when no minimum precedes it).
        before = minima[minima < m]
        low_before = seg[before[-1]] if before.size else seg[:m].min()
        h = seg[m] - max(low_before, seg[after[0]])
        # Keep the tallest deflection within the low-amplitude band.
        if h >= p["min_uV"] and h <= p["max_uV"] and (best is None or h > best[1]):
            best = (int(m), float(h))
    out["present"] = best is not None
    if best is not None:
        out["index"], out["height_uV"] = a + best[0], best[1]  # segment index back to the beat
    return out
