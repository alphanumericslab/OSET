"""
qrs_delta_wave - Delta-wave (slurred initial QRS upstroke) test on one lead of an average beat.

    res = qrs_delta_wave(x, fs, qrs_onset, qrs_offset, params)

The 'peak wave' is the first wave of the complex (from QRS onset) reaching `min_peak_uV` (smaller initial
deflections are skipped), its peak the 'peak level'. 'Start' is where its upstroke reaches `start_level_uV` from the
QRS-onset level (the last crossing of that level before the peak). The upstroke is slurred (a delta wave) when the
level at Start + t1_ms is at most frac1 x peak level and the level at Start + t2_ms is at most frac2 x peak level, both
still before the peak: a steep upstroke passes those fractions earlier.

The quantities are those of the 'Delta Wave Test' figure of the GE Marquette 12SL Physician's Guide
(2056246-002C, p. 67): 'Start' at '20 µV', 'Start + 16 ms', 'Start + 28 ms', '1/8 Peak Level', '1/4 Peak Level', one
steep upstroke marked 'Test Failed' and one slurred upstroke marked 'Test Passed'. The figure does not print the
comparison; 'level at Start + 16 ms <= 1/8 peak and level at Start + 28 ms <= 1/4 peak' is this implementation's
reading of the two drawn examples. The literature (AHA/ACCF/HRS recommendations, part III, Surawicz et al. 2009; the
international criteria for athletes, Drezner et al. 2017) defines the delta wave only qualitatively ('slurring of
initial portion of the QRS complex') and prints no test.

Also returned: the polarity of the initial QRS forces over `polarity_ms` after QRS onset (+1, -1, or 0 when the
mean level stays within +-`polarity_iso_uV`), as used for accessory-pathway localisation (Fitzpatrick et al. 1994;
the window and the isoelectric band are choices of this implementation), and the delta-wave amplitude, the signed
level at Start + t2_ms (a choice of this implementation: the end of the tested slur).

Revision History:
    2026: First release (ecg-diagnosis project)
    2026: A beat that contains NaN raises ValueError("beat contains NaN"); a fixed key set: a missing number is NaN
        (was None), a missing point or label None
    2026: Comments and help text
    2026 (v5.1.0): Help: the three values of present (met, unmet, test not applicable) and the cases
        of the third are stated.

Authors:
    Reza Sameni, 2026

References:
    GE Marquette 12SL ECG Analysis Program, Physician's Guide 2056246-002C (2019), p. 67, 'Delta Wave Test'.
    B. Surawicz et al., AHA/ACCF/HRS Recommendations ... Part III: Intraventricular conduction disturbances,
    Circulation 2009;119:e235-e240, doi:10.1161/CIRCULATIONAHA.108.191095.
    A. P. Fitzpatrick et al., New algorithm for the localization of accessory atrioventricular connections using
    a baseline electrocardiogram, J Am Coll Cardiol 1994;23:107-116, doi:10.1016/0735-1097(94)90508-8.
    J. A. Drezner et al., International criteria for electrocardiographic interpretation in athletes, Br J Sports
    Med 2017;51:704-731, doi:10.1136/bjsports-2016-097331.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.morphology._morphology_common import as_index, beat_array, n_of, smooth, split_signed

DEFAULTS = {
    "start_level_uV": 20.0,   # µV; GE 12SL guide p. 67 '20 µV'
    "t1_ms": 16.0,            # ms; GE 12SL guide p. 67 'Start + 16 ms'
    "frac1": 0.125,           # GE 12SL guide p. 67 '1/8 Peak Level'
    "t2_ms": 28.0,            # ms; GE 12SL guide p. 67 'Start + 28 ms'
    "frac2": 0.25,            # GE 12SL guide p. 67 '1/4 Peak Level'
    "min_peak_uV": 160.0,     # µV; a first wave smaller than this is not tested (8 x start level; chosen)
    "wave_min_uV": 20.0,      # µV; smallest deflection that counts as a wave (chosen)
    "smooth_ms": 4.0,         # ms; moving average before the test (chosen)
    "polarity_ms": 20.0,      # ms; initial window for the polarity (chosen, after Fitzpatrick 1994)
    "polarity_iso_uV": 20.0,  # µV; isoelectric band of the polarity (chosen)
}


def qrs_delta_wave(x, fs, qrs_onset, qrs_offset, params=None):
    """Test one lead for a delta wave (slurred initial QRS upstroke), after the GE 12SL 'Delta Wave Test' figure.

    Parameters
    ----------
    x : array_like, shape (n_samples,)
        One lead of an average beat, in microvolts.
    fs : float
        Sampling frequency (Hz).
    qrs_onset, qrs_offset : float
        Sample indices (0-based) of QRS onset and offset.
    params : dict, optional
        Overrides of `DEFAULTS` (see the comments there for the source of each value).

    Returns
    -------
    dict
        present : True (the criteria are met), False (the test ran and its criteria were unmet) or None (the test
        could not be applied: the QRS bounds are missing, no wave of the QRS reaches `min_peak_uV`, no start
        crossing was found because the wave is already above `start_level_uV` at the QRS onset, or the second
        test time, Start + t2, falls outside the QRS or the beat);
        start : sample index of 'Start' (0-based, or None); peak, peak_uV : the first wave's peak (signed µV);
        level1_uV, level2_uV : rectified levels at Start + t1 and Start + t2; amp_uV : signed level at Start + t2;
        polarity : +1, -1 or 0 (initial forces); sign : the first wave's sign. The key set is fixed: a point,
        polarity or sign not found is None, a level or amplitude not measured is NaN.

    Raises
    ------
    ValueError
        "beat contains NaN" when any sample of `x` is NaN, in the window or not (checked before the window).
    """
    p = dict(DEFAULTS, **(params or {}))
    x = beat_array(x)      # ValueError when a sample is NaN
    n = len(x)
    on, off = as_index(qrs_onset, n), as_index(qrs_offset, n)
    nan = float("nan")
    out = {"present": None, "start": None, "peak": None, "peak_uV": nan, "level1_uV": nan, "level2_uV": nan,
           "amp_uV": nan, "polarity": None, "sign": None}
    if on is None or off is None or off <= on:
        return out
    # Levels are taken against the raw sample at QRS onset, on the smoothed beat.
    base = float(x[on])
    y = smooth(x, fs, p["smooth_ms"]) - base
    # Polarity of the initial forces: the mean level over the first polarity_ms of the QRS (not past its offset).
    k = n_of(p["polarity_ms"], fs)
    m = float(np.mean(y[on:min(on + k, off) + 1]))  # + 1: the last sample is included
    out["polarity"] = 0 if abs(m) <= p["polarity_iso_uV"] else (1 if m > 0 else -1)
    # The peak wave: the first wave of the QRS that reaches min_peak_uV; smaller initial deflections are skipped.
    waves = [w for w in split_signed(y[on:off + 1], on, p["wave_min_uV"]) if abs(w["amp"]) >= p["min_peak_uV"]]
    if not waves:
        return out
    w = waves[0]
    s = w["sign"]
    out["sign"], out["peak"], out["peak_uV"] = s, w["peak"], w["amp"]
    peak = abs(w["amp"])
    # Rectify by the wave's sign so that a negative peak wave is tested like a positive one.
    r = s * y
    # 'Start': where the upstroke of the peak wave last reaches the start level before its peak.
    below = np.flatnonzero(r[on:w["peak"] + 1] < p["start_level_uV"])
    if below.size == 0:
        return out                               # the wave is already above the start level at QRS onset
    st = on + int(below[-1]) + 1  # first sample at or above the start level
    i1, i2 = st + n_of(p["t1_ms"], fs), st + n_of(p["t2_ms"], fs)
    out["start"] = st
    # The test points must lie inside the QRS and the beat; otherwise the test cannot be applied (present None).
    if i2 > off or i2 >= n:
        return out
    l1, l2 = float(r[i1]), float(r[i2])
    out["level1_uV"], out["level2_uV"], out["amp_uV"] = l1, l2, float(s * l2)  # back to the signed level
    # A level reached after the peak has been passed is not on the upstroke: the upstroke was steep.
    passed = i2 <= w["peak"] and l1 <= p["frac1"] * peak and l2 <= p["frac2"] * peak
    out["present"] = bool(passed)
    return out
