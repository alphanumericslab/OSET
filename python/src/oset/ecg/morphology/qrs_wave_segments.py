"""
qrs_wave_segments - Split the QRS complex of an average beat into its deflections (waves) against the QRS-onset
level, and label them Q, R, S, R', S', ... for the shape detections of oset.ecg.morphology.

    waves = qrs_wave_segments(x, fs, qrs_onset, qrs_offset, params)

A deflection is a stretch between crossings of the reference level whose peak reaches `min_amp_uV`; neighboring
stretches of the same sign separated only by smaller pieces are one wave (a notched R is one R). The first positive
wave is R, a negative wave before it Q, after it S; later waves R', S', R'', ... A complex whose only wave is
negative is labeled QS; several negative waves without a positive one are each labeled Q. Amplitudes are signed
(negative for Q, S).

A terminal wave must turn back (`terminal_return`): the last wave of a complex with more than one wave counts only
when its peak lies at least `min_amp_uV` beyond the J level (the mean from the QRS offset over `j_level_ms`, the
samples off to off + j_level_ms inclusive); otherwise it is the J point of a deviated ST segment that the QRS window
ends on (the test keeps an S wave rising into the elevated ST segment of V1-V3 in left bundle branch block from
being read as R', as observed on PTB-XL). The test and its limits are choices of this implementation.

This split serves the shape detections only; the amplitudes and durations reported to the diagnosis are computed
by the feature extraction from the delivered points.

Revision History:
    2026: First release (ecg-diagnosis project)
    2026: terminal_return: a terminal wave must turn back from the J level
    2026: A beat with a NaN sample raises ValueError("beat contains NaN"); the params help lists all six options
    2026 (v5.1.0): The error of a missing or too short window is a WaveWindowError (a ValueError; same message),
        which the 12-lead detectors read as "lead not measured". Levels on a threshold: see _morphology_common

Authors:
    Reza Sameni, 2026

References:
    P. Kligfield et al., Recommendations for the standardization and interpretation of the electrocardiogram,
    Part I: the electrocardiogram and its technology, Circulation 2007;115:1306-1324,
    doi:10.1161/CIRCULATIONAHA.106.180200 (wave labelling Q, R, S, R', S').

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.morphology._morphology_common import (
    WaveWindowError,
    as_index,
    beat_array,
    level_at,
    smooth,
    split_signed,
)

DEFAULTS = {
    "min_amp_uV": 20.0,     # µV; smallest deflection that counts as a wave (chosen)
    "smooth_ms": 0.0,       # ms; moving-average width before the split (0: none)
    "level_half_ms": 0.0,   # ms; reference level: mean over +-level_half_ms around QRS onset
    "drop_edge": True,      # a piece whose extreme is on the first or last sample of the QRS window is the
                            # onset or J level, not a wave (chosen)
    "terminal_return": True,    # the last wave must stand min_amp_uV beyond the J level (chosen)
    "j_level_ms": 20.0,     # ms: the J level, the mean from the QRS offset over this long (one 50 Hz period: the
    #                         mean cancels residual mains; still in the early ST segment)
}


def qrs_wave_segments(x, fs, qrs_onset, qrs_offset, params=None):
    """Split one QRS complex into its waves and label them Q, R, S, R', S', ... or QS.

    Parameters
    ----------
    x : array_like, shape (n_samples,)
        One lead of an average beat, in microvolts.
    fs : float
        Sampling frequency (Hz).
    qrs_onset, qrs_offset : float
        Sample indices (0-based) of QRS onset and offset in `x`.
    params : dict, optional
        Overrides of `DEFAULTS` (6 options): min_amp_uV (smallest wave, µV), smooth_ms (moving average before
        the split, 0: none), level_half_ms (reference level: mean over +-level_half_ms around the QRS onset),
        drop_edge (a piece whose extreme lies on the first or last sample of the window is not a wave),
        terminal_return (the last of several waves must stand min_amp_uV beyond the J level) and j_level_ms
        (the J level: the mean from the QRS offset over this many ms, inclusive).

    Returns
    -------
    dict
        level : float, the reference level (µV, x at QRS onset);
        waves : list of dicts with name, sign (+1/-1), start, end, peak (sample indices in `x`), amp_uV (signed
        against the level) and dur_ms (the time the wave stays at least min_amp_uV from the level: a flat
        stretch next to the wave is not part of its width). Empty when no deflection reaches min_amp_uV.

    Raises
    ------
    ValueError
        "beat contains NaN" when any sample of `x` is NaN, in the window or not (checked before the window);
        when a QRS point is missing or `qrs_offset` is not after `qrs_onset`.
    """
    p = dict(DEFAULTS, **(params or {}))
    x = beat_array(x)      # ValueError when a sample is NaN
    n = len(x)
    on, off = as_index(qrs_onset, n), as_index(qrs_offset, n)
    if on is None or off is None or off <= on:
        raise WaveWindowError("qrs_wave_segments: need qrs_onset < qrs_offset inside the beat")
    # Reference level at QRS onset; split the QRS window into one-signed deflections against it.
    base = level_at(x, on, fs, p["level_half_ms"])
    y = smooth(x, fs, p["smooth_ms"])[on:off + 1] - base
    waves = split_signed(y, on, p["min_amp_uV"], p["drop_edge"])
    # Terminal return: drop the last wave when its peak does not stand min_amp_uV beyond the J level (it is the
    # deviated ST segment the window ends on, not a wave). A single wave is always kept.
    if p["terminal_return"] and len(waves) > 1:
        # At least one sample after the offset enters the J level.
        k = max(1, int(np.round(p["j_level_ms"] * fs / 1000.0)))
        j_level = float(np.mean(smooth(x, fs, p["smooth_ms"])[off:min(n, off + k + 1)])) - base
        w = waves[-1]
        if w["sign"] * (w["amp"] - j_level) < p["min_amp_uV"]:  # distance beyond the J level on the wave's side
            waves = waves[:-1]
    # Labels: the k-th positive wave is R with k-1 primes; a negative wave is Q before the first R, else S with the
    # primes of the R it follows.
    seen_r, n_pos = False, 0
    for w in waves:
        if w["sign"] > 0:
            name = "R" + "'" * n_pos
            n_pos += 1
            seen_r = True
        else:
            name = "S" + "'" * (n_pos - 1) if seen_r else "Q"
        w["name"] = name
        w["amp_uV"] = w.pop("amp")
        # Duration: the time the rectified wave stays at least min_amp_uV from the level (flat stretches excluded).
        seg = w["sign"] * y[w["start"] - on:w["end"] - on + 1]  # beat indices to window indices, end inclusive
        k = np.flatnonzero(seg >= p["min_amp_uV"])
        w["dur_ms"] = 1000.0 * ((k[-1] - k[0] + 1) if k.size else 0) / fs  # samples, both ends counted
    # A single negative wave with no R is a QS complex.
    if waves and not any(w["sign"] > 0 for w in waves) and len(waves) == 1:
        waves[0]["name"] = "QS"
    return {"level": base, "waves": waves}
