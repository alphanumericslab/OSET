"""
st_level_model - ST level of one lead of an average beat read from a model fitted on the ST segment, against a
reference level fitted on the PR segment.

The usual reading takes one sample at J + 60 or 80 ms and subtracts the level before the QRS onset; one sample
carries the beat's residual noise. Here the ST segment (J point to T onset) is fitted by least squares with a
straight line ("line") or a quadratic ("quad", for an ST segment curving into the T wave) and the fit is read at
J + `at_ms`; the reference is the mean of the `ref_ms` before the QRS onset ("mean"), or a straight line fitted on the
PR segment (P end to QRS onset) read at the QRS onset ("pr_line": straight-line baselines between isoelectric
points, as in the MEANS Physicians' Manual, p. 4). "sample" keeps the one-sample reading. Where a segment is too
short for its fit (the PR segment under 3 samples, the ST segment under order + 3 samples) the reading falls back to
the sample (or the mean). Sample indices are 0-based; the level is in the unit of the input.

Revision History:
    2026: First release (ecg-diagnosis project; the fitted readings added by interpretation)
    2026: A reading point before the beat's first sample gives None (a negative index read the end of the beat)

Authors:
    Reza Sameni, 2026

References:
    Welch Allyn, MEANS ECG Physicians' Manual for Welch Allyn CP Series Electrocardiographs, DIR 80011564 Ver F,
    2016 (the Modular ECG Analysis System, Erasmus University Rotterdam), p. 4: straight-line baselines between
    isoelectric points.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def _fit_at(x, a, b, order, at):
    """Value at sample `at` of the least-squares polynomial of `order` fitted on x[a..b] (0-based, inclusive)."""
    # The axis starts at 0 on the segment's first sample.
    t = np.arange(a, b + 1, dtype=float)
    cf = np.polyfit(t - a, x[a:b + 1], order)
    return float(np.polyval(cf, at - a))


def st_level_model(x, fs, qrs_onset, j, t_onset=None, p_offset=None, at_ms=80.0, model="sample", reference="mean",
                   ref_ms=10.0):
    """ST level (input units) of one lead: the ST reading at J + `at_ms` minus the reference level.

    Parameters
    ----------
    x : array_like
        One lead of the average beat (vector).
    fs : float
        Sampling frequency (Hz).
    qrs_onset, j : int
        0-based sample indices of the QRS onset and of the J point (None: no reading).
    t_onset, p_offset : int or None, optional
        0-based sample indices of the T onset (end of the "line" / "quad" fit) and of the P end (start of the
        "pr_line" reference).
    at_ms : float, optional
        The reading point after J (ms). Default 80.
    model : {"sample", "line", "quad"}, optional
        One sample, or a straight line or a quadratic fitted on the ST segment. Default "sample".
    reference : {"mean", "pr_line"}, optional
        The mean over `ref_ms` before the QRS onset, or a line fitted on the PR segment read at the QRS onset.
        Default "mean".
    ref_ms : float, optional
        Window of the "mean" reference before the QRS onset (ms). Default 10.

    Returns
    -------
    float or None
        ST level in the unit of `x`; None when J + at_ms is outside the beat or a point is missing.
    """
    x = np.asarray(x, dtype=float)
    # ms to a whole number of samples
    k = lambda ms: int(np.round(ms * fs / 1000.0))
    # No QRS onset or J point: no reading.
    if qrs_onset is None or j is None:
        return None
    # The reading point J + at_ms must lie inside the beat.
    at = int(j) + k(at_ms)
    if at < 0 or at >= len(x):  # outside the beat; a negative index would wrap to its end
        return None
    # Reference: the mean over ref_ms ending at the QRS onset (inclusive); with "pr_line", the line fitted on the PR
    # segment read at the QRS onset, when the segment has at least 3 samples.
    on = int(qrs_onset)
    ref = float(np.mean(x[max(0, on - k(ref_ms)):on + 1]))
    if reference == "pr_line" and p_offset is not None and on - int(p_offset) >= 2:
        ref = _fit_at(x, int(p_offset), on, 1, on)
    # ST reading: the sample at J + at_ms, or the line or quadratic fitted on the ST segment read there.
    val = float(x[at])
    if model in ("line", "quad"):
        order = 1 if model == "line" else 2
        # The ST segment runs from J to the T onset; without a T onset, to the reading point.
        b = int(t_onset) if t_onset is not None else at
        b = max(b, at)                       # the fit covers the reading point
        # Too short an ST segment for the fit: the sample stands; the fit's end is clipped to the beat.
        if b - int(j) >= order + 2:
            val = _fit_at(x, int(j), min(b, len(x) - 1), order, at)
    return val - ref
