"""
ecg_wave_area - Area between one ECG lead and a reference level over a window, in amplitude unit x ms: signed
(net), absolute, positive part or negative part.

    area = ecg_wave_area(ecg, fs, start, end, mode="signed", ref=None, absent=False, absent_value=0.0)

An absent wave (absent=True: the wave was looked for and is not there) has the area `absent_value` (0); a bound
or level that is NaN (not delineated, not measured) gives NaN: nothing is guessed.

The signal is a straight line between samples, so the integration is exact: trapezoids, split where the signal
crosses the level. An Ashman unit is one small box of standard paper (10 mm/mV, 25 mm/s): 1 mm x 1 mm =
0.1 mV x 40 ms = 4 uV s = 4000 uV ms.

Bounds are 0-based sample indexes, fractional where needed. Typical uses are the QRS, T-wave and ST-segment areas
of an average beat against an isoelectric baseline.

Revision History:
    2026: First release (ecg-diagnosis project, ecg_diagnosis/measure/area.py)

Authors:
    Reza Sameni, 2026

References:
    ecg-diagnosis project (2026), the neutral measurement layer, ecg_diagnosis/measure/area.py.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

from ._piecewise import MS_PER_S, as_signal, breakpoints, level, level_at, sample, window

MODES = ("signed", "absolute", "positive", "negative")


def _integrate(x, t0, t1, lvl):
    """(area above the level, area below the level as a negative number), in amplitude unit x samples.

    Exact integral of the piecewise-linear signal minus the (linear) level over [t0, t1]: one trapezoid per step
    between consecutive knots (the window ends and the whole samples between them); a step in which the
    difference changes sign is split at its zero crossing into two triangles, one on each side of the level."""
    pos = neg = 0.0
    pts = breakpoints(t0, t1)
    d = [sample(x, t) - level_at(lvl, t) for t in pts]
    for i in range(len(pts) - 1):
        dt, a, b = pts[i + 1] - pts[i], d[i], d[i + 1]
        # A step on one side of the level (or touching it): one trapezoid, booked to the side of its sign.
        if a * b >= 0:
            part = (a + b) / 2.0 * dt
            if a + b >= 0:
                pos += part
            else:
                neg += part
        else:  # the signal crosses the level inside this step
            # Two triangles, before and after the crossing xc (samples from the step start).
            xc = dt * a / (a - b)
            first, second = a / 2.0 * xc, b / 2.0 * (dt - xc)
            pos += max(first, second)
            neg += min(first, second)
    return pos, neg


def ecg_wave_area(ecg, fs, start, end, mode="signed", ref=None, absent=False, absent_value=0.0):
    """Area of one ECG lead against a reference level.

    Parameters
    ----------
    ecg : array_like
        One lead (a vector), e.g. an average beat.
    fs : float
        Sampling frequency (Hz).
    start, end : float
        Sample indexes (0-based, may be fractional; NaN = not delineated) of the window.
    mode : {"signed", "absolute", "positive", "negative"}
        Area above the level minus area below it (default "signed"); their sum; only the area above (>= 0); only
        the area below (<= 0).
    ref : None, float or array_like, optional
        Reference level: None (the signal's zero), a constant, or the line (v0, t0, slope) of
        ecg_reference_level(kind="line"). NaN = not measured.
    absent : bool
        True when the wave is absent (looked for, not there): the result is `absent_value` and the bounds are
        not read. Default False.
    absent_value : float
        The area of an absent wave, default 0.

    Returns
    -------
    area : float
        Area in amplitude unit x ms; `absent_value` for an absent wave; NaN when a bound or the level is NaN
        (not delineated), or the window lies outside the signal or is reversed.

    See Also
    --------
    oset.ecg.features.ecg_area_amp_features : area and amplitude features of the average beat.

    References
    ----------
    ecg-diagnosis project (2026), ecg_diagnosis/measure/area.py (area).

    Examples
    --------
    QRS area (uV x ms) of an average beat in uV, against the level at the QRS onset:

    >>> lvl = ecg_reference_level(beat, fs, qrs_on)  # doctest: +SKIP
    >>> a_qrs = ecg_wave_area(beat, fs, qrs_on, qrs_off, ref=lvl)  # doctest: +SKIP
    >>> a_qrs / 4000.0  # Ashman units  # doctest: +SKIP
    """
    if mode not in MODES:
        raise ValueError(f"mode must be one of {', '.join(MODES)}")
    # An absent wave: its area is absent_value; the bounds are not read.
    if absent:
        return float(absent_value)
    x = as_signal(ecg)
    lvl = level(ref)
    w = window(x, start, end)
    # A missing bound or level, or an unusable window: not measured.
    if lvl is None or not isinstance(w, tuple):
        return float("nan")
    pos, neg = _integrate(x, w[0], w[1], lvl)
    # neg is negative, so the absolute area is pos - neg.
    value = {"signed": pos + neg, "absolute": pos - neg, "positive": pos, "negative": neg}[mode]
    return value * MS_PER_S / fs  # unit x samples to unit x ms
