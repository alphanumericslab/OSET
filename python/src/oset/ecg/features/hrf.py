"""
hrf - Heart rate fragmentation (HRF) indexes of a beat series: PIP, IALS, PSS and PAS.

Revision History:
    2026: First release (clean-room implementation from the definitions of Costa et al., 2017;
        replaces the earlier heart_rate_fragmentation, now an alias of hrf)
    2026: Default nn_max 1.8 s instead of 1.5 s, as in the authors' AWK program (the README value
        1.5 s is available as nn_max = 1.5)

Authors:
    Reza Sameni, 2026

References:
    Costa, M. D., Davis, R. B., & Goldberger, A. L. (2017). Heart rate fragmentation: a new
    approach to the analysis of cardiac interbeat interval dynamics. Frontiers in Physiology, 8,
    255. doi:10.3389/fphys.2017.00255
    Costa, M. (2024). Software for computing Heart Rate Fragmentation (version 1.0.0). PhysioNet.
    doi:10.13026/0mzj-gn98

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

# NN-interval bounds (s) of the AWK program of the PhysioNet HRF software (its README gives 1.5 s
# for the upper bound)
NN_MIN = 0.3
NN_MAX = 1.8
# Short segments have fewer than 3 NN intervals; alternation segments at least 4 (Costa et al.,
# 2017, Methods)
SHORT_SEGMENT_MAX = 2
ALTERNATION_MIN = 4


def _opt(v, default):
    # An omitted (None) or empty optional input selects its default, as [] does in MATLAB.
    return default if v is None or np.size(v) == 0 else v


def _positive_scalar(v, name):
    a = np.asarray(v, dtype=float)
    if a.size != 1 or not np.isfinite(a.item()) or a.item() <= 0:
        raise ValueError(f"{name} must be a positive finite scalar (s).")
    return a.item()


def _grid_bound(b):
    # A bound that is an integer number of time steps up to round-off is that integer, so that an
    # interval of exactly the bound is excluded in both languages
    r = np.floor(b + 0.5)
    return r if abs(b - r) <= 1e-9 * max(1.0, abs(b)) else b


def hrf(beat_times, is_sinus=None, nn_min=None, nn_max=None, time_step=None):
    """Heart rate fragmentation (HRF) indexes of a beat series: PIP, IALS, PSS and PAS.

    Heart rate fragmentation quantifies the abrupt, short-term reversals of the heart rate
    acceleration sign, which are not explained by autonomic (vagal) modulation and increase
    with age and coronary artery disease (Costa et al., 2017).

    Method (definitions of Costa et al., 2017, Methods; implemented from them):

    1. The NN intervals are NN_i = t_i - t_(i-1) (s) between successive beats, and the increments
       dNN_i = NN_i - NN_(i-1) (s). An NN interval is valid when both of its beats are sinus beats
       and ``nn_min < NN_i < nn_max``; an increment needs two valid NN intervals.
    2. Beat i (the end of NN_i) is tested when NN_(i-1), NN_i and NN_(i+1) are valid. It is an
       inflection point when dNN_i * dNN_(i+1) <= 0 and the two increments are not both zero:
       hard when the product is negative (the acceleration changes sign), soft when it is zero
       (the heart rate starts or stops changing).
    3. A segment is the run of NN intervals between two consecutive inflection points; its length
       L is its number of NN intervals (the intervals ending at the beats after the first
       inflection point, up to and including the second). Its increments all have one sign:
       acceleration (dNN < 0), deceleration (dNN > 0) or flat (dNN = 0, no change of the heart
       rate; neither acceleration nor deceleration).
    4. A segment is excluded when a beat between its two inflection points could not be tested
       (a non-sinus beat or an NN interval out of the bounds nearby). The excluded zone around a
       non-sinus beat or an outlier thus runs from the inflection point before it to the
       inflection point after it, as in Costa et al. (2017). The first inflection point opens the
       first segment; the beats before it and after the last one are not in any segment.
    5. The indexes:

       - PIP (%): inflection points / analyzed beats. The analyzed beats are the inflection
         points and the beats inside the retained segments (the beats of excluded segments and
         those before the first and after the last inflection point are not analyzed).
       - IALS (1 / NN interval): number of acceleration and deceleration segments / number of
         their NN intervals, the inverse of their average length.
       - PSS (%): NN intervals in short (L < 3) acceleration and deceleration segments / NN
         intervals in all acceleration and deceleration segments; the complement of the
         percentage in segments of 3 or more NN intervals.
       - PAS (%): NN intervals in alternation segments / NN intervals in acceleration and
         deceleration segments. An alternation segment is a run of at least 4 consecutive
         one-interval acceleration and deceleration segments: at least 4 NN intervals over which
         the acceleration changes sign every beat ("ABAB" pattern); this is the reading of the
         definition of Costa et al. (2017) confirmed by the maintainer.

    Parameters
    ----------
    beat_times : array_like
        Beat (R-peak) times (s), strictly increasing (vector, any orientation). Sample indexes
        must be converted first: ``r_peaks / fs`` (and pass ``time_step = 1 / fs``).
    is_sinus : array_like of bool, optional
        True (or 1) for a normal sinus beat, False (or 0) for any other beat (ventricular or
        supraventricular premature beat, artifact, unknown), one value per beat. With the
        PhysioNet beat types (1 sinus, 2 PVC, 3 PAC): ``is_sinus = beat_type == 1``. Default: all
        sinus (the RR series is analyzed as an NN series).
    nn_min, nn_max : float, optional
        NN intervals (s) outside the open interval (nn_min, nn_max) are excluded as outliers; an
        interval of exactly nn_min or nn_max is excluded. Defaults: 0.3 and 1.8 s, the bounds (and
        strict comparisons) of the authors' AWK program of the PhysioNet HRF software (Costa,
        2024). Its README and description give 1.5 s for the upper bound; pass ``nn_max = 1.5``
        for that value.
    time_step : float, optional
        Time resolution of the beat times (s), e.g. 1 / fs of the ECG they come from. When given,
        the times are rounded to the nearest multiple of ``time_step`` and the NN intervals,
        increments and bounds are compared in whole steps, so that equal intervals give exactly
        zero increments (soft inflection points and flat segments) and an interval of exactly
        nn_min or nn_max is excluded. Default: none, the times are used as given and the zero
        tests are exact floating-point tests; times computed as ``index / fs`` may then give
        tiny nonzero increments between equal intervals, so give ``time_step`` for such data.

    ``None`` or an empty input selects the default.

    Returns
    -------
    pip : float
        Percentage of inflection points (%).
    ials : float
        Inverse of the average length of the acceleration/deceleration segments (1 / NN interval).
    pss : float
        Percentage of NN intervals in short acceleration/deceleration segments (%).
    pas : float
        Percentage of NN intervals in alternation segments (%).
    info : dict
        Counts behind the indexes and the segments:

        - ``n_beats``: number of beats; ``n_nn_valid``: number of valid NN intervals;
        - ``n_ip``, ``n_ip_hard``, ``n_ip_soft``: inflection points (all, hard, soft);
        - ``n_beats_analysed``: the PIP denominator;
        - ``n_segments``, ``n_segments_excluded``, ``n_segments_acc_dec``, ``n_segments_short``,
          ``n_segments_long``, ``n_segments_flat``: segments (all, excluded, and the retained
          ones by kind);
        - ``n_nn_acc_dec``, ``n_nn_short``, ``n_nn_long``, ``n_nn_flat``, ``n_nn_alternation``:
          NN intervals in the retained segments of each kind and in alternation segments;
        - ``pls``: percentage of NN intervals in long (L >= 3) acceleration/deceleration
          segments (%), 100 - pss;
        - ``pnnls``: the PNNLS of the PhysioNet software (%): NN intervals in long segments / NN
          intervals in all retained segments, flat ones included (so pss + pnnls is not 100 when
          there are flat segments);
        - ``ip_index``: indexes of the inflection-point beats (0-based); ``ip_hard``: True for
          the hard ones;
        - ``segment_start``, ``segment_end``: indexes of the inflection-point beats that bound
          each segment (0-based); ``segment_length``: its number of NN intervals;
          ``segment_type``: -1 acceleration, +1 deceleration, 0 flat; ``segment_retained``.

    The indexes are NaN when there is no retained segment (PIP) or no retained acceleration or
    deceleration segment (IALS, PSS, PAS), e.g. with fewer than 5 beats.

    Notes
    -----
    The indexes do not depend on the amplitude of the NN fluctuations (only signs of the
    increments are used) nor on the mean heart rate, except through the NN bounds (Costa et al.,
    2017, Discussion).

    On the three test series of the PhysioNet HRF software (Costa, 2024; R-peak times on a 4 ms
    grid), with ``time_step = 0.004`` s, PIP = 33/53, 31/50 and 30/46 and PSS = 24/43, 21/40 and
    21/36, the PIP and PNNSS that its README gives (0.623, 0.620, 0.652 and 0.558, 0.525,
    0.583), and ``info['pnnls']`` = 19/51, 19/47 and 15/43, its PNNLS (0.373, 0.404, 0.349). Its
    PNNLS is relative to all the retained NN intervals, flat segments included, whereas the paper
    defines PSS as the complement of the long acceleration/deceleration segments (``pls``).

    The heart rate variability measures (SDNN, RMSSD, spectral powers, ...) of the same beat times
    are given by hrv.

    References
    ----------
    M. D. Costa, R. B. Davis and A. L. Goldberger, "Heart rate fragmentation: a new approach to
    the analysis of cardiac interbeat interval dynamics," Frontiers in Physiology 8:255, 2017.
    doi:10.3389/fphys.2017.00255.

    M. Costa, "Software for computing Heart Rate Fragmentation" (version 1.0.0), PhysioNet,
    2024. doi:10.13026/0mzj-gn98 (source of the test series used to validate this function).

    Examples
    --------
    HRF indexes of the R-peaks (sample indexes) of an ECG sampled at 360 Hz, with the beat
    annotations giving the sinus beats:

    >>> pip, ials, pss, pas, info = hrf(r_peaks / 360, beat_type == 1, None, None, 1 / 360)  # doctest: +SKIP

    An alternans (NN intervals of 0.8 and 0.9 s) has an inflection point at every beat:

    >>> t = np.concatenate([[0.0], np.cumsum(np.tile([0.8, 0.9], 10))])
    >>> pip, ials, pss, pas, info = hrf(t, None, None, None, 0.001)
    >>> float(pip), float(ials), float(pss), float(pas)
    (100.0, 1.0, 100.0, 100.0)
    """
    t = np.asarray(beat_times, dtype=float).ravel()
    if not np.all(np.isfinite(t)) or np.any(np.diff(t) <= 0):
        raise ValueError("beat_times must be finite and strictly increasing (s).")
    n = t.size
    if is_sinus is None or np.size(is_sinus) == 0:
        sinus = np.ones(n, dtype=bool)
    else:
        s = np.asarray(is_sinus).ravel()
        if s.size != n:
            raise ValueError("is_sinus must have one value per beat.")
        if s.dtype != bool and not np.all((s == 0) | (s == 1)):
            raise ValueError("is_sinus must be logical (True: sinus beat) or 0/1.")
        sinus = s.astype(bool)
    nn_min = _positive_scalar(_opt(nn_min, NN_MIN), "nn_min")
    nn_max = _positive_scalar(_opt(nn_max, NN_MAX), "nn_max")
    if nn_min >= nn_max:
        raise ValueError("nn_min must be smaller than nn_max.")

    # NN intervals and their bounds, in whole time steps when the time resolution is given (exact
    # zero tests and bounds), otherwise in s
    if time_step is None or np.size(time_step) == 0:
        nn = np.diff(t)
        lo, hi = nn_min, nn_max
    else:
        step = _positive_scalar(time_step, "time_step")
        nn = np.diff(np.floor(t / step + 0.5))
        lo, hi = _grid_bound(nn_min / step), _grid_bound(nn_max / step)
    nn_valid = sinus[:-1] & sinus[1:] & (nn > lo) & (nn < hi)
    dnn = np.diff(nn)  # dnn[j] = NN ending at beat j + 2 minus NN ending at beat j + 1

    # Beat i (2 <= i <= n - 2) is tested when the NN intervals ending at beats i - 1, i, i + 1
    # are valid; its two increments are dnn[i - 2] (before) and dnn[i - 1] (after)
    tested = np.zeros(n, dtype=bool)
    hard = np.zeros(n, dtype=bool)
    soft = np.zeros(n, dtype=bool)
    if n >= 4:
        idx = np.arange(2, n - 1)
        tested[idx] = nn_valid[idx - 2] & nn_valid[idx - 1] & nn_valid[idx]
        d_before, d_after = dnn[idx - 2], dnn[idx - 1]
        hard[idx] = tested[idx] & (d_before * d_after < 0)
        soft[idx] = tested[idx] & (d_before * d_after == 0) & (d_before != d_after)
    ip = np.flatnonzero(hard | soft)

    # Segments between consecutive inflection points: length, kind (sign of the increments after
    # the first point) and whether every beat inside them was tested
    seg_start, seg_end = ip[:-1], ip[1:]
    seg_len = seg_end - seg_start
    seg_type = np.sign(dnn[seg_start - 1]).astype(int) if seg_start.size else np.zeros(0, int)
    untested_before = np.concatenate([[0], np.cumsum(~tested)])  # untested beats before beat k
    seg_retained = (untested_before[seg_end] - untested_before[seg_start + 1]) == 0
    acc_dec = seg_retained & (seg_type != 0)
    short = acc_dec & (seg_len <= SHORT_SEGMENT_MAX)
    long_ = acc_dec & (seg_len > SHORT_SEGMENT_MAX)
    flat = seg_retained & (seg_type == 0)

    # Alternation segments: runs of at least ALTERNATION_MIN consecutive one-interval
    # acceleration/deceleration segments (consecutive ones alternate in sign, since a soft
    # inflection point is always next to a flat segment)
    n_alt = 0
    run = 0
    for one in np.append(acc_dec & (seg_len == 1), False):
        if one:
            run += 1
        else:
            n_alt += run if run >= ALTERNATION_MIN else 0
            run = 0

    n_nn_acc_dec = int(np.sum(seg_len[acc_dec]))
    n_nn_short = int(np.sum(seg_len[short]))
    n_nn_long = int(np.sum(seg_len[long_]))
    n_nn_flat = int(np.sum(seg_len[flat]))
    n_analysed = int(ip.size + np.sum(seg_len[seg_retained] - 1))
    pip = ials = pss = pas = pls = pnnls = np.nan
    if np.any(seg_retained):
        pip = 100 * ip.size / n_analysed
        pnnls = 100 * n_nn_long / (n_nn_acc_dec + n_nn_flat)
    if n_nn_acc_dec > 0:
        ials = np.sum(acc_dec) / n_nn_acc_dec
        pss = 100 * n_nn_short / n_nn_acc_dec
        pas = 100 * n_alt / n_nn_acc_dec
        pls = 100 * n_nn_long / n_nn_acc_dec
    info = {
        "n_beats": n, "n_nn_valid": int(np.sum(nn_valid)),
        "n_ip": int(ip.size), "n_ip_hard": int(np.sum(hard)), "n_ip_soft": int(np.sum(soft)),
        "n_beats_analysed": n_analysed,
        "n_segments": int(seg_len.size), "n_segments_excluded": int(np.sum(~seg_retained)),
        "n_segments_acc_dec": int(np.sum(acc_dec)), "n_segments_short": int(np.sum(short)),
        "n_segments_long": int(np.sum(long_)), "n_segments_flat": int(np.sum(flat)),
        "n_nn_acc_dec": n_nn_acc_dec, "n_nn_short": n_nn_short, "n_nn_long": n_nn_long,
        "n_nn_flat": n_nn_flat, "n_nn_alternation": n_alt,
        "pls": pls, "pnnls": pnnls,
        "ip_index": ip, "ip_hard": hard[ip],
        "segment_start": seg_start, "segment_end": seg_end, "segment_length": seg_len,
        "segment_type": seg_type, "segment_retained": seg_retained,
    }
    return pip, ials, pss, pas, info
