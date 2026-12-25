"""
find_in_phase_samples - Pairs of samples of equal cardiac phase in consecutive beats, by phase
matching between the shortest and the longest RR interval.

Revision History:
    2020: First release
    2026: Renamed from FIND_in_phase_samples; Python port (0-based indexes). Fixes: the search
        kept the last candidate instead of the best-matching one, the minimal-distance test
        compared a window position with a sample index, T1 was limited to NN instead of the
        record length, and phases near +pi and -pi were treated as 2*pi apart (circular phase
        difference).
    2026: NN < 0 (record shorter than avg_rr + w) gives empty outputs, as MATLAB (it raised
        ValueError).
    2026: Fewer than two R-peaks give empty outputs, as MATLAB (it raised ValueError).
    2026: Search window t + min(RR) ... t + max(RR) (was t + prd - w ... t + prd + w with an
        unsigned minimum distance min(RR)), so T1 is always in the next beat (it could be one
        beat behind or two ahead when w >= prd); shared lag search of the PiCA functions.
    2026: Search restricted to the next phase cycle (unwrapped phase advance from t in
        (pi, 3*pi]): when max(RR) >= 2*min(RR) (e.g. a missed R-peak) the window also holds the
        beat after next, whose sample was kept whenever its phase was closer (35 % of the pairs of
        a record with two missed R-peaks), and exact ties between the two beats were decided by
        round-off (MATLAB and Python could differ by one beat).

Authors:
    Reza Sameni, 2020-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mmod, mround


def find_in_phase_samples(peaks, phase):
    """Pairs of samples of equal cardiac phase in consecutive beats.

    For each sample t, T1[t] is the sample closest in cardiac phase to t within the search
    window t + min(RR) ... t + max(RR) (RR: the RR intervals of peaks, in samples). The phase is
    assumed to grow from -pi to pi over each beat and to be equal at the R-peaks (as from
    ``phase_calculator``, linear in time between R-peaks), so that equal phases in different
    beats mark the same point of the cardiac cycle even when the RR interval varies. Phases are
    compared circularly (circular distance |wrap(phase[t] - phase[t'])|, wrap to (-pi, pi]), so
    phases close to +pi and -pi match.

    Choice of the search window: for a sample t of the beat R_k ... R_k+1, the sample of equal
    phase of the next beat lies (t - R_k) * RR_k+1 / RR_k samples after R_k+1, i.e.
    t + RR_k + (t - R_k) * (RR_k+1 - RR_k) / RR_k, a weighted mean of two consecutive RR
    intervals: its lag is between min(RR) and max(RR), and so is the nearest sample (both bounds
    are integers). The window therefore always contains the match of the next beat and never t
    itself (the minimum lag is min(RR) >= 1) or the previous beats. It is the narrowest window
    without a tuning parameter. When max(RR) >= 2*min(RR) (e.g. a missed R-peak) it also contains
    the equal-phase sample of the beat after next; the search is therefore restricted to the
    samples of the next phase cycle, whose unwrapped phase advance from t is in (pi, 3*pi] (one
    cycle, 2*pi, +/- pi; unwrapped phase: the sum of the sample-to-sample phase increments wrapped
    to [-pi, pi)). Up to
    2025 the window was t + prd - w ... t + prd + w (prd: rounded mean RR,
    w = max(RR) - min(RR)), which contains this one; both give the same pair whenever the former
    match was in the next beat (e.g. regular rhythms), but when w >= prd (one missed or false
    R-peak suffices) it also contained t or the previous beats and the beat after next.

    The pairs (T0, T1) give the one-beat-lagged samples used by periodic component analysis
    (PiCA), which maximizes the beat-to-beat correlation x[T0] x[T1]^T (Sameni et al. 2008).
    This is the lag search shared by ``calculate_time_lags``, ``pica_matrices``,
    ``pica_matrices_double_peaks`` and the phase mode of ``synchronous_phase_samples``; the
    R-peaks-only mode of ``synchronous_phase_samples`` finds similar pairs from the R-peaks
    alone.

    Parameters
    ----------
    peaks : array_like
        R-peak impulse train (vector of length N, nonzero at the R-peaks; at least two
        R-peaks). Any orientation.
    phase : array_like
        Cardiac phase (rad) of each sample, vector of length at least N, e.g. from
        ``phase_calculator``. Any orientation.

    Returns
    -------
    T0 : ndarray of int
        Samples 0, 1, ..., NN - 1, with NN = N - prd - w (prd: rounded mean RR interval,
        w = max(RR) - min(RR), in samples).
    T1 : ndarray of int
        0-based sample of equal phase in the next beat of each sample of T0 (NN,);
        T1 - T0 is between min(RR) and max(RR) samples.

    Notes
    -----
    NN is kept as up to 2025 (so that the pairs of regular rhythms are unchanged); NN <= 0
    (record shorter than prd + w) or fewer than two R-peaks give empty outputs. The closest phase
    of the next phase cycle is kept, the first sample (smallest lag) on exact ties. NaN phases are
    skipped (they are bridged by the previous valid phase in the phase unwrapping). If no sample
    of the window lies in the next phase cycle (a phase that does not grow by 2*pi per beat, or RR
    intervals of one or two samples, for which the cycles are undefined), the closest phase of the
    whole window is kept. Same pairs as MATLAB find_in_phase_samples, shifted to 0-based indexes.

    References
    ----------
    Sameni, R., Jutten, C., & Shamsollahi, M. B. (2008). Multichannel electrocardiogram
    decomposition using periodic component analysis. IEEE Transactions on Biomedical
    Engineering, 55(8), 1935-1940, doi:10.1109/TBME.2008.919714.

    Examples
    --------
    One-beat-lagged sample pairs of an ECG ``x`` (channels x samples) for PiCA:

    >>> phase, _ = phase_calculator(peaks)                     # doctest: +SKIP
    >>> T0, T1 = find_in_phase_samples(peaks, phase)           # doctest: +SKIP
    >>> C1 = x[:, T0] @ x[:, T1].T / len(T0)                    # doctest: +SKIP
    """
    peaks = np.asarray(peaks).ravel()
    phase = np.asarray(phase, dtype=float).ravel()
    # RR statistics (samples): the reference samples as up to 2025, the window from the RR range
    L = len(peaks)
    rr = np.diff(np.flatnonzero(peaks))
    if rr.size == 0:  # fewer than two R-peaks: empty outputs, as MATLAB
        return np.array([], dtype=int), np.array([], dtype=int)
    avg_rr = int(mround(np.mean(rr)))
    min_rr = int(np.min(rr))
    max_rr = int(np.max(rr))
    wlen = max_rr - min_rr
    # Samples whose search window ends inside the record (t + max(RR) <= L, since prd >= min(RR))
    NN = max(L - avg_rr - wlen, 0)  # a record shorter than prd + w gives empty outputs, as MATLAB
    if NN > 0 and NN + max_rr > len(phase):  # the last window must lie in phase, as MATLAB indexing
        raise IndexError("Index exceeds the number of array elements.")
    # Unwrapped phase (rad): sum of the sample-to-sample increments wrapped to [-pi, pi), NaN
    # phases bridged by the previous valid phase (NaN increments count as zero)
    # (MATLAB fillmissing 'previous'; leading NaN phases stay NaN)
    filled = phase[np.maximum.accumulate(np.where(np.isnan(phase), 0, np.arange(len(phase))))]
    inc = mmod(np.diff(filled) + np.pi, 2 * np.pi) - np.pi
    inc[np.isnan(inc)] = 0
    unwrapped = np.r_[0.0, np.cumsum(inc)]
    T1 = np.zeros(NN, dtype=int)
    for t in range(1, NN + 1):  # 1-based sample numbers, as in MATLAB
        w0 = t + min_rr  # first sample of the window: the shortest possible lag
        win = slice(w0 - 1, t + max_rr)
        # Circular phase distance: the difference wrapped to (-pi, pi], in absolute value
        df = mmod(np.abs(phase[t - 1] - phase[win]), 2 * np.pi)
        df = np.minimum(df, 2 * np.pi - df)
        # Next phase cycle only: phase advance from t in (pi, 3*pi], one cycle (2*pi) +/- pi; the
        # other cycles in the window (the beat after next when max(RR) >= 2*min(RR)) are excluded,
        # unless the window holds no sample of the next cycle (e.g. a phase not growing over the beats)
        adv = unwrapped[win] - unwrapped[t - 1]
        other_cycle = (adv <= np.pi) | (adv > 3 * np.pi)
        if not np.all(other_cycle):
            df[other_cycle] = np.inf
        df[np.isnan(df)] = np.inf  # NaN phases are skipped
        T1[t - 1] = w0 + int(np.argmin(df))  # first sample on ties
    return np.arange(NN), T1 - 1
