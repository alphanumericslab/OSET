"""
hr_smoother_conditional_z_score - Robust RR (or any beat-wise) interval series: outliers relative to a
moving median are replaced in two passes, then by a z-score test, and gaps are filled by
linear interpolation.

Revision History:
    2024: First release (MATLAB, as em_interval_calc)
    2026: Renamed from em_interval_calc (em_interval_calc remains as a deprecated MATLAB
        wrapper); Python port. Each argument has its own default and None takes it; R-peak
        vectors are accepted in any orientation; matrices other than vectors and N x 2 raise
        an error.

Authors:
    Sajjad Karimi, Reza Sameni, 2024
    Reza Sameni, 2026: help, input handling and Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import fillmissing, movmedian, movstd


def hr_smoother_conditional_z_score(ecg_rpeaks_index, thr_max=None, thr_fast_max=None, max_lag=None):
    """Robust RR (or any beat-wise) interval series: intervals that deviate from a moving median
    are replaced in two passes, then by a z-score test, and the gaps are filled by linear
    interpolation.

    Missed or false R-peaks produce RR intervals that are roughly a multiple or a fraction of
    their neighbours. The deviation of each interval from a moving median is therefore measured
    relative to that median (RR/median - 1), which makes the thresholds independent of the heart
    rate. A long-window pass removes the gross outliers; if any were found, a shorter-window
    pass with a tighter threshold follows the local rhythm more closely, and a final z-score
    test removes the remaining intervals whose deviation from the short-window median exceeds 5
    moving standard deviations of that deviation. The moving statistics omit NaN intervals, and
    the NaN intervals left are filled by linear interpolation. The number of intervals is
    preserved: a missed beat is corrected in its interval value, not re-inserted.

    The function is used by the LSIM-based ECG delineation (ecg_delineate_lsim) and by
    fiducial_det_ppg to regularize the RR interval series and, with an N x 2 input
    np.column_stack([np.zeros(N), x]), to smooth beat-wise wave durations.

    Parameters
    ----------
    ecg_rpeaks_index : array_like
        Event (R-peak) sample indexes, a vector in any orientation (the intervals are their
        differences), or an N x 2 array of [start, end] samples (the intervals are end - start;
        e.g. np.column_stack([np.zeros(N), x]) smooths any beat-wise series x).
    thr_max : float, optional
        Maximum relative deviation from the moving median in the first pass. Default 0.5
        (i.e. 50%).
    thr_fast_max : float, optional
        Maximum relative deviation in the second, shorter-window pass. Default 0.4.
    max_lag : int, optional
        Half window of the moving median, in intervals. Default 20; the second pass uses
        ceil(max_lag / 3).

    Returns
    -------
    rr_intervals : ndarray
        Corrected intervals (samples, or the units of the input), 1-D. Its length is the number
        of intervals (N - 1 for N R-peaks, N for an N x 2 input).

    Notes
    -----
    1. Intervals deviating from the moving median (half window max_lag) by more than
       thr_max (relative) are replaced by the median.
    2. Only if step 1 replaced any interval: the same with the half window ceil(max_lag / 3)
       and thr_fast_max, then the intervals whose deviation from that median exceeds 5
       moving standard deviations (half window of 100 intervals) are replaced by the median.
    3. Missing (NaN) intervals are filled by linear interpolation (and linear extrapolation at
       the ends).

    Examples
    --------
    R-peaks every 400 samples (75 BPM at 500 Hz) with one missed beat:

    >>> import numpy as np
    >>> rpeaks = np.delete(400.0 * np.arange(1, 101), 49)
    >>> rr = hr_smoother_conditional_z_score(rpeaks)
    >>> float(rr.max())  # the 800-sample interval becomes 400
    400.0
    """
    # Defaults
    thr_max = 0.5 if thr_max is None else thr_max
    thr_fast_max = 0.4 if thr_fast_max is None else thr_fast_max
    max_lag = 20 if max_lag is None else max_lag
    x = np.asarray(ecg_rpeaks_index, dtype=float)
    # Interval series: end - start for [start, end] pairs, differences of the event indexes
    # otherwise
    if x.ndim == 2 and x.shape[1] == 2 and x.shape[0] > 1:  # [start, end] pairs
        rr = x[:, 1] - x[:, 0]
    elif x.ndim <= 1 or min(x.shape) <= 1:  # R-peaks (any vector orientation)
        rr = np.diff(x.ravel())
    else:
        raise ValueError("ecg_rpeaks_index must be a vector or an N x 2 array")
    # Pass 1: relative deviation from a long moving median; gross outliers (missed or false
    # beats) are replaced by the median
    md = movmedian(rr, [max_lag, max_lag], "omitnan")
    with np.errstate(invalid="ignore", divide="ignore"):
        bad = np.abs(rr / md - 1) > thr_max
    rr[bad] = md[bad]
    # Pass 2 (only when pass 1 found outliers): a shorter window and a tighter threshold follow
    # the local rhythm
    if bad.any():
        h = int(np.ceil(max_lag / 3))
        md = movmedian(rr, [h, h], "omitnan")
        with np.errstate(invalid="ignore", divide="ignore"):
            bad = np.abs(rr / md - 1) > thr_fast_max
        rr[bad] = md[bad]
        # z-score test: deviations from the short-window median beyond 5 moving standard
        # deviations (+/-100 intervals) are replaced by the median
        dev = rr - md
        sd = movstd(dev, [100, 100], "omitnan")
        with np.errstate(invalid="ignore", divide="ignore"):
            bad = np.abs(np.abs(dev / sd)) > 5
        rr[bad] = md[bad]
    # NaN intervals (e.g. from NaN event indexes) are interpolated linearly
    return fillmissing(rr, "linear")
