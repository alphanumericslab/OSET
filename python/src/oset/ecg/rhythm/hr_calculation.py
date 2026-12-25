"""
hr_calculation - Average heart rate (beats per minute) of an ECG segment from detected R-peaks.

Revision History:
    2009: First release
    2023: Combined the deprecated versions HRCalculation1 to HRCalculation4
    2026: Python port; a single-channel ECG is accepted in any vector orientation (1-D, 1 x N
        or N x 1)

Authors:
    Reza Sameni, 2009-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import filtfilt, mround, std
from oset.ecg.peak_detection.peak_det_local_search import peak_det_local_search


def hr_calculation(x, f, fs, peak_det_method=None, averaging_method=None, params=None):
    """Average heart rate (beats per minute) of an ECG segment from detected R-peaks.

    Detects the R-peaks with a local-extremum search (peak_det_local_search) and returns the
    average heart rate over the segment, 60*fs divided by the mean, median or trimmed mean of
    the RR intervals (in samples).

    The local search looks for one extremum in every window of about one expected beat period
    (fs/f samples); f is therefore a prior on the heart rate: beats closer than half that period
    are missed, and for beat periods much longer than fs/f secondary extrema (e.g. large T
    waves) can be detected (see peak_det_local_search). The search runs on one of the following
    signals:

    - the ECG itself ('LOCAL-PEAKS'); the peak polarity follows the larger of max(x) and
      |min(x)|;
    - its power envelope ('POWER-ENVELOPE'): x**2 smoothed by a zero-phase moving average of
      params['wlen'] samples (applied forward and backward), which merges the QRS lobes into one
      positive bump and is insensitive to the QRS polarity;
    - the power envelope, followed by a refinement ('LOCAL-PEAKS-REFINED'): each envelope peak
      is moved to the largest |x| within +/-params['wlen']/2 samples, so the R-peak is located
      on the ECG rather than on the smoother envelope;
    - a multi-lead envelope ('MULTI-LEAD-POWER-ENVELOPE'): the square root of the sum over leads
      of the per-lead power envelopes, which uses all leads and is robust to a low-amplitude or
      noisy lead.

    The median and the trimmed mean are robust to missed or false beats; the mean is exact for
    a clean, regular rhythm. hr_from_peaks computes the median and trimmed-mean rates from a
    given R-peak impulse train.

    Parameters
    ----------
    x : array_like
        ECG, a vector (1-D, 1 x N or N x 1), or a channels x samples array for
        'MULTI-LEAD-POWER-ENVELOPE' (any amplitude unit).
    f : float
        Approximate heart rate (Hz), e.g. 1.2 for 72 BPM.
    fs : float
        Sampling frequency (Hz).
    peak_det_method : str, optional
        'LOCAL-PEAKS' (default), 'LOCAL-PEAKS-REFINED', 'POWER-ENVELOPE' or
        'MULTI-LEAD-POWER-ENVELOPE' (see above).
    averaging_method : {'mean', 'median', 'trmean'}, optional
        Mean (default), median or trimmed mean of the RR intervals.
    params : dict, optional
        'wlen': moving-average length of the power envelope (samples), required by the
        envelope methods; typically about a QRS width (e.g. 50 ms).
        'trim': number of RR intervals removed at each end of the sorted intervals before
        averaging, required by 'trmean'.

    Returns
    -------
    hr : float
        Average heart rate (beats per minute).
    peaks : ndarray
        R-peak impulse train, one value per sample (ones at the R-peaks), 1-D.
    hr_period_std : float
        Standard deviation of the RR intervals used for hr (samples); for 'mean' and 'median'
        all intervals, for 'trmean' the trimmed intervals.

    Notes
    -----
    - Remove the baseline wander before calling (e.g. with a high-pass filter); the local
      search and the power envelope are biased by it.
    - Fewer than two detected R-peaks give no RR interval and hr is NaN; a trim that removes
      all intervals also gives NaN.

    Examples
    --------
    Synthetic ECG-like pulse train at 72 BPM, sampled at 500 Hz:

    >>> import numpy as np
    >>> fs = 500.0
    >>> t = np.arange(5000) / fs
    >>> x = sum(np.exp(-0.5 * ((t - r) / 0.01) ** 2) for r in np.arange(0.4, 10, 60 / 72))
    >>> x = x + 0.02 * np.random.default_rng(0).standard_normal(t.size)
    >>> hr, peaks, _ = hr_calculation(x, 1.2, fs)  # about 72
    >>> hr, peaks, _ = hr_calculation(x, 1.2, fs, "POWER-ENVELOPE", "median", {"wlen": 25})
    """
    # Optional arguments: None takes the default
    method = peak_det_method or "LOCAL-PEAKS"
    avg = averaging_method or "mean"
    p = params or {}
    x = np.asarray(x, dtype=float)
    if method != "MULTI-LEAD-POWER-ENVELOPE":
        x = x.ravel()  # a vector in any orientation (e.g. a 1 x N row, as in MATLAB)

    # Power envelope: zero-phase moving average of the instantaneous power; it is positive, so
    # its peaks are searched with flag = 1 (positive peaks).
    def envelope(v):
        return filtfilt(np.ones(p["wlen"]), [p["wlen"]], v**2)

    if method == "LOCAL-PEAKS":
        peaks = peak_det_local_search(x, f / fs)[0]
    elif method == "LOCAL-PEAKS-REFINED":
        # Coarse peaks on the envelope, then each one moved to the largest |x| within
        # +/-wlen/2 samples (the envelope peak lags or leads the R-peak for asymmetric QRS
        # complexes)
        half = mround(p["wlen"] / 2)
        T = len(x)
        peaks0 = peak_det_local_search(envelope(x), f / fs, 1)[0]
        peaks = np.zeros_like(peaks0)
        for k in np.flatnonzero(peaks0):
            lo, hi = max(k - half, 0), min(k + half, T - 1)
            peaks[lo + int(np.argmax(np.abs(x[lo:hi + 1])))] = 1
    elif method == "POWER-ENVELOPE":
        peaks = peak_det_local_search(envelope(x), f / fs, 1)[0]
    elif method == "MULTI-LEAD-POWER-ENVELOPE":
        # Per-lead power envelopes (rows of x), combined as the root of their sum: an RMS-like
        # amplitude over the leads
        env = np.vstack([envelope(row) for row in np.atleast_2d(x)])
        peaks = peak_det_local_search(np.sqrt(np.sum(env, axis=0)), f / fs, 1)[0]
    else:
        raise ValueError("undefined peak detection method")
    # RR intervals (samples) between consecutive R-peaks, averaged and converted to beats per
    # minute: 60*fs/RR
    rr = np.diff(np.flatnonzero(peaks)).astype(float)
    if avg == "mean":
        return 60 * fs / np.mean(rr), peaks, std(rr)
    if avg == "median":
        return 60 * fs / np.median(rr), peaks, std(rr)
    if avg == "trmean":
        # Trimmed mean: the trim shortest and trim longest intervals are dropped
        rr = np.sort(rr)[p["trim"]:len(rr) - p["trim"]]
        return 60 * fs / np.mean(rr), peaks, std(rr)
    raise ValueError("undefined averaging method")
