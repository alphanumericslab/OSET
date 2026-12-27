"""
resp_features - Breath detection and breath-to-breath period of a respiration signal.

Revision History:
    2024: First release (MATLAB script that also wrote the features to a file)
    2026 (v5.1.0): First version in OSET, in MATLAB and Python: the file output is dropped; the
        spike threshold, the filter frequencies, the saturation level and the number of
        detection rounds are inputs; only the maxima above a minimum height (default: the
        mean) are breaths; one period per breath is returned.
    2026 (v5.1.1): The default f_smooth follows the sampling frequency (it was 5 Hz, an error at
        the 10 Hz of resp_est_ecg).

Authors:
    Reza Sameni, 2024-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.peak_detection.peak_det_local_search import peak_det_local_search
from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase
from oset.generic.filters.outlier_filter_median import outlier_filter_median
from oset.generic.filters.saturation_tanh import saturation_tanh


def resp_features(rsp, fs, spike_threshold, f_resp=0.25, f_trend=0.05, f_smooth=None,
                  spike_wlen_s=0.016, k_sigma=6.0, num_rounds=2, min_height=0.0):
    """Breath detection and breath-to-breath period of a respiration signal.

    For a respiration signal of a belt, of the airflow, of the thoracic impedance or derived
    from another signal (see ``resp_est_ecg``). Narrow spikes are replaced by the local median
    (``outlier_filter_median``) and the signal is smoothed (lowpass at ``f_smooth``); the slow
    trend (lowpass at ``f_trend``) is removed; the remaining large excursions (motion
    artifacts) are softly saturated at ``k_sigma`` standard deviations (``saturation_tanh``).
    The breaths are the maxima of the result in a sliding window of one expected respiratory
    period, which is updated from the median breath interval at each round
    (``peak_det_local_search``); only the maxima higher than ``min_height`` standard deviations
    above the mean are kept.

    Parameters
    ----------
    rsp : array_like
        Respiration signal, a vector in any orientation (any unit), increasing with
        inspiration, without NaN (the all-NaN output of ``resp_est_ecg`` for an ECG without
        modulation is an error).
    fs : float
        Sampling frequency in Hz (any positive real value).
    spike_threshold : float
        Deviation from the local median above which a sample is replaced, in the unit of
        ``rsp``.
    f_resp : float, optional
        Initial respiratory rate in Hz. Default 0.25 (15 breaths/min, a resting adult).
    f_trend : float, optional
        Cut-off frequency of the trend in Hz, below ``f_resp``. Default 0.05.
    f_smooth : float, optional
        Cut-off frequency of the smoothing in Hz, above ``f_resp`` and below fs/2. Default
        (None): the smaller of 5 and 0.4 ``fs`` (5 from fs = 12.5 Hz on; 4 at the 10 Hz of
        ``resp_est_ecg``).
    spike_wlen_s : float, optional
        Window of the median filter in s, about twice the width of the spikes. Default 0.016;
        the window has an odd number of samples, at least 3.
    k_sigma : float, optional
        Saturation level in standard deviations of the detrended signal. Default 6.
    num_rounds : int, optional
        Rounds of the breath detection, 1 to 3. Default 2.
    min_height : float, optional
        Minimum height of a breath, in standard deviations of the detrended signal above its
        mean. Default 0: the maxima below the mean are rejected. A sinusoidal respiration has
        its maxima at 1.4; a value such as 0.3 also rejects the ripple of a pause.

    Returns
    -------
    features : dict
        'breath_indexes': sample indexes (0-based) of the breaths (end of inspiration);
        'period': breath-to-breath interval in s, one per breath (the interval that ends at the
        breath; the first repeats the second); 'rate': 60/period, in breaths/min; and the 1-D
        signals of the length of ``rsp``: 'refined' (spikes replaced), 'smoothed', 'detrended'
        (trend removed and saturated), all in the unit of ``rsp``, and 'normalized'
        ('detrended' with zero mean and unit variance).

    Raises
    ------
    ValueError
        For an input that is not a vector, has NaN or is constant, a frequency out of range,
        and when fewer than two breaths are found.

    Examples
    --------
    >>> import numpy as np
    >>> fs = 100.0
    >>> t = np.arange(0, 120, 1 / fs)
    >>> f = resp_features(np.sin(2 * np.pi * 0.3 * t) + 0.02 * t, fs, 1.0)  # 18 breaths/min on a drift
    >>> round(float(np.median(f["rate"])), 1)
    18.0
    """
    rsp = np.asarray(rsp, dtype=float)
    if rsp.ndim > 2 or rsp.size != max(rsp.shape, default=0) or rsp.size < 3:
        raise ValueError("rsp must be a vector of at least 3 samples")
    rsp = rsp.ravel()
    if not np.all(np.isfinite(rsp)):
        raise ValueError("rsp must not contain NaN or infinite samples")
    if not (np.isfinite(fs) and fs > 0):
        raise ValueError("fs must be a positive finite sampling frequency (Hz)")
    if f_smooth is None:
        f_smooth = min(5.0, 0.4 * fs)  # below the Nyquist frequency at any sampling rate
    if not 0 < f_trend < f_resp < f_smooth < fs / 2:
        raise ValueError("0 < f_trend < f_resp < f_smooth < fs/2 is required (Hz)")
    if num_rounds not in (1, 2, 3):
        raise ValueError("num_rounds must be 1, 2 or 3")
    wlen = max(3, 2 * int(np.floor(spike_wlen_s * fs / 2)) + 1)  # odd, at least 3 samples

    # Remove the spikes before any linear filter, which would spread them
    refined, smoothed = outlier_filter_median(rsp, wlen, spike_threshold, f_smooth / fs)
    refined = np.ravel(refined)
    smoothed = np.ravel(smoothed)

    # Baseline drift (posture, belt tension) below the respiratory band
    detrended = smoothed - np.ravel(lp_filter_zero_phase(smoothed, f_trend / fs))

    # Limit the motion artifacts, which would dominate the variance and the peak search
    detrended = np.ravel(saturation_tanh(detrended - detrended.mean(), k_sigma, "ksigma"))
    sd = detrended.std()
    if sd == 0:
        raise ValueError("rsp is constant")
    normalized = (detrended - detrended.mean()) / sd

    # One maximum per expected respiratory period, with the period updated from the data
    breaths = np.asarray(peak_det_local_search(normalized, f_resp / fs, 1, num_rounds)[1], dtype=int).ravel()

    # A window always has a maximum, also in a pause: keep the maxima of sufficient height
    breaths = breaths[normalized[breaths] > min_height]
    if breaths.size < 2:
        raise ValueError("fewer than two breaths were found; check f_resp and min_height")

    # Breath-to-breath intervals in seconds, assigned to the later breath of each pair
    period = np.diff(breaths) / fs
    period = np.concatenate([period[:1], period])
    return {
        "breath_indexes": breaths,
        "period": period,
        "rate": 60 / period,
        "refined": refined,
        "smoothed": smoothed,
        "detrended": detrended,
        "normalized": normalized,
    }
