"""
ecg_features_phase_domain - Phase-domain average beats, beat covariance and per-beat SQI of multichannel ECG.

Revision History:
    2022: First release
    2023: Renamed from deprecated version PhaseDomainECGFeatures
    2026: Python port
    2026: The default number of bins (median RR interval) is rounded: it was not an integer
        for an even number of beats, which raised an error (fix by the maintainer)
    2026: params['window'] = 0 selects the rectangular window, as MATLAB's
        isequal(window, false) (only None, False and empty did)
    2026: beats_sqi is the absolute correlation coefficient, as in ecg_features_time_domain (it
        was squared, so the two SQIs were not on the same scale; by the maintainer)
    2026 (v5.1.0): ECG_cov is NaN with a single full beat, without the NumPy warnings (MATLAB
        returned the variance of that beat over its bins)

Authors:
    Reza Sameni, 2022-2026

Reference (ECG phase domain):
    R. Sameni, C. Jutten, and M. B. Shamsollahi. Multichannel electrocardiogram
    decomposition using periodic component analysis. IEEE Transactions on Biomedical
    Engineering, 55(8):1935-1940, Aug. 2008.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np
from scipy.signal.windows import hamming

from oset._compat import mround
from oset.generic.events.robust_weighted_average import robust_weighted_average
from oset.generic.resampling.linear_warp import linear_warp

_AVG = {"MEAN": 0, "MEDIAN": 1, "ROBUST_MEAN": 2, "ROBUST_MEDIAN": 3}


def ecg_features_phase_domain(data, peaks, params):
    """Phase-domain average beats, beat covariance and per-beat SQI of multichannel ECG.

    Each RR interval (from one R-peak to the next) is linearly warped onto a fixed
    number of phase bins, so that every beat has the same length regardless of
    heart-rate variations (the ECG phase domain of Sameni et al., 2008). The
    warped beats are circularly shifted by half a cycle (fftshift), which centers
    the R-peak in the beat, and stacked as rows. Per channel, the function
    returns the bin-wise mean, median, robust weighted mean and robust weighted
    median beats (robust_weighted_average), the bins x bins covariance matrix of
    the (optionally Hamming-windowed) beats, and a beat-quality index: the
    absolute correlation coefficient between each beat and the average beat
    selected by ``params['BEAT_AVG_METHOD']``. Compared with
    ecg_features_time_domain (fixed-width windows around the R-peaks), the
    phase-domain representation aligns the P and T waves of beats with
    different RR intervals at the cost of a heart-rate-dependent time scaling.

    Parameters
    ----------
    data : array_like
        Channels x samples (a vector is one channel; any amplitude unit).
    peaks : array_like
        R-peak impulse train (length of the signal, nonzero at the R-peaks), not
        the peak indexes.
    params : dict
        'BEAT_AVG_METHOD' (required): average beat used for beats_sqi, 'MEAN',
        'MEDIAN', 'ROBUST_MEAN' or 'ROBUST_MEDIAN'.
        'bins': number of phase bins per beat (default: the median RR interval
        in samples, rounded).
        'window': window for the covariance: True (or any nonempty value other
        than False/0) for a Hamming window; None, False, 0, empty or absent
        (default) for a rectangular window. beats_sqi is computed without the
        window.

    Returns
    -------
    ECG_mean, ECG_median : ndarray
        Mean and median beats, bins x channels (units of data).
    ECG_cov : ndarray
        Beat covariance matrices, bins x bins x channels ((units of data)^2). The covariance
        over the beats needs at least two full beats: NaN with one.
    ECG_mean_robust, ECG_median_robust : ndarray
        Robust weighted mean and median beats, bins x channels (units of data).
    stacked_beats_all_channels : ndarray
        Phase-domain stacked beats, n_full_beats x bins x channels (units of data), where
        n_full_beats is the number of R-peaks minus one.
    beats_sqi : ndarray
        n_full_beats x channels: absolute correlation coefficient (unitless, 0 to 1) between each
        beat and the selected average beat (unwindowed), as beats_sqi of
        ecg_features_time_domain.

    Raises
    ------
    ValueError
        If params['bins'] is not an integer or BEAT_AVG_METHOD is unknown.

    Notes
    -----
    The R-peaks fall in bin ``bins // 2`` (0-based) after the half-cycle shift.
    At least two R-peaks (one full beat) are needed.

    References
    ----------
    R. Sameni, C. Jutten, and M. B. Shamsollahi. Multichannel electrocardiogram
    decomposition using periodic component analysis. IEEE Transactions on
    Biomedical Engineering, 55(8):1935-1940, Aug. 2008, doi:10.1109/TBME.2008.919714.
    """
    data = np.atleast_2d(np.asarray(data, dtype=float))
    # R-peak sample indexes; consecutive pairs delimit the full beats
    I = np.flatnonzero(np.asarray(peaks).ravel())
    bins = params.get("bins")
    if bins is None or np.size(bins) == 0:
        bins = mround(np.median(np.diff(I)))  # median RR (samples), rounded
    if bins != int(bins):
        raise ValueError("Size inputs must be integers (params['bins'] must be an integer)")
    bins = int(bins)
    nb, nch = len(I) - 1, data.shape[0]
    win = params.get("window")
    # rectangular window for an absent, empty, False or 0 value (MATLAB: isempty or isequal(window, false))
    rect = win is None or np.size(win) == 0 or (
        np.ndim(win) == 0 and not isinstance(win, str) and not win)
    window = np.ones(bins) if rect else hamming(bins)
    if params.get("BEAT_AVG_METHOD") not in _AVG:
        raise ValueError("Unknown averaging method")
    mn, md, mnr, mdr = (np.zeros((bins, nch)) for _ in range(4))
    cov = np.zeros((bins, bins, nch))
    sqi = np.zeros((nb, nch))
    stacked_all = np.zeros((nb, bins, nch))
    for ch in range(nch):
        sb = np.zeros((nb, bins))
        # Warp each RR interval (both R-peaks included) onto bins + 1 points and drop the
        # last one, which is the next R-peak: the phase grid covers [0, 2*pi) once
        for k in range(1, nb + 1):
            sb[k - 1] = linear_warp(data[ch, I[k - 1]:I[k] + 1], bins + 1)[:-1]
        # Half-cycle circular shift: centers the R-peak, with the end of the RR interval
        # (P wave) before it and its start (ST segment, T wave) after it
        sb = np.fft.fftshift(sb, axes=1)
        # Bin-wise ensemble statistics across beats; the window only weights the covariance
        mn[:, ch], md[:, ch] = np.mean(sb, axis=0), np.median(sb, axis=0)
        # one beat: the covariance over the beats is undefined
        cov[:, :, ch] = np.cov(sb * window, rowvar=False) if nb > 1 else np.nan
        mnr[:, ch], _, mdr[:, ch], _ = robust_weighted_average(sb)[:4]
        stacked_all[:, :, ch] = sb
        # Average beat used as the template for the beat-quality index
        avg = (mn, md, mnr, mdr)[_AVG[params["BEAT_AVG_METHOD"]]][:, ch]
        for k in range(nb):
            sqi[k, ch] = abs(np.corrcoef(sb[k], avg)[0, 1])
    return mn, md, cov, mnr, mdr, stacked_all, sqi
