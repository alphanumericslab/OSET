"""
qt_int_gaus_fit - QT interval of every beat by fitting Gaussian kernels to the Q and T waves,
with fixed, RR-based or knot-based segments of interest.

Revision History:
    2021: First release (MATLAB qtIntGausFit_v1, qtIntGausFit_v2, qtIntGausFit_v3)
    2026: Renamed qt_int_gaus_fit_v1/v2/v3; Python port (scipy least squares); a scalar rpeaks
        (heart rate) is passed to the R-peak detector (v2 and v3 used it as an R-peak index)
    2026: Help: the unbounded automatic Gaussian fits are documented (negative widths swap the
        wave boundaries; the QTs are not range-checked); kept unbounded
    2026: Merges the former qt_int_gaus_fit_v1, qt_int_gaus_fit_v2 and qt_int_gaus_fit_v3, which
        differed only in the segments of interest, into one function with the required
        soi_method 'fixed' (v1), 'rr' (v2) or 'knots' (v3); same outputs
    2026 (v5.1.0): with 'rr' and 'knots', a single detected R-peak gives one QT (it was read as a heart rate and
        the detector was run again) and no detected R-peak gives an empty output

Authors:
    Davood Fattahi, 2021
    Reza Sameni, 2026: update and Python port

Reference:
    Fattahi, Davood, and Reza Sameni. "Cramer-Rao Lower Bounds of Model-Based
    Electrocardiogram Parameter Estimation." IEEE Transactions on Signal Processing 70
    (2022): 3181-3192, doi:10.1109/TSP.2022.3182113.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.ecg.delineation._qt_params import qt_params_engine
from oset.ecg.delineation.ecg_waves_soi_k import ecg_waves_soi_k
from oset.ecg.delineation.ecg_waves_soi_rr import ecg_waves_soi_rr
from oset.ecg.delineation.qt_params_gaus_fit_cl import qt_params_gaus_fit_cl
from oset.ecg.peak_detection.peak_det_amp_threshold import peak_det_amp_threshold

_SOI_METHODS = ("fixed", "rr", "knots")


def qt_int_gaus_fit(ecg, fs, soi_method, rpeaks=None, beta_q=None, beta_t=None):
    """QT interval of every beat from Gaussian fits of the Q and T waves.

    The ECG of each beat is modeled, on a short segment around the Q wave and on one around
    the T wave, by one Gaussian kernel each, a exp(-(t - c)^2 / (2 b^2)), fitted by
    qt_params_gaus_fit_cl (nonlinear least squares, i.e. maximum likelihood under white Gaussian
    noise, with an automatic initialization) after referring the Q segment to the isoelectric
    level before it and the T segment to the ST level. The wave boundaries are read from the
    fitted kernels: Q onset = c_Q - beta_q b_Q and T offset = c_T + beta_t b_T; the QT interval
    is their difference. With the default beta = 3 the boundary is where the Gaussian has fallen
    to exp(-4.5), about 1.1% of its peak.

    The segments of interest (the Q and T segments of each beat) are chosen by soi_method:

    'fixed': the same windows for every beat, relative to its R peak: Q: [-80, -20] ms,
        T: [100, 500] ms. They suit adult resting heart rates; at fast rates the T window (up
        to 500 ms after the R peak) may reach the next P wave.

    'rr': per-beat windows set from the RR intervals around each beat (ecg_waves_soi_rr), so
        they follow the heart rate: Q: [R - 0.1 RR, R - 0.025 RR], T: [R + 0.15 RR,
        R + 0.6 RR], the preceding RR setting the Q segment and the following RR the T segment.

    'knots': per-beat windows around the knots of the ECG (ecg_waves_soi_k): the Q segment runs
        from the Q onset (the Q peak, a knot of [R - 0.4 RR, R], minus 0.05 RR) to the Q offset,
        and the T segment from T peak - 0.2 RR to T peak + 0.25 RR (the T peak a knot of
        [R + 0.1 RR, R + 0.6 RR]).

    Parameters
    ----------
    ecg : array_like
        Single-channel ECG (vector, any orientation; any amplitude unit).
    fs : float
        Sampling frequency (Hz).
    soi_method : str
        Segments of interest of the Q and T kernels: 'fixed', 'rr' or 'knots' (see above).
        Required.
    rpeaks : array_like or float, optional
        R-peak sample indexes (0-based), or a binary vector of the ECG length with ones at the
        R-peaks, or a scalar: the average heart rate (Hz) of the internal R-peak detector
        (peak_det_amp_threshold). Default: R-peaks detected with a heart rate of 70/60 Hz.
    beta_q, beta_t : float, optional
        Wave boundary factors of the Q and T waves (wave onset/offset = kernel center -/+
        beta * kernel width; dimensionless). Default: 3.

    Returns
    -------
    qt_int : ndarray
        QT interval of every beat (s), shape (N,); NaN for the beats whose segments fall outside
        the record.

    Raises
    ------
    ValueError
        If soi_method is not 'fixed', 'rr' or 'knots'.

    Notes
    -----
    The fits use scipy least squares where MATLAB uses lsqnonlin (see qt_params_gaus_fit_cl);
    the QT intervals agree to about 0.3% relative with 'fixed' and to about 1e-4 relative with
    'rr' and 'knots' on a synthetic and a PTB ECG, but where the RR-based Q segment includes the
    R upstroke the fits, and the QT, can differ.

    The Gaussian fits are unbounded (automatic initialization of qt_params_gaus_fit_cl;
    kept as in the original): a fitted width can be negative (about one
    beat-lead in three on QTDB and LUDB), which swaps the onset and offset of that wave and
    shortens the QT, and the QTs are not range-checked: they can be negative or longer than 0.7
    s. Callers should screen them (e.g. keep 0.2 to 0.6 s, as qt_estimator_sum_of_gaussians does
    with shortest_qt and widest_qt). MATLAB and Python can converge to different solutions of an
    unbounded fit. See the notes of qt_params_gaus_fit_cl.

    References
    ----------
    Fattahi D, Sameni R. Cramer-Rao lower bounds of model-based electrocardiogram parameter
    estimation. IEEE Transactions on Signal Processing 2022;70:3181-3192.

    Examples
    --------
    Per-beat QT (s) of lead II of a 12-lead ECG sampled at 500 Hz, R peaks detected internally,
    RR-based segments, and the median QT in ms:

    >>> qt = qt_int_gaus_fit(ecg[1], 500, "rr")  # doctest: +SKIP
    >>> qt_median_ms = 1000 * np.nanmedian(qt)  # doctest: +SKIP
    """
    if not isinstance(soi_method, str) or soi_method not in _SOI_METHODS:
        raise ValueError("soi_method must be 'fixed', 'rr' or 'knots'")
    x = np.asarray(ecg, dtype=float).ravel()
    if soi_method == "fixed":
        # Segments of interest (s, relative to the R peak) of the Q and T kernels; the R peaks
        # (given, binary or detected) are handled by qt_params_gaus_fit_cl
        soi = {"q": [-0.080, -0.020], "t": [0.1, 0.5]}
    else:
        # R peaks: detected when not given, the scalar form being the expected heart rate (Hz) of the detector.
        if rpeaks is None or np.size(rpeaks) <= 1:
            hr = 70 / 60 if rpeaks is None or np.size(rpeaks) == 0 else float(np.ravel(rpeaks)[0])
            rpeaks = peak_det_amp_threshold(x, hr / fs, 0.6, 2, "MEDIAN")[1]
        rpeaks = np.asarray(rpeaks).ravel()
        # A binary mask of the ECG's length becomes sample indexes.
        if len(rpeaks) == len(x):
            rpeaks = np.flatnonzero(rpeaks)
        # Per-beat segments of interest of the Q and T waves (columns 0 and 2: start and end samples,
        # relative to the R peak), converted to seconds.
        waves = ecg_waves_soi_rr if soi_method == "rr" else ecg_waves_soi_k
        _, Q, _, _, T = waves(x, rpeaks, True)
        soi = {"q": Q[:, [0, 2]] / fs, "t": T[:, [0, 2]] / fs}
    # One Gaussian per wave and beat; None keeps the default boundary factor (3, set in
    # qt_params_gaus_fit_cl). The QT interval is the fifth output.
    beta = {"q": beta_q, "t": beta_t}
    if soi_method == "fixed":
        return qt_params_gaus_fit_cl(x, fs, rpeaks, None, soi, None, None, beta)[4]
    # 'rr' and 'knots': the R-peaks are indexes here whatever their number (one R-peak is not a heart rate).
    return qt_params_engine(True, x, fs, rpeaks, None, soi, None, None, beta, rpeaks_are_indexes=True)[4]
