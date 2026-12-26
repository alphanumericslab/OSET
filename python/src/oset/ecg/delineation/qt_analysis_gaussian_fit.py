"""
qt_analysis_gaussian_fit - QT interval of every beat and channel by Gaussian fits of the Q and T
waves, by maximum likelihood (ML) and Bayesian (BYS) estimation.

Revision History:
    2021: First release (MATLAB QT_analysis_GaussianFit)
    2026: Renamed to qt_analysis_gaussian_fit; Python implementation; the second output is the
        Bayesian QT interval; the ML QT interval uses the given soi (see the MATLAB revision
        history)
    2026: Help: the unbounded automatic Gaussian fits are documented (negative widths swap the
        wave boundaries; the QTs are not range-checked); kept unbounded
    2026 (v5.1.0): a channel with one detected R-peak gives one QT (the R-peak was read as a heart rate and the
        detector was run again), and a channel without R-peaks gives empty QTs (it raised); with fewer than two
        beats with an ML fit there is no prior, and the Bayesian QTs are NaN

Authors:
    Davood Fattahi, 2021
    Reza Sameni, 2026: Python port

Reference:
    Fattahi, Davood, and Reza Sameni. "Cramer-Rao Lower Bounds of Model-Based
    Electrocardiogram Parameter Estimation." IEEE Transactions on Signal Processing 70
    (2022): 3181-3192, doi:10.1109/TSP.2022.3182113.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import matplotlib.pyplot as plt
import numpy as np

from oset._compat import colon, mround, var
from oset.ecg.delineation._qt_params import qt_params_engine
from oset.ecg.modeling.gaus_val import gaus_val
from oset.ecg.peak_detection.peak_det_amp_threshold import peak_det_amp_threshold
from oset.generic.filters.baseline_sliding_window import baseline_sliding_window


def _cov_omitrows(m):
    """Covariance of the columns of m over the rows without NaN (MATLAB cov(m, 'omitrows'))."""
    return np.cov(m[~np.any(np.isnan(m), axis=1)], rowvar=False)


def qt_analysis_gaussian_fit(ecg, fs, soi=None, var_noise=None, plot_results=False):
    """QT interval of every beat and channel by ML and Bayesian Gaussian fits.

    For each channel: the baseline is removed (median then moving-average filters of 0.75 s and
    0.9 s), the R-peaks are detected (peak_det_amp_threshold), one Gaussian kernel is fitted to
    the Q and T segments of every beat by maximum likelihood (qt_params_gaus_fit_cl), and the
    fits are repeated as Bayesian (maximum a posteriori) estimates with a prior given by the
    mean and covariance of the ML estimates of all beats. The wave onset (offset) is the kernel
    center minus (plus) beta = 3 kernel widths, and the QT interval runs from the Q-wave onset
    to the T-wave offset. The Bayesian fits use the per-beat segments returned by the ML fits.
    qt_estimator_sum_of_gaussians is the later version of this analysis, with more settings
    and the wave boundaries in its output.

    Parameters
    ----------
    ecg : array_like
        ECG, channels x samples (a vector is a single channel; any amplitude unit).
    fs : float
        Sampling frequency (Hz).
    soi : dict, optional
        Segments of interest (s, relative to the R-peak): 'q' = [q_start, q_end] and 't' =
        [t_start, t_end]. Default: q = [-0.080, -0.020], t = [0.1, 0.5].
    var_noise : float, optional
        Variance of the additive noise of the Bayesian fit ((units of ecg)^2). Default: the ECG variance divided
        by 1e10 (an SNR of 100 dB, as in qt_estimator_sum_of_gaussians).
    plot_results : bool, optional
        Plot the fitted kernels and the Q onsets and T offsets of every channel. Default False.

    Returns
    -------
    qt_ml : list of ndarray
        The ML QT intervals (s) of the beats of each channel (NaN for the beats whose segments
        fall outside the record).
    qt_bys : list of ndarray
        The Bayesian QT intervals (s).

    Notes
    -----
    The fits use scipy's least_squares (MATLAB: lsqnonlin). The ML QT intervals match the
    MATLAB version; the Bayesian QT intervals of a few beats can differ (up to 36 ms on
    synthetic beats), from the different optimizers.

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
    """
    # Default segments of interest (s from the R-peak): Q wave 80 to 20 ms before, T wave 0.1 to 0.5 s after.
    if soi is None or len(soi) == 0:
        soi = {"q": [-0.080, -0.020], "t": [0.1, 0.5]}
    x_all = np.asarray(ecg, dtype=float)
    x_all = x_all.reshape(1, -1) if x_all.ndim == 1 or 1 in x_all.shape else x_all
    tst = np.arange(x_all.shape[1]) / fs
    # Baseline removal: a median filter rejects the QRS and T waves, then a moving average smooths the baseline.
    x_all = x_all - baseline_sliding_window(baseline_sliding_window(x_all, int(mround(0.75 * fs)), "md"),
                                            int(mround(0.9 * fs)), "mn")
    beta = 3  # onset/offset at the kernel center -/+ 3 kernel widths
    qt_ml, qt_bys = [], []
    for ch, x in enumerate(x_all):
        _, rpeaks = peak_det_amp_threshold(x, 70 / 60 / fs, 0.6, 2, "MEDIAN")
        # Maximum likelihood: one Gaussian kernel per Q and T segment of every beat
        # (the level-corrected fits of qt_params_gaus_fit_cl, on the R-peaks detected here whatever their number)
        ml, rpeaks, soi_ml, wave_ml, qt = qt_params_engine(True, x, fs, rpeaks, None, soi, None, None, beta,
                                                           rpeaks_are_indexes=True)
        qt_ml.append(qt)
        # Bayesian (MAP), with a Gaussian prior on the kernel parameters: the mean and covariance of the ML estimates
        # of all beats, the beats without an ML fit (NaN) left out. The noise variance weighs the data against
        # the prior.
        pr_mu = {k: np.nanmean(ml[k], axis=1) for k in ("q", "t")}
        pr_cov = {k: _cov_omitrows(ml[k].T) for k in ("q", "t")}
        vn = var(x) / 1e10 if var_noise is None or np.size(var_noise) == 0 else var_noise
        if min(np.sum(~np.isnan(ml[k]).any(axis=0)) for k in ("q", "t")) < 2:
            # Fewer than two beats with an ML fit: the prior covariance is not defined, so there is no Bayesian fit.
            by = {k: np.full_like(ml[k], np.nan) for k in ("q", "t")}
            soi_by, wave_by = soi_ml, {k: np.full_like(wave_ml[k], np.nan) for k in ("q", "t")}
            qt = np.full_like(qt, np.nan)
        else:
            by, _, soi_by, wave_by, qt = qt_params_engine(True, x, fs, rpeaks, None, soi_ml, None, None, beta,
                                                          pr_mu, pr_cov, vn, rpeaks_are_indexes=True)
        qt_bys.append(qt)
        if plot_results:
            _plot_fits(tst, x, fs, rpeaks, ml, soi_ml, wave_ml, f"ML framework, channel {ch + 1}")
            _plot_fits(tst, x, fs, rpeaks, by, soi_by, wave_by, f"BYS framework, channel {ch + 1}")
    return qt_ml, qt_bys


def _plot_fits(tst, x, fs, rpeaks, params, soi, wave, title):
    """Plot one channel with the fitted Q and T kernels of every beat and the Q onsets and T offsets; beats without
    a fit (NaN segment) are skipped, and the legend lists only the items drawn."""
    plt.figure()
    plt.plot(tst, x, label="ecg")
    first_fit = first_point = True
    for j, r in enumerate(rpeaks):
        if np.isnan(soi["q"][j, 0]) or np.isnan(soi["t"][j, 0]):
            continue
        tq = colon(soi["q"][j, 0], 1 / fs, soi["q"][j, 1])
        tt = colon(soi["t"][j, 0], 1 / fs, soi["t"][j, 1])
        plt.plot(tq + tst[r], gaus_val(tq, params["q"][:, j]), "r-", label="Gaussians" if first_fit else None)
        plt.plot(tt + tst[r], gaus_val(tt, params["t"][:, j]), "r-")
        first_fit = False
        idx = r + np.floor(fs * np.array([wave["q"][0, j], wave["t"][1, j]]))
        idx = idx[~np.isnan(idx) & (idx >= 0) & (idx < len(x))].astype(int)
        if len(idx):
            plt.plot(tst[idx], x[idx], "c*", label="Q onset / T offset" if first_point else None)
            first_point = False
    plt.legend()
    plt.xlabel("time (s)")
    plt.title(title)
    plt.grid(True)
