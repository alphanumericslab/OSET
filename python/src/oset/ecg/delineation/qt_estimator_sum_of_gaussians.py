"""
qt_estimator_sum_of_gaussians - QT interval and Q/T wave boundaries of every beat from
Gaussian models of the Q and T segments, by maximum likelihood (ML) and Bayesian (BYS)
estimation.

Each channel is processed on its own: the baseline wander (a median filter of w1 s followed by a moving
average of w2 s) is subtracted; R-peaks are detected (peak_det_amp_threshold); one Gaussian kernel per
segment is fitted by least squares to the level-corrected Q and T segments of every beat
(qt_params_gaus_fit_cl), the wave boundaries being the kernel center -/+ beta widths and QT = T offset - Q
onset (ML); optionally, the ML parameters over the beats give a Gaussian prior with which every beat is
refitted by maximum a posteriori estimation (BYS). Estimates out of the physiological range (QT outside
[shortest_qt, widest_qt], Q boundaries more than earliest_q_onset before the R-peak, T boundaries more than
latest_t_offset after it) are NaN.

Revision History:
    2023: First release (MATLAB)
    2026: Outliers are cleaned in every channel (only channel 1 was); removed dead code
    2026: Python implementation (0-based R-peaks; scipy least_squares instead of lsqnonlin)
    2026: New parameter shortest_qt (0.2 s): shorter QT estimates, including negative ones, are NaN
        (there was no lower limit). New parameter legacy (default False) keeps the previous behavior.
    2026: Help: the unbounded automatic Gaussian fits are documented (negative widths swap the
        wave boundaries, which step 5 does not remove); kept unbounded
    2026 (v5.1.0): a channel with one detected R-peak gives one value per output (the R-peak was read as a heart
        rate and the detector was run again), and a channel without R-peaks gives empty outputs (it raised); with
        fewer than two beats with an ML fit there is no prior, and the Bayesian outputs are NaN

Authors:
    Davood Fattahi, Reza Sameni, 2023
    Reza Sameni, 2026: Python port

Reference:
    Fattahi, Davood, and Reza Sameni. "Cramer-Rao Lower Bounds of Model-Based
    Electrocardiogram Parameter Estimation." IEEE Transactions on Signal Processing 70
    (2022): 3181-3192. doi:10.1109/TSP.2022.3182113

    Gollob, Michael H., Calum J. Redpath, and Jason D. Roberts. "The short QT syndrome: proposed
    diagnostic criteria." Journal of the American College of Cardiology 57.7 (2011): 802-812,
    doi:10.1016/j.jacc.2010.09.048.

    Sagie, Alexander, et al. "An improved method for adjusting the QT interval for heart rate (the
    Framingham Heart Study)." The American Journal of Cardiology 70.7 (1992): 797-801,
    doi:10.1016/0002-9149(92)90562-D.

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

_DEFAULTS = {"w1": 0.75, "w2": 0.9, "f_hr": 1.2, "amp_th": 0.6, "polarity_detection_mode": 2,
             "initial_q": [-0.080, -0.020], "initial_t": [0.1, 0.5], "BayesianEstimation": True,
             "snr": 100, "beta": 3, "plot_results": False, "widest_qt": 0.6,
             "earliest_q_onset": 0.150, "latest_t_offset": 0.400,
             "shortest_qt": 0.2,  # s, see the help (Gollob et al. 2011; Sagie et al. 1992)
             "legacy": False}


def _cov_omitrows(m):
    """Covariance of the columns of `m` over its rows without NaN (MATLAB cov(m, "omitrows"))."""
    m = m[~np.any(np.isnan(m), axis=1)]
    return np.cov(m, rowvar=False)


def qt_estimator_sum_of_gaussians(ecg, fs, params=None):
    """Estimate QT intervals and Q/T boundaries by sum-of-Gaussians modeling.

    Parameters
    ----------
    ecg : array_like
        ECG (channels x samples; any amplitude unit: the fit and the thresholds do not depend on it).
    fs : float
        Sampling frequency (Hz).
    params : dict, optional
        w1 (0.75 s) and w2 (0.9 s): median/mean baseline windows; f_hr (1.2 Hz) and amp_th
        (0.6, unitless: fraction of the median peak amplitude, th of peak_det_amp_threshold):
        R-peak detector settings; polarity_detection_mode (2); initial_q
        ([-0.08, -0.02] s) and initial_t ([0.1, 0.5] s): Q and T segments relative to the
        R-peak; BayesianEstimation (True); snr (100 dB) of the Bayesian noise variance;
        beta (3, or a dict with 'q', 't'): width multiplier of the wave boundaries;
        widest_qt (0.6 s), earliest_q_onset (0.15 s before the R-peak, positive), latest_t_offset
        (0.4 s after the R-peak): outlier limits; shortest_qt (0.2 s): shorter QT estimates, including negative ones, are NaN
        (about the QT at 200 bpm of a heart at the short-QT-syndrome threshold, QTc 330 ms,
        Gollob et al. 2011: 0.22 s by the Framingham formula QT = QTc - 0.154 (1 - RR), Sagie
        et al. 1992); plot_results (False); legacy (False): True reproduces the behavior
        before 2026, no lower QT limit (shortest_qt is ignored).

    Returns
    -------
    fiducials : dict
        Lists over channels: 'R_peaks' (sample indexes, 0-based), 'QT_ML' (s), 'Q_onsets_ML', 'Q_offsets_ML',
        'T_onsets_ML', 'T_offsets_ML' and, with Bayesian estimation, the '_BYS'
        counterparts ('QT_BYS' in s). Boundaries are in seconds relative to each R-peak; outliers are NaN.

    Notes
    -----
    The fits use scipy.optimize.least_squares (trust-region reflective) where MATLAB uses
    lsqnonlin: on well-conditioned beats the two versions agree within the solver tolerances;
    the unbounded fits of noisy beats are ill-posed and can converge to different solutions
    (mostly in the Bayesian estimates).

    The fits of steps 3 and 4 are unbounded (automatic initialization of qt_params_gaus_fit_cl;
    kept as in the original): a fitted width can be negative (about one
    beat-lead in three on QTDB and LUDB), which swaps the onset and offset of that wave and
    shortens the QT. Step 5 removes the QTs outside [shortest_qt, widest_qt] but not the swapped
    boundaries. MATLAB and Python can converge to different solutions of an unbounded fit. See
    the notes of qt_params_gaus_fit_cl.

    Examples
    --------
    QT intervals (ML) of a 12-lead ECG (leads x samples, fs in Hz):

    >>> fid = qt_estimator_sum_of_gaussians(ecg, fs, {"BayesianEstimation": False})  # doctest: +SKIP
    >>> qt_ms_lead2 = 1000 * fid["QT_ML"][1]  # doctest: +SKIP
    """
    p = {**_DEFAULTS, **(params or {})}
    beta = p["beta"] if isinstance(p["beta"], dict) else {"q": p["beta"], "t": p["beta"]}
    soi_initial = {"q": np.ravel(p["initial_q"]), "t": np.ravel(p["initial_t"])}
    bys = p["BayesianEstimation"]
    ecg = np.atleast_2d(np.asarray(ecg, dtype=float))
    num_ch = ecg.shape[0]
    keys = ["R_peaks", "QT_ML", "Q_onsets_ML", "Q_offsets_ML", "T_onsets_ML", "T_offsets_ML"]
    if bys:
        keys += ["QT_BYS", "Q_onsets_BYS", "Q_offsets_BYS", "T_onsets_BYS", "T_offsets_BYS"]
    fid = {k: [None] * num_ch for k in keys}
    # Baseline wander: a median filter of w1 s, then a moving average of w2 s, subtracted.
    ecg = ecg - baseline_sliding_window(baseline_sliding_window(ecg, int(mround(p["w1"] * fs)), "md"),
                                        int(mround(p["w2"] * fs)), "mn")

    def bounds(gp, tag):
        # Wave boundaries of one channel: kernel center -/+ beta widths (s from the R-peak).
        fid[f"Q_onsets_{tag}"][ch] = gp["q"][2] - beta["q"] * gp["q"][1]
        fid[f"Q_offsets_{tag}"][ch] = gp["q"][2] + beta["q"] * gp["q"][1]
        fid[f"T_onsets_{tag}"][ch] = gp["t"][2] - beta["t"] * gp["t"][1]
        fid[f"T_offsets_{tag}"][ch] = gp["t"][2] + beta["t"] * gp["t"][1]

    for ch in range(num_ch):
        _, r = peak_det_amp_threshold(ecg[ch], p["f_hr"] / fs, p["amp_th"], p["polarity_detection_mode"], "MEDIAN")
        fid["R_peaks"][ch] = r
        r1 = r + 1  # MATLAB sample numbers
        # (the level-corrected fits of qt_params_gaus_fit_cl, on the R-peaks detected here whatever their number)
        ml, _, soi_ml, wave_ml, qt_ml = qt_params_engine(True, ecg[ch], fs, r, None, soi_initial, None, None, beta,
                                                         rpeaks_are_indexes=True)
        fid["QT_ML"][ch] = qt_ml
        bounds(ml, "ML")
        # Bayesian refit: Gaussian prior of the kernel parameters from the ML fits over the beats (the beats whose
        # fit failed are left out), noise variance from the presumed SNR, on the same segments of interest (soi_ml).
        if bys:
            pr_mu = {k: np.nanmean(ml[k], axis=1) for k in ("q", "t")}
            pr_cov = {k: _cov_omitrows(ml[k].T) for k in ("q", "t")}
            var_noise = var(ecg[ch]) / 10 ** (p["snr"] / 10)
            if min(np.sum(~np.isnan(ml[k]).any(axis=0)) for k in ("q", "t")) < 2:
                # Fewer than two beats with an ML fit: the prior covariance is not defined, so there is no Bayesian
                # fit.
                by = {k: np.full_like(ml[k], np.nan) for k in ("q", "t")}
                soi_by, wave_by = soi_ml, {k: np.full_like(wave_ml[k], np.nan) for k in ("q", "t")}
                qt_by = np.full_like(qt_ml, np.nan)
            else:
                by, _, soi_by, wave_by, qt_by = qt_params_engine(True, ecg[ch], fs, r, None, soi_ml, None, None,
                                                                 beta, pr_mu, pr_cov, var_noise,
                                                                 rpeaks_are_indexes=True)
            fid["QT_BYS"][ch] = qt_by
            bounds(by, "BYS")
        if p["plot_results"]:
            runs = [(ml, soi_ml, wave_ml, "ML framework")]
            if bys:
                runs.append((by, soi_by, wave_by, "BYS framework"))
            _plot(ecg[ch], fs, r1, runs)
    shortest_qt = -np.inf if p["legacy"] else p["shortest_qt"]  # before 2026: no lower QT limit
    _clean(fid, p["widest_qt"], shortest_qt, p["earliest_q_onset"], p["latest_t_offset"])
    return fid


def _clean(fid, widest_qt, shortest_qt, earliest_q_onset, latest_t_offset):
    """Set to NaN, in place and in every channel, the estimates outside their physiological range: QT outside
    [shortest_qt, widest_qt]; both Q boundaries when either is earlier than earliest_q_onset before the R-peak;
    both T boundaries when either is later than latest_t_offset after it."""
    for ch in range(len(fid["R_peaks"])):
        for tag in ("ML", "BYS"):
            if f"QT_{tag}" not in fid:
                continue
            qt = fid[f"QT_{tag}"][ch]
            qt[(qt > widest_qt) | (qt < shortest_qt)] = np.nan
            qon, qoff = fid[f"Q_onsets_{tag}"][ch], fid[f"Q_offsets_{tag}"][ch]
            bad = (qon < -earliest_q_onset) | (qoff < -earliest_q_onset)
            qon[bad] = qoff[bad] = np.nan
            ton, toff = fid[f"T_onsets_{tag}"][ch], fid[f"T_offsets_{tag}"][ch]
            bad = (ton > latest_t_offset) | (toff > latest_t_offset)
            ton[bad] = toff[bad] = np.nan


def _plot(x, fs, r1, runs):
    """One figure per estimation: the ECG, the fitted Q and T kernels of every beat and the Q onset / T offset
    (r1: 1-based R-peaks, as the time axis starts at 1 / fs)."""
    time = np.arange(1, len(x) + 1) / fs
    for gp, soi, wave, title in runs:
        plt.figure()
        plt.plot(time, x, label="ecg")
        for j, r in enumerate(r1):
            tq = colon(soi["q"][j, 0], 1 / fs, soi["q"][j, 1])
            tt = colon(soi["t"][j, 0], 1 / fs, soi["t"][j, 1])
            plt.plot(tq + r / fs, gaus_val(tq, gp["q"][:, j]), "r-")
            plt.plot(tt + r / fs, gaus_val(tt, gp["t"][:, j]), "r-")
            qi = int(mround(fs * wave["q"][0, j] + r)) if np.isfinite(wave["q"][0, j]) else 0
            ti = int(mround(fs * wave["t"][1, j] + r)) if np.isfinite(wave["t"][1, j]) else 0
            if 0 < qi <= len(x) and 0 < ti <= len(x):
                plt.plot(time[[qi - 1, ti - 1]], x[[qi - 1, ti - 1]], "c*")
        plt.title(title)
