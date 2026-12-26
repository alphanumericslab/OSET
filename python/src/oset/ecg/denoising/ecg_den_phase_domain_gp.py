"""
ecg_den_phase_domain_gp - ECG denoiser based on a data-driven Gaussian process
(MAP) filter in the ECG phase domain.

Revision History:
    2021: First release
    2023: Renamed from deprecated version ECGPhaseDomainMAPFilter()
    2026: Python port
    2026: Default percentile p of NOISE_VAR_EST_METHOD 'PERCENTILE' is 50 (percent: the median of
        the STDs); it was 0.5, the 0.5th percentile (almost the minimum STD), since prctile takes
        percent.
    2026 (v5.1.0): Where the estimated signal and noise variances are both zero (a flat channel, a
        noise-free periodic record, a single beat) the posterior is the prior; it was NaN (0/0).

Authors:
    Reza Sameni, 2021-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import filter2, imgaussfilt, mround
from oset.ecg.beats.avg_beat_calculator_phase_domain import avg_beat_calculator_phase_domain
from oset.ecg.denoising._gp_common import noise_std, sigmoid
from oset.ecg.phase.ecg_phase_to_matrix import ecg_phase_to_matrix
from oset.ecg.phase.phase_calculator import phase_calculator
from oset.ecg.phase.phase_shifter import phase_shifter


def ecg_den_phase_domain_gp(data, peaks, params=None):
    """ECG denoiser based on a data-driven Gaussian process (GP) filter in the phase domain.

    The ECG beats are mapped to the cardiac phase domain: the phase (phase_calculator) is zero at
    each R-peak and advances linearly by 2*pi over each RR interval (wrapped to [-pi, pi]), so
    every beat is time-warped onto the same number of phase bins with aligned R-peaks. In each bin, the ECG samples of all beats are
    modeled as independent Gaussian variables: their mean (or median) across the beats is the
    average beat (the GP prior mean), and their variance is the sum of the intrinsic beat-to-beat
    variance of the ECG and the noise variance. The noise variance is estimated from the bins with
    the smallest spread (typically the isoelectric segments, where the ECG is most repeatable),
    and the intrinsic variance is the excess over it. Both the average beat and the intrinsic
    variance are mapped back to time through a (phase bin x time) indicator matrix (optionally
    smoothed in phase and time), and each sample is estimated by the Gaussian posterior mean

        s_hat = (s_var * (x - n_mean) + n_var * s_prior) / (s_var + n_var),

    a sample-wise Wiener shrinkage of the noisy ECG toward the average beat: where the beats vary
    little (or the noise is large) the output follows the average beat, elsewhere it follows the
    data.

    Parameters
    ----------
    data : array_like
        Single or multichannel ECG (channels x samples), or a vector (any amplitude unit).
    peaks : array_like
        R-peak impulse train (1 at the R-peaks, 0 elsewhere), common to all channels.
    params : dict, optional
        Algorithm parameters (all optional):

        - 'bins': number of phase bins, made odd if even. Default: the median RR interval in
          samples.
        - 'BEAT_AVG_METHOD': 'MEAN' (default, with a warning) or 'MEDIAN'.
        - 'NOISE_VAR_EST_METHOD': noise variance estimation from the per-bin STDs: 'MIN'
          (default; smallest STD), 'AVGLOWER' (pooled variance of the avg_bins smallest-STD bins),
          'MEDLOWER' (median variance of the avg_bins smallest-STD bins) or 'PERCENTILE' (the
          p-th percentile of the STDs).
        - 'avg_bins': number of bins for 'AVGLOWER' and 'MEDLOWER'. Default: 3 (with a warning).
        - 'p': percentile (in percent, 0-100) for 'PERCENTILE'. Default: 50 (percent: the median
          of the STDs; with a warning). Before 2026 the default was 0.5 (the 0.5th percentile).
        - 'SMOOTH_PHASE': smoothing of the (phase x time) mapping matrix: 'BYPASS' (default,
          none), 'MA' (moving average) or 'GAUSSIAN'.
        - 'wlen_phase', 'wlen_time': moving-average window lengths (bins, samples) for 'MA'.
          Default: 3 each (with a warning).
        - 'gaussianstd': STD (matrix samples) of the Gaussian kernel for 'GAUSSIAN'. Default: 3
          (with a warning).
        - 'nvar': stationary noise variance ((units of data)^2), if known; estimated internally when not given.
        - 'nvar_factor': over/under estimation factor of the estimated noise variance.
          Default: 1.
        - 'n_mean': noise mean (units of data). Default: 0.
        - 'Q_onset_lead', 'T_offset_lag': (under development) numbers of bins before/after the
          R-peak between which the average beat is kept; when both are given, the average beat
          is multiplied by a window made of two sigmoids (QRS and ventricular wave suppression,
          e.g. for P-wave analysis).
        - 'plotresults': True to plot the average beat, the STDs and the filtering results.
          Default: False.

    Returns
    -------
    data_posterior_est : ndarray
        Posterior (denoised) ECG estimate, same shape and units as ``data``.
    data_prior_est : ndarray
        Prior ECG estimate (the average beat repeated over time), same shape and units as ``data``.
    n_var : float
        Noise variance ((units of data)^2) used by the filter (of the last channel when estimated per channel).

    Notes
    -----
    The R-peaks should be reliable: missed or false peaks distort the phase and therefore the
    average beat. An undefined BEAT_AVG_METHOD, NOISE_VAR_EST_METHOD or SMOOTH_PHASE raises
    ValueError.

    Where the signal and noise variances are both zero (s_var + n_var = 0: a flat or all-zero
    channel, a noise-free periodic record, a single beat), the posterior is the prior (the
    average beat, which equals the data there), instead of 0/0.

    References
    ----------
    Dumitru, M., Li, Q., Perez Alday, E. A., Bahrami Rad, A., Clifford, G. D., and Sameni, R.
    (2023). A data-driven Gaussian process filter for electrocardiogram denoising.
    arXiv:2301.02607.

    ECG phase domain: Sameni, R., Jutten, C., and Shamsollahi, M. B. (2008). Multichannel
    electrocardiogram decomposition using periodic component analysis. IEEE Transactions on
    Biomedical Engineering, 55(8), 1935-1940, doi:10.1109/TBME.2008.919714.

    Examples
    --------
    Denoise a noisy ECG with known R-peaks, using the median beat and the pooled variance of the
    5 quietest bins:

    >>> params = {"BEAT_AVG_METHOD": "MEDIAN", "NOISE_VAR_EST_METHOD": "AVGLOWER", "avg_bins": 5}
    >>> ecg_den = ecg_den_phase_domain_gp(ecg_noisy, peaks, params)[0]  # doctest: +SKIP
    """
    p = dict(params or {})
    data = np.asarray(data, dtype=float)
    x2 = np.atleast_2d(data)
    phase, _ = phase_calculator(peaks)
    if "bins" not in p:
        p["bins"] = mround(np.median(np.diff(np.flatnonzero(np.asarray(peaks).ravel()))))
    p.setdefault("NOISE_VAR_EST_METHOD", "MIN")
    p.setdefault("SMOOTH_PHASE", "BYPASS")
    p.setdefault("n_mean", 0)
    if "BEAT_AVG_METHOD" not in p:
        p["BEAT_AVG_METHOD"] = "MEAN"
        warnings.warn("Beat averaging method not defined; using MEAN as default", stacklevel=2)
    p.setdefault("nvar_factor", 1)
    # Odd number of bins, so the R-peak falls in a central bin
    bins = int(p["bins"])
    if bins % 2 == 0:
        bins += 1
    # Phase shifted by half a bin width (2*pi/bins) so the bins of the mapping matrix are centered
    # on the bin phases of the average beat
    M, _ = ecg_phase_to_matrix(phase_shifter(phase, np.pi / bins), bins)
    prior = np.zeros_like(x2)
    post = np.zeros_like(x2)
    n_var = np.nan
    for ch in range(x2.shape[0]):
        x = x2[ch]
        # Per-bin statistics across the beats: average beat (prior mean) and STD (signal
        # variability plus noise)
        mn, sd, mean_ph, md, spb = avg_beat_calculator_phase_domain(x, phase, bins, 1)
        if p["BEAT_AVG_METHOD"] == "MEAN":
            avg = mn
        elif p["BEAT_AVG_METHOD"] == "MEDIAN":
            avg = md
        else:
            raise ValueError("Undefined beat averaging method")
        # Under development: two-sigmoid window around the R-peak bin (QRS and ventricular wave
        # suppression)
        if p.get("Q_onset_lead") is not None and p.get("T_offset_lag") is not None:
            c = int(np.ceil(len(avg) / 2))
            avg = avg * (sigmoid(len(avg), c - p["Q_onset_lead"], 2.0)
                         - sigmoid(len(avg), c + p["T_offset_lag"], 1.0))
        # Noise STD from the bins with the smallest spread; the intrinsic ECG variance is the excess
        nstd = noise_std(p, sd, samples_per_bin=spb)
        n_var = p["nvar"] if "nvar" in p else p["nvar_factor"] * nstd**2
        intrinsic = np.maximum(0, sd**2 - n_var)
        # Smooth the phase-time mapping matrix in phase and time, which spreads each sample over
        # neighboring bins and absorbs small phase errors
        if p["SMOOTH_PHASE"] == "BYPASS":
            Ms = M
        elif p["SMOOTH_PHASE"] == "MA":
            for key in ("wlen_time", "wlen_phase"):
                if key not in p:
                    p[key] = 3
                    warnings.warn(f"Undefined {key} smoothing window length; using 3 as default",
                                  stacklevel=2)
            wp, wt = int(p["wlen_phase"]), int(p["wlen_time"])
            Ms = filter2(np.ones((wp, wt)) / (wp * wt), M)
        elif p["SMOOTH_PHASE"] == "GAUSSIAN":
            if "gaussianstd" not in p:
                p["gaussianstd"] = 3
                warnings.warn("Undefined gaussian smoothing window length; using 3 as default",
                              stacklevel=2)
            Ms = imgaussfilt(M, p["gaussianstd"])
        else:
            raise ValueError("Undefined phase smoothing method")
        # Map the average beat and its intrinsic variance back to time, then take the posterior
        # mean of a Gaussian sample N(prior, s_var) in Gaussian noise N(n_mean, n_var)
        prior[ch] = avg @ Ms
        s_var = intrinsic @ Ms
        # (the prior where both variances are zero, instead of 0/0)
        den = s_var + n_var
        zero_den = den == 0
        post[ch] = np.where(zero_den, prior[ch],
                            (s_var * (x - p["n_mean"]) + n_var * prior[ch]) / np.where(zero_den, 1.0, den))
        if p.get("plotresults") is True:
            import matplotlib.pyplot as plt

            plt.figure()
            plt.errorbar(mean_ph, avg, sd / 2)
            plt.title("Average ECG beat +/- STD")
            plt.figure()
            plt.plot(mean_ph, sd, mean_ph, np.sqrt(intrinsic), mean_ph, np.sqrt(n_var) * np.ones(bins))
            plt.legend(["Signal+Noise STD", "Signal STD", "Noise STD"])
            plt.figure()
            plt.plot(x)
            plt.plot(prior[ch])
            plt.plot(post[ch])
            plt.legend(["Noisy ECG", "Prior ECG estimate", "Posterior ECG estimate"])
    return post.reshape(data.shape), prior.reshape(data.shape), n_var
