"""
ecg_den_time_domain_gp - ECG denoiser based on a data-driven Gaussian process
(MAP) estimator in the time domain.

Revision History:
    2021: First release
    2023: Renamed from deprecated version ECGTimeDomainMAPFilter()
    2026: Python port. Overlapping beats are combined using all their average-beat samples
        (previously only the last one).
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

from oset.ecg.denoising._gp_common import noise_std, sigmoid
from oset.generic.events.event_stacker import event_stacker
from oset.generic.events.robust_weighted_average import robust_weighted_average


def ecg_den_time_domain_gp(data, peaks, params=None):
    """ECG denoiser based on a data-driven Gaussian process (GP) MAP estimator in the time domain.

    Time-domain counterpart of ecg_den_phase_domain_gp. The beats are stacked in fixed-length
    windows centered on the R-peaks (window length: the longest RR interval, or the longer of the
    segments before the first and after the last R-peak, plus one, made odd, so consecutive
    windows overlap and every sample between the first and last R-peaks is covered). Across the beats, each sample of
    the window is modeled as an independent Gaussian variable whose mean is the average beat
    (robust weighted mean, median or best beat from robust_weighted_average) and whose variance
    is the intrinsic beat-to-beat variance of the ECG plus the noise variance. The noise variance
    is estimated from the window samples with the smallest spread (typically the isoelectric
    segments) and the intrinsic variance is the excess over it. A (window sample x time) matrix
    maps the average beat back to every time sample; where windows of neighboring beats overlap,
    their estimates are fused as independent Gaussians (inverse-variance weighting), and before
    the first and after the last beat the mapping is mirrored from the neighboring beat. Each
    sample is then estimated by the Gaussian posterior mean

        s_hat = (s_var * (x - n_mean) + n_var * s_prior) / (s_var + n_var),

    a sample-wise Wiener shrinkage of the noisy ECG toward the average beat. Unlike the
    phase-domain filter, the beats are not time-warped, so the average beat is sharper around the
    R-peak and blurred far from it when the heart rate varies.

    Parameters
    ----------
    data : array_like
        Single or multichannel ECG (channels x samples), or a vector (any amplitude unit).
    peaks : array_like
        R-peak impulse train (1 at the R-peaks, 0 elsewhere), common to all channels.
    params : dict, optional
        Algorithm parameters (all optional):

        - 'BEAT_AVG_METHOD': 'MEAN' (default, with a warning), 'MEDIAN' or 'BEST-BEAT' (see
          robust_weighted_average).
        - 'NOISE_VAR_EST_METHOD': noise variance estimation from the per-sample STDs: 'MIN'
          (default; smallest STD), 'AVGLOWER' (pooled variance of the avg_bins smallest-STD
          samples), 'MEDLOWER' (median variance of the avg_bins smallest-STD samples) or
          'PERCENTILE' (the p-th percentile of the STDs).
        - 'avg_bins': number of average-beat samples for 'AVGLOWER' and 'MEDLOWER'. Default: 3
          (with a warning).
        - 'p': percentile (in percent, 0-100) for 'PERCENTILE'. Default: 50 (percent: the median
          of the STDs; with a warning). Before 2026 the default was 0.5 (the 0.5th percentile).
        - 'nvar': stationary noise variance ((units of data)^2), if known; estimated internally when not given.
        - 'nvar_factor': over/under estimation factor of the estimated noise variance.
          Default: 1.
        - 'n_mean': noise mean (units of data). Default: 0.
        - 'Q_onset_lead', 'T_offset_lag': (under development) numbers of samples before/after the
          R-peak between which the average beat is kept; when both are given, the average beat
          is multiplied by a window made of two sigmoids (QRS and ventricular wave suppression,
          e.g. for P-wave analysis).
        - 'plotresults': True to plot the average beat and the filtering results. Default: False.

    Returns
    -------
    data_posterior_est : ndarray
        Posterior (denoised) ECG estimate, same shape and units as ``data``.
    data_prior_est : ndarray
        Prior ECG estimate (the average beat placed at every beat, overlaps fused), same shape
        and units as ``data``.
    n_var : float
        Noise variance ((units of data)^2) used by the filter (of the last channel when estimated per channel).

    Notes
    -----
    The R-peaks should be reliable. Where two or more overlapping estimates all have zero
    intrinsic variance, the prior is their mean and the posterior equals the prior. An undefined
    BEAT_AVG_METHOD or NOISE_VAR_EST_METHOD raises ValueError.

    Where the signal and noise variances are both zero (s_var + n_var = 0: a flat or all-zero
    channel, a noise-free periodic record, a single beat), the posterior is the prior (the
    average beat, which equals the data there), instead of 0/0.

    References
    ----------
    Dumitru, M., Li, Q., Perez Alday, E. A., Bahrami Rad, A., Clifford, G. D., and Sameni, R.
    (2023). A data-driven Gaussian process filter for electrocardiogram denoising.
    arXiv:2301.02607.

    Examples
    --------
    Denoise a noisy ECG with known R-peaks, using the robust weighted median beat:

    >>> params = {"BEAT_AVG_METHOD": "MEDIAN", "NOISE_VAR_EST_METHOD": "MIN"}
    >>> ecg_den = ecg_den_time_domain_gp(ecg_noisy, peaks, params)[0]  # doctest: +SKIP
    """
    p = dict(params or {})
    data = np.asarray(data, dtype=float)
    x2 = np.atleast_2d(data)
    p.setdefault("NOISE_VAR_EST_METHOD", "MIN")
    p.setdefault("n_mean", 0)
    if "BEAT_AVG_METHOD" not in p:
        p["BEAT_AVG_METHOD"] = "MEAN"
        warnings.warn("Beat averaging method not defined; using MEAN as default", stacklevel=2)
    p.setdefault("nvar_factor", 1)
    # Beat window: the longest RR interval (including the segments before the first and after the
    # last R-peak) plus one, made odd and centered on the R-peak
    T = x2.shape[1]
    pk = np.flatnonzero(np.asarray(peaks).ravel())
    nb = len(pk)
    ew = int(np.max(np.diff(np.r_[0, pk, T - 1]))) + 1
    ew += 1 - ew % 2
    half = ew // 2
    # Time to average-beat mapping matrix: column n flags the window samples of all beats that
    # cover time n (computed on a zero-padded axis, then cropped)
    M = np.zeros((ew, T + 2 * ew))
    for k in pk:
        M[:, k - half + ew:k + half + ew + 1] += np.eye(ew)
    M = M[:, ew:ew + T]
    # Fill the samples before the first and after the last beat window by mirroring the mapping of
    # the neighboring samples in time
    first = pk[0] + 1 - half  # MATLAB sample numbers below
    for m in range(1, first):
        M[:, m - 1] = M[::-1, 2 * first - m - 2]
    last = pk[-1] + 1 + half
    for m in range(last + 1, T + 1):
        M[:, m - 1] = M[::-1, 2 * last - m]
    prior = np.zeros_like(x2)
    post = np.zeros_like(x2)
    n_var = np.nan
    for ch in range(x2.shape[0]):
        x = x2[ch]
        # Stack the beats; average beat and its per-sample variance across the beats
        stacked = event_stacker(x, pk, ew)[0]
        mn, vmn, md, vmd, best, vbest, _ = robust_weighted_average(stacked)
        method = p["BEAT_AVG_METHOD"]
        if method == "MEAN":
            avg, sd = mn, np.sqrt(vmn)
        elif method == "MEDIAN":
            avg, sd = md, np.sqrt(vmd)
        elif method == "BEST-BEAT":
            avg, sd = best, np.sqrt(vbest)
        else:
            raise ValueError("Undefined beat averaging method")
        # Under development: two-sigmoid window around the R-peak (QRS and ventricular wave
        # suppression)
        if p.get("Q_onset_lead") is not None and p.get("T_offset_lag") is not None:
            c = int(np.ceil(len(avg) / 2))
            avg = avg * (sigmoid(len(avg), c - p["Q_onset_lead"], 2.0)
                         - sigmoid(len(avg), c + p["T_offset_lag"], 0.5))
        # Noise STD from the window samples with the smallest spread; the intrinsic ECG variance is
        # the excess
        nstd = noise_std(p, sd, num_beats=nb)
        n_var = p["nvar"] if "nvar" in p else p["nvar_factor"] * nstd**2
        intrinsic = np.maximum(0, sd**2 - n_var)
        # Prior mean and variance at each time sample: fuse the overlapping estimates m_i (variances
        # v_i) by inverse-variance weighting, written with the products prod_{j != i} v_j so that
        # zero variances are allowed (a zero-variance estimate is taken as exact)
        s_eq = np.zeros(T)
        for n in range(T):
            nzb = np.flatnonzero(M[:, n])
            if nzb.size == 0:
                raise ValueError("Empty column in mapping matrix")
            if nzb.size == 1:
                prior[ch, n] = avg[nzb[0]]
                s_eq[n] = intrinsic[nzb[0]]
                continue
            partial = np.array([np.prod(np.delete(intrinsic[nzb], b)) for b in range(nzb.size)])
            total = np.sum(partial)
            if total > 0:
                prior[ch, n] = np.sum(avg[nzb] * partial) / total
                s_eq[n] = np.prod(intrinsic[nzb]) / total
            else:  # several exact (zero-variance) estimates: their mean
                prior[ch, n] = np.mean(avg[nzb])
        # Posterior mean of a Gaussian sample N(prior, s_eq) in Gaussian noise N(n_mean, n_var)
        # (the prior where both variances are zero, instead of 0/0)
        den = s_eq + n_var
        zero_den = den == 0
        post[ch] = np.where(zero_den, prior[ch],
                            (s_eq * (x - p["n_mean"]) + n_var * prior[ch]) / np.where(zero_den, 1.0, den))
        if p.get("plotresults") is True:
            import matplotlib.pyplot as plt

            idx = np.arange(ew) - ew / 2
            plt.figure()
            plt.errorbar(idx, avg, sd / 2)
            plt.title("Average ECG beat +/- STD")
            plt.figure()
            plt.plot(x)
            plt.plot(prior[ch])
            plt.plot(post[ch])
            plt.legend(["Noisy ECG", "Prior ECG estimate", "Posterior ECG estimate"])
    return post.reshape(data.shape), prior.reshape(data.shape), n_var
