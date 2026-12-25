"""
Shared pieces of the Gaussian process (GP) ECG denoisers (ecg_den_phase_domain_gp and
ecg_den_time_domain_gp): the sigmoid beat-shaping window and the noise STD estimators. In MATLAB
the same code is inline in each function (SigmoidFunction is a local function).

Authors:
    Reza Sameni, 2021-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import prctile


def sigmoid(length, center, alpha):
    """Logistic function 1/(1 + exp(-alpha*(t - center))) on t = 1..length (MATLAB sample numbers).

    Rises from 0 to 1 around ``center``, with the slope set by ``alpha``; the difference of two
    such sigmoids is the beat-shaping window of the GP denoisers.
    """
    t = np.arange(1, length + 1)
    return 1 / (1 + np.exp(-alpha * (t - center)))


def noise_std(params, ecg_std, samples_per_bin=None, num_beats=None):
    """Noise standard deviation from the per-sample (or per-bin) STDs of the average beat.

    The noise is taken as the spread of the least variable samples of the beat, where the ECG is
    most repeatable. ``params["NOISE_VAR_EST_METHOD"]`` selects 'MIN' (smallest STD), 'AVGLOWER'
    (pooled variance of the ``avg_bins`` smallest STDs), 'MEDLOWER' (median variance of the
    ``avg_bins`` smallest STDs) or 'PERCENTILE' (the ``p``-th percentile of the STDs, ``p`` in
    percent). ``avg_bins`` (default 3) and ``p`` (default 50 percent, the median; 0.5 before
    2026) are written back to ``params`` with a warning when missing. For 'AVGLOWER',
    ``samples_per_bin`` (phase domain: per-bin counts) or ``num_beats`` (time domain: the same
    count in every sample) gives the counts used to pool the variances. An unknown method raises ValueError.
    """
    method = params["NOISE_VAR_EST_METHOD"]
    if method == "MIN":
        return np.min(ecg_std)
    if method in ("AVGLOWER", "MEDLOWER"):
        if "avg_bins" not in params:
            params["avg_bins"] = 3
            warnings.warn("Undefined numer of averaging bins; using 3 as default", stacklevel=3)
        nb = int(params["avg_bins"])
        order = np.argsort(ecg_std, kind="stable")  # ascending, ties in index order as MATLAB sort
        s = ecg_std[order][:nb]
        # Median of the variances (not of the STDs), then back to an STD
        if method == "MEDLOWER":
            return np.sqrt(np.median(s**2))
        # Pooled variance: per-bin sums of squared deviations over the total count minus one
        if samples_per_bin is not None:
            n = samples_per_bin[order][:nb]
            return np.sqrt(np.sum(s**2 * (n - 1)) / (np.sum(n) - 1))
        return np.sqrt(np.sum(s**2 * (num_beats - 1)) / (num_beats * nb - 1))
    if method == "PERCENTILE":
        if "p" not in params:
            params["p"] = 50
            warnings.warn("Undefined averaging percentile; using 50 (percent, the median) as default",
                          stacklevel=3)
        return prctile(ecg_std, params["p"])
    raise ValueError("Undefined noise variance estimation method")

