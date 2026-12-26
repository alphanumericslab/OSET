"""
freq_domain_equalizer - Frequency-domain equalization: smooths the Fourier magnitude (globally or
at outlier frequency bins) while preserving the phase.

Revision History:
    2023: First release
    2026: Python implementation
    2026: outlier_mse_percentage renamed after its meaning: outlier_percentile
        ('MED_PERCENTILE') and outlier_rel_deviation ('MED_MSE', 'MEAN_MSE'); the old name is
        accepted with a DeprecationWarning. Results unchanged.
    2026 (v5.1.0): A column vector (N, 1) is one channel, processed along its length and
        returned as a column (it was read as N one-sample channels and returned unchanged).

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import prctile
from oset.generic.filters.smoothness_prior_filter_tikhonov import smoothness_prior_filter_tikhonov


def _require(params, key):
    """Value of the required field key of params; ValueError if it is missing."""
    if key not in params:
        raise ValueError(f"params.{key} undefined")
    return params[key]


def freq_domain_equalizer(x, method, params, plot_flag=None):
    """Frequency-domain equalization: smooth the Fourier magnitude while preserving the phase.

    The DFT of each channel is computed and its magnitude is smoothed across frequency, either
    globally or only at outlier bins, while the phase is kept; the inverse DFT gives the
    equalized signal. Narrow spectral peaks (e.g. power-line harmonics or other narrowband
    interference in an ECG, EEG or EMG recording) are thereby flattened to the level of their
    spectral neighborhood, without designing a notch for each peak. The methods are:

    - 'GLOBAL_EQ': the magnitude is smoothed at every frequency by
      smoothness_prior_filter_tikhonov (a smoothness-prior penalty on its differences across
      frequency).
    - 'MED_PERCENTILE': a bin is an outlier when its magnitude lies outside the
      [min(p, 100 - p), max(p, 100 - p)] percentiles of its sliding window of 2*half_wlen + 1
      bins; outliers are replaced by the median of the window.
    - 'MED_MSE' / 'MEAN_MSE': the magnitude is smoothed by a sliding median / mean of
      2*half_wlen + 1 bins; a bin is an outlier when it differs from the smoothed magnitude by
      more than k times the smoothed magnitude, and outliers are replaced by the smoothed value.

    In the last three methods only bins above the filtering_perctile percentile of the
    magnitude of their channel can be replaced (low-level bins are kept). In all methods the
    magnitude is then made even (|X[k]| averaged with its mirror |X[T-k]|, T the number of
    samples, DC excluded) so that the output is real. The
    windows are cut at the ends of the spectrum (the spectrum is centered by fftshift, so DC is in
    the middle and the windows run across it).

    Parameters
    ----------
    x : array_like
        Input data, a vector or a matrix (channels x samples). A vector in any orientation (1-D,
        1 x N or N x 1) is one channel, and the output has the shape of the input. Any amplitude
        unit.
    method : {'GLOBAL_EQ', 'MED_PERCENTILE', 'MED_MSE', 'MEAN_MSE'}
        Equalization method; another value raises ValueError.
    params : dict
        'GLOBAL_EQ': 'diff_order_or_filter_coefs' (difference order or filter coefficients of
        the Tikhonov smoothness prior; default 2, with a warning) and 'lambda' (regularization
        parameter, required; see smoothness_prior_filter_tikhonov).
        Other methods: 'half_wlen' (half-width of the sliding median/mean window, in frequency
        bins), 'filtering_perctile' (percentile, 0 to 100, of the magnitudes of each channel
        above which bins can be replaced; suggested 5 to 10) and the outlier threshold:
        'outlier_percentile' in 'MED_PERCENTILE', a percentile p (a magnitude outside the
        [min(p, 100 - p), max(p, 100 - p)] percentiles of its sliding window is an outlier;
        suggested 5 to 20), and 'outlier_rel_deviation' in 'MED_MSE' and 'MEAN_MSE', a factor k
        (a bin is an outlier when the difference between the original and the smoothed
        magnitude exceeds k times the smoothed magnitude; suggested 5 to 20). The former name
        'outlier_mse_percentage' (both meanings) is still accepted, with a DeprecationWarning.
        A missing required field raises ValueError.
    plot_flag : bool, optional
        Plot each channel and its spectrum before and after equalization. Default None (no
        plot).

    Returns
    -------
    x_filtered : ndarray
        Equalized signal (real), same shape as ``x``. Units of x.

    Examples
    --------
    >>> import numpy as np
    >>> x = np.random.default_rng(0).standard_normal((8, 1000))
    >>> params = {"half_wlen": 5, "filtering_perctile": 5, "outlier_rel_deviation": 10}
    >>> x_filtered = freq_domain_equalizer(x, "MED_MSE", params)
    """
    x = np.asarray(x, dtype=float)
    # A vector in any orientation is one channel: an (N, 1) column is processed along its length
    x2 = x.T if x.ndim == 2 and x.shape[1] == 1 else np.atleast_2d(x)
    N, T = x2.shape
    # Magnitude spectrum, centered (DC in the middle) so that the sliding windows run continuously
    # across DC.
    X = np.fft.fft(x2, T, axis=1)
    Xa = np.abs(np.fft.fftshift(X, axes=1))
    if method == "GLOBAL_EQ":
        if "diff_order_or_filter_coefs" in params:
            order = params["diff_order_or_filter_coefs"]
        else:
            order = 2
            warnings.warn("Undefined Tikhonov regularization model order set to 2", stacklevel=2)
        # Smoothness-prior smoothing of the magnitude across frequency (all bins).
        refined = smoothness_prior_filter_tikhonov(Xa, order, _require(params, "lambda"))
    elif method in ("MED_PERCENTILE", "MED_MSE", "MEAN_MSE"):
        pct = _require(params, "filtering_perctile")
        half = int(_require(params, "half_wlen"))
        omp = _outlier_param(params, "outlier_percentile" if method == "MED_PERCENTILE"
                             else "outlier_rel_deviation")
        op = np.mean if method == "MEAN_MSE" else np.median
        filtered = np.zeros_like(Xa)
        thr = prctile(Xa, pct, 2).reshape(N, 1)  # only magnitudes above this percentile can be replaced
        if method == "MED_PERCENTILE":
            # Sliding window (cut at the ends): a bin outside the [lo, hi] percentiles of its
            # window is an outlier; the window median is its replacement.
            lo, hi = min(omp, 100 - omp), max(omp, 100 - omp)
            idx = np.zeros(Xa.shape, dtype=bool)
            for t in range(T):
                w = Xa[:, max(t - half, 0):min(t + half, T - 1) + 1]
                pc = prctile(w, [lo, hi], 2).reshape(N, 2)
                idx[:, t] = ((Xa[:, t] < pc[:, 0]) | (Xa[:, t] > pc[:, 1])) & (Xa[:, t] > thr[:, 0])
                filtered[:, t] = op(w, axis=1)
        else:
            # Sliding median/mean of the magnitude; outliers deviate from it by more than k times
            # its value, among the bins above the filtering percentile.
            for t in range(T):
                filtered[:, t] = op(Xa[:, max(t - half, 0):min(t + half, T - 1) + 1], axis=1)
            idx = (np.abs(Xa - filtered) > omp * filtered) & (Xa > thr)
        # Only the outlier bins are replaced by the smoothed magnitude.
        refined = Xa.copy()
        refined[idx] = filtered[idx]
    else:
        raise ValueError("Undefined method")
    # Back to the DFT order; the magnitude is made even (bin k averaged with bin T - k, DC
    # excluded), so that with the odd phase of a real signal the output is real.
    Xr = np.fft.ifftshift(refined, axes=1)
    Xr[:, 1:] = (Xr[:, 1:] + Xr[:, :0:-1]) / 2
    # Equalized magnitude with the original phase, back to the time domain.
    Xf = Xr * np.exp(1j * np.angle(X))
    y = np.real(np.fft.ifft(Xf, T, axis=1))  # real() removes the rounding residue
    if plot_flag:
        import matplotlib.pyplot as plt

        f = np.arange(T) / T
        for ch in range(N):
            plt.figure()
            plt.plot(x2[ch], label="Original")
            plt.plot(y[ch], label="Filtered")
            plt.title(f"Ch #{ch + 1}")
            plt.legend()
            plt.grid(True)
            plt.figure()
            plt.plot(f, 20 * np.log10(np.abs(X[ch])), label="Original")
            plt.plot(f, 20 * np.log10(np.abs(Xf[ch])), label="Filtered")
            plt.title(f"Ch #{ch + 1} spectrum")
            plt.legend()
            plt.grid(True)
    return y.reshape(x.shape)


def _outlier_param(params, name):
    """Outlier threshold of the method from params: the field name ('outlier_percentile' or
    'outlier_rel_deviation'), else the deprecated 'outlier_mse_percentage' (with a
    DeprecationWarning), else ValueError."""
    if name in params:
        return params[name]
    if "outlier_mse_percentage" in params:
        warnings.warn(f"params['outlier_mse_percentage'] is deprecated: use params['{name}'].",
                      DeprecationWarning, stacklevel=3)
        return params["outlier_mse_percentage"]
    return _require(params, name)
