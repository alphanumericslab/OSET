"""
common_mode_noise_canceller - Estimates and removes common-mode noise from
multichannel data.

Revision History:
    2024: First release
    2026: Unified Python implementation (fixed smoothing order and plotting)

Authors:
    Reza Sameni, 2024-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase
from oset.generic.filters.smoothness_prior_filter_tikhonov import smoothness_prior_filter_tikhonov


def common_mode_noise_canceller(x, fs, fc=None, itr=None, lambda_=None, optim_indexes=None,
                                plot_results=None):
    """Estimate and remove common-mode noise from multichannel data.

    Models the multichannel data X (N channels x T samples) as a common-mode signal s (1 x T)
    seen by every channel with its own gain alpha (N x 1), plus the channel-specific signals:
    X = alpha * s + X_den. The rank-one term alpha * s is fitted by minimizing the Frobenius norm
    ||X - alpha * s||^2 by alternating least squares, and subtracted. Typical uses are the removal
    of a shared interference (powerline pickup, reference-electrode noise, motion) from
    multichannel ECG/EEG/EMG recordings. Optionally, the baseline of each channel is removed first,
    and the denoised signals are smoothed by second-order Tikhonov regularization.

    Parameters
    ----------
    x : array_like
        Multichannel data (N channels x T samples; any amplitude unit, the same for all channels).
    fs : float
        Sampling frequency (Hz).
    fc : float, optional
        Cut-off frequency (Hz) of the zero-phase lowpass filter (``lp_filter_zero_phase``) that
        estimates the baseline removed before the fit. If None, no baseline is removed; if 0,
        the channel-wise mean is subtracted.
    itr : int, optional
        Number of iterations. Default is 10.
    lambda_ : float, optional
        Second-order Tikhonov regularization factor (dimensionless; ``smoothness_prior_filter_tikhonov``) of
        the denoised signal. Default is 100; 0 disables smoothing.
    optim_indexes : array_like of int, optional
        0-based indexes of the samples used to fit alpha (e.g. a segment dominated by the
        common-mode noise). Default: all.
    plot_results : bool, optional
        Plot the results. Default is False.

    Returns
    -------
    x_den : ndarray
        Denoised signal (N x T; units of x). With ``fc`` set, the baseline ``bl`` is removed too (it is
        not added back).
    x_den_smoothed : ndarray
        Denoised signal after Tikhonov smoothing (N x T; units of x).
    s : ndarray
        Estimated common-mode signal (1 x T; units of x).
    alpha : ndarray
        Channel gains of the common-mode signal (N x 1; dimensionless).
    bl : ndarray or None
        Channel means (N x 1, fc = 0), lowpass baseline (N x T), or None if ``fc`` is None (units of
        x).

    Notes
    -----
    Method: s is initialized as the median of X across channels (restricted to
    ``optim_indexes``), then the two least-squares updates

        alpha = X[:, I] s^T / (s s^T),   s = (alpha^T alpha)^-1 alpha^T X[:, I]

    alternate, with I = optim_indexes. This alternation is the power iteration of
    X[:, I] X[:, I]^T, so alpha converges to the dominant spatial direction (first left singular
    vector) of the selected samples, i.e. the best rank-one approximation of X[:, I]. Only the
    product alpha * s is unique (the scale may move between alpha and s). Once alpha is fixed, s
    is re-estimated on all the samples by projecting every sample onto alpha, so that
    x_den = (I - alpha pinv(alpha)) X: the component along alpha is removed and every other
    spatial direction is kept unchanged. Fitting alpha on a segment (``optim_indexes``) where the
    common-mode noise dominates avoids removing the strongest physiological component instead.
    """
    x = np.atleast_2d(np.asarray(x, dtype=float))
    itr = 10 if itr is None else itr
    lambda_ = 100 if lambda_ is None else lambda_
    oi = np.arange(x.shape[1]) if optim_indexes is None else np.asarray(optim_indexes, dtype=int)
    plot_results = bool(plot_results)

    # Baseline subtraction (channel means or lowpass baseline), based on fc
    if fc is not None:
        bl = np.mean(x, axis=1, keepdims=True) if fc == 0 else lp_filter_zero_phase(x, fc / fs)
        x = x - bl
    else:
        bl = None

    # Initial common-mode estimate: the cross-channel median (robust to single-channel activity)
    s = np.median(x, axis=0, keepdims=True)[:, oi]
    # Alternating least squares on the selected samples (power iteration towards the rank-one fit)
    for _ in range(itr):
        alpha = np.linalg.lstsq(s.T, x[:, oi].T, rcond=None)[0].T   # alpha = x(:, oi) / s
        s = np.linalg.lstsq(alpha, x[:, oi], rcond=None)[0]           # s = alpha \ x(:, oi)
    # Common-mode signal over the whole record (projection of each sample onto alpha), then removal
    s = np.linalg.lstsq(alpha, x, rcond=None)[0]
    x_den = x - alpha @ s

    x_den_smoothed = smoothness_prior_filter_tikhonov(x_den, 2, lambda_) if lambda_ > 0 else x_den

    if plot_results:
        import matplotlib.pyplot as plt

        plt.figure()
        plt.plot(x.T)
        plt.plot(s.ravel(), "k", linewidth=2)
        plt.grid(True)
        plt.xlabel("Samples")
        plt.ylabel("Amplitude")
        plt.title("Original Signals with Estimated Common-Mode Signal")
        plt.figure()
        plt.subplot(211)
        plt.plot(x.T)
        plt.grid(True)
        plt.title("Original Signals")
        plt.xlabel("Samples")
        plt.ylabel("Amplitude")
        plt.subplot(212)
        plt.plot(x_den.T)
        plt.grid(True)
        plt.title("Denoised Signals")
        plt.xlabel("Samples")
        plt.ylabel("Amplitude")
    return x_den, x_den_smoothed, s, alpha, bl
