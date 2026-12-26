"""
similarity_autocorr_spectral - Similarity of the channels of two signals, from their
autocorrelations or their spectra.

Revision History:
    2026 (v5.1.0): First version.

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numbers

import numpy as np


def similarity_autocorr_spectral(x1, x2, mode="xcorr", lag_fraction=0.5, nfft=256):
    """Similarity of the channels of two signals, from their autocorrelations or their spectra.

    Neither the autocorrelation function nor the magnitude spectrum of a channel depends on
    its sign, scale or delay. Comparing them therefore matches the components of two source
    separation runs, whose order, sign and scale are arbitrary, and which may come from
    different segments of a recording:

    - 'xcorr': the correlation coefficient of the two normalized autocorrelation functions,
      over the lags up to lag_fraction of the signal length;
    - 'spectral': the cosine of the angle between the two magnitude spectra, estimated by the
      Blackman-Tukey method (DFT of the autocorrelation, tapered by a Hamming window).

    Parameters
    ----------
    x1, x2 : array_like
        Multichannel signals (N1 x T1 and N2 x T2 samples; any units). A vector (1-D, row or
        column) is one channel. The mean of each channel is removed. In the 'xcorr' mode the
        longer signal is cut to the length of the other; in the 'spectral' mode the lengths
        may differ.
    mode : {'xcorr', 'spectral'}, optional
        Compared feature (case-insensitive). Default 'xcorr'.
    lag_fraction : float, optional
        Largest lag, as a fraction of the signal length (unitless, in (0, 1)): the lags
        -L..L with L = floor(lag_fraction T) are used. Longer lags are averages of few
        products. Default 0.5.
    nfft : int, optional
        DFT length of the 'spectral' mode (samples). The autocorrelation is cut to its nfft
        central lags when it is longer (L <= (nfft - 1) / 2). Default 256.

    Returns
    -------
    similarity : ndarray
        Similarities (N1 x N2; unitless), at most 1: in [-1, 1] for 'xcorr' and in [0, 1] for
        'spectral'. NaN in the row or column of a constant channel.

    Raises
    ------
    ValueError
        For an unknown mode, a lag_fraction outside (0, 1), an nfft that is not a positive
        integer, or signals with fewer than two samples.

    Notes
    -----
    The autocorrelation is the biased estimate (sum of the lagged products, divided by the
    energy of the channel: 1 at lag zero), computed by the DFT. In the 'spectral' mode the
    frequency resolution is fs / (2 L + 1), fs being the sampling frequency: the two signals
    must be sampled at the same frequency in both modes.

    The MATLAB similarity_autocorr_spectral gives the same results.

    Examples
    --------
    >>> sim = similarity_autocorr_spectral(y1, y2)  # doctest: +SKIP
    >>> sim = similarity_autocorr_spectral(y1, y2, 'spectral', 0.5, 512)  # doctest: +SKIP
    """
    mode = str(mode).lower()
    if mode not in ("xcorr", "spectral"):
        raise ValueError("mode must be 'xcorr' or 'spectral'.")
    if not 0 < lag_fraction < 1:
        raise ValueError("lag_fraction must be in (0, 1).")
    if isinstance(nfft, bool) or not isinstance(nfft, (numbers.Integral, numbers.Real)) or nfft != np.round(nfft) \
            or nfft < 1:
        raise ValueError("nfft must be a positive integer.")
    nfft = int(nfft)

    def channels(x):
        x = np.atleast_2d(np.asarray(x, dtype=float))
        return x.T if x.shape[1] == 1 and x.shape[0] > 1 else x  # a column vector is one channel

    x1, x2 = channels(x1), channels(x2)
    if mode == "xcorr":
        # The autocorrelations are compared lag by lag: same number of lags
        n = min(x1.shape[1], x2.shape[1])
        x1, x2 = x1[:, :n], x2[:, :n]
    if min(x1.shape[1], x2.shape[1]) < 2:
        raise ValueError("The signals must have at least two samples.")

    def features(x):
        n = x.shape[1]
        x = x - x.mean(axis=1, keepdims=True)

        # Long lags are averages of few products, and are left out
        lag = int(np.floor(lag_fraction * n))
        if mode == "spectral":
            lag = min(lag, (nfft - 1) // 2)

        # Autocorrelation by the DFT (zero-padded to 2 n: no circular overlap), lags -lag..lag
        acf = np.fft.ifft(np.abs(np.fft.fft(x, 2 * n, axis=1)) ** 2, axis=1).real
        r = np.concatenate([acf[:, 2 * n - lag:], acf[:, :lag + 1]], axis=1)

        # Divided by the energy (1 at lag zero): no scale, sign or delay left
        with np.errstate(invalid="ignore", divide="ignore"):
            r = r / acf[:, :1]
            if mode == "xcorr":
                r = r - r.mean(axis=1, keepdims=True)
            else:
                # Blackman-Tukey spectrum: DFT of the tapered autocorrelation
                m = r.shape[1]
                taper = 0.54 - 0.46 * np.cos(2 * np.pi * np.arange(m) / (m - 1)) if m > 1 else np.ones(1)
                r = np.abs(np.fft.fft(r * taper, nfft, axis=1))

            # Unit-norm rows, so that the matrix product gives the correlation coefficients
            return r / np.linalg.norm(r, axis=1, keepdims=True)

    return features(x1) @ features(x2).T
