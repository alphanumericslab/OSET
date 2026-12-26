"""
lp_filter_zero_phase - Second-order zero-phase lowpass filter.

Revision History:
    2006: First release
    2023: Renamed from deprecated version LPFilter()
    2026: Warning for fc > 0.5 (aliased cut-off), suppressed by free_alias
    2026: Python version rewritten from the MATLAB code (MATLAB filtfilt padding, matrix input).
    2026 (v5.1.0): A column vector (N, 1) is one channel, filtered along its length and
        returned as a column, as in MATLAB (it raised a padding-length error).

Authors:
    Reza Sameni, 2006-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import filtfilt


def lp_filter_zero_phase(x, fc, free_alias=False):
    """Second-order zero-phase lowpass filter.

    Filters each channel forward and backward (filtfilt) with the first-order recursive lowpass
    filter H(z) = (1 - alpha) / (1 - alpha z^-1), which has unit gain at DC. The forward-backward
    pass cancels the phase and squares the magnitude, giving a zero-phase second-order response

        |H(f)|^2 = (1 - alpha)^2 / (1 - 2 alpha cos(2 pi f) + alpha^2).

    The pole alpha is obtained in closed form from |H(fc)|^2 = 1/sqrt(2), i.e. -3 dB amplitude
    attenuation of the overall (forward-backward) filter at fc; it is the smaller root of the
    resulting quadratic in alpha, which lies inside the unit circle. Typical uses are smoothing of
    slow trends and baseline wander estimation (e.g. fc = 0.7 Hz / fs for the ECG baseline).

    Parameters
    ----------
    x : array_like
        Vector or matrix of input data (channels x samples). A vector in any orientation (1-D,
        1 x N or N x 1) is one channel, filtered along its length. Any amplitude unit.
    fc : float
        -3 dB cut-off frequency normalized by the sampling frequency (cut-off in Hz / fs),
        smaller than 1; the valid range is 0 < fc <= 0.5 (see Notes).
    free_alias : bool, optional
        True to accept fc > 0.5 without a warning (default False). MATLAB name-value option
        ``'free-alias'``.

    Returns
    -------
    y : ndarray
        Filtered data, same shape as ``x``. Units of x.

    Notes
    -----
    The response depends on fc only through cos(2 pi fc), so a cut-off 0.5 < fc < 1 above the
    Nyquist frequency aliases: the filter is the one designed for 1 - fc. Such an fc gives a
    ``UserWarning`` unless ``free_alias`` is True.

    The forward-backward filtering uses the MATLAB ``filtfilt`` edge padding, so the output matches
    the MATLAB function.

    References
    ----------
    Mitra SK. Digital Signal Processing (4th ed.). New York, NY: McGraw-Hill, 2010.
    """
    if fc >= 1:
        raise ValueError("fc should be smaller than 1")
    if fc > 0.5 and not free_alias:
        # cos(2*pi*fc) = cos(2*pi*(1 - fc)): the cut-off aliases to 1 - fc
        warnings.warn(
            f"fc = {fc:g} is above the Nyquist frequency 0.5: the filter equals the one for "
            f"fc = {1 - fc:g} (aliasing). Set free_alias to True to accept it.",
            UserWarning,
            stacklevel=2,
        )

    k = 1 / np.sqrt(2.0)  # cut-off value of 1/sqrt(2) (-3 dB) of the forward-backward filter
    # Pole of the first-order section from (1 - alpha)^2 = k (1 - 2 alpha cos(2 pi fc) + alpha^2),
    # analytically derived (see Mitra, 2010)
    alpha = (1 - k * np.cos(2 * np.pi * fc)
             - np.sqrt(2 * k * (1 - np.cos(2 * np.pi * fc)) - k**2 * np.sin(2 * np.pi * fc) ** 2)) / (1 - k)
    # Forward-backward filtering of each channel along the samples (an (N, 1) column is one
    # channel, filtered along its length)
    x = np.asarray(x, dtype=float)
    axis = 0 if x.ndim == 2 and x.shape[1] == 1 else -1
    return filtfilt([1 - alpha], [1, -alpha], x, axis=axis)
