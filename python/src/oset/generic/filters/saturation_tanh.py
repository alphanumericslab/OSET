"""
saturation_tanh - Soft saturation of outlier samples by a tanh shape function.

Revision History:
    2020: First release
    2023: Renamed from deprecated version TanhSaturation()
    2026: Renamed from tanh_saturation (purpose-based names); tanh_saturation remains as a
        deprecated alias (oset.generic)
    2026: Channels with a zero saturation level return zeros (the limit as alpha -> 0+)
        instead of NaN; other channels unchanged
    2026: Elementwise scaling (a NaN sample stays in its own sample and channel); a param of
        another size in 'absolute' mode raises ValueError
    2026: Python version rewritten from the MATLAB code, including the 'absolute' mode.
    2026-12-24: The Python alias tanh_saturation and the module path oset.generic.tanh_saturation
        removed (OSET v5 is the first Python release); tanh_saturation remains a deprecated MATLAB
        wrapper
    2026 (v5.1.0): A column vector (N, 1) is one channel, processed along its length and
        returned as a column (it was read as N one-sample channels, which gave zeros in 'ksigma'
        mode).

Authors:
    Reza Sameni, 2020-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import std


def saturation_tanh(x, param, mode=None):
    """Soft saturation of outlier samples by a tanh shape function.

    Each channel is mapped through y = alpha*tanh(x/alpha), with a saturation level alpha per
    channel. Samples small compared to alpha pass almost unchanged (slope 1 at zero, about 1%
    reduction at |x| = alpha/6), while large samples are compressed smoothly toward +-alpha,
    which they never exceed. Unlike hard clipping, the mapping is smooth and monotonic, so it
    limits spikes, motion artifacts or large R-peaks before filtering or adaptive processing
    without creating discontinuities. In 'ksigma' mode alpha is k times the standard deviation
    of each channel; in 'absolute' mode it is given.

    Parameters
    ----------
    x : array_like
        Input data (any amplitude unit), a vector or a matrix (channels x samples). A vector in
        any orientation (1-D, 1 x N or N x 1) is one channel, and the output has the shape of the
        input.
    param : float or array_like
        Saturation level parameter. With ``mode='ksigma'`` (default) the factor k (dimensionless,
        a number of standard deviations): alpha is k times the standard deviation of each channel.
        With ``mode='absolute'`` the saturation levels alpha (units of x): a scalar (the same for all channels) or one value per channel; another
        size raises ValueError.
    mode : {'ksigma', 'absolute'}, optional
        Default (None) ``'ksigma'``; another value raises ValueError.

    Returns
    -------
    y : ndarray
        Saturated data, same shape and units as ``x``, with abs(y) <= alpha per channel. Channels with a
        zero saturation level (e.g. constant channels in ``'ksigma'`` mode) return zeros, the
        limit of ``alpha*tanh(x/alpha)`` as alpha -> 0+.

    Examples
    --------
    >>> import numpy as np
    >>> y = saturation_tanh(np.array([0.1, -0.2, 8.0, 0.3]), 1.0, "absolute")
    >>> bool(np.all(np.abs(y) <= 1.0))
    True
    """
    if mode is None or (isinstance(mode, str) and mode == ""):
        mode = "ksigma"
    x = np.asarray(x, dtype=float)
    # A vector in any orientation is one channel: an (N, 1) column is processed along its length
    xm = x.T if x.ndim == 2 and x.shape[1] == 1 else np.atleast_2d(x)
    num_channels = xm.shape[0]

    if mode == "ksigma":
        alpha = param * std(xm, axis=1)  # k times the standard deviation of each channel
    elif mode == "absolute":
        if np.size(param) == 1:
            alpha = float(np.ravel(param)[0]) * np.ones(num_channels)
        elif np.size(param) == num_channels:
            alpha = np.asarray(param, dtype=float).ravel()
        else:
            raise ValueError("Parameter must be a scalar or a vector with the same number of "
                             "elements as the data channels")
    else:
        raise ValueError("Undefined mode")

    # Per-channel soft saturation alpha*tanh(x/alpha), row by row (elementwise, so a NaN sample
    # stays in its own sample and channel)
    alpha = np.ravel(alpha)[:, None]
    zero_alpha = alpha[:, 0] == 0  # e.g. constant channels in 'ksigma' mode
    # alpha * tanh(x / alpha) -> 0 as alpha -> 0+: these channels return zeros (their scaling
    # 1/alpha = Inf would give NaN at their zero samples), with the sign of x kept as in
    # alpha * tanh(x); NaN inputs stay NaN
    alpha_safe = alpha.copy()
    alpha_safe[zero_alpha] = 1.0
    y = alpha_safe * np.tanh(xm / alpha_safe)
    if np.any(zero_alpha):
        y[zero_alpha, :] = alpha[zero_alpha] * np.tanh(xm[zero_alpha, :])
    return y.reshape(x.shape)
