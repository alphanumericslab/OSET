"""
approximate_quantizer - Normalize data to the [-1, 1] range by a bias and a gain.

Revision History:
    2023: First release
    2026: Python implementation

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def approximate_quantizer(data, gain_mode, bias_mode):
    """Normalize data to the [-1, 1] range by a bias and a gain.

    Removes a bias (zero, the mean or the median of all samples) and divides the result by
    its maximum absolute value, so that the output spans [-1, 1] with at least one sample at
    +1 or -1. This is the scaling step that precedes uniform quantization: multiplying the
    output by 2^(b-1) - 1 and rounding gives b-bit signed integers without overflow, and the
    data are recovered as ``bias + gain * quantized``. The median bias is robust to outliers
    and to skewed amplitude distributions (e.g. ECG with tall R peaks).

    Parameters
    ----------
    data : array_like
        Input data (any shape); all samples share one bias and one gain. Any amplitude unit.
    gain_mode : {'max', 'max_plus_eps'}
        Gain: maximum absolute value of ``data - bias``; 'max_plus_eps' adds machine epsilon
        to the divisor to avoid a division by zero for constant data.
    bias_mode : {'zero', 'mean', 'median'}
        Bias subtracted before normalization (statistic of all samples).

    Returns
    -------
    quantized : ndarray
        ``(data - bias) / gain`` (or ``/ (gain + eps)``), of the shape of ``data``, in [-1, 1].
        Dimensionless.
    gain : float
        ``max(abs(data - bias))``; for 'max_plus_eps' the returned gain excludes the added eps.
        Units of data.
    bias : float
        Bias subtracted from the data. Units of data.

    Raises
    ------
    ValueError
        For an undefined ``gain_mode`` or ``bias_mode``.

    Notes
    -----
    The output is not rounded: it is the normalized (approximately quantizable) data, not
    integers. With 'max', constant data give gain = 0 and NaN outputs; use 'max_plus_eps'
    when constant segments can occur.

    Examples
    --------
    12-bit signed integers, centered on the median, and their reconstruction:

    >>> x = np.array([0.1, 0.2, 1.5, 0.15, -0.3])
    >>> u, gain, bias = approximate_quantizer(x, "max_plus_eps", "median")
    >>> q = np.round(u * (2**11 - 1))
    >>> bool(np.max(np.abs(bias + gain * q / (2**11 - 1) - x)) < gain / 2**11)
    True
    """
    data = np.asarray(data, dtype=float)
    # Bias: a single offset for all samples (median: robust to outliers)
    if bias_mode == "zero":
        bias = 0.0
    elif bias_mode == "mean":
        bias = float(np.mean(data))
    elif bias_mode == "median":
        bias = float(np.median(data))
    else:
        raise ValueError("Undefined bias calculation mode.")
    data = data - bias
    # Gain: peak absolute value, so that the output reaches +1 or -1
    gain = float(np.max(np.abs(data)))
    if gain_mode == "max":
        return data / gain, gain, bias
    if gain_mode == "max_plus_eps":
        return data / (gain + np.finfo(float).eps), gain, bias  # eps guards constant data
    raise ValueError("Undefined gain calculation mode.")
