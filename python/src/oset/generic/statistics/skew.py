"""
skew - Skewness, mean and standard deviation of each row (channel) of a data matrix.

The skewness of a channel is the third central moment over the cube of the standard deviation, both with the 1/T
(biased) normalisation, g1 = m3 / m2^(3/2), computed over the non-NaN samples: 0 for a symmetric distribution,
positive for a long right tail, independent of the mean and the scale of the data. With flag = 0 the bias-corrected
estimate G1 = g1 sqrt(T (T - 1)) / (T - 2) is returned. The result equals MATLAB's skewness(data, flag, 2).

References:
    Joanes DN, Gill CA. Comparing measures of sample skewness and kurtosis. J R Stat Soc Ser D (The Statistician)
    1998;47(1):183-189, doi:10.1111/1467-9884.00122.

Revision History:
    2019: First release (MATLAB)
    2023: Added documentation
    2026: Python port; skewness computed as MATLAB's skewness (the former formula used the unbiased SD in an
          identity that needs the biased one, so the result depended on the mean of the data)

Authors:
    Reza Sameni, 2019-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import std


def skew(data, flag=1):
    """Skewness, mean and standard deviation per channel (along the last axis).

    The skewness is g1 = m3 / m2^(3/2) with the 1/T central moments m_k of the non-NaN samples (flag 1), or the
    bias-corrected G1 = g1 sqrt(T (T - 1)) / (T - 2) (flag 0), as MATLAB's ``skewness(data, flag, 2)``. On ECG, the
    skewness of a lead or of a separated component is large when the QRS complexes stand out of the baseline, and its
    sign gives the polarity of the dominant peaks.

    Parameters
    ----------
    data : array_like
        1-D signal (one channel) or N channels x T samples matrix (any amplitude unit).
    flag : {1, 0}, optional
        1 (default) biased estimate g1, 0 bias-corrected estimate G1.

    Returns
    -------
    skw : float or ndarray
        Skewness per channel (unitless; NaN samples ignored). NaN with flag 0 for fewer than 3 non-NaN samples. A
        constant channel gives 0/0 (NaN), or a meaningless value when round-off leaves a tiny residual around its
        mean (e.g. a channel of 0.1 values).
    m : float or ndarray
        Mean per channel (units of data; NaN samples not ignored).
    sd : float or ndarray
        Standard deviation per channel with the 1/(T - 1) normalisation (units of data; NaN samples not ignored).

    Scalars for a 1-D input, length-N arrays for a matrix.

    Notes
    -----
    A 2-D (T, 1) column is T channels of one sample each, as a MATLAB column vector; pass one channel as 1-D.

    Examples
    --------
    Skewness of the leads of a multichannel ECG (channels x samples):

    >>> skw, m, sd = skew(ecg)  # doctest: +SKIP
    """
    data = np.asarray(data, dtype=float)
    # Mean and (1/(T - 1)) standard deviation of each channel, returned as such.
    m = np.mean(data, axis=-1)
    sd = std(data, axis=-1)
    if flag not in (0, 1):
        raise ValueError("skew: flag must be 0 or 1.")
    # Third central moment over the biased variance^1.5, NaN samples ignored: the computation of
    # MATLAB's skewness(data, flag, 2), invariant to the mean and the scale of the data.
    x0 = data - np.nanmean(data, axis=-1, keepdims=True)
    s2 = np.nanmean(x0**2, axis=-1)  # biased variance
    m3 = np.nanmean(x0**3, axis=-1)
    skw = m3 / s2**1.5
    if flag == 0:
        # Bias correction sqrt(n (n - 1)) / (n - 2), with n the non-NaN samples per channel.
        n = np.sum(~np.isnan(data), axis=-1).astype(float)
        n = np.where(n < 3, np.nan, n)  # bias correction is not defined for n < 3
        skw = skw * np.sqrt((n - 1) / n) * n / (n - 2)
    return skw, m, sd
