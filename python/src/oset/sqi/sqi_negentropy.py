"""
sqi_negentropy - Signal quality index based on negentropy estimation.

Revision History:
    2008: First release
    2023: Corrected negentropy definition according to the reference and renamed
          from deprecated version ChannelIndex4 and added sorting mode
    2026: The 'J' method uses the excess kurtosis (kurtosis - 3), as in eq. (5.35) of
          the reference; computed directly. The method argument is documented.
    2026: Python port (Reza Sameni)
    2026 (v5.1.0): A channel whose index is undefined (zero variance, e.g. an all-zero channel, or a
          NaN sample) gets NaN and is ranked last in either ranking mode (it was ranked first in
          'descend' mode)

Authors:
    Reza Sameni, Giulia Baldazzi, 2008-2023

References:
    A. Hyvarinen, J. Karhunen, and E. Oja, Independent Component Analysis.
    Wiley-Interscience, 2001, Chapter 5.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import std
from oset.sqi._common import as_matrix, check_ranking_mode, rank_nan_last


def sqi_negentropy(x, ranking_mode=None, method=None):
    """Signal quality index based on negentropy estimation.

    Negentropy, the entropy of a Gaussian of the same variance minus the entropy of the signal,
    is zero for Gaussian data and positive otherwise; it measures the non-Gaussianity of the
    amplitude distribution. An ECG channel is strongly non-Gaussian (sparse, spiky R peaks over a
    quiet baseline), whereas broadband noise is close to Gaussian, so a larger index indicates a
    channel richer in cardiac activity. Each channel is made zero-mean and unit-variance, then one
    of the approximations of Hyvarinen et al. (2001, Chapter 5) is evaluated with sample averages
    E{.}:

    - 'J' (eq. 5.35): E{x^3}^2/12 + kurt(x)^2/48, kurt the excess kurtosis (0 for Gaussian data),
      estimated as E{x^4}/E{x^2}^2 - 3;
    - 'Ja' (eq. 5.47): k1 E{x exp(-x^2/2)}^2 + k2a (E{|x|} - sqrt(2/pi))^2,
      k1 = 36/(8 sqrt(3) - 9), k2a = 1/(2 - 6/pi);
    - 'Jb' (eq. 5.48, default): k1 E{x exp(-x^2/2)}^2 + k2b (E{exp(-x^2/2)} - sqrt(1/2))^2,
      k2b = 24/(16 sqrt(3) - 27).

    'Ja' and 'Jb' use non-polynomial functions that are more robust to outliers than the
    moment-based 'J'. A channel whose index is undefined (a constant channel, e.g. all zeros, or a
    channel containing a NaN sample) gets a NaN index and is ranked last in either ranking mode.

    Parameters
    ----------
    x : array_like
        Multichannel signal (channels x samples; any amplitude unit: the index does not depend on
        it); a 1-D array is one channel.
    ranking_mode : {'ascend', 'descend'}, optional
        Order of ``rank``. Default 'ascend'.
    method : {'J', 'Ja', 'Jb'}, optional
        Negentropy approximation (see above). Default 'Jb'.

    Returns
    -------
    index : ndarray
        Negentropy estimate of each channel (unitless); NaN for a constant channel or a channel
        with a NaN sample.
    rank : ndarray of int
        0-based channel numbers sorted by index in ``ranking_mode``, the channels with a NaN
        index last.

    References
    ----------
    A. Hyvarinen, J. Karhunen, and E. Oja, Independent Component Analysis.
    Wiley-Interscience, 2001, Chapter 5.
    """
    ranking_mode = check_ranking_mode(ranking_mode, "ascend")
    method = method or "Jb"
    if method not in ("J", "Ja", "Jb"):
        raise ValueError("Undefined method. Please use 'J', 'Ja' or 'Jb'.")
    x = as_matrix(x)
    k1 = 36 / (8 * np.sqrt(3) - 9)
    index = np.zeros(x.shape[0])
    for i in range(x.shape[0]):
        # Zero mean and unit variance: the approximations assume a standardized variable
        sd = std(x[i])
        if not sd > 0:  # constant channel (0/0) or NaN sample: the index is undefined
            index[i] = np.nan
            continue
        xi = (x[i] - np.mean(x[i])) / sd
        g = np.exp(-xi ** 2 / 2)
        if method == "J":
            index[i] = np.mean(xi ** 3) ** 2 / 12 + (np.mean(xi ** 4) / np.mean(xi ** 2) ** 2 - 3) ** 2 / 48
        elif method == "Ja":
            k2a = 1 / (2 - 6 / np.pi)
            index[i] = k1 * np.mean(xi * g) ** 2 + k2a * (np.mean(np.abs(xi)) - np.sqrt(2 / np.pi)) ** 2
        else:
            k2b = 24 / (16 * np.sqrt(3) - 27)
            index[i] = k1 * np.mean(xi * g) ** 2 + k2b * (np.mean(g) - np.sqrt(1 / 2)) ** 2
    # Rank the channels; an undefined (NaN) index is ranked last in either order
    return index, rank_nan_last(index, ranking_mode)
