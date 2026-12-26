"""
similarity_mutual_importance - Joint importance of the channel pairs of two signals, from the
channel variances.

Revision History:
    2026 (v5.1.0): First version.

Authors:
    Reza Sameni, 2023-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import var


def similarity_mutual_importance(x1, x2, mode="linear-scale", kappa=1.0):
    """Joint importance of the channel pairs of two signals, from the channel variances.

    The importance of the pair (i, j) is the product of the fraction of the total variance
    of x1 carried by its channel i and the fraction of the total variance of x2 carried by
    its channel j. It weights a waveform similarity (similarity_autocorr_spectral,
    similarity_sync_avg_cov) when the components of two source separation runs are matched,
    so that a match between two weak components counts less than a match between two strong
    ones.

    Parameters
    ----------
    x1, x2 : array_like
        Multichannel signals (N1 x T1 and N2 x T2 samples), each in units for which the
        variance is meaningful and common to its channels: e.g. source components
        back-projected to the sensors, or scaled by the norms of their mixing vectors
        (components normalized to unit variance are all equally important). A vector (1-D,
        row or column) is one channel.
    mode : {'linear-scale', 'exp-scale'}, optional
        'linear-scale' (default): the product of the variance fractions, m(i, j); the entries
        sum to 1. 'exp-scale': exp(-(1 - m) / (kappa (1 - median(m)))), rescaled to the range
        [0, 1], which contrasts the pairs above the median with those below it.
        Case-insensitive.
    kappa : float, optional
        Scale of the exponential map (unitless, > 0); used by 'exp-scale' only. Default 1.

    Returns
    -------
    importance : ndarray
        Mutual importance (N1 x N2; unitless, in [0, 1]). With 'exp-scale', all ones when
        all the pairs are equally important.

    Raises
    ------
    ValueError
        For an unknown mode, a kappa that is not positive, a signal with a single sample, or
        a signal whose channels are all constant.

    Notes
    -----
    The MATLAB similarity_mutual_importance gives the same results.

    Examples
    --------
    >>> import numpy as np
    >>> x = np.array([[3.0, -3.0, 3.0, -3.0], [1.0, -1.0, 1.0, -1.0]])
    >>> similarity_mutual_importance(x, x)
    array([[0.81, 0.09],
           [0.09, 0.01]])
    """
    mode = str(mode).lower()
    if mode not in ("linear-scale", "exp-scale"):
        raise ValueError("mode must be 'linear-scale' or 'exp-scale'.")
    if not kappa > 0:
        raise ValueError("kappa must be positive.")

    def fractions(x):
        x = np.atleast_2d(np.asarray(x, dtype=float))
        if x.shape[1] == 1 and x.shape[0] > 1:
            x = x.T  # a column vector is one channel
        if x.shape[1] < 2:
            raise ValueError("The signals must have at least two samples.")
        v = np.atleast_1d(var(x, 1))  # power of each channel
        if not v.sum() > 0:
            raise ValueError("All the channels of a signal are constant: the variance fractions are undefined.")
        return v / v.sum()

    # Product of the power fractions: large only if both channels are strong
    m = np.outer(fractions(x1), fractions(x2))
    if mode == "linear-scale":
        return m

    # Exponential contrast around the median pair, then the full range [0, 1]
    med = np.median(m)
    if med == 1:
        return np.ones_like(m)  # a single pair
    m = np.exp(-(1 - m) / (kappa * (1 - med)))
    span = np.ptp(m)
    return (m - m.min()) / span if span > 0 else np.ones_like(m)  # all pairs equal
