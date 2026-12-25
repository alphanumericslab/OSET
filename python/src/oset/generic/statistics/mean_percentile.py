"""
mean_percentile - Column-wise mean of the samples within a percentile range (trimmed mean).

For every column, the lower and upper percentiles of its samples are found (MATLAB prctile semantics, NaN samples
ignored) and the samples between them, bounds included, are averaged. Discarding the tails makes the mean robust to
outliers and artefacts, e.g. the mean RR interval of a record with a few missed or false beat detections.

Revision History:
    2024: First release (MATLAB)
    2026: Python port; the column-wise trimming of 1-D arrays (returned unchanged) is documented

Authors:
    Reza Sameni, 2024-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import prctile


def mean_percentile(data, lower_percentile, upper_percentile):
    """Mean of each column within [lower_percentile, upper_percentile].

    Parameters
    ----------
    data : array_like
        Matrix whose columns are separate datasets. A single dataset must be an
        n x 1 column: a 1-D array is taken as a MATLAB row vector (one single-sample
        dataset per element) and is returned unchanged.
    lower_percentile, upper_percentile : float
        Percentile range (percent), 0 <= lower < upper <= 100, e.g. 2.5 and 97.5.

    Returns
    -------
    mean_values : ndarray
        Mean per column of the samples within the percentile range (units of data; length = number of columns).

    Notes
    -----
    The trimming is always along the columns, also for vectors: a 1-D array (or a 1 x n row) is n
    datasets of one sample each, so ``mean_percentile(x, lo, hi)`` returns ``x`` unchanged. To trim
    a single vector dataset, pass it as a column: ``mean_percentile(np.reshape(x, (-1, 1)), lo, hi)``.

    Examples
    --------
    Mean RR interval (s) of a record, robust to a few missed or false R-peak detections:

    >>> rr = np.diff(peak_indexes) / fs  # doctest: +SKIP
    >>> rr_mean = mean_percentile(np.reshape(rr, (-1, 1)), 5, 95)  # doctest: +SKIP
    """
    data = np.asarray(data, dtype=float)
    if data.size == 0:
        raise ValueError("Input data cannot be empty")
    if lower_percentile < 0 or upper_percentile > 100 or lower_percentile >= upper_percentile:
        raise ValueError("Invalid percentile range. Ensure 0 <= lower_percentile < "
                         "upper_percentile <= 100")
    if data.ndim == 1:
        data = data[None, :]  # a MATLAB row vector: each sample is a column
    out = np.zeros(data.shape[1])
    # Each column is trimmed independently at its own percentiles, bounds included (NaN samples fail the test).
    for i in range(data.shape[1]):
        col = data[:, i]
        lo, hi = prctile(col, [lower_percentile, upper_percentile])
        out[i] = np.mean(col[(col >= lo) & (col <= hi)])
    return out
