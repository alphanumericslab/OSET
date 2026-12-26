"""
Shared argument checks for the signal quality indexes.

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def check_ranking_mode(ranking_mode, default):
    """Validated ranking order: ``default`` when ``ranking_mode`` is None or empty (as an omitted or
    [] MATLAB argument), otherwise 'ascend' or 'descend'; any other value raises ValueError."""
    if ranking_mode is None or (isinstance(ranking_mode, str) and ranking_mode == ""):
        return default
    if ranking_mode not in ("ascend", "descend"):
        raise ValueError("Undefined ranking mode. Please use 'ascend' or 'descend'.")
    return ranking_mode


def as_matrix(x):
    """Channels x samples float copy of ``x`` (a 1-D array is one channel); the copy lets the
    callers normalize channels in place without changing the input."""
    x = np.array(x, dtype=float)
    return x.reshape(1, -1) if x.ndim == 1 else x


def rank_nan_last(index, ranking_mode):
    """0-based ranking of ``index`` in ``ranking_mode`` order ('ascend' or 'descend'), the channels
    with a NaN index last in either order (MATLAB sort(index, mode, 'MissingPlacement', 'last'));
    equal indexes keep the channel order."""
    index = np.asarray(index, dtype=float).ravel()
    if ranking_mode not in ("ascend", "descend"):
        raise ValueError("Undefined ranking mode. Please use 'ascend' or 'descend'.")
    nan = np.isnan(index)
    key = np.where(nan, 0.0, index if ranking_mode == "ascend" else -index)
    return np.lexsort((key, nan))  # primary key: NaN last; secondary: the index (stable)
