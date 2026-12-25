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
