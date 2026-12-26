"""
baseline_sliding_window_twice - Baseline wander extraction using two stages of
median or moving average filtering.

Revision History:
    2006: First release
    2023: Renamed from deprecated version BaseLine2()
    2026: Python implementation
    2026: An unknown approach is an error (it returned zeros)
    2026: Half windows floor(L1/2) and floor(L2/2), as in baseline_sliding_window (round gave
        L + 2 samples for odd L)
    2026 (v5.1.0): A column vector (N, 1) is one channel, processed along its length and
        returned as a column (it was read as N one-sample channels and returned unchanged).

Authors:
    Reza Sameni, 2006-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np


def _sliding(x, flen, op):
    """Centered sliding-window statistic along the samples (axis 1).

    Output sample j is ``op`` (mean or median) over samples max(j - flen, 0) ... min(j + flen,
    n - 1) of each row: a window of 2*flen + 1 samples, truncated at the borders (no padding).
    """
    n = x.shape[1]
    out = np.zeros_like(x)
    for j in range(n):
        out[:, j] = op(x[:, max(j - flen, 0):min(j + flen, n - 1) + 1], axis=1)
    return out


def baseline_sliding_window_twice(x, L1, L2, approach):
    """Two-stage sliding median or mean baseline estimator.

    Estimates the slow baseline of each channel with two cascaded sliding-window filters of the
    same kind: stage 1 filters x with a window of length L1, and stage 2 filters the output of
    stage 1 with a window of length L2. With the median ('md'), which removes pulses shorter than
    about half its window, stage 1 (about twice the QRS width) removes the QRS complexes and
    stage 2 (about twice the P- and T-wave widths) removes the P and T waves, leaving the baseline
    wander; a typical ECG choice is L1 = 200 ms and L2 = 600 ms (de Chazal et al., 2004). With the
    mean ('mn'), the cascade of two moving averages is a smoother (triangular-like) low-pass
    filter than a single moving average. The baseline-corrected signal is x - baseline. The
    windows are centered on the current sample and truncated at the borders, so there is no delay
    and no padding.

    Parameters
    ----------
    x : array_like
        Vector or matrix of noisy data (channels x samples; any amplitude unit). A vector in any
        orientation (1-D, 1 x N or N x 1) is one channel, and the outputs have the shape of the
        input.
    L1, L2 : int
        First and second stage window lengths (in samples). Each stage uses the samples within
        floor(L/2) of the current one: L samples for odd L, L + 1 for even L (shorter at the
        borders), as ``baseline_sliding_window``.
    approach : {'md', 'mn'}
        Median ('md') or moving average ('mn') filtering. Any other value raises ValueError.

    Returns
    -------
    baseline : ndarray
        Baseline after stage 2, same shape and units as ``x``.
    baseline1 : ndarray
        Baseline after stage 1, same shape and units as ``x``.

    References
    ----------
    de Chazal P, O'Dwyer M, Reilly RB. Automatic classification of heartbeats using ECG
    morphology and heartbeat interval features. IEEE Transactions on Biomedical Engineering,
    51(7):1196-1206, 2004, doi:10.1109/TBME.2004.827359.

    Examples
    --------
    ECG baseline wander removal (fs in Hz) with 200 ms and 600 ms median filters:

    >>> L1, L2 = round(0.2 * fs), round(0.6 * fs)  # doctest: +SKIP
    >>> bl, _ = baseline_sliding_window_twice(ecg, L1, L2, "md")  # doctest: +SKIP
    >>> ecg_corrected = ecg - bl  # doctest: +SKIP
    """
    x = np.asarray(x, dtype=float)
    # A vector in any orientation is one channel: an (N, 1) column is processed along its length
    x2 = x.T if x.ndim == 2 and x.shape[1] == 1 else np.atleast_2d(x)
    op = {"mn": np.mean, "md": np.median}.get(approach)
    if op is None:
        raise ValueError("Undefined approach")
    # Stage 1 on the input, stage 2 on the stage-1 output; half windows floor(L/2)
    b1 = _sliding(x2, int(np.floor(L1 / 2)), op)
    b = _sliding(b1, int(np.floor(L2 / 2)), op)
    return b.reshape(x.shape), b1.reshape(x.shape)
