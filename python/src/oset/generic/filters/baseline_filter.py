"""
baseline_filter - Baseline wander estimation with different OSET methods.

Revision History:
    2021: First release
    2023: Renamed from deprecated version BaselineEstimator()
    2026: Python implementation
    2026 (v5.1.0): A column vector (N, 1) is one channel with every method and the outputs
        are columns (the sliding-window methods returned it unchanged and 'LP' raised an error).

Authors:
    Reza Sameni, 2020-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.generic.filters.baseline_sliding_window import baseline_sliding_window
from oset.generic.filters.baseline_sliding_window_twice import baseline_sliding_window_twice
from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase
from oset.generic.filters.smoothness_prior_filter_tikhonov import smoothness_prior_filter_tikhonov


def baseline_filter(x_raw, baseline_removal_method, params=None):
    """Baseline wander estimation with a selectable OSET method.

    Front end to the OSET baseline estimators, selected by name. Each method returns a smooth
    estimate of the slow baseline (baseline wander) of every channel; the corrected signal is
    ``x_raw - baseline``. The methods are:

    - 'BYPASS': no baseline (all zeros).
    - 'LP': zero-phase lowpass filter (``lp_filter_zero_phase``) with -3 dB cut-off
      params['fc'] (Hz) at sampling rate params['fs'].
    - 'MNMN': two cascaded moving averages of lengths wlen1 and wlen2
      (``baseline_sliding_window_twice`` with 'mn').
    - 'MDMN': moving median of length wlen1 (removes the sharp waves, e.g. QRS complexes)
      followed by a moving average of length wlen2 (smooths the median staircase).
    - 'MDMDMDMN': average of three moving medians of lengths wlen1, wlen2, wlen3 applied in
      parallel to x_raw, then a moving average of length wlen4.
    - 'MD->MD->MD->MN': three cascaded moving medians of lengths wlen1, wlen2, wlen3, then a
      moving average of length wlen4.
    - 'TIKHONOV': smoothness-prior (Tikhonov-regularized) least-squares smoother of difference
      order DiffOrder and weight lambda (``smoothness_prior_filter_tikhonov``).

    The sliding windows are centered and truncated at the borders (see
    ``baseline_sliding_window``); their lengths are in samples.

    Parameters
    ----------
    x_raw : array_like
        Raw input signal (channels x samples; any amplitude unit). A vector in any orientation
        (1-D, 1 x N or N x 1) is one channel, and the outputs have the shape of the input.
    baseline_removal_method : str
        'BYPASS', 'LP', 'MNMN', 'MDMN', 'MDMDMDMN', 'MD->MD->MD->MN' or 'TIKHONOV'; any other
        name raises ValueError.
    params : dict
        Method parameters: 'fc', 'fs' in Hz (LP); 'wlen1', 'wlen2' (MNMN, MDMN) and also 'wlen3',
        'wlen4' (MDMDMDMN, MD->MD->MD->MN), in samples; 'DiffOrder', 'lambda' (TIKHONOV; lambda
        dimensionless). Unused
        for BYPASS.

    Returns
    -------
    baseline : ndarray
        Estimated baseline wander, same shape and units as ``x_raw``.
    bl1, bl2, bl3 : ndarray or None
        Intermediate median stages ('MDMN': bl1 only; 'MDMDMDMN', 'MD->MD->MD->MN': all three; units
        of ``x_raw``);
        None for the other methods.

    Examples
    --------
    ECG baseline (fs in Hz): 200 ms moving median, then 600 ms moving average:

    >>> params = {"wlen1": round(0.2 * fs), "wlen2": round(0.6 * fs)}  # doctest: +SKIP
    >>> bl, *_ = baseline_filter(ecg, "MDMN", params)  # doctest: +SKIP
    >>> ecg_corrected = ecg - bl  # doctest: +SKIP
    """
    x = np.asarray(x_raw, dtype=float)
    p = params or {}
    bl1 = bl2 = bl3 = None
    if baseline_removal_method == "BYPASS":
        baseline = np.zeros_like(x)
    elif baseline_removal_method == "LP":
        baseline = lp_filter_zero_phase(x, p["fc"] / p["fs"])
    elif baseline_removal_method == "MNMN":
        baseline, _ = baseline_sliding_window_twice(x, p["wlen1"], p["wlen2"], "mn")
    elif baseline_removal_method == "MDMN":
        # The median removes the sharp waves; the moving average smooths its staircase output
        bl1 = baseline_sliding_window(x, p["wlen1"], "md")
        baseline = baseline_sliding_window(bl1, p["wlen2"], "mn")
    elif baseline_removal_method == "MDMDMDMN":
        # Three parallel medians, averaged, then a moving average
        bl1 = baseline_sliding_window(x, p["wlen1"], "md")
        bl2 = baseline_sliding_window(x, p["wlen2"], "md")
        bl3 = baseline_sliding_window(x, p["wlen3"], "md")
        baseline = baseline_sliding_window((bl1 + bl2 + bl3) / 3, p["wlen4"], "mn")
    elif baseline_removal_method == "MD->MD->MD->MN":
        # Three cascaded medians, then a moving average
        bl1 = baseline_sliding_window(x, p["wlen1"], "md")
        bl2 = baseline_sliding_window(bl1, p["wlen2"], "md")
        bl3 = baseline_sliding_window(bl2, p["wlen3"], "md")
        baseline = baseline_sliding_window(bl3, p["wlen4"], "mn")
    elif baseline_removal_method == "TIKHONOV":
        baseline = smoothness_prior_filter_tikhonov(x, p["DiffOrder"], p["lambda"])
    else:
        raise ValueError("Unknown baseline removal method")
    return baseline, bl1, bl2, bl3
