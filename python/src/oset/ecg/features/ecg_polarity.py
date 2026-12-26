"""
ecg_polarity - Polarity of each lead of a multilead ECG from the sign of its skewness after baseline removal; used
to identify the QRS deflection sign or polarity-inverted leads.

Revision History:
    2021: First release (MATLAB)
    2026: Python implementation
    2026 (v5.1.0): A single lead given as a column (n x 1) is read as one lead, as in MATLAB (it was read as n
        one-sample leads and the filter raised an error)

Authors:
    Reza Sameni, 2021-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase
from oset.generic.statistics.skew import skew


def ecg_polarity(ecg, fs):
    """Polarity of each lead of a multilead ECG from the sign of its skewness.

    The baseline of each lead is estimated with a zero-phase first-order lowpass filter (lp_filter_zero_phase)
    with a 3 Hz cut-off, which is aggressive on purpose: it removes the baseline wander together with the slow P
    and T waves and leaves the sharp QRS complexes. The skewness (third standardized moment) of the residual is
    then dominated by the QRS deflections: positive when the main QRS deflection is upward (dominant R waves),
    negative when it is downward (dominant Q or S waves). The sign of the skewness is the polarity of the lead.
    It can be used to distinguish QRS complexes with positive and negative deflections, to flip a lead before
    R-peak detection or averaging, or to identify polarity-inverted leads (e.g. due to wrong lead placement).

    Parameters
    ----------
    ecg : array_like
        Multilead ECG, leads x samples (a vector is one lead: 1-D, 1 x n or n x 1), a few seconds or more so
        that several beats are included.
    fs : float
        Sampling frequency (Hz).

    Returns
    -------
    polarity : ndarray of bool or bool
        True for a positive and False for a negative polarity, per lead (a single bool for a 1-D input, an
        array of one element for a 1 x n or n x 1 input); a zero skewness counts as positive, a constant lead
        gives NaN skewness and False.

    Examples
    --------
    Make the dominant QRS deflection of every lead positive:

    >>> pol = ecg_polarity(ecg, fs)  # doctest: +SKIP
    >>> ecg[~pol] = -ecg[~pol]  # doctest: +SKIP
    """
    ecg = np.asarray(ecg, dtype=float)
    if ecg.ndim == 2 and ecg.shape[1] == 1:
        ecg = ecg.T  # a single lead given as a column is processed as a row (as MATLAB)
    # Skewness of the residual after an aggressive 3 Hz baseline removal: its sign follows the dominant QRS
    # deflection.
    return skew(ecg - lp_filter_zero_phase(ecg, 3.0 / fs))[0] >= 0
