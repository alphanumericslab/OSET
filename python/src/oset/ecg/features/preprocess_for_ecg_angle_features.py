"""
preprocess_for_ecg_angle_features - ECG preprocessing for the electrical axis (angle) features: NaN filling, moving
median/mean baseline removal and zero-phase band-pass filtering.

Revision History:
    2026: First release (ECG feature extraction, MATLAB)
    2026: Python implementation

Authors:
    Seyedeh Somayyeh Mousavi, Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import movmean, movmedian, mround
from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase


def _baseline_removed(x, fs, med_coeff, mean_coeff):
    """x minus its baseline wander: a centered moving median (robust to the QRS complexes) smoothed by a centered
    moving mean, with the half-windows round(coeff * fs) samples (MATLAB rounding). Also used by
    preprocess_ecg_leads_for_leadwise_features."""
    km, kn = mround(med_coeff * fs), mround(mean_coeff * fs)
    return x - movmean(movmedian(x, [km, km]), [kn, kn])


def preprocess_for_ecg_angle_features(data, fs, low_pass_fre, high_pass_fre, median_window_coff,
                                      mean_window_coff):
    """ECG preprocessing for the electrical axis (angle) features.

    Each lead is processed independently in four steps:

    1. NaN samples are replaced by the median of the lead, so that the filters can run on gaps;
    2. the baseline wander is estimated by a centered moving median (robust to the QRS complexes) smoothed by a
       centered moving mean, and subtracted;
    3. a zero-phase first-order lowpass filter with cut-off `low_pass_fre` is applied and its output subtracted:
       a highpass step that removes the residual drift;
    4. a zero-phase first-order lowpass filter with cut-off `high_pass_fre` removes the high-frequency noise.

    Steps 3 and 4 form a zero-phase band-pass filter with the band [low_pass_fre, high_pass_fre] Hz
    (lp_filter_zero_phase), which keeps the wave timing needed by the angle features.

    Parameters
    ----------
    data : array_like
        Raw ECG, leads x samples (a vector is one lead; any amplitude unit).
    fs : float
        Sampling frequency (Hz).
    low_pass_fre : float
        Lower band edge (Hz): cut-off of the lowpass filter whose output is subtracted (highpass step).
    high_pass_fre : float
        Upper band edge (Hz): cut-off of the final lowpass filter.
    median_window_coff, mean_window_coff : float
        Half-lengths (s) of the centered moving median and moving mean windows of the baseline estimate (each
        window spans 2 * round(coff * fs) + 1 samples).

    Returns
    -------
    data_filtered : ndarray
        Preprocessed ECG, leads x samples (2-D; units of data).

    Examples
    --------
    Preprocessing of extract_ecg_features_multileads (0.5-40 Hz band):

    >>> y = preprocess_for_ecg_angle_features(data, fs, 0.5, 40, 0.3, 0.15)  # doctest: +SKIP
    """
    data = np.atleast_2d(np.asarray(data, dtype=float))
    out = np.zeros_like(data)
    for c in range(data.shape[0]):
        x = data[c].copy()
        # Fill the NaN samples with the lead median so that the filters can run.
        x[np.isnan(x)] = np.nanmedian(x)
        x1 = _baseline_removed(x, fs, median_window_coff, mean_window_coff)
        # Band-pass: subtracting a lowpass output at low_pass_fre is the highpass step; the second lowpass at
        # high_pass_fre removes the high-frequency noise (both zero-phase).
        x2 = x1 - lp_filter_zero_phase(x1, low_pass_fre / fs)
        out[c] = lp_filter_zero_phase(x2, high_pass_fre / fs)
    return out
