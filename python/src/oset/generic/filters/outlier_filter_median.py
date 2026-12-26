"""
outlier_filter_median - Conditional median filter: replaces samples that
deviate from the sliding-window median by more than a threshold (or are NaN),
then lowpass filters the result.

Revision History:
    2024: First release
    2026: Python implementation
    2026: Renamed from conditional_median_filter (purpose-based names; the MATLAB name
        conditional_median_filter remains as a deprecated wrapper)
    2026 (v5.1.0): A column vector (N, 1) is accepted and returned as a column, as in MATLAB
        (the lowpass step raised a padding-length error).

Authors:
    Reza Sameni, 2024-2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import movmedian
from oset.generic.filters.lp_filter_zero_phase import lp_filter_zero_phase


def outlier_filter_median(data_in, wlen, threshold, fc):
    """Outlier replacement by a conditional median filter, followed by lowpass smoothing.

    A conditional (switching) median filter: unlike a plain median filter, which replaces every
    sample, it replaces only the samples that deviate from the centered sliding-window median by
    more than an absolute threshold, and the NaN samples, by that local median; the other samples
    are kept unchanged. The median ignores NaNs, so isolated spikes and gaps are filled from their
    neighbors. Samples whose whole window is NaN stay NaN in ``data_out``; in the smoothed output
    they are replaced by the global median of ``data_out`` before a zero-phase lowpass filter
    (``lp_filter_zero_phase``) smooths the result. Typical uses are the cleaning of beat-to-beat
    series (RR intervals, heart rate, QT) and other slowly varying trends with occasional spikes
    or missing values.

    Parameters
    ----------
    data_in : array_like
        Input vector in any orientation (1-D, 1 x N or N x 1; any amplitude unit); may contain
        outliers or NaNs. The outputs have the shape of ``data_in``.
    wlen : int
        Sliding window length (samples, odd; an even length is incremented with a warning). The
        window is centered and shrinks at the borders.
    threshold : float
        Absolute deviation from the local median above which a sample is an outlier (units of
        ``data_in``).
    fc : float
        Cut-off frequency of the final lowpass filter, normalized by the sampling frequency.

    Returns
    -------
    data_out : ndarray
        Data with the outliers replaced by the local median (NaN only where the whole window is
        NaN; units of ``data_in``).
    data_out_smoothed : ndarray
        ``data_out`` (NaNs replaced by its global median) after lowpass filtering (units of
        ``data_in``).

    Examples
    --------
    >>> data_out, data_out_smoothed = outlier_filter_median(
    ...     [1, 2, 100, 4, 5, np.nan, 7, 8, 200], 3, 20, 0.2)  # doctest: +SKIP

    RR-interval series (s): replace beats more than 0.2 s from the median of 5 beats:

    >>> rr_clean, rr_smooth = outlier_filter_median(rr, 5, 0.2, 0.1)  # doctest: +SKIP
    """
    data_in = np.asarray(data_in, dtype=float)
    # Odd window length (a centered window)
    if wlen % 2 == 0:
        wlen += 1
        warnings.warn("wlen needs to be odd, increasing it by 1", stacklevel=2)
    # Sliding median (NaNs ignored); outliers are the samples far from it, and the NaN samples
    med = movmedian(data_in, wlen, "omitnan")
    with np.errstate(invalid="ignore"):
        outliers = (np.abs(data_in - med) > threshold) | np.isnan(data_in) | np.isnan(med)
    data_out = data_in.copy()
    data_out[outliers] = med[outliers]
    # Remaining NaNs (all-NaN windows) set to the global median, so the lowpass filter does not
    # spread them over the whole record
    nanless = data_out.copy()
    nanless[np.isnan(nanless)] = np.nanmedian(data_out)
    return data_out, lp_filter_zero_phase(nanless, fc)
