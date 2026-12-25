"""
ecg_area_amp_features - Amplitude and area features of the P wave, QRS complex, T wave and ST segment of one
ECG lead: baseline-referenced peak amplitudes, signed and absolute areas, ST-segment level and R/T, R/P ratios.

Revision History:
    2026: First release

Authors:
    Seyedeh Somayyeh Mousavi, Sajjad Karimi, Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import round_digits
from oset.ecg.features._fiducials import field, stats, valid

NAMES = ["mean_qrs_amp", "std_qrs_amp", "median_qrs_amp", "mean_qrs_area", "std_qrs_area",
         "median_qrs_area", "mean_qrs_abs_area", "std_qrs_abs_area", "median_qrs_abs_area",
         "mean_t_amp", "std_t_amp", "median_t_amp", "ratio_qrs_t_amp", "mean_t_area",
         "std_t_area", "median_t_area", "mean_t_abs_area", "std_t_abs_area", "median_t_abs_area",
         "mean_p_amp", "std_p_amp", "median_p_amp", "ratio_qrs_p_amp", "mean_p_area",
         "std_p_area", "median_p_area", "mean_p_abs_area", "std_p_abs_area", "median_p_abs_area",
         "mean_st_amp", "std_st_amp", "median_st_amp"]
UNITS = (["uv"] * 3 + ["uv*ms"] * 6 + ["uv"] * 3 + ["scalar"] + ["uv*ms"] * 6 + ["uv"] * 3
         + ["scalar"] + ["uv*ms"] * 6 + ["uv"] * 3)
DESCRIPTION = [
    "Mean R-peak amplitude", "Standard deviation R-peak amplitude", "Median R-peak amplitude",
    "Mean QRS area", "Standard deviation QRS area", "Median QRS area",
    "Mean area of absolute QRS", "Standard deviation area of absolute QRS",
    "Median area of absolute QRS", "Mean T-peak amplitude", "Standard deviation T-peak amplitude",
    "Median T-peak amplitude", "QRS peak to T peak ratio", "Mean T wave area",
    "Standard deviation T wave area", "Median T wave area", "Mean area of absolute T wave",
    "Standard deviation area of absolute T wave", "Median area of absolute T wave",
    "Mean P-peak amplitude", "Standard deviation P-peak amplitude", "Median P-peak amplitude",
    "QRS peak to P peak ratio", "Mean P wave area", "Standard deviation P wave area",
    "Median P wave area", "Mean area of absolute P wave",
    "Standard deviation area of absolute P wave", "Median area of absolute P wave",
    "Mean ST-segment amplitude", "Standard deviation ST-segment amplitude",
    "Median ST-segment amplitude"]


def _wave(data, on, pk, off, fs):
    """Statistics (mean, std, median) of the amplitude, area and absolute area of one wave over the beats.

    Only the beats whose onset, peak and offset are all present and inside the signal are used. The amplitude
    is referred to the mean of the onset and offset samples; the areas are rectangle-rule sums from onset to
    offset (both included) in amplitude unit x ms. A wave without any valid beat gives NaN statistics.
    """
    ok = valid(len(data), pk, on, off)
    if not np.any(ok):
        return (np.nan,) * 3, (np.nan,) * 3, (np.nan,) * 3
    o, p, f = on[ok].astype(int), pk[ok].astype(int), off[ok].astype(int)
    # Peak against the local baseline (mean of the onset and offset samples)
    amp = data[p] - (data[o] + data[f]) / 2
    # Signed and absolute areas from onset to offset, x / fs s each, times 1000 ms/s
    area = np.array([np.sum(data[a:b + 1]) for a, b in zip(o, f)]) * (1 / fs) * 1000
    abs_area = np.array([np.sum(np.abs(data[a:b + 1])) for a, b in zip(o, f)]) * (1 / fs) * 1000
    return stats(amp), stats(area), stats(abs_area)


def ecg_area_amp_features(data, position, fs):
    """Amplitude and area features of the P wave, QRS complex, T wave and ST segment of one ECG lead.

    Beat-by-beat amplitudes and areas of the ECG waves, summarized over the beats by their mean,
    standard deviation and median (32 features):

    - Peak amplitude of the P wave, QRS complex (at the R fiducial) and T wave, referred to the local
      baseline of the wave, i.e. the mean of the signal at its onset and offset:
      A = x[peak] - (x[on] + x[off]) / 2. This removes the baseline offset and most of a slow drift.
    - Area (signed) and absolute area of each wave: the rectangle-rule integral of x and |x| from
      onset to offset (both included), sum(x) / fs, in uV x ms. Unlike the amplitudes, the areas
      are not baseline-referenced, so they include any residual offset of the lead; the input is
      expected to be baseline-corrected.
    - ST-segment amplitude (uV): the mean of the signal from the QRS offset (J point) to the T-wave
      onset of each beat. Like the areas, it is not baseline-referenced: it is the ST level relative to
      the zero of the input, so a residual offset or baseline wander of the lead enters it directly,
      and the input must be baseline-corrected (as in extract_ecg_features). Clinical ST deviation is
      usually measured against the PR segment or the QRS onset; refer the input to that level first if
      that definition is needed.
    - R/T and R/P amplitude ratios: ratios of the median QRS amplitude to the median T- and P-wave
      amplitudes.

    A beat enters the statistics of a wave only when the onset, peak and offset of that wave are all
    present (not NaN) and inside the signal (the onset and offset for the ST segment). A wave without
    any valid beat gives NaN features. The features are rounded to 3 decimals and infinite values
    (e.g. a zero median T amplitude in a ratio) are set to NaN.

    Parameters
    ----------
    data : array_like
        Single-lead ECG (vector, microvolts), typically baseline-corrected and band-pass filtered.
    position : dict
        Fiducial points of the beats, with the keys Pon, P, Poff, QRSon, R, QRSoff, Ton, T and Toff
        (vectors of 0-based integer sample indexes, one value per beat; NaN = not detected), e.g. from
        ecg_delineate_lsim.
    fs : float
        Sampling frequency (Hz).

    Returns
    -------
    feature_vec : ndarray
        The 32 features, in the order of ``feature_info['names']``: QRS amplitude, area and absolute
        area; T amplitude, R/T ratio, T area and absolute area; P amplitude, R/P ratio, P area and
        absolute area; ST amplitude (each as mean, std and median, except the ratios).
    feature_info : dict
        'names', 'units' ('uv', 'uv*ms' or 'scalar') and 'description' lists of 32 strings.

    Examples
    --------
    Features of lead II of a delineated 12-lead ECG sampled at 500 Hz:

    >>> feature_vec, feature_info = ecg_area_amp_features(ecg_uv[1], position, 500.0)  # doctest: +SKIP
    """
    data = np.asarray(data, dtype=float).ravel()
    F = {k: field(position, k) for k in ("Pon", "P", "Poff", "QRSon", "R", "QRSoff", "Ton", "T",
                                        "Toff")}
    # T wave, P wave and QRS complex (amplitude at the R fiducial)
    t_amp, t_area, t_abs = _wave(data, F["Ton"], F["T"], F["Toff"], fs)
    p_amp, p_area, p_abs = _wave(data, F["Pon"], F["P"], F["Poff"], fs)
    q_amp, q_area, q_abs = _wave(data, F["QRSon"], F["R"], F["QRSoff"], fs)
    # R/T and R/P ratios of the medians; NaN without a valid QRS, Inf (zero denominator) set to NaN below
    if np.isnan(q_amp[2]) and np.isnan(q_amp[0]):
        ratio_t = ratio_p = np.nan
    else:
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio_t, ratio_p = np.float64(q_amp[2]) / t_amp[2], np.float64(q_amp[2]) / p_amp[2]
    # ST segment: mean level from the J point (QRS offset) to the T onset of each beat
    ok = valid(len(data), F["Ton"], F["QRSoff"])
    if not np.any(ok):
        st = (np.nan,) * 3
    else:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)  # T onset before QRS offset: empty segment, NaN
            st_amp = [np.nanmean(data[a:b + 1]) for a, b in
                      zip(F["QRSoff"][ok].astype(int), F["Ton"][ok].astype(int))]
        st = stats(st_amp)
    # Feature vector in the order of NAMES, rounded to 3 decimals as in MATLAB
    vec = [*q_amp, *q_area, *q_abs, *t_amp, ratio_t, *t_area, *t_abs, *p_amp, ratio_p,
           *p_area, *p_abs, *st]
    vec = round_digits(vec, 3)
    vec[np.isinf(vec)] = np.nan
    return vec, {"names": list(NAMES), "units": list(UNITS), "description": list(DESCRIPTION)}
