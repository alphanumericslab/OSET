"""
ecg_time_intervals_features - ECG time interval features from the fiducial points.

Revision History:
    2026: First release (ECG feature extraction)
    2026: Python port

Authors:
    Seyedeh Somayyeh Mousavi, Sajjad Karimi and Reza Sameni, 2026
    Emory University, Georgia, USA
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import warnings

import numpy as np

from oset._compat import round_digits
from oset.ecg.features._fiducials import field, stats

NAMES = ["mean_pr_interval", "std_pr_interval", "median_pr_interval", "mean_qt_interval",
         "std_qt_interval", "median_qt_interval", "qtc_b", "qtc_f", "mean_st_segment",
         "std_st_segment", "median_st_segment", "mean_pr_segment", "std_pr_segment",
         "median_pr_segment", "mean_pr_peaks_interval", "std_pr_peaks_interval",
         "median_pr_peaks_interval", "mean_qr_peaks_interval", "std_qr_peaks_interval",
         "median_qr_peaks_interval", "mean_qrs_complex_interval", "std_qrs_complex_interval",
         "median_qrs_complex_interval", "mean_rs_peaks_interval", "std_rs_peaks_interval",
         "median_rs_peaks_interval", "mean_rt_peaks_interval", "std_rt_peaks_interval",
         "median_rt_peaks_interval"]
DESCRIPTION = [
    "Mean PR-interval", "Standard deviation of PR-interval", "Median PR-interval",
    "Mean QT-interval", "Standard deviation of QT-interval", "Median QT-interval",
    "QTc (Bazett)", "QTc (Fridericia)", "Mean ST-segment (QRSoff-Ton)",
    "Standard deviation of ST-segment (QRSoff-Ton)", "Median ST-segment (QRSoff-Ton)",
    "Mean PR-segment (Poff-QRSon)", "Standard deviation of PR-segment (Poff-QRSon)",
    "Median PR-segment (Poff-QRSon)", "Mean P to R peaks interval",
    "Standard deviation of P to R peaks interval", "Median P to R peaks interval",
    "Mean QRSon to R peak interval", "Standard deviation of QRSon to R peak interval",
    "Median QRSon to R peak interval", "Mean QRS-complex interval",
    "Standard deviation of QRS-complex interval", "Median  QRS-complex interval",
    "Mean R peak to QRSoff interval", "Standard deviation of R peak to QRSoff interval",
    "Median R peak to QRSoff interval", "Mean R peak to T peak interval",
    "Standard deviation of R peak to T peak interval", "Median R peak to T peak interval"]


# Beat-wise interval values without the missing (NaN) and negative ones; a negative
# interval means the fiducial points of that beat are out of order.
def _nonneg(v):
    with np.errstate(invalid="ignore"):
        return v[~np.isnan(v) & (v >= 0)]


def ecg_time_intervals_features(position, fs):
    """ECG time interval features from the fiducial points.

    For every beat, the intervals between the fiducial points are converted
    from samples to milliseconds: PR interval (QRSon - Pon), QT interval
    (Toff - QRSon), ST segment (Ton - QRSoff), PR segment (QRSon - Poff),
    P-peak to R-peak (R - P), QRS onset to R-peak (R - QRSon), QRS duration
    (QRSoff - QRSon), R-peak to QRS offset (QRSoff - R) and R-peak to T-peak
    (T - R). Beats where an interval is missing (NaN fiducial) or negative
    (inconsistent delineation) are dropped for that interval, and the mean,
    standard deviation and median over the remaining beats are returned. The
    mean QT interval is also corrected for heart rate with the mean RR
    interval RR (in seconds) by the Bazett (QT / RR^(1/2)) and Fridericia
    (QT / RR^(1/3)) formulas. This gives 29 features in total.

    Parameters
    ----------
    position : dict
        Fiducial points of the beats: keys Pon, P, Poff, QRSon, R, QRSoff, Ton,
        T and Toff, each a vector of sample indexes with one entry per beat
        (NaN for a missing point), e.g. from ecg_delineate_lsim. The interval
        features only use index differences, so 0- or 1-based indexes give the
        same result.
    fs : float
        Sampling frequency (Hz).

    Returns
    -------
    feature_vec : ndarray
        Feature values (29, milliseconds, rounded to 3 decimals), in the order
        of ``feature_info['names']``: mean, std and median of the PR interval,
        QT interval, then QTc (Bazett), QTc (Fridericia), then mean, std and
        median of the ST segment, PR segment, P-R peaks, QRSon-R, QRS duration,
        R-QRSoff and R-T peaks. A feature with no valid beat is NaN.
    feature_info : dict
        'names', 'units' and 'description' lists.

    Notes
    -----
    The standard deviation uses the N-1 normalization (0 for a single beat).
    QTc is computed from the mean QT and mean RR intervals, not beat by beat;
    it is NaN with fewer than two R-peaks.

    References
    ----------
    H. C. Bazett. An analysis of the time-relations of electrocardiograms.
    Heart, 7:353-370, 1920; reprinted in Ann Noninvasive Electrocardiol
    1997;2:177-194, doi:10.1111/j.1542-474X.1997.tb00325.x.

    L. S. Fridericia. Die Systolendauer im Elektrokardiogramm bei normalen
    Menschen und bei Herzkranken. Acta Medica Scandinavica, 53:469-486, 1920;
    English translation in Ann Noninvasive Electrocardiol 2003;8:343-351,
    doi:10.1046/j.1542-474X.2003.08413.x.
    """
    F = {k: field(position, k) for k in ("Pon", "P", "Poff", "QRSon", "R", "QRSoff", "Ton", "T",
                                        "Toff")}
    c = 1000 / fs  # samples to milliseconds
    # Mean RR interval (ms), only used for QTc
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        mean_rr = np.nanmean(np.diff(F["R"]) * c) if len(F["R"]) > 1 else np.nan
    qt = stats(_nonneg((F["Toff"] - F["QRSon"]) * c))
    # Heart-rate corrected QT: Bazett QT/sqrt(RR) and Fridericia QT/RR^(1/3), with RR in
    # seconds and QT in ms
    if not np.isnan(mean_rr) and mean_rr > 0 and not np.isnan(qt[0]):
        qtc_b = qt[0] / (mean_rr / 1000) ** (1 / 2)
        qtc_f = qt[0] / (mean_rr / 1000) ** (1 / 3)
    else:
        qtc_b = qtc_f = np.nan
    # Mean, std and median of each beat-wise interval (ms), in the order of NAMES
    vec = [*stats(_nonneg((F["QRSon"] - F["Pon"]) * c)), *qt, qtc_b, qtc_f,
           *stats(_nonneg((F["Ton"] - F["QRSoff"]) * c)),
           *stats(_nonneg((F["QRSon"] - F["Poff"]) * c)),
           *stats(_nonneg((F["R"] - F["P"]) * c)), *stats(_nonneg((F["R"] - F["QRSon"]) * c)),
           *stats(_nonneg((F["QRSoff"] - F["QRSon"]) * c)),
           *stats(_nonneg((F["QRSoff"] - F["R"]) * c)), *stats(_nonneg((F["T"] - F["R"]) * c))]
    vec = np.array(vec, dtype=float)
    vec[np.isinf(vec)] = np.nan  # Inf values are reported as missing
    vec = round_digits(vec, 3)
    return vec, {"names": list(NAMES), "units": ["ms"] * len(NAMES),
                 "description": list(DESCRIPTION)}
