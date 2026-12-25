"""
ecg_angle_features - Electrical axis (angle) features of the P-wave, R-wave and T-wave from
leads I, II and aVF.

Revision History:
    2026: First release (MATLAB)
    2026: Python implementation
    2026: NaN features when the leads I, II or aVF are missing or a processing step fails (both
        raised errors), as in MATLAB
    2026: Records longer than 10 s are processed by peak_det_likelihood_long_recs in 10-s
        segments (the whole record was passed as one segment), as extract_ecg_features_leadwise

Authors:
    Seyedeh Somayyeh Mousavi, Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import numpy as np

from oset._compat import mround
from oset.ecg.delineation.ecg_delineate_lsim import ecg_delineate_lsim
from oset.ecg.features.ecg_angles import ecg_angles
from oset.ecg.features.ecg_fiducials_avg_amp import ecg_fiducials_avg_amp
from oset.ecg.features.preprocess_for_ecg_angle_features import preprocess_for_ecg_angle_features
from oset.ecg.peak_detection.peak_det_likelihood import peak_det_likelihood
from oset.ecg.peak_detection.peak_det_likelihood_long_recs import peak_det_likelihood_long_recs

_WAVES = ("T", "P", "R")
NAMES = [f"{w}axis_{s}.Form_{k}" for s in ("mean", "median") for w in _WAVES for k in (1, 2, 3)]
_FORMS = ("atan2(aVF, I)", "atan2(2*aVF, sqrt(3)*I)", "atan2(2*II-I, sqrt(3)*I)")
DESCRIPTION = [f"{w}-axis using {s} amplitude: {f}" for s in ("mean", "median") for w in _WAVES
               for f in _FORMS]


def ecg_angle_features(data, fs, low_pass_fre, high_pass_fre, median_window_coff,
                       mean_window_coff, lead_list, flag_post_processing):
    """Electrical axis features (degrees) of the P, R and T waves from leads I, II and aVF.

    Estimates the frontal-plane electrical axes of the P wave, the QRS complex (R wave) and the
    T wave of a standard multilead ECG. The method:

    1. The leads I, II and aVF are taken from ``data`` (by name, see ``lead_list``) and
       preprocessed by preprocess_for_ecg_angle_features: NaN samples are replaced by the lead
       median, the baseline wander is removed by a moving median followed by a moving mean, and
       the lead is bandpass filtered with zero-phase filters.
    2. The R-peaks are detected once in lead I (peak_det_likelihood for records of 10 s or
       less, peak_det_likelihood_long_recs in 10-s segments otherwise) and shared by the three
       leads.
    3. Each lead is delineated (ecg_delineate_lsim) and the mean and median amplitudes of its
       P, R and T waves over all beats are computed (ecg_fiducials_avg_amp).
    4. Each axis is the angle (ecg_angles, atan2 in degrees) of the vector whose components
       are derived from these amplitudes, by three formulas:

       - Form 1: atan2(aVF, I), the classical approximation that treats the leads I and aVF as
         an orthogonal pair of equal gain;
       - Form 2: atan2(2*aVF, sqrt(3)*I), which corrects for the gain of the augmented lead
         (aVF = (sqrt(3)/2) E sin(theta) for a heart vector of magnitude E and angle theta in
         the Einthoven model, while I = E cos(theta));
       - Form 3: atan2(2*II - I, sqrt(3)*I), the same angle from the limb leads only
         (2*II - I = sqrt(3) E sin(theta)) [2].

    The mean and median amplitudes give 2 x 3 waves x 3 formulas = 18 features, rounded to whole
    degrees.

    Parameters
    ----------
    data : array_like
        Raw multilead ECG (channels x samples), any amplitude unit.
    fs : float
        Sampling frequency (Hz).
    low_pass_fre : float
        Lower band edge (highpass cut-off) of the preprocessing bandpass (Hz).
    high_pass_fre : float
        Upper band edge (lowpass cut-off) of the preprocessing bandpass (Hz).
    median_window_coff : float
        Half-length (s) of the centered moving median window of the baseline estimate (window
        of 2*round(median_window_coff*fs)+1 samples).
    mean_window_coff : float
        Half-length (s) of the centered moving mean window of the baseline estimate.
    lead_list : list of str
        Names of the leads, in the row order of ``data``. It must include I, II and aVF (case
        insensitive, surrounding blanks ignored; the first one when a name is repeated);
        otherwise the features are NaN.
    flag_post_processing : int
        Post-processing flag of the delineation (ecg_delineate_lsim).

    Returns
    -------
    feature_vec : ndarray, shape (18,)
        Axes (degrees, rounded, in [-180, 180]): the T, P and R axes from the mean amplitudes
        (Forms 1, 2 and 3 each), then the same from the median amplitudes. A non-finite angle
        is NaN.
    feature_info : dict
        'names', 'units' and 'description' lists (18 entries each).

    Notes
    -----
    A record without the leads I, II and aVF, or a failure of any processing step (its error
    message is printed), gives 18 NaN features, so that a batch run over many records
    continues.

    References
    ----------
    .. [1] J. Mueller-Leisse et al., "Determining the QRS axis: visual estimation is equal to
       calculation," Herzschrittmachertherapie + Elektrophysiologie 36(1):70-74, 2025,
       doi:10.1007/s00399-025-01065-x.
    .. [2] D. Novosel, G. Noll and T. F. Luescher, "Corrected formula for the calculation of the
       electrical heart axis," Croatian Medical Journal 40:77-79, 1999.

    Examples
    --------
    12-lead record (leads x samples) with its lead names; 0.5-40 Hz band, 0.3 s and 0.15 s
    baseline half-windows:

    >>> leads = ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6"]
    >>> f, info = ecg_angle_features(ecg, fs, 0.5, 40, 0.3, 0.15, leads, 1)  # doctest: +SKIP
    >>> qrs_axis = f[info["names"].index("Raxis_median.Form_2")]  # doctest: +SKIP
    """
    data = np.atleast_2d(np.asarray(data, dtype=float))
    # The three limb leads used by the axis formulas, matched by trimmed, case-insensitive name
    names = [str(n).strip().lower() for n in lead_list]
    desired = ("I", "II", "aVF")
    info = {"names": list(NAMES), "units": ["degree"] * len(NAMES), "description": list(DESCRIPTION)}
    if not all(d.lower() in names for d in desired):
        return np.full(len(NAMES), np.nan), info  # the leads I, II and aVF are required
    try:
        # Rows of I, II and aVF (first match of each name), then baseline removal and bandpass
        idx = [names.index(d.lower()) for d in desired]
        filtered = np.atleast_2d(preprocess_for_ecg_angle_features(
            data[idx], fs, low_pass_fre, high_pass_fre, median_window_coff, mean_window_coff))
        # R-peaks are detected once, in lead I, and shared by the three leads so that their
        # amplitudes refer to the same beats; records longer than 10 s in 10-s segments
        lead_I = filtered[0]
        seg_len_time = len(lead_I) / fs
        if seg_len_time <= 10:
            rpeaks = peak_det_likelihood(lead_I, fs)[1]
        else:
            rpeaks = peak_det_likelihood_long_recs(lead_I, fs, 10)[1]  # 10-s segments
        # Delineate the beats of each lead and average its P, R and T amplitudes over them
        mean_amp, median_amp = {}, {}
        for j, lead in enumerate(desired):
            ch = filtered[j]
            position = ecg_delineate_lsim(ch, fs, rpeaks, flag_post_processing)[0]
            mean_amp[lead], median_amp[lead] = ecg_fiducials_avg_amp(ch, position, len(ch))
        # Axis formulas (degrees), with E and theta the magnitude and angle of the heart vector:
        # 1 - atan2(aVF, I): I and aVF taken as an orthogonal pair of equal gain
        # 2 - atan2(2*aVF, sqrt(3)*I): aVF = (sqrt(3)/2) E sin(theta), I = E cos(theta)
        # 3 - atan2(2*II-I, sqrt(3)*I): 2*II - I = sqrt(3) E sin(theta) (Novosel et al.)
        r2, r31, r32 = 2 / np.sqrt(3), 2, np.sqrt(3)

        def axes(amp, w):
            return [ecg_angles(amp["aVF"][w], amp["I"][w]),
                    ecg_angles(r2 * amp["aVF"][w], amp["I"][w]),
                    ecg_angles(r31 * amp["II"][w] - amp["I"][w], r32 * amp["I"][w])]

        # Feature order: T, P, R axes (Forms 1-3) from the mean, then from the median
        vec = np.array([a for amp in (mean_amp, median_amp) for w in _WAVES for a in axes(amp, w)],
                       dtype=float)
        # Non-finite angles are reported as NaN; angles are rounded to whole degrees
        vec[~np.isfinite(vec)] = np.nan
        vec = np.where(np.isnan(vec), np.nan, mround(vec))
    except Exception as err:  # noqa: BLE001 - any failed processing step gives NaN features (as MATLAB's catch)
        print(f"Error in ecg_angle_features: {err}")
        vec = np.full(len(NAMES), np.nan)
    return vec, info
