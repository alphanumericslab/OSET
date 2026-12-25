"""
extract_ecg_features_leadwise - Extracts the lead-wise features of one ECG record (HRV, SNR,
time intervals, amplitudes and areas, amplitude-to-interval ratios, Hjorth parameters, mean
phase-domain beat, SVD) and saves them as a CSV file.

Revision History:
    2026: First release (MATLAB)
    2026: Python implementation
    2026: The message of a caught error is printed (as in MATLAB), and the table already built
        is returned when only the CSV write fails
    2026: Records longer than 10 s use peak_det_likelihood_long_recs with 10-s segments
        (the long-record detector was never used)

Authors:
    Seyedeh Somayyeh Mousavi, Reza Sameni, 2026

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import os

import numpy as np

from oset.ecg.delineation.ecg_delineate_lsim import ecg_delineate_lsim
from oset.ecg.features._feature_table import concat_info, feature_table, write_feature_table
from oset.ecg.features.ecg_amp_to_int_ratio_features import ecg_amp_to_int_ratio_features
from oset.ecg.features.ecg_area_amp_features import ecg_area_amp_features
from oset.ecg.features.ecg_hjorth_features import ecg_hjorth_features
from oset.ecg.features.ecg_hrv_features import ecg_hrv_features
from oset.ecg.features.ecg_mean_phase_beat import ecg_mean_phase_beat
from oset.ecg.features.ecg_snr_features import ecg_snr_features
from oset.ecg.features.ecg_svd_features import ecg_svd_features
from oset.ecg.features.ecg_time_intervals_features import ecg_time_intervals_features
from oset.ecg.peak_detection.peak_det_likelihood import peak_det_likelihood
from oset.ecg.peak_detection.peak_det_likelihood_long_recs import peak_det_likelihood_long_recs


def extract_ecg_features_leadwise(signal_name, data, fs, increasing_ECG_beat_length,
                                  flag_post_processing, pre_R_peak_segment, post_R_peak_segment,
                                  n_mean_ECG_beats, flag_baseline_alignment, n_svd, lead_list,
                                  output_path):
    """All lead-wise features of one ECG record, written to a CSV file.

    Computes, independently for every lead of a preprocessed multilead ECG, a fixed set of
    rhythm, quality, interval, morphology and complexity features, and writes them as one table
    (one row per lead) to ``<output_path>/<signal_name>_features_leadwise.csv``. For each lead:

    1. R-peak detection: peak_det_likelihood for records of 10 s or less,
       peak_det_likelihood_long_recs in 10-s segments otherwise.
    2. Delineation of the P, QRS and T waves (ecg_delineate_lsim).
    3. Features, concatenated in this order: ecg_hrv_features (12, heart-rate variability from
       the R-peaks), ecg_snr_features (2, beat-to-beat signal-to-noise ratio),
       ecg_time_intervals_features (29, wave durations and intervals), ecg_area_amp_features
       (32, wave amplitudes and areas), ecg_amp_to_int_ratio_features (12, amplitude-to-interval
       ratios), ecg_hjorth_features (3, Hjorth activity, mobility, complexity),
       ecg_mean_phase_beat (n_mean_ECG_beats, mean beat in the phase domain) and
       ecg_svd_features (n_svd, normalized singular values of the beat matrix).

    The leads are processed separately (each lead has its own R-peaks and delineation), so the
    features of one lead do not depend on the others.

    Parameters
    ----------
    signal_name : str
        Name of the record, used in the file name and messages.
    data : array_like
        Preprocessed ECG (leads x samples, microvolts), e.g. the output of
        preprocess_ecg_leads_for_leadwise_features.
    fs : float
        Sampling frequency (Hz).
    increasing_ECG_beat_length : float
        Beat length as a multiple of the median RR interval (ecg_snr_features).
    flag_post_processing : int
        Post-processing flag of the delineation (ecg_delineate_lsim).
    pre_R_peak_segment, post_R_peak_segment : float
        Fractions of the beat before and after the R-peak (ecg_snr_features).
    n_mean_ECG_beats : int
        Number of phase bins of the mean beat (ecg_mean_phase_beat).
    flag_baseline_alignment : int
        Beat baseline alignment flag of the mean beat (ecg_mean_phase_beat).
    n_svd : int
        Number of singular values of the SVD features (ecg_svd_features).
    lead_list : list of str
        Names of the leads, in the row order of ``data``; one table row per lead.
    output_path : str
        Output folder: the features are written to
        ``<output_path>/<signal_name>_features_leadwise.csv``.

    Returns
    -------
    table : dict or None
        Keys 'row_names' ('Descriptions', 'Units', then the lead names), 'names',
        'descriptions', 'units' and 'values' (leads x (90 + n_mean_ECG_beats + n_svd)), the
        content of the CSV file. None when every feature is NaN (no file is written) or when a
        processing step fails before the table is built (the record, channel and error message
        are printed); MATLAB returns an empty table there. When only the file write fails, the
        table is returned and the error printed.

    Examples
    --------
    Beats of 1.2 median RR (30 % before, 70 % after the R-peak), 50-bin mean beat, 3 singular
    values:

    >>> leads = ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6"]
    >>> table = extract_ecg_features_leadwise("rec001", ecg_uV, fs, 1.2, 1, 0.3, 0.7, 50, 0, 3,
    ...                                       leads, "/tmp")  # doctest: +SKIP
    """
    data = np.atleast_2d(np.asarray(data, dtype=float))
    n_channels, n_points = data.shape
    # Number of features per lead: fixed-size groups plus the mean beat and SVD groups
    n_features = 12 + 2 + 29 + 32 + 12 + 3 + n_svd + n_mean_ECG_beats
    values = np.full((n_channels, n_features), np.nan)
    j = 0
    table = None  # returned as built when only the CSV write fails (as in MATLAB)
    # Lead-by-lead extraction; any error stops the record and is reported
    try:
        seg_len_time = min(10, n_points / fs)  # segment length (s) of the long-record detector
        infos = None
        for j in range(n_channels):
            x = data[j]
            # R-peaks of this lead; records longer than 10 s are detected block-wise in 10-s segments
            if n_points / fs <= 10:
                locs, rpeaks = peak_det_likelihood(x, fs)[:2]
            else:
                locs, rpeaks = peak_det_likelihood_long_recs(x, fs, seg_len_time)[:2]
            # P, QRS and T fiducial points of every beat
            position = ecg_delineate_lsim(x, fs, rpeaks, flag_post_processing)[0]
            # Feature groups, concatenated into one row per lead in the order of the docstring
            parts = [ecg_hrv_features(x, rpeaks, fs),
                     ecg_snr_features(x, rpeaks, increasing_ECG_beat_length, pre_R_peak_segment,
                                      post_R_peak_segment)[:2],
                     ecg_time_intervals_features(position, fs),
                     ecg_area_amp_features(x, position, fs),
                     ecg_amp_to_int_ratio_features(x, position, fs),
                     ecg_hjorth_features(x, fs),
                     ecg_mean_phase_beat(x, locs, n_mean_ECG_beats, flag_baseline_alignment),
                     ecg_svd_features(x, rpeaks, n_svd)]
            values[j] = np.concatenate([np.ravel(p[0]) for p in parts])
            infos = [p[1] for p in parts]  # names, units, descriptions: identical for all leads
        # A record without any measurable feature (e.g. no beat detected) is not written
        if np.all(np.isnan(values)):
            print(f"All features are NaN. Skipping save operation: {signal_name}")
            return None
        # Table: the first two rows hold the descriptions and units, then one row per lead
        table = feature_table(["Descriptions", "Units"] + [str(n) for n in lead_list],
                              concat_info(infos), values)
        write_feature_table(table, os.path.join(output_path, f"{signal_name}_features_leadwise.csv"))
        return table
    except Exception as err:  # noqa: BLE001 (MATLAB catch: report and continue)
        # Report the record, the lead (1-based, as in MATLAB) and the error
        print("\nERROR while processing")
        print(f"Signal : {signal_name}")
        print(f"Channel: {j + 1}")
        print(f"Error  : {err}")
        return table
