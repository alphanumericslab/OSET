"""
extract_ecg_features_multileads - Extracts the multi-lead (electrical axis) features of one ECG
record and saves them as a CSV file.

    extract_ecg_features_multileads(signal_name, data, fs, low_pass_fre, high_pass_fre, median_window_coff,
                                    mean_window_coff, lead_list, flag_post_processing, output_path)

Revision History:
    2026: First release (MATLAB)
    2026: Python port
    2026: The message of a caught error is printed (as in MATLAB); help completed (band edges, half-window
        lengths, output folder)

Authors:
    Seyedeh Somayyeh Mousavi and Reza Sameni, 2026
    Reza Sameni, 2026: Python port

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import os

from oset.ecg.features._feature_table import concat_info, feature_table, write_feature_table
from oset.ecg.features.ecg_angle_features import ecg_angle_features


def extract_ecg_features_multileads(signal_name, data, fs, low_pass_fre, high_pass_fre,
                                    median_window_coff, mean_window_coff, lead_list,
                                    flag_post_processing, output_path):
    """Electrical axis features (ecg_angle_features) of one record, saved to
    <output_path>/<signal_name>_features_multileads.csv (rows Descriptions, Units, Values).

    Batch runner of the multilead (inter-lead) features of one record. The features are computed by
    oset.ecg.features.ecg_angle_features: the leads I, II and aVF are preprocessed (NaN samples replaced by the
    lead median, baseline removed by a moving median followed by a moving mean, zero-phase bandpass), the R-peaks
    are detected in lead I, every lead is delineated (ecg_delineate_lsim), and the frontal-plane P, QRS and T axes
    are formed from the mean and median wave amplitudes with three lead formulas (18 features, in degrees). The
    features are written as one table: a "Features" column of row names (Descriptions, Units, Values) followed by
    one column per feature. Any error is caught and reported on the console with the record name, so that a batch
    over many records continues.

    Parameters
    ----------
    signal_name : str
        Record name (used in the file name).
    data : array_like
        Raw multilead ECG (leads x samples).
    fs : float
        Sampling frequency (Hz).
    low_pass_fre, high_pass_fre : float
        Lower and upper band edges of the preprocessing bandpass (Hz), i.e. its highpass and lowpass cut-offs.
    median_window_coff, mean_window_coff : float
        Half-lengths (s) of the centered moving median and moving mean windows of the baseline estimate.
    lead_list : list of str
        Lead names of the channels (must include I, II and aVF).
    flag_post_processing : int
        Post-processing flag of ecg_delineate_lsim.
    output_path : str
        Output folder: the features are written to <output_path>/<signal_name>_features_multileads.csv.

    Returns
    -------
    None
        As in MATLAB. A failure is reported (with its error message) and no file is written.
    """
    try:
        # Electrical axis features, then one table (row names Descriptions, Units, Values; one column per feature).
        vec, info = ecg_angle_features(data, fs, low_pass_fre, high_pass_fre, median_window_coff,
                                       mean_window_coff, lead_list, flag_post_processing)
        table = feature_table(["Descriptions", "Units", "Values"], concat_info([info]), [vec])
        write_feature_table(table, os.path.join(output_path, f"{signal_name}_features_multileads.csv"))
    except Exception as err:  # noqa: BLE001 (MATLAB catch: report and continue)
        # Batch use: the record name and the reason are reported; no file is written.
        print("\nERROR while processing")
        print(f"Signal : {signal_name}")
        print(f"Error  : {err}")
