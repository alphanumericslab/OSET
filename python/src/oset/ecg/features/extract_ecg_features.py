"""
extract_ecg_features - Lead-wise and multilead ECG features of an ECG record or of every record of a folder, saved as CSV files.

Revision History:
    2026: First release (ECG feature extraction, MATLAB)
    2026: Python implementation
    2026: The message of a failing record is printed (as in MATLAB)
    2026: input_path may also be one record file; the records may be OSET MAT-file records
        (read by load_and_preprocess_ecg) as well as WFDB records
    2026: A missing WFDB-x (optional dependency) stops the run instead of failing every record
    2026 (v5.1.0): Help: the default filter settings need fs > 200 Hz; a setting at or above fs/2 is reported
        per record with a message that names it (preprocess_ecg_leads_for_leadwise_features)

Authors:
    Seyedeh Somayyeh Mousavi, Reza Sameni, 2026
    Reza Sameni, 2026: update

The Open-Source Electrophysiological Toolbox (OSET)
https://github.com/alphanumericslab/OSET
"""

import glob
import os

from oset._compat import rng
from oset.ecg.features.extract_ecg_features_leadwise import extract_ecg_features_leadwise
from oset.ecg.features.extract_ecg_features_multileads import extract_ecg_features_multileads
from oset.ecg.features.load_and_preprocess_ecg import load_and_preprocess_ecg
from oset.ecg.features.preprocess_ecg_leads_for_leadwise_features import (
    preprocess_ecg_leads_for_leadwise_features,
)

# Default options, as the MATLAB arguments block.
DEFAULTS = {
    "lead_list": ["I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6"],
    "N_svd": 5, "N_mean_ECG_beats": 100, "flag_baseline_alignment": 0, "f_notch": 60,
    "low_pass_fre_leadwise": 0.1, "high_pass_fre_leadwise": 100, "low_pass_fre_multileads": 0.5,
    "high_pass_fre_multileads": 40, "median_window_coff": 0.3, "mean_window_coff": 0.15,
    "Q_factor": 40, "Pre_R_peak_segment": 0.3, "Post_R_peak_segment": 0.7,
    "increasing_ECG_beat_lenght": 1.2, "flag_post_processing": 1,
}


def extract_ecg_features(input_path, output_path, **opts):
    """Lead-wise and multilead ECG features of an ECG record or of every record of a folder.

    Batch feature extraction for ECG databases. `input_path` is one record file or a folder; every record of the
    folder (its .mat files, searched recursively) is read in microvolts with the leads of `lead_list`
    (load_and_preprocess_ecg): a .mat file with a WFDB header (.hea) of the same name is a WFDB record (read with
    WFDB-x), another .mat file an OSET MAT-file record (variables data, fs, channel_names, units and, for integer
    samples, adc_gain and adc_zero; units in mV or uV).
    Two processing paths follow:

    - lead-wise: the leads are notch filtered at `f_notch`, their baseline (moving median then moving mean) is
      removed and they are band-pass filtered (preprocess_ecg_leads_for_leadwise_features); then
      extract_ecg_features_leadwise computes, per lead, the HRV, SNR, mean beat, time interval, amplitude and
      area, amplitude-to-interval ratio, complexity (Hjorth) and SVD features;
    - multilead: extract_ecg_features_multileads computes the electrical axis (angle) features from the loaded
      leads, preprocessed by preprocess_for_ecg_angle_features with its own band.

    Each record gives one CSV file in <output_path>/leadwise_features and one in <output_path>/multileads_features.
    A record that fails is reported on the console with its error message and skipped. The records are processed
    serially, in sorted order (MATLAB: parfor).
    WFDB records are read with WFDB-x, an optional dependency of OSET (pip install wfdb-x); OSET MAT-file
    records are read without it. Without WFDB-x an ImportError (name "wfdbx", with the install command) stops the run
    at the first WFDB record instead of skipping every record; any other error, including another ImportError, is
    reported for that record as above.

    Parameters
    ----------
    input_path : str
        One record file (.mat signal file or .hea header of a WFDB record, or an OSET MAT-file record), or a
        folder of records (searched recursively for *.mat files).
    output_path : str
        Output folder of the CSV feature files (created if needed).
    **opts
        lead_list (12 standard leads), N_svd (5), N_mean_ECG_beats (100), flag_baseline_alignment (0), f_notch
        (60 Hz), Q_factor (40), low_pass_fre_leadwise (0.1 Hz), high_pass_fre_leadwise (100 Hz),
        low_pass_fre_multileads (0.5 Hz), high_pass_fre_multileads (40 Hz), median_window_coff (0.3 s),
        mean_window_coff (0.15 s), Pre_R_peak_segment (0.3), Post_R_peak_segment (0.7; the two must sum to 1),
        increasing_ECG_beat_lenght (1.2) and flag_post_processing (1). f_notch and Q_factor set the powerline
        notch filter; the ``*_fre_*`` options are the lower (low_pass_fre_*) and upper (high_pass_fre_*) band
        edges (Hz) of each path; median_window_coff and mean_window_coff are the half-lengths (s) of the baseline
        windows; Pre_R_peak_segment and Post_R_peak_segment split the beat window around the R-peak; see
        extract_ecg_features_leadwise for the other options. Unknown options raise TypeError.
        The defaults are set for records sampled above 200 Hz (e.g. 500 Hz): f_notch and the upper band edges
        must be below fs/2, so the default high_pass_fre_leadwise = 100 Hz needs fs > 200 Hz. For a lower rate
        give a lower high_pass_fre_leadwise (e.g. 40 Hz at fs = 100 Hz) and, below fs = 120 Hz, a mains frequency
        f_notch below fs/2 (50 Hz at fs = 100 Hz is not: such records cannot be notched); otherwise every record
        is reported with the error of preprocess_ecg_leads_for_leadwise_features and skipped.

    Returns
    -------
    None
        The features are written to CSV files. The random state is first set to MATLAB's rng(42)
        (oset.generic.random.rng), as in MATLAB; no step of the pipeline is randomized.

    Examples
    --------
    Features of all records of a PhysioNet-style database, 50 Hz mains:

    >>> extract_ecg_features("data/records", "results/features", f_notch=50)  # doctest: +SKIP

    Features of the PTB-XL sample record of OSET (CSV files named after the record, ecg_0006_features_*.csv):

    >>> extract_ecg_features("datasets/sample-data/ecg_0006.mat", "results/features")  # doctest: +SKIP
    """
    if not (os.path.isdir(input_path) or os.path.isfile(input_path)):
        raise ValueError(f"input_path must be a record file or a folder: {input_path}")
    unknown = set(opts) - set(DEFAULTS)
    if unknown:
        raise TypeError(f"Unknown options: {sorted(unknown)}")
    o = {**DEFAULTS, **opts}
    rng(42)
    if not os.path.isdir(output_path):
        print(f'Output path "{output_path}" does not exist. Creating...')
        os.makedirs(output_path)
    if o["Pre_R_peak_segment"] + o["Post_R_peak_segment"] != 1:
        raise ValueError("Pre_R_peak_segment and Post_R_peak_segment must sum to 1.")
    # One subfolder per feature family.
    lead_out = os.path.join(output_path, "leadwise_features")
    multi_out = os.path.join(output_path, "multileads_features")
    os.makedirs(lead_out, exist_ok=True)
    os.makedirs(multi_out, exist_ok=True)
    # The record file, or all .mat files of the folder and its subfolders (one per record).
    if os.path.isfile(input_path):
        files = [input_path]
    else:
        files = sorted(glob.glob(os.path.join(input_path, "**", "*.mat"), recursive=True))
    print("Loop through each file, process the data, and extract features.")
    print(f"Number of ECG files in the folder: {len(files)}")
    for i, f in enumerate(files, start=1):
        if i % 200 == 0:
            print(f"Processing file {i} of {len(files)}")
        try:
            # Load the record in microvolts with the leads of lead_list.
            data, fs, base_name = load_and_preprocess_ecg(f, o["lead_list"])
            # Lead-wise path: notch, baseline removal and band-pass filtering.
            filtered = preprocess_ecg_leads_for_leadwise_features(
                data, fs, o["f_notch"], o["Q_factor"], o["low_pass_fre_leadwise"],
                o["high_pass_fre_leadwise"], o["median_window_coff"], o["mean_window_coff"])
            extract_ecg_features_leadwise(
                base_name, filtered, fs, o["increasing_ECG_beat_lenght"], o["flag_post_processing"],
                o["Pre_R_peak_segment"], o["Post_R_peak_segment"], o["N_mean_ECG_beats"],
                o["flag_baseline_alignment"], o["N_svd"], o["lead_list"], lead_out)
            # Multilead path (electrical axes): its own preprocessing of the loaded leads.
            extract_ecg_features_multileads(
                base_name, data, fs, o["low_pass_fre_multileads"], o["high_pass_fre_multileads"],
                o["median_window_coff"], o["mean_window_coff"], o["lead_list"],
                o["flag_post_processing"], multi_out)
        except Exception as err:  # MATLAB catch: report and continue
            if isinstance(err, ImportError) and err.name == "wfdbx":
                raise  # missing optional dependency (require_wfdbx; MATLAB OSET:missingDependency): stop the run
            print(f"Error processing file {os.path.basename(f)}: {err}")
