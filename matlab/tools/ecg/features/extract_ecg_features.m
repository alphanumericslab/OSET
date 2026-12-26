function extract_ecg_features( input_path, output_path, opts)
% extract_ecg_features - Lead-wise and multilead ECG features of an ECG record or of every record of a folder.
%
%   Batch feature extraction for ECG databases. input_path is one record
%   file or a folder; every record of the folder (its .mat files, searched
%   recursively) is read in microvolts with the leads of lead_list
%   (load_and_preprocess_ecg): a .mat file with a WFDB header (.hea) of the
%   same name is a WFDB record (read with WFDB-x), another .mat file an
%   OSET MAT-file record (variables data, fs, channel_names, units and, for
%   integer samples, adc_gain and adc_zero; units in mV or uV).
%   Two processing paths follow:
%     - lead-wise: the leads are notch filtered at f_notch, their baseline
%       (moving median then moving mean) is removed and they are band-pass
%       filtered (preprocess_ecg_leads_for_leadwise_features); then
%       extract_ecg_features_leadwise computes, per lead, the HRV, SNR, mean
%       beat, time interval, amplitude and area, amplitude-to-interval ratio,
%       complexity (Hjorth) and SVD features;
%     - multilead: extract_ecg_features_multileads computes the electrical
%       axis (angle) features from the loaded leads, preprocessed by
%       preprocess_for_ecg_angle_features with its own band.
%   Each record gives one CSV file in output_path/leadwise_features and one
%   in output_path/multileads_features. A record that fails is reported on
%   the console with its error message and skipped. The records are
%   processed in a parfor loop. WFDB records are read with WFDB-x, an
%   optional package installed separately (see matlab/README.md); without
%   it the run stops with the error OSET:missingDependency at the first
%   WFDB record (OSET MAT-file records are read without it).
%
%   Features (count per lead or record):
%     1. HRV features (12) (with N_beats and ECG_length)
%     2. SNR features (2)
%     3. Mean ECG beat (N_mean_ECG_beats samples)
%     4. Time interval features (29)
%     5. Amplitude and area-under-curve features (32)
%     6. Amplitude-to-interval ratio features (12)
%     7. Complexity analysis features (3)
%     8. SVD features (N_svd)
%     9. ECG angle features (18)
%
% Syntax:
%   extract_ecg_features(input_path, output_path)
%   extract_ecg_features(input_path, output_path, Name, Value)
%
% Inputs:
%   input_path: One record file (.mat signal file or .hea header of a WFDB
%       record, or an OSET MAT-file record), or a folder of records
%       (searched recursively for .mat files).
%   output_path: Output folder of the CSV feature files (created if needed).
%   Name-Value options (defaults in brackets): lead_list [12 standard leads],
%       N_svd [5], N_mean_ECG_beats [100], flag_baseline_alignment [0],
%       f_notch [60 Hz], Q_factor [40], low_pass_fre_leadwise [0.1 Hz],
%       high_pass_fre_leadwise [100 Hz], low_pass_fre_multileads [0.5 Hz],
%       high_pass_fre_multileads [40 Hz], median_window_coff [0.3 s],
%       mean_window_coff [0.15 s], Pre_R_peak_segment [0.3],
%       Post_R_peak_segment [0.7], increasing_ECG_beat_lenght [1.2],
%       flag_post_processing [1].
%       f_notch and Q_factor set the powerline notch filter; the *_fre_*
%       options are the lower (low_pass_fre_*) and upper (high_pass_fre_*)
%       band edges (Hz) of each path; median_window_coff and mean_window_coff
%       are the half-lengths (s) of the baseline windows;
%       Pre_R_peak_segment and Post_R_peak_segment (summing to 1) split the
%       beat window around the R-peak; see extract_ecg_features_leadwise for
%       the other options.
%       The defaults are set for records sampled above 200 Hz (e.g. 500 Hz):
%       f_notch and the upper band edges must be below fs/2, so the default
%       high_pass_fre_leadwise = 100 Hz needs fs > 200 Hz. For a lower rate
%       give a lower high_pass_fre_leadwise (e.g. 40 Hz at fs = 100 Hz) and,
%       below fs = 120 Hz, a mains frequency f_notch below fs/2 (50 Hz at
%       fs = 100 Hz is not: such records cannot be notched); otherwise every
%       record is reported with the error of
%       preprocess_ecg_leads_for_leadwise_features and skipped.
%
% Outputs:
%   None; the features are written to CSV files.
%
% Requirements:
%   Signal Processing Toolbox (via preprocess_ecg_leads_for_leadwise_features,
%     extract_ecg_features_leadwise)
%   Wavelet Toolbox (via extract_ecg_features_leadwise): with the default filter_type of
%     peak_det_likelihood
%   Statistics and Machine Learning Toolbox (via extract_ecg_features_leadwise)
%   DSP System Toolbox (via preprocess_ecg_leads_for_leadwise_features)
%   Parallel Computing Toolbox, optional (parfor): parallel batches; runs serially without it
%   WFDB-x, optional (via load_and_preprocess_ecg): only for WFDB records (OSET MAT-file records are
%     read without it); MATLAB package wfdbx, not a MathWorks toolbox, an optional package installed
%     separately (see matlab/README.md): https://github.com/alphanumericslab/wfdb-x
%
% Example:
%   % Features of all records of a PhysioNet-style database, 50 Hz mains
%   extract_ecg_features('data/records', 'results/features', f_notch=50);
%
%   % Features of the PTB-XL sample record of OSET (CSV files named after the record, ecg_0006_features_*.csv)
%   extract_ecg_features(which('ecg_0006.mat'), fullfile(tempdir, 'features'));
%
% Revision History:
%   2026: First release (ECG feature extraction)
%   2026: The message of a failing record is printed (the format had two
%       conversions for one argument: no reason and no newline were printed).
%   2026: input_path may also be one record file; the records may be OSET
%       MAT-file records (read by load_and_preprocess_ecg) as well as WFDB
%       records
%   2026: A missing WFDB-x (OSET:missingDependency) stops the run instead of
%       failing every record
%   2026 (v5.1.0): Help: the default filter settings need fs > 200 Hz; a
%       setting at or above fs/2 is reported per record with a message that
%       names it (preprocess_ecg_leads_for_leadwise_features)
%
% Authors:
%   Seyedeh Somayyeh Mousavi and Reza Sameni, 2026
%   Emory University, Georgia, USA
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments

    input_path  (1,:) char {mustBeFolderOrFile}
    output_path (1,:) char
    opts.lead_list (1,:) cell = ...
                        {"I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6"};
    opts.N_svd (1,1) double {mustBeInteger, mustBePositive} = 5
    opts.N_mean_ECG_beats (1,1) double {mustBeInteger, mustBePositive} = 100
    opts.flag_baseline_alignment (1,1) double {mustBeMember(opts.flag_baseline_alignment,[0,1])} = 0
    opts.f_notch (1,1) double {mustBePositive} = 60
    opts.low_pass_fre_leadwise (1,1) double {mustBePositive} = 0.1
    opts.high_pass_fre_leadwise (1,1) double {mustBePositive} = 100
    opts.low_pass_fre_multileads (1,1) double {mustBePositive} = 0.5
    opts.high_pass_fre_multileads (1,1) double {mustBePositive} = 40
    opts.median_window_coff (1,1) double {mustBePositive} = 0.3
    opts.mean_window_coff (1,1) double {mustBePositive} = 0.15
    opts.Q_factor (1,1) double {mustBePositive} = 40
    opts.Pre_R_peak_segment (1,1) double {mustBeInRange(opts.Pre_R_peak_segment,0,1,"exclusive")} = 0.3
    opts.Post_R_peak_segment (1,1) double {mustBeInRange(opts.Post_R_peak_segment,0,1,"exclusive")} = 0.7
    opts.increasing_ECG_beat_lenght (1,1) double {mustBePositive} = 1.2
    opts.flag_post_processing (1,1) double {mustBeMember(opts.flag_post_processing,[0,1])} = 1

end
rng(42) % fixed seed of the original pipeline; no step below is randomized (parfor workers would not inherit it)

% Output folder and option checks
if ~exist(output_path, 'dir')
     fprintf('Output path "%s" does not exist. Creating...\n', output_path);
     mkdir(output_path);
end

if (opts.Pre_R_peak_segment + opts.Post_R_peak_segment) ~= 1
    error('Pre_R_peak_segment and Post_R_peak_segment must sum to 1.');
end

% One subfolder per feature family
leadwise_output_path    = fullfile(output_path, 'leadwise_features');
multileads_output_path  = fullfile(output_path, 'multileads_features');

if ~exist(leadwise_output_path, 'dir')
     mkdir(leadwise_output_path);
end

if ~exist(multileads_output_path, 'dir')
     mkdir(multileads_output_path);
end
% The record file, or all .mat files of the folder and its subfolders (one per record)
if isfile(input_path)
    file_list = dir(input_path);
else
    file_list = dir(fullfile(input_path, '**', '*.mat'));
end
fprintf('Loop through each file, process the data, and extract features.\n')
fprintf('Number of ECG files in the folder: %d\n', length(file_list));

% Records are independent: parallel loop; a failing record is reported and skipped
parfor i = 1:length(file_list)

    % Display progress every 200 files
    if mod(i, 200) == 0
           fprintf('Processing file %d of %d\n', i, length(file_list));
    end

    try 
           % Load the record in microvolts with the leads of lead_list
           [data, fs, base_name] = load_and_preprocess_ecg(file_list(i), opts.lead_list);
           
           
           % Lead-wise path: notch, baseline removal and band-pass filtering
           data_filtered_for_leadwise_feature = ...
           preprocess_ecg_leads_for_leadwise_features(data,fs, opts.f_notch, opts.Q_factor, ...
                                                      opts.low_pass_fre_leadwise, opts.high_pass_fre_leadwise, ...
                                                      opts.median_window_coff, opts.mean_window_coff );  
           
           % Extract leadwise features
           extract_ecg_features_leadwise( ...
                        base_name, data_filtered_for_leadwise_feature, fs, ...
                        opts.increasing_ECG_beat_lenght, ...
                        opts.flag_post_processing, ...
                        opts.Pre_R_peak_segment, ...
                        opts.Post_R_peak_segment,...
                        opts.N_mean_ECG_beats, ...
                        opts.flag_baseline_alignment,  ...
                        opts.N_svd, ...
                        opts.lead_list, ...
                        leadwise_output_path);

           % Multilead path (electrical axes): its own preprocessing of the loaded leads
           extract_ecg_features_multileads( ...
                        base_name, data, fs, ...
                        opts.low_pass_fre_multileads, ...
                        opts.high_pass_fre_multileads, ...
                        opts.median_window_coff, ...
                        opts.mean_window_coff, ...
                        opts.lead_list, ...
                        opts.flag_post_processing, ...
                        multileads_output_path);
    catch ME
           if strcmp(ME.identifier, 'OSET:missingDependency'), rethrow(ME); end % no WFDB-x: stop

           fprintf("Error processing file %s: %s\n", file_list(i).name, ME.message);
        
    end

end

end

function mustBeFolderOrFile(p)
% input_path is an existing folder or file
if ~(isfolder(p) || isfile(p))
    error('extract_ecg_features:input', 'input_path must be a record file or a folder: %s', p);
end
end
