function [Table_csv] = extract_ecg_features_leadwise(signal_name, data, fs , ...
                                                                        increasing_ECG_beat_length, ...
                                                                        flag_post_processing, ...
                                                                        pre_R_peak_segment, post_R_peak_segment, ...
                                                                        n_mean_ECG_beats, flag_baseline_alignment, ...
                                                                        n_svd,  lead_list, output_path)
% extract_ecg_features_leadwise - All lead-wise features of one ECG record, written to a CSV file.
%
%   Computes, independently for every lead of a preprocessed multilead ECG,
%   a fixed set of rhythm, quality, interval, morphology and complexity
%   features, and writes them as one table (one row per lead) to
%   <output_path>/<signal_name>_features_leadwise.csv. For each lead:
%     1. R-peak detection: peak_det_likelihood for records of 10 s or less,
%        peak_det_likelihood_long_recs in 10-s segments otherwise.
%     2. Delineation of the P, QRS and T waves (ecg_delineate_lsim).
%     3. Features, concatenated in this order:
%          ecg_hrv_features (12): heart-rate variability from the R-peaks;
%          ecg_snr_features (2): beat-to-beat signal-to-noise ratio;
%          ecg_time_intervals_features (29): wave durations and intervals;
%          ecg_area_amp_features (32): wave amplitudes and areas;
%          ecg_amp_to_int_ratio_features (12): amplitude-to-interval ratios;
%          ecg_hjorth_features (3): Hjorth activity, mobility, complexity;
%          ecg_mean_phase_beat (n_mean_ECG_beats): mean beat in the phase
%            domain;
%          ecg_svd_features (n_svd): normalized singular values of the beat
%            matrix.
%   The leads are processed separately (each lead has its own R-peaks and
%   delineation), so the features of one lead do not depend on the others.
%
% Syntax:
%   Table_csv = extract_ecg_features_leadwise(signal_name, data, fs, increasing_ECG_beat_length, ...
%       flag_post_processing, pre_R_peak_segment, post_R_peak_segment, n_mean_ECG_beats, ...
%       flag_baseline_alignment, n_svd, lead_list, output_path)
%
% Inputs:
%   signal_name: Name of the record (char), used in the file name and messages.
%   data: Preprocessed ECG (leads x samples, microvolts), e.g. the output of
%       preprocess_ecg_leads_for_leadwise_features.
%   fs: Sampling frequency (Hz).
%   increasing_ECG_beat_length: Beat length as a multiple of the median RR
%       interval (ecg_snr_features).
%   flag_post_processing: Post-processing flag of the delineation
%       (ecg_delineate_lsim).
%   pre_R_peak_segment, post_R_peak_segment: Fractions of the beat before and
%       after the R-peak (ecg_snr_features).
%   n_mean_ECG_beats: Number of phase bins of the mean beat
%       (ecg_mean_phase_beat).
%   flag_baseline_alignment: Beat baseline alignment flag of the mean beat
%       (ecg_mean_phase_beat).
%   n_svd: Number of singular values of the SVD features (ecg_svd_features).
%   lead_list: Names of the leads, in the row order of data (cell array of
%       char); one table row per lead.
%   output_path: Output folder: the features are written to
%       <output_path>/<signal_name>_features_leadwise.csv.
%
% Outputs:
%   Table_csv: Table of the features, also written to the CSV file: a first
%       column Features with the row names 'Descriptions', 'Units' and the
%       lead names, then one column per feature (2 + number of leads rows,
%       1 + 90 + n_mean_ECG_beats + n_svd columns). An empty table when
%       every feature is NaN (no file is written) or when a processing step
%       fails (the record, channel and error message are printed). When only
%       the file write fails, the table is returned and the error printed.
%
% Requirements:
%   Signal Processing Toolbox (via peak_det_likelihood, ecg_delineate_lsim)
%   Wavelet Toolbox (via peak_det_likelihood): with the default filter_type of peak_det_likelihood
%   Statistics and Machine Learning Toolbox (via ecg_delineate_lsim)
%   Parallel Computing Toolbox, optional (parfor, via lsim_fit_detect): parallel batches; runs
%     serially without it
%
% Example:
%   leads = {'I','II','III','aVR','aVL','aVF','V1','V2','V3','V4','V5','V6'};
%   % beats of 1.2 median RR (30% before, 70% after the R-peak), 50-bin mean beat, 3 singular values
%   T = extract_ecg_features_leadwise('rec001', ecg_uV, fs, 1.2, 1, 0.3, 0.7, ...
%       50, 0, 3, leads, tempdir);
%
% Revision History:
%   2026: First release (ECG feature extraction)
%   2026: Table_csv is an empty table (it was unassigned, an error when the
%       output was requested) when every feature is NaN or a processing
%       step fails; the message of the caught error is printed.
%   2026: Records longer than 10 s use peak_det_likelihood_long_recs with 10-s segments (the
%       test seg_len_time <= 10 was always true, so the long-record detector was never used).
%
% Authors:
%   Seyedeh Somayyeh Mousavi and Reza Sameni, 2026
%   Emory University, Georgia, USA
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

    % Number of features per lead: fixed-size groups plus the mean beat and SVD groups
    n_features = 12 + 2 + 29 + 32 + 12 + 3;
    [n_channels, ECG_points] = size(data);
    n_features =  n_features + n_svd + n_mean_ECG_beats;
    all_features_vector = nan(n_channels, n_features);
    Table_csv = table(); % returned empty when nothing is written (all-NaN features or a processing error)

    % Lead-by-lead extraction; any error stops the record and is reported
    try
         seg_len_time = min(10, ECG_points/fs); % segment length (s) of the long-record detector
         for j = 1:n_channels

                         data_channel = data(j, :);                          
                         % R-peaks of this lead; records longer than 10 s are detected block-wise in 10-s segments
                         if ECG_points/fs <= 10
                                    [R_locs_indexes, R_peaks_indexes] = peak_det_likelihood(data_channel, fs);
                         else  
                                    [R_locs_indexes, R_peaks_indexes] = peak_det_likelihood_long_recs(data_channel, fs , seg_len_time);
                         end

                         % P, QRS and T fiducial points of every beat
                         position = ecg_delineate_lsim(data_channel, fs, R_peaks_indexes, flag_post_processing);
                         % Feature groups (R-peak based, fiducial based, whole-signal and beat-matrix based)
                         [hrv_features, hrv_feature_info]  = ecg_hrv_features(data_channel, R_peaks_indexes, fs);
                         [snr_features, snr_feature_info, ~]  = ecg_snr_features(data_channel, R_peaks_indexes, increasing_ECG_beat_length, pre_R_peak_segment, post_R_peak_segment);
                         [ti_features, ti_feature_info]  = ecg_time_intervals_features(position, fs);
                         [amps_areas_features, amps_areas_feature_info]  = ecg_area_amp_features(data_channel, position, fs);
                         [amp_to_int_ratio_features, amp_to_int_ratio_feature_info]  = ecg_amp_to_int_ratio_features(data_channel, position, fs);
                         [hjorth_features,  hjorth_feature_info]  = ecg_hjorth_features(data_channel, fs);
                         [mean_phase_beat_features, mean_beat_feature_info] = ecg_mean_phase_beat(data_channel, R_locs_indexes, n_mean_ECG_beats, flag_baseline_alignment);
                         [svd_features, svd_feature_info]  = ecg_svd_features(data_channel, R_peaks_indexes, n_svd);

                         % One row of features per lead, in the order of the help
                         all_features = [hrv_features, snr_features,  ti_features, amps_areas_features, ...
                                 amp_to_int_ratio_features, hjorth_features , mean_phase_beat_features, svd_features];

                         all_features_vector(j, :) = all_features;
          end

          % A record without any measurable feature (e.g. no beat detected) is not written
         if all(isnan(all_features_vector))
             fprintf("All features are NaN. Skipping save operation: %s\n", signal_name);
         else

             % Names, units and descriptions of the feature groups (identical for all leads)
             feature_infos = { ...
                                        hrv_feature_info, ...
                                        snr_feature_info, ...
                                        ti_feature_info, ...
                                        amps_areas_feature_info, ...
                                        amp_to_int_ratio_feature_info, ...
                                        hjorth_feature_info, ...
                                        mean_beat_feature_info, ...
                                        svd_feature_info ...
                                        };
        
             all_feature_names = {};
             all_features_units = {};
             all_feature_description = {};
        
             for i = 1:numel(feature_infos)
                     fi = feature_infos{i};
                     all_feature_names = [all_feature_names, fi.names];
                     all_features_units = [all_features_units, fi.units];
                     all_feature_description = [all_feature_description, fi.description];
             end
                        
             % Table: the first two rows hold the descriptions and units, then one row per lead
             feature_names = all_feature_names(:);  
             feature_names = cellstr(feature_names(:)');   
             feature_units = all_features_units(:);           
             feature_description = all_feature_description(:);
             feature_values = num2cell(all_features_vector); 
        
             feature_data = [
                                feature_description(:)'; 
                                feature_units(:)'; 
                                feature_values
                                ];
        
             row_names = [{'Descriptions'; 'Units'}; lead_list(:)];
        
             Table_csv = cell2table(feature_data, 'VariableNames', cellstr(feature_names(:)'));
        
             csv_filename = fullfile(output_path, [signal_name '_features_leadwise.csv']);
        
             % Row names as a first column, so that they are written to the CSV file
             Table_csv = [table(row_names, 'VariableNames', {'Features'}), Table_csv];
        
             writetable(Table_csv, csv_filename);

         end 

     catch ME

         % Report the record, the lead and the error; the table is empty unless only the file write failed
         fprintf("\nERROR while processing\n");
         fprintf("Signal : %s\n", signal_name);
         fprintf("Channel: %d\n", j);
         fprintf("Error  : %s\n", ME.message);

    end         
end

