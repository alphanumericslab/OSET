function extract_ecg_features_multileads(signal_name, data, fs, low_pass_fre, high_pass_fre, ...
                                                                   median_window_coff, mean_window_coff, lead_list, ...
                                                                                                flag_post_processing, output_path)
% extract_ecg_features_multileads - Multilead features of one ECG record (electrical axes), written to a CSV file.
%
%   Batch runner of the multilead (inter-lead) features of one record. The
%   features are computed by ecg_angle_features: the leads I, II and aVF are
%   preprocessed (NaN samples replaced by the lead median, baseline removed by
%   a moving median followed by a moving mean, zero-phase bandpass), the
%   R-peaks are detected in lead I, every lead is delineated
%   (ecg_delineate_lsim), and the frontal-plane P, QRS and T axes are formed
%   from the mean and median wave amplitudes with three lead formulas (18
%   features, in degrees). The features are written as one table: a
%   'Features' column of row names (Descriptions, Units, Values) followed by
%   one column per feature. Any error is caught and reported on the console
%   with the record name, so that a batch over many records continues.
%
% Syntax:
%   extract_ecg_features_multileads(signal_name, data, fs, low_pass_fre, high_pass_fre, ...
%       median_window_coff, mean_window_coff, lead_list, flag_post_processing, output_path)
%
% Inputs:
%   signal_name: Name of the record.
%   data: Raw multilead ECG (leads x samples).
%   fs: Sampling frequency (Hz).
%   low_pass_fre, high_pass_fre: Lower and upper band edges of the
%       preprocessing bandpass (Hz), i.e. its highpass and lowpass cut-offs.
%   median_window_coff, mean_window_coff: Half-lengths (s) of the centered
%       moving median and moving mean windows of the baseline estimate.
%   lead_list: Names of the leads of the rows of data (cell array; must
%       include I, II and aVF).
%   flag_post_processing: Post-processing of the delineation (ecg_delineate_lsim).
%   output_path: Output folder: the features are written to
%       <output_path>/<signal_name>_features_multileads.csv.
%
% Outputs:
%   None; the features of ecg_angle_features are written to the CSV file. A
%       failure is reported (with its error message) and no file is written.
%
% Requirements:
%   Signal Processing Toolbox (via peak_det_likelihood, ecg_delineate_lsim)
%   Wavelet Toolbox (via peak_det_likelihood): with the default filter_type of peak_det_likelihood
%   Statistics and Machine Learning Toolbox (via ecg_delineate_lsim)
%   Parallel Computing Toolbox, optional (parfor, via lsim_fit_detect): parallel batches; runs
%     serially without it
%
% Revision History:
%   2026: First release (ECG feature extraction)
%   2026: The message of a caught error is printed; help completed (band
%     edges, half-window lengths, output folder)
%
% Authors:
%   Seyedeh Somayyeh Mousavi and Reza Sameni, 2026
%   Emory University, Georgia, USA
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

try
      % Electrical axis features of the record (feature values and their names, units and descriptions)
      [angles_feature_vec, angles_feature_info] = ecg_angle_features(data, fs, ...
                                                                   low_pass_fre, high_pass_fre, ...
                                                                   median_window_coff, mean_window_coff, lead_list, ...
                                                                   flag_post_processing);
      % One info struct per feature group (a single group here; more groups are concatenated in order)
      feature_infos = { angles_feature_info};
      all_feature_names = {};   
      all_features_units = {};
      all_feature_description = {};

      % Concatenate metadata from each struct
      for i = 1:numel(feature_infos)

               fi = feature_infos{i};
               all_feature_names = [all_feature_names, fi.names];
               all_features_units = [all_features_units, fi.units];
               all_feature_description = [all_feature_description, fi.description];
      end

      % Convert metadata to columns
      feature_names = all_feature_names(:);            
      feature_units = all_features_units(:);           
      feature_description = all_feature_description(:);
      % Convert feature values to a row
      feature_values = num2cell(angles_feature_vec(:)'); 

      % Table body: one column per feature, rows Descriptions, Units, Values
      feature_data = [
                                feature_description(:)'; 
                                feature_units(:)'; 
                                feature_values
                                ];

      % Row names (vertical)
      row_names = {'Descriptions'; 'Units'; 'Values'};

      % Convert feature names to a row of character vectors
      variable_names = cellstr(feature_names');

      Table_csv = cell2table(feature_data, ...
                                 'VariableNames', variable_names');

      % Construct the full file path using output_path and signal_name
      csv_filename = fullfile(output_path, [signal_name '_features_multileads.csv']);

      % First column: the row names
      Table_csv = [table(row_names, 'VariableNames', {'Features'}), Table_csv];

      % Write the table to CSV
      writetable(Table_csv, csv_filename);

catch ME

      % Report and continue (batch use): the record name and the reason; no file is written
      fprintf("\nERROR while processing\n");
      fprintf("Signal : %s\n", signal_name);
      fprintf("Error  : %s\n", ME.message);

end
end
