function [feature_vec, feature_info] = ecg_angle_features(data, fs, ...
                                                                   low_pass_fre, high_pass_fre, ...
                                                                   median_window_coff, mean_window_coff, lead_list, ...
                                                                   flag_post_processing)
% ecg_angle_features - Electrical axis features of a multilead ECG (QRS, P and T wave axes).
%
%   Estimates the frontal-plane electrical axes of the P wave, the QRS complex
%   (R wave) and the T wave of a standard multilead ECG from the leads I, II
%   and aVF. The method:
%     1. The leads I, II and aVF are taken from data (by name, see lead_list)
%        and preprocessed by preprocess_for_ecg_angle_features: NaN samples are
%        replaced by the lead median, the baseline wander is removed by a
%        moving median followed by a moving mean, and the lead is bandpass
%        filtered with zero-phase filters.
%     2. The R-peaks are detected once in lead I (peak_det_likelihood for
%        records of 10 s or less, peak_det_likelihood_long_recs in 10-s
%        segments otherwise) and shared by the three leads.
%     3. Each lead is delineated (ecg_delineate_lsim) and the mean and median
%        amplitudes of its P, R and T waves over all beats are computed
%        (ecg_fiducials_avg_amp).
%     4. Each axis is the angle (ecg_angles, atan2 in degrees) of the vector
%        whose components are derived from these amplitudes, by three formulas:
%          Form 1: atan2(aVF, I), the classical approximation that treats
%                  the leads I and aVF as an orthogonal pair of equal gain;
%          Form 2: atan2(2*aVF, sqrt(3)*I), which corrects for the gain of
%                  the augmented lead (aVF = (sqrt(3)/2) E sin(theta) for a
%                  heart vector of magnitude E and angle theta in the
%                  Einthoven model, while I = E cos(theta));
%          Form 3: atan2(2*II - I, sqrt(3)*I), the same angle from the
%                  limb leads only (2*II - I = sqrt(3) E sin(theta)) [2].
%   The mean and median amplitudes give 2 x 3 waves x 3 formulas = 18
%   features, rounded to whole degrees.
%
% Syntax:
%   [feature_vec, feature_info] = ecg_angle_features(data, fs, low_pass_fre, high_pass_fre, ...
%       median_window_coff, mean_window_coff, lead_list, flag_post_processing)
%
% Inputs:
%   data: Raw multilead ECG (channels x samples), any amplitude unit.
%   fs: Sampling frequency (Hz).
%   low_pass_fre: Lower band edge (highpass cut-off) of the preprocessing
%       bandpass (Hz).
%   high_pass_fre: Upper band edge (lowpass cut-off) of the preprocessing
%       bandpass (Hz).
%   median_window_coff: Half-length (s) of the centered moving median window
%       of the baseline estimate (window of 2*round(median_window_coff*fs)+1
%       samples).
%   mean_window_coff: Half-length (s) of the centered moving mean window of
%       the baseline estimate.
%   lead_list: Names of the leads, in the row order of data (cell array or
%       string array). It must include I, II and aVF (case insensitive,
%       surrounding blanks ignored; the first one when a name is repeated);
%       otherwise the features are NaN.
%   flag_post_processing: Post-processing flag of the delineation
%       (ecg_delineate_lsim).
%
% Outputs:
%   feature_vec: 1 x 18 row vector of axes (degrees, rounded, in
%       [-180, 180]): the T, P and R axes from the mean amplitudes (Forms 1,
%       2 and 3 each), then the same from the median amplitudes. A
%       non-finite angle is NaN.
%   feature_info: Structure with the fields names, description and units
%       (cell arrays of 18 entries).
%
% Requirements:
%   Signal Processing Toolbox (via peak_det_likelihood, ecg_delineate_lsim)
%   Wavelet Toolbox (via peak_det_likelihood): with the default filter_type of peak_det_likelihood
%   Statistics and Machine Learning Toolbox (via ecg_delineate_lsim)
%   Parallel Computing Toolbox, optional (parfor, via lsim_fit_detect): parallel batches; runs
%     serially without it
%
% Notes:
%   - A record without the leads I, II and aVF, or a failure of any
%     processing step (its error message and call stack are printed), gives
%     18 NaN features, so that a batch run over many records continues.
%   - Uses MATLAB dictionary objects (R2022b or later).
%
% Example:
%   % 12-lead record (leads x samples) with its lead names; 0.5-40 Hz band,
%   % 0.3 s and 0.15 s baseline half-windows
%   leads = {'I','II','III','aVR','aVL','aVF','V1','V2','V3','V4','V5','V6'};
%   [f, info] = ecg_angle_features(ecg, fs, 0.5, 40, 0.3, 0.15, leads, 1);
%   qrs_axis = f(strcmp([info.names{:}], "Raxis_median.Form_2"));
%
% References:
%   [1] J. Mueller-Leisse et al., "Determining the QRS axis: visual estimation
%       is equal to calculation," Herzschrittmachertherapie + Elektrophysiologie
%       36(1):70-74, 2025, doi:10.1007/s00399-025-01065-x.
%   [2] D. Novosel, G. Noll and T. F. Luescher, "Corrected formula for the
%       calculation of the electrical heart axis," Croatian Medical Journal
%       40:77-79, 1999.
%
% Revision History:
%   2026: First release (ECG feature extraction)
%   2026: NaN features when a lead is missing (the output was unassigned) and on
%       a processing error (the catch block read an undefined variable).
%   2026: Lead names with surrounding blanks are found (they were trimmed for the
%       row lookup but not for the presence test: NaN features), and a repeated
%       lead name uses its first row (it failed: NaN features).
%   2026: Records longer than 10 s are processed by peak_det_likelihood_long_recs in 10-s
%       segments (the whole record was passed as one segment), as extract_ecg_features_leadwise.
%
% Authors:
%   Seyedeh Somayyeh Mousavi and Reza Sameni, 2026
%   Emory University, Georgia, USA
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

    % The three limb leads used by the axis formulas, matched by trimmed, case-insensitive name
    desired_leads = {"I", "II", "aVF"};
    lead_list_flat = strtrim(string(lead_list));   
    try 

            [~, desired_list] = ismember(lower(string(desired_leads)), lower(lead_list_flat));
                
            % Proceed only if all three leads are listed
            if all(desired_list ~= 0)

                    % Mean and median P, R and T amplitudes per lead, keyed by lead name
                    mean_amplitude = dictionary();
                    median_amplitude = dictionary();

                    % Rows of I, II and aVF (first match of each name), then baseline removal and bandpass
                    lead_idx_in_original = zeros(1, numel(desired_leads));
                    for k = 1:numel(desired_leads)
                                idx_k = find(strcmpi(lead_list_flat, desired_leads{k}), 1);
                                lead_idx_in_original(k) = idx_k;
                    end
                    data_subset = data(lead_idx_in_original, :);
                    data_filtered = preprocess_for_ecg_angle_features(data_subset, ...
                           fs, low_pass_fre, high_pass_fre, median_window_coff, mean_window_coff); 

                    % R-peaks are detected once, in lead I, and shared by the three leads so that
                    % their amplitudes refer to the same beats
                    data_filtered_I = data_filtered(1, :);

                    % Short records are processed in one block; longer ones in 10-s segments
                    seg_len_time = length(data_filtered_I)/fs;
                    if seg_len_time <= 10
                            [~, R_peaks_indexes] = peak_det_likelihood(data_filtered_I, fs);
                    else  
                            [~, R_peaks_indexes] = peak_det_likelihood_long_recs(data_filtered_I, fs, 10); % 10-s segments
                    end

                    for j = 1:length(desired_leads)
                                          
                              lead_name = desired_leads{j};
                              data_channel = data_filtered(j, :);

                              % Delineate the beats and average the P, R and T amplitudes over them
                              position = ecg_delineate_lsim(data_channel, fs, R_peaks_indexes, flag_post_processing);
                              Length_data = length(data_channel);
                              [mean_amp, median_amp] = ecg_fiducials_avg_amp(data_channel, position, Length_data);

                              mean_amplitude(lead_name)  = mean_amp;
                              median_amplitude(lead_name) = median_amp;

                    end
                
                    % Axis formulas (degrees), with E and theta the magnitude and angle of the heart vector:
                    % 1 - atan2(aVF, I): I and aVF taken as an orthogonal pair of equal gain
                    % 2 - atan2(2*aVF, sqrt(3)*I): aVF = (sqrt(3)/2) E sin(theta), I = E cos(theta)
                    % 3 - atan2(2*II-I, sqrt(3)*I): 2*II - I = sqrt(3) E sin(theta) (Novosel et al.)
        
                    corrected_ratio_2 = 2/sqrt(3);
                    corrected_ratio_31 = 2;
                    corrected_ratio_32 = sqrt(3);
                    waves = ["P", "R", "T"];

                    % Axes from the mean amplitudes
                    for w = 1:length(waves)
        
                            wave = waves(w);
                            % Form 1
                            axis_mean.(wave).Form_1 = ecg_angles(mean_amplitude("aVF").(wave), mean_amplitude("I").(wave));
                            % Form 2
                            axis_mean.(wave).Form_2 = ecg_angles(corrected_ratio_2 * mean_amplitude("aVF").(wave), mean_amplitude("I").(wave));
                            % Form 3
                            axis_mean.(wave).Form_3 = ecg_angles(...
                                (corrected_ratio_31 * mean_amplitude("II").(wave) - mean_amplitude("I").(wave)), ...
                                 corrected_ratio_32 * mean_amplitude("I").(wave));
                    end
        
                    % Axes from the median amplitudes (robust to outlier beats)
                    for w = 1:length(waves)
                            
                            wave = waves(w);
                            % Form 1
                            axis_median.(wave).Form_1 = ecg_angles(median_amplitude("aVF").(wave), median_amplitude("I").(wave));
                            % Form 2
                            axis_median.(wave).Form_2 = ecg_angles(corrected_ratio_2 * median_amplitude("aVF").(wave), median_amplitude("I").(wave));
                            % Form 3
                            axis_median.(wave).Form_3 = ecg_angles(...
                                (corrected_ratio_31 * median_amplitude("II").(wave) - median_amplitude("I").(wave)), ...
                                 corrected_ratio_32 * median_amplitude("I").(wave));
                    end

                    % Feature order: T, P, R axes (Forms 1-3) from the mean, then from the median
                    feature_vec = [ ...
                            axis_mean.T.Form_1, axis_mean.T.Form_2, axis_mean.T.Form_3, ...
                            axis_mean.P.Form_1, axis_mean.P.Form_2, axis_mean.P.Form_3, ...
                            axis_mean.R.Form_1, axis_mean.R.Form_2, axis_mean.R.Form_3, ...
                            axis_median.T.Form_1, axis_median.T.Form_2, axis_median.T.Form_3, ...
                            axis_median.P.Form_1, axis_median.P.Form_2, axis_median.P.Form_3, ...
                            axis_median.R.Form_1, axis_median.R.Form_2, axis_median.R.Form_3 ...
                            ];
                    % Non-finite angles are reported as NaN; angles are rounded to whole degrees
                    feature_vec(~isfinite(feature_vec)) = NaN;
                    feature_vec = round(feature_vec); 
            
            else
                    feature_vec = NaN(1, 18); % the leads I, II and aVF are required
            end        
    catch ME
          % Any failure (e.g. too few beats to delineate) gives NaN features so batch runs continue

          fprintf('Error in ecg_angle_features: %s\n', ME.message);
          fprintf('  Identifier: %s\n', ME.identifier);
          for k = 1:numel(ME.stack)
                     fprintf('  at %s (line %d)\n', ME.stack(k).name, ME.stack(k).line);
          end
          feature_vec = NaN(1, 18);    
    end 

    % Feature names, units and descriptions (also returned with NaN features)
    feature_info.names = { ...
            "Taxis_mean.Form_1",    "Taxis_mean.Form_2",    "Taxis_mean.Form_3", ...
            "Paxis_mean.Form_1",    "Paxis_mean.Form_2",   "Paxis_mean.Form_3", ...
            "Raxis_mean.Form_1",    "Raxis_mean.Form_2",   "Raxis_mean.Form_3", ...
            "Taxis_median.Form_1",  "Taxis_median.Form_2", "Taxis_median.Form_3", ...
            "Paxis_median.Form_1", "Paxis_median.Form_2", "Paxis_median.Form_3", ...
            "Raxis_median.Form_1", "Raxis_median.Form_2", "Raxis_median.Form_3" ...
            };
    feature_info.units = repmat({"degree"}, 1, length(feature_vec));

    feature_info.description = { ...
    "T-axis using mean amplitude: atan2(aVF, I)", ...
    "T-axis using mean amplitude: atan2(2*aVF, sqrt(3)*I)", ...
    "T-axis using mean amplitude: atan2(2*II-I, sqrt(3)*I)", ...
    ...
    "P-axis using mean amplitude: atan2(aVF, I)", ...
    "P-axis using mean amplitude: atan2(2*aVF, sqrt(3)*I)", ...
    "P-axis using mean amplitude: atan2(2*II-I, sqrt(3)*I)", ...
    ...
    "R-axis using mean amplitude: atan2(aVF, I)", ...
    "R-axis using mean amplitude: atan2(2*aVF, sqrt(3)*I)", ...
    "R-axis using mean amplitude: atan2(2*II-I, sqrt(3)*I)", ...
    ...
    "T-axis using median amplitude: atan2(aVF, I)", ...
    "T-axis using median amplitude: atan2(2*aVF, sqrt(3)*I)", ...
    "T-axis using median amplitude: atan2(2*II-I, sqrt(3)*I)", ...
    ...
    "P-axis using median amplitude: atan2(aVF, I)", ...
    "P-axis using median amplitude: atan2(2*aVF, sqrt(3)*I)", ...
    "P-axis using median amplitude: atan2(2*II-I, sqrt(3)*I)", ...
    ...
    "R-axis using median amplitude: atan2(aVF, I)", ...
    "R-axis using median amplitude: atan2(2*aVF, sqrt(3)*I)", ...
    "R-axis using median amplitude: atan2(2*II-I, sqrt(3)*I)" ...
    };    

end
