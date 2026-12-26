function data_filtered = preprocess_for_ecg_angle_features(data, fs, low_pass_fre, high_pass_fre, median_window_coff, mean_window_coff)
% preprocess_for_ecg_angle_features - ECG preprocessing for the electrical axis (angle) features.
%
%   Each lead is processed independently in four steps:
%     1. NaN samples are replaced by the median of the lead, so that the
%        filters can run on gaps;
%     2. the baseline wander is estimated by a centered moving median (robust
%        to the QRS complexes) smoothed by a centered moving mean, and
%        subtracted;
%     3. a zero-phase first-order lowpass filter with cut-off low_pass_fre
%        is applied and its output subtracted: a highpass step that removes
%        the residual drift;
%     4. a zero-phase first-order lowpass filter with cut-off high_pass_fre
%        removes the high-frequency noise.
%   Steps 3 and 4 form a zero-phase band-pass filter with the band
%   [low_pass_fre, high_pass_fre] Hz (lp_filter_zero_phase), which keeps
%   the wave timing needed by the angle features.
%
% Syntax:
%   data_filtered = preprocess_for_ecg_angle_features(data, fs, low_pass_fre, high_pass_fre, ...
%       median_window_coff, mean_window_coff)
%
% Inputs:
%   data: Raw ECG, leads x samples (any amplitude unit).
%   fs: Sampling frequency (Hz).
%   low_pass_fre, high_pass_fre: Lower and upper band edges of the bandpass
%       (Hz), i.e. its highpass and lowpass cut-off frequencies; both below
%       fs/2 (error preprocess_for_ecg_angle_features:nyquist otherwise).
%   median_window_coff, mean_window_coff: Half-lengths (s) of the centered
%       moving median and moving mean windows of the baseline estimate (each
%       window spans 2*round(coff*fs) + 1 samples).
%
% Outputs:
%   data_filtered: Preprocessed ECG, same size and units as data.
%
% Requirements:
%   Signal Processing Toolbox (via lp_filter_zero_phase)
%
% Example:
%   % Preprocessing of extract_ecg_features_multileads (0.5-40 Hz band)
%   y = preprocess_for_ecg_angle_features(data, fs, 0.5, 40, 0.3, 0.15);
%
% Revision History:
%   2026: First release (ECG feature extraction)
%   2026 (v5.1.0): A band edge at or above the Nyquist frequency fs/2 is an
%       error that names it (between fs/2 and fs the filter ran with an
%       aliased cut-off and a warning only)
%
% Authors:
%   Seyedeh Somayyeh Mousavi and Reza Sameni, 2026
%   Emory University, Georgia, USA
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

    % The band edges must lie below the Nyquist frequency
    names = {'low_pass_fre', 'high_pass_fre'};
    values = [low_pass_fre, high_pass_fre];
    for k = 1 : numel(values)
        if ~(values(k) < fs/2)
            error('preprocess_for_ecg_angle_features:nyquist', ...
                '%s = %g Hz must be below the Nyquist frequency fs/2 = %g Hz: give a lower %s for a record sampled at %g Hz', ...
                names{k}, values(k), fs/2, names{k}, fs);
        end
    end

    data_filtered = zeros(size(data));
    n_channels = size(data, 1);
    % Preprocessing
    for c = 1:n_channels

                    ecg_raw = data(c,:);
                    
                    % Fill the NaN samples with the lead median so that the filters can run
                    ecg_raw(isnan(ecg_raw)) = median(ecg_raw,'omitnan');

                    % Baseline: moving median (robust to the QRS) then moving mean, half-windows round(coff*fs)
                    ecg_raw1 = ecg_raw - (movmean(movmedian(ecg_raw(:),[round(median_window_coff*fs),round(median_window_coff*fs)]),[round(mean_window_coff*fs),round(mean_window_coff*fs)]))';

                    % Band-pass: subtracting a lowpass output at low_pass_fre is the highpass step; the second
                    % lowpass at high_pass_fre removes the high-frequency noise (both zero-phase)
                    ecg_raw2 = ecg_raw1 - lp_filter_zero_phase(ecg_raw1, low_pass_fre / fs);
                    ecg_raw3 = lp_filter_zero_phase(ecg_raw2, high_pass_fre / fs);

                    data_filtered(c,:) = ecg_raw3;
    end
        
end
