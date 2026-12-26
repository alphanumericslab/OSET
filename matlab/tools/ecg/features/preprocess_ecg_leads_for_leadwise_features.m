function data_filtered = preprocess_ecg_leads_for_leadwise_features(data, fs, f_notch, Q_factor, low_pass_fre, high_pass_fre, median_window_coff, mean_window_coff)
% preprocess_ecg_leads_for_leadwise_features - ECG preprocessing for the lead-wise features.
%
%   Each lead is cleaned in four steps before the lead-wise feature
%   extraction (e.g. 12-lead ECG at fs = 500 Hz):
%   1) NaN samples are replaced by the median of the lead, so that the
%      filters can run over gaps;
%   2) the powerline is removed by a second-order IIR notch at f_notch with
%      bandwidth f_notch/Q_factor, applied forward-backward (zero phase);
%   3) the baseline wander, estimated by a centered moving median (robust to
%      the QRS complexes) smoothed by a centered moving mean, is subtracted;
%   4) the residual is band-limited by zero-phase lowpass filters: the
%      output of a lowpass at low_pass_fre is subtracted (highpass step),
%      then a lowpass at high_pass_fre is applied.
%
% Syntax:
%   data_filtered = preprocess_ecg_leads_for_leadwise_features(data, fs, f_notch, Q_factor, ...
%       low_pass_fre, high_pass_fre, median_window_coff, mean_window_coff)
%
% Inputs:
%   data: Raw ECG (leads x samples; a single lead is a row vector; any
%       amplitude unit).
%   fs: Sampling frequency (Hz).
%   f_notch: Powerline frequency (Hz), below fs/2.
%   Q_factor: Quality factor of the notch filter.
%   low_pass_fre, high_pass_fre: Lower and upper band edges of the bandpass
%       (Hz), i.e. its highpass and lowpass cut-off frequencies; both below
%       fs/2. A frequency at or above fs/2 is the error
%       preprocess_ecg_leads_for_leadwise_features:nyquist.
%   median_window_coff, mean_window_coff: Half-lengths (s) of the centered
%       moving median and moving mean windows of the baseline estimate (each
%       window spans 2*round(coff*fs) + 1 samples).
%
% Outputs:
%   data_filtered: Preprocessed ECG (same size and units as data).
%
% Requirements:
%   Signal Processing Toolbox (filtfilt; via lp_filter_zero_phase)
%   DSP System Toolbox (iirnotch)
%
% Revision History:
%   2026: First release (ECG feature extraction)
%   2026: Help corrected: NaN filling (median, not interpolation), window half-lengths and
%       band edges
%   2026 (v5.1.0): A notch frequency or band edge at or above the Nyquist
%       frequency fs/2 is an error that names it (iirnotch stopped with its own
%       message, and a band edge between fs/2 and fs ran with an aliased
%       cut-off)
%
% Authors:
%   Seyedeh Somayyeh Mousavi and Reza Sameni, 2026
%   Emory University, Georgia, USA
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

    n_channels = size(data, 1);

    % The notch frequency and the band edges must lie below the Nyquist frequency
    names = {'f_notch', 'low_pass_fre', 'high_pass_fre'};
    values = [f_notch, low_pass_fre, high_pass_fre];
    for k = 1 : numel(values)
        if ~(values(k) < fs/2)
            error('preprocess_ecg_leads_for_leadwise_features:nyquist', ...
                '%s = %g Hz must be below the Nyquist frequency fs/2 = %g Hz: give a lower %s for a record sampled at %g Hz', ...
                names{k}, values(k), fs/2, names{k}, fs);
        end
    end

    % Notch at f_notch (normalized by the Nyquist frequency), -3 dB bandwidth f_notch/Q
    W0 = f_notch / (fs/2);
    [b, a] = iirnotch(W0, W0 / Q_factor);

    data_filtered = zeros(size(data));

    for c = 1:n_channels
        ecg_raw = data(c,:);

        % Fill NaN samples with the lead median so that the filters run over gaps
        ecg_raw(isnan(ecg_raw)) = median(ecg_raw,'omitnan');

        % Zero-phase powerline notch
        ecg_raw1 = filtfilt(b, a, ecg_raw);

        % Baseline: centered moving median (robust to the QRS) smoothed by a centered
        % moving mean; half-lengths round(coff*fs) samples
        ecg_raw2 = ecg_raw1 - (movmean(movmedian(ecg_raw1(:),[round(median_window_coff*fs),round(median_window_coff*fs)]),[round(mean_window_coff*fs),round(mean_window_coff*fs)]))';

        % Zero-phase band limitation: subtracting a lowpass at low_pass_fre gives the
        % highpass step, then a lowpass at high_pass_fre removes high-frequency noise
        ecg_raw3 = ecg_raw2 - lp_filter_zero_phase(ecg_raw2, low_pass_fre / fs);
        ecg_raw4 = lp_filter_zero_phase(ecg_raw3, high_pass_fre / fs);

        data_filtered(c,:) = ecg_raw4;
    end
end
