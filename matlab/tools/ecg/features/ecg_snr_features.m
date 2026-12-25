function [feature_vec, feature_info, mean_beat] = ecg_snr_features(data, R_peaks_indexes, increasing_beat_length, Pre_Rpeak_segment, Post_Rpeak_segment)
% ecg_snr_features - Beat signal-to-noise ratio (SNR) features of a single-lead ECG.
%
%   Measures how reproducible the beat morphology is. The beats are cut
%   around the R-peaks with a window adapted to the heart rate and stacked
%   (event_snr, event_stacker). Each beat is compared with a robust
%   weighted mean and median template of all beats (robust_weighted_average):
%   the SNR of a beat is 10 log10 of the variance of the template over the
%   variance of the beat-minus-template residual. The features are the
%   median of the per-beat SNRs against the median template and the mean
%   of the per-beat SNRs against the mean template (non-finite SNRs are
%   ignored). A clean, stable recording gives high SNRs; noise, artifacts
%   and beat-to-beat morphology changes lower them.
%
%   Beat window: L = round(increasing_beat_length x median RR) samples,
%   made odd, split into ceil(Pre_Rpeak_segment x L) samples before and
%   ceil(Post_Rpeak_segment x L) samples after the R-peak.
%
% Syntax:
%   [feature_vec, feature_info, mean_beat] = ecg_snr_features(data, R_peaks_indexes, ...
%       increasing_beat_length, Pre_Rpeak_segment, Post_Rpeak_segment)
%
% Inputs:
%   data: Single-lead ECG (vector, microvolts).
%   R_peaks_indexes: R-peak sample indexes (1-based), at least two.
%   increasing_beat_length: Beat length as a multiple of the median RR
%       interval (e.g. 1.2 to cover a whole beat).
%   Pre_Rpeak_segment, Post_Rpeak_segment: Fractions of the beat length
%       before and after the R-peak (e.g. 0.3 and 0.7).
%
% Outputs:
%   feature_vec: [median SNR, mean SNR] (dB), 1 x 2, rounded to 3
%       decimals; infinite values are set to NaN.
%   feature_info: Structure with the fields names, units and description
%       (cell arrays of 2 strings).
%   mean_beat: Robust weighted mean beat (row vector of
%       ceil(Pre_Rpeak_segment x L) + ceil(Post_Rpeak_segment x L) + 1
%       samples).
%   When the SNR cannot be computed (an error in the beat stacking or the
%   SNR), feature_vec is [NaN, NaN] and mean_beat is a NaN row vector of the
%   same length as on success, or empty when L is unknown (fewer than two
%   R-peaks).
%
% Example:
%   % Beat SNR of lead II at 500 Hz: beats of 1.2 RR, 30% before the R-peak
%   [feature_vec, feature_info, mean_beat] = ecg_snr_features(ecg_uv(2, :), r_peaks, 1.2, 0.3, 0.7);
%
% Revision History:
%   2026: First release (ECG feature extraction)
%   2026: NaN features and an empty mean beat when the beat length is
%       unknown (fewer than two R-peaks), which raised an error
%   2026: The NaN mean beat of the failure path has the length of a
%       computed one (ceil(Pre_Rpeak_segment*L) + ceil(Post_Rpeak_segment*L)
%       + 1 samples; it had L samples)
%
% Authors:
%   Seyedeh Somayyeh Mousavi, Sajjad Karimi and Reza Sameni, 2026
%   Emory University, Georgia, USA
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

    beat_length = NaN; % known once the RR intervals are available (for the catch block)
    try 
            % Beat length from the median RR interval, made odd so the
            % window has a centre sample
            beat_length = round(increasing_beat_length * median(diff(R_peaks_indexes)));
                
            if mod(beat_length, 2) == 0
                 beat_length = beat_length + 1;
            end
                
            % Samples before and after the R-peak
            beat_length_modified = ceil([Pre_Rpeak_segment*beat_length, Post_Rpeak_segment*beat_length]);
                
            % Per-beat SNRs (dB) against the median and mean templates
            [snr_median, snr_mean, mean_beat] = event_snr(data, R_peaks_indexes, beat_length_modified);
                
            % Median and mean over the beats, ignoring non-finite SNRs
            snr_median = snr_median(isfinite(snr_median));
            snr_mean = snr_mean(isfinite(snr_mean));
            snr_features.median = median(snr_median, 'omitnan');
            snr_features.mean = mean(snr_mean, 'omitnan');
                
            feature_vec = [snr_features.median, snr_features.mean];
            feature_vec = round(feature_vec, 3);
            % Convert Inf to NaN
            feature_vec(isinf(feature_vec)) = NaN;

    catch

            % SNR not computable: NaN features; a NaN beat of the length of
            % a computed mean beat when the beat length is known
            feature_vec = [NaN, NaN];
            if isfinite(beat_length) && beat_length >= 1
                mean_beat = nan(1, sum(ceil([Pre_Rpeak_segment, Post_Rpeak_segment]*beat_length)) + 1);
            else
                mean_beat = []; % no beat length (e.g. fewer than two R-peaks)
            end

    end

    % Names, units and descriptions of the two features
    feature_info.names = {"snr_median", "snr_mean"};
    feature_info.units = {"dB", "dB"};
    feature_info.description = {"Median beat SNR", "Mean beat SNR"};

end
