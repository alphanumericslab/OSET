function [ECG_mean, ECG_median, ECG_cov, ECG_mean_robust, ECG_median_robust, stacked_beats_all_channels, beats_sqi] = PhaseDomainECGFeatures(data, peaks, params)
% PhaseDomainECGFeatures - Deprecated: use ecg_features_phase_domain instead.
%
%   PhaseDomainECGFeatures(data, peaks, params) keeps the legacy beats_sqi:
%   the squared correlation coefficient of each beat with the average beat.
%
% Revision History:
%   2026: Squares beats_sqi, which ecg_features_phase_domain now returns as the
%       absolute correlation coefficient (matlab_issues item 84).
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('PhaseDomainECGFeatures has been deprecated. Use ecg_features_phase_domain instead.');
[ECG_mean, ECG_median, ECG_cov, ECG_mean_robust, ECG_median_robust, stacked_beats_all_channels, beats_sqi] = ecg_features_phase_domain(data, peaks, params);
beats_sqi = beats_sqi.^2; % legacy definition: squared correlation coefficient
