function [ECG_mean, ECG_median, ECG_cov, ECG_mean_robust, ECG_median_robust, stacked_beats, beats_sqi] = TimeDomainECGFeatures(data, peaks, params)
% TimeDomainECGFeatures - Deprecated: use ecg_features_time_domain instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('TimeDomainECGFeatures has been deprecated. Use ecg_features_time_domain instead.');
[ECG_mean, ECG_median, ECG_cov, ECG_mean_robust, ECG_median_robust, stacked_beats, beats_sqi] = ecg_features_time_domain(data, peaks, params);
