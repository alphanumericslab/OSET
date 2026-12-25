function [ECGmean, ECGsd] = ECGBeatVariance2(x, peaks, wlen)
% ECGBeatVariance2 - Deprecated: use avg_beat_calculator instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ECGBeatVariance2 has been deprecated. Use avg_beat_calculator instead.');
offset_method = 'peak';
[ECGmean, ECGsd] = avg_beat_calculator(x, peaks, wlen, offset_method);
