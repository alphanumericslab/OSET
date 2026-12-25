function [ECGmean, ECGsd] = ECGBeatVariance(x, peaks, wlen)
% ECGBeatVariance - Deprecated: use avg_beat_calculator instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ECGBeatVariance has been deprecated. Use avg_beat_calculator instead.');
[ECGmean, ECGsd] = avg_beat_calculator(x, peaks, wlen);
