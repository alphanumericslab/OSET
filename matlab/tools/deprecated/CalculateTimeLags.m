function [T0, T1] = CalculateTimeLags(peaks, phase)
% CalculateTimeLags - Deprecated: use calculate_time_lags instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('CalculateTimeLags has been deprecated. Use calculate_time_lags instead.');
[T0, T1] = calculate_time_lags(peaks, phase);
