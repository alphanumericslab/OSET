function [HR, peaks, HRPeriodSD] = HRCalculation2(x, f, fs, trim, wlen, averaging_method)
% HRCalculation2 - Deprecated: use hr_calculation instead. Check the options in hr_calculation
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('HRCalculation2 has been deprecated. Use hr_calculation instead. Check the options in hr_calculation');
peak_det_method = 'POWER-ENVELOPE';
params.trim = trim;
params.wlen = wlen;
[HR, peaks, HRPeriodSD] = hr_calculation(x, f, fs, peak_det_method, averaging_method, params);
