function [HR, peaks, HRPeriodSD] = HRCalculation4(x, f, fs, trim, wlen, averaging_method)
% HRCalculation4 - Deprecated: use hr_calculation instead. Check the options in hr_calculation
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('HRCalculation4 has been deprecated. Use hr_calculation instead. Check the options in hr_calculation');
peak_det_method = 'LOCAL-PEAKS-REFINED';
params.trim = trim;
params.wlen = wlen;
[HR, peaks, HRPeriodSD] = hr_calculation(x, f, fs, peak_det_method, averaging_method, params);
