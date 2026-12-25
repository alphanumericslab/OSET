function [peaks, mn, r] = PeakDetection3(x, fs, h, th, fmax)
% PeakDetection3 - Deprecated: use peak_det_matched_filter instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('PeakDetection3 has been deprecated. Use peak_det_matched_filter instead.');
[peaks, mn, r] = peak_det_matched_filter(x, fs, h, th, fmax);
