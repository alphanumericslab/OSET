function [peaks, peak_indexes] = PeakDetection6(x,ff,th,varargin)
% PeakDetection6 - Deprecated: use peak_det_amp_threshold instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('PeakDetection6 has been deprecated. Use peak_det_amp_threshold instead.');
[peaks, peak_indexes] = peak_det_amp_threshold(x, ff, th, varargin{:});
