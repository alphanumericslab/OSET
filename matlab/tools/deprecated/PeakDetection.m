function [peaks, peak_indexes] = PeakDetection(x, ff, varargin)
% PeakDetection - Deprecated: use peak_det_local_search instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('PeakDetection has been deprecated. Use peak_det_local_search instead.');
[peaks, peak_indexes] = peak_det_local_search(x, ff, varargin{:});
