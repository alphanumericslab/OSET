function [peaks, peak_indexes] = PeakDetectionAdaptiveHR(x, ff, fs, varargin)
% PeakDetectionAdaptiveHR - Deprecated: use peak_det_adaptive_hr instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('PeakDetectionAdaptiveHR has been deprecated. Use peak_det_adaptive_hr instead.');
[peaks, peak_indexes] = peak_det_adaptive_hr(x, ff, fs, varargin{:});
