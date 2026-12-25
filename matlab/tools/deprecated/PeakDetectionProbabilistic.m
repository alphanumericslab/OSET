function [peaks, peak_indexes, qrs_likelihood] = PeakDetectionProbabilistic(signal, fs, varargin)
% PeakDetectionProbabilistic - Deprecated: use peak_det_likelihood instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('PeakDetectionProbabilistic has been deprecated. Use peak_det_likelihood instead.');
[peaks, peak_indexes, ~, qrs_likelihood] = peak_det_likelihood(signal, fs, varargin{:});
