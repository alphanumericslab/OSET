function [interpeaks, ref_to_out_lag] = IntermediatePeakDetection(x, peaks, wlen, n_peaks, varargin)
% IntermediatePeakDetection - Deprecated: use peak_det_intermed instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('IntermediatePeakDetection has been deprecated. Use peak_det_intermed instead.');
[interpeaks, ref_to_out_lag] = peak_det_intermed(x, peaks, wlen, n_peaks, varargin{:});
