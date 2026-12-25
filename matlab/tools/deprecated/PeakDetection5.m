function [peaks, peak_indexes] = PeakDetection5(x, ff, varargin)
% PeakDetection5 - Deprecated: use peak_det_simple instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('PeakDetection5 has been deprecated. Use peak_det_simple instead.');

if nargin > 2 && ~isempty(varargin{1})
    flag = varargin{1};
else
    flag = abs(max(x)) > abs(min(x));
end    

omit_close_peaks = 0;
[peaks, peak_indexes] = peak_det_simple(x, ff, flag, omit_close_peaks);
