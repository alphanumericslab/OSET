function varargout = MFPeakDetector(varargin)
% MFPeakDetector - Deprecated: use peak_det_matched_filter_segment instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('MFPeakDetector has been deprecated. Use peak_det_matched_filter_segment instead.');
[varargout{1:nargout}] = peak_det_matched_filter_segment(varargin{:});
