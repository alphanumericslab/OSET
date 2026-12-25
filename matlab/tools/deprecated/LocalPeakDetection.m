function varargout = LocalPeakDetection(varargin)
% LocalPeakDetection - Deprecated: use peak_det_top_local_maxima instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('LocalPeakDetection has been deprecated. Use peak_det_top_local_maxima instead.');
[varargout{1:nargout}] = peak_det_top_local_maxima(varargin{:});
