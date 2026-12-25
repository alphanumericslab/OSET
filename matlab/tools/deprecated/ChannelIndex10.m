function varargout = ChannelIndex10(varargin)
% ChannelIndex10 - Deprecated: use sqi_matched_filter_rr_regularity instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ChannelIndex10 has been deprecated. Use sqi_matched_filter_rr_regularity instead.');
[varargout{1:nargout}] = sqi_matched_filter_rr_regularity(varargin{:});
