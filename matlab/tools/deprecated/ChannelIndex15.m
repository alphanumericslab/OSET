function varargout = ChannelIndex15(varargin)
% ChannelIndex15 - Deprecated: use sqi_envelope_periodicity instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ChannelIndex15 has been deprecated. Use sqi_envelope_periodicity instead.');
[varargout{1:nargout}] = sqi_envelope_periodicity(varargin{1 : min(5, end)}); % the unused th input dropped
