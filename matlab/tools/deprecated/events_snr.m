function varargout = events_snr(varargin)
% events_snr - Deprecated: use event_snr instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('events_snr has been deprecated. Use event_snr instead.');
[varargout{1:nargout}] = event_snr(varargin{:});
