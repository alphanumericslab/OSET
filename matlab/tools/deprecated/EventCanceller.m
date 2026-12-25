function varargout = EventCanceller(varargin)
% EventCanceller - Deprecated: use event_canceller instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('EventCanceller has been deprecated. Use event_canceller instead.');
[varargout{1:nargout}] = event_canceller(varargin{:});
