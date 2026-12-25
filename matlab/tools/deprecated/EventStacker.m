function [stacked_events, num_non_zeros] = EventStacker(signal, event_indexes, event_width, varargin)
% EventStacker - Deprecated: use event_stacker instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('EventStacker has been deprecated. Use event_stacker instead.');
[stacked_events, num_non_zeros] = event_stacker(signal, event_indexes, event_width, varargin{:});
