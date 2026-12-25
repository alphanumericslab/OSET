function [e,n] = AdaptiveFilter(x, delay, taps, mu)
% AdaptiveFilter - Deprecated: use adaptive_filter_lms instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('AdaptiveFilter has been deprecated. Use adaptive_filter_lms instead.');
[e, n] = adaptive_filter_lms(x, delay, taps, mu);
