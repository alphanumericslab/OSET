function [e, n] = AdaptiveFilterMultipleDelay(x, mindelay, maxdelay, taps, mu)
% AdaptiveFilterMultipleDelay - Deprecated: use adaptive_filter_lms_multi_lag instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('AdaptiveFilterMultipleDelay has been deprecated. Use adaptive_filter_lms_multi_lag instead.');
[e, n] = adaptive_filter_lms_multi_lag(x, mindelay, maxdelay, taps, mu);
