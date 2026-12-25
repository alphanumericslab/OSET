function [s, W, A, B, C] = MultichannelNotchFilter(x, fc, Q, fs)
% MultichannelNotchFilter - Deprecated: use notch_filter_sca instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('MultichannelNotchFilter has been deprecated. Use notch_filter_sca instead.');
[s, W, A, B, C] = notch_filter_sca(x, fc, Q, fs);
