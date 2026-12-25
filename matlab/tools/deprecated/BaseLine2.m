function [b2, b1] = BaseLine2(x, L1, L2, approach)
% BaseLine2 - Deprecated: use baseline_sliding_window_twice instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('BaseLine2 has been deprecated. Use baseline_sliding_window_twice instead.');
[b2, b1] = baseline_sliding_window_twice(x, L1, L2, approach);
