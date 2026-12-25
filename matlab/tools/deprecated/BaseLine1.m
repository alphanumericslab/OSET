function b = BaseLine1(x, L, approach)
% BaseLine1 - Deprecated: use baseline_sliding_window instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('BaseLine1 has been deprecated. Use baseline_sliding_window instead.');
b = baseline_sliding_window(x, L, approach);
