function y = BPFilterComplex(x, w0, N)
% BPFilterComplex - Deprecated: use bp_filter_complex_ma_fixed_tap instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('BPFilterComplex has been deprecated. Use bp_filter_complex_ma_fixed_tap instead.');
y = bp_filter_complex_ma_fixed_tap(x, w0, N);
