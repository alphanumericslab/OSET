function y = BPFilter2(x, fl, fu, N)
% BPFilter2 - Deprecated: use bp_filter_dft_varlen instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('BPFilter2 has been deprecated. Use bp_filter_dft_varlen instead.');
y = bp_filter_dft_varlen(x, fl, fu, N);
