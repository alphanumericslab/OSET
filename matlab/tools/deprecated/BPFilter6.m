function y = BPFilter6(x, fc, bw, factor)
% BPFilter6 - Deprecated: use bp_filter_complex_equiripple instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('BPFilter6 has been deprecated. Use bp_filter_complex_equiripple instead.');
y = bp_filter_complex_equiripple(x, fc, bw, factor);
