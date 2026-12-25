function [y, W, A] = SCA2(x, f0, bw, order)
% SCA2 - Deprecated: use sca_ma instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('SCA2 has been deprecated. Use sca_ma instead.');
[y, W, A] = sca_ma(x, f0, bw, order);
