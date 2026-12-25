function [y,W,A] = SCA(x, fl, fu)
% SCA - Deprecated: use sca_dft instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('SCA has been deprecated. Use sca_dft instead.');
[y, W, A] = sca_dft(x, fl, fu);
