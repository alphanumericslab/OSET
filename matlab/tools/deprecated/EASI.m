function [y, B, conv] = EASI(x, nsou, lambda, nlintype)
% EASI - Deprecated: use easi instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('EASI has been deprecated. Use easi instead.');
[y, B, conv] = easi(x, nsou, lambda, nlintype);
