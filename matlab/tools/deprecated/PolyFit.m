function [y, p] = PolyFit(x, fs, N, varargin)
% PolyFit - Deprecated: use polynomial_fit instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('PolyFit has been deprecated. Use polynomial_fit instead.');
[y, p] = polynomial_fit(x, fs, N, varargin{:});
