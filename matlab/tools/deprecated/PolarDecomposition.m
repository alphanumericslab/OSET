function [Q, P] = PolarDecomposition(A, varargin)
% PolarDecomposition - Deprecated: use polar_decomposition instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('PolarDecomposition has been deprecated. Use polar_decomposition instead.');
[Q, P] = polar_decomposition(A, varargin{:});
