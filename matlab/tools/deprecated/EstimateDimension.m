function [lambda, AIC, MDL, NEW, ENSTh, ENS, fhand] = EstimateDimension(x, noisevar, varargin)
% EstimateDimension - Deprecated: use dimension_estimation instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('EstimateDimension has been deprecated. Use dimension_estimation instead.');
[lambda, AIC, MDL, NEW, ENSTh, ENS, fhand] = dimension_estimation(x, noisevar, varargin{:}); % flagplot is optional
