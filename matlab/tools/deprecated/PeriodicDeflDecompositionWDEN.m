function varargout = PeriodicDeflDecompositionWDEN(varargin)
% PeriodicDeflDecompositionWDEN - Deprecated: use deflation_pica_den_wden instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('PeriodicDeflDecompositionWDEN has been deprecated. Use deflation_pica_den_wden instead.');
[varargout{1:nargout}] = deflation_pica_den_wden(varargin{:});
