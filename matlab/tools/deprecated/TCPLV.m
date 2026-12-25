function varargout = TCPLV(varargin)
% TCPLV - Deprecated: use tc_plv instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('TCPLV has been deprecated. Use tc_plv instead.');
[varargout{1:nargout}] = tc_plv(varargin{:});
