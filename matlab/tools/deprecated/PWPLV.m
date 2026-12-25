function varargout = PWPLV(varargin)
% PWPLV - Deprecated: use pw_plv instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('PWPLV has been deprecated. Use pw_plv instead.');
[varargout{1:nargout}] = pw_plv(varargin{:});
