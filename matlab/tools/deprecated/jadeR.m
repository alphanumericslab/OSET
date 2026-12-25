function varargout = jadeR(varargin)
% jadeR - Deprecated: use jade_r instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('jadeR has been deprecated. Use jade_r instead.');
[varargout{1:nargout}] = jade_r(varargin{:});
