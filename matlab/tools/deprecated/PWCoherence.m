function varargout = PWCoherence(varargin)
% PWCoherence - Deprecated: use pw_coherence instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('PWCoherence has been deprecated. Use pw_coherence instead.');
[varargout{1:nargout}] = pw_coherence(varargin{:});
