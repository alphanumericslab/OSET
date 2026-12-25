function varargout = PLV_RawSig(varargin)
% PLV_RawSig - Deprecated: use plv_raw_sig instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('PLV_RawSig has been deprecated. Use plv_raw_sig instead.');
[varargout{1:nargout}] = plv_raw_sig(varargin{:});
