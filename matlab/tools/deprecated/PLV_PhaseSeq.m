function varargout = PLV_PhaseSeq(varargin)
% PLV_PhaseSeq - Deprecated: use plv_phase_seq instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('PLV_PhaseSeq has been deprecated. Use plv_phase_seq instead.');
[varargout{1:nargout}] = plv_phase_seq(varargin{:});
