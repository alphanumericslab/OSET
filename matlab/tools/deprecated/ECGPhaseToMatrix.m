function varargout = ECGPhaseToMatrix(varargin)
% ECGPhaseToMatrix - Deprecated: use ecg_phase_to_matrix instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ECGPhaseToMatrix has been deprecated. Use ecg_phase_to_matrix instead.');
[varargout{1:nargout}] = ecg_phase_to_matrix(varargin{:});
