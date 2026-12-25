function varargout = calculate_ecg_angle(varargin)
% calculate_ecg_angle - Deprecated: use ecg_angles instead.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('calculate_ecg_angle has been deprecated. Use ecg_angles instead.');
[varargout{1:nargout}] = ecg_angles(varargin{:});
