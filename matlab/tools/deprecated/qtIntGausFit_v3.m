function qt_int = qtIntGausFit_v3(ecg, fs, varargin)
% qtIntGausFit_v3 - Deprecated: use qt_int_gaus_fit instead.
%
%   Calls qt_int_gaus_fit(ecg, fs, 'knots', ...) with the remaining inputs
%   (rpeaks, betaQ, betaT) unchanged.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('qtIntGausFit_v3 has been deprecated. Use qt_int_gaus_fit instead.');
qt_int = qt_int_gaus_fit(ecg, fs, 'knots', varargin{:});
