function varargout = qtParamsGausFit_cl(ecg, varargin)
% qtParamsGausFit_cl - Deprecated: use qt_params_gaus_fit_cl instead.
%   The ECG of qtParamsGausFit_cl is samples x channels; qt_params_gaus_fit_cl takes channels x samples.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('qtParamsGausFit_cl has been deprecated. Use qt_params_gaus_fit_cl instead.');
if ~isvector(ecg)
    ecg = ecg.'; % samples x channels -> channels x samples
end
[varargout{1:max(nargout, 1)}] = qt_params_gaus_fit_cl(ecg, varargin{:});
