function varargout = qtParamsGausFit(ecg, varargin)
% qtParamsGausFit - Deprecated: use qt_params_gaus_fit instead.
%   The ECG of qtParamsGausFit is samples x channels; qt_params_gaus_fit takes channels x samples.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('qtParamsGausFit has been deprecated. Use qt_params_gaus_fit instead.');
if ~isvector(ecg)
    ecg = ecg.'; % samples x channels -> channels x samples
end
[varargout{1:max(nargout, 1)}] = qt_params_gaus_fit(ecg, varargin{:});
