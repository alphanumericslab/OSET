function [QT_ML, QT_BYS] = QT_analysis_GaussianFit(ecg, varargin)
% QT_analysis_GaussianFit - Deprecated: use qt_analysis_gaussian_fit instead.
%   The ECG of QT_analysis_GaussianFit is samples x channels; qt_analysis_gaussian_fit takes channels x samples.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('QT_analysis_GaussianFit has been deprecated. Use qt_analysis_gaussian_fit instead.');
if ~isvector(ecg)
    ecg = ecg.'; % samples x channels -> channels x samples
end
[QT_ML, QT_BYS] = qt_analysis_gaussian_fit(ecg, varargin{:});
