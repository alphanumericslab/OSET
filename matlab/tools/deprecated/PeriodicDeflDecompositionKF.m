function varargout = PeriodicDeflDecompositionKF(x, Itr, peaks, bins, f0, fs, varargin)
% PeriodicDeflDecompositionKF - Deprecated: use deflation_pica_den_kf instead.
%
%   PeriodicDeflDecompositionKF(x, Itr, peaks, bins, f0, fs) and
%   PeriodicDeflDecompositionKF(x, Itr, peaks, bins, f0, fs, fitter) keep the
%   legacy windows of the extended Kalman smoother: 0.5 s of innovation
%   monitoring and 0.5 s of observation covariance adaptation.
%
% Revision History:
%   2026: Passes the legacy windows (0.5 s and 0.5 s) that
%       deflation_pica_den_kf requires (innov_wlen_s, r_adapt_wlen_s).
%   2026: Calls deflation_pica_den_kf (periodic_deflation_kf renamed).
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('PeriodicDeflDecompositionKF has been deprecated. Use deflation_pica_den_kf instead.');
fitter = [];
if ~isempty(varargin)
    fitter = varargin{1};
end
[varargout{1:nargout}] = deflation_pica_den_kf(x, Itr, peaks, bins, f0, fs, fitter, 0.5, 0.5);
