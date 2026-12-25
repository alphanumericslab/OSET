function varargout = EKSmoother(Y, X0, P0, Q, R0, Wmean, Vmean, Inits, VarWinlen1, tau, gamma, VarWinlen2, varargin)
% EKSmoother - Deprecated: use ecg_den_ekf_smoother instead.
%
%   EKSmoother(Y, X0, P0, Q, R0, Wmean, Vmean, Inits, VarWinlen1, tau, gamma, VarWinlen2, flag)
%   keeps the legacy arguments: the innovation monitoring (VarWinlen1) and
%   observation covariance adaptation (VarWinlen2) windows in samples.
%
% Revision History:
%   2026: Converts the legacy windows in samples to the seconds that
%       ecg_den_ekf_smoother requires (innov_wlen_s, r_adapt_wlen_s), with
%       fs = Inits(end); the windows in samples are unchanged.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('EKSmoother has been deprecated. Use ecg_den_ekf_smoother instead.');
fs = Inits(end);
innov_wlen_s = max(VarWinlen1 - 0.5, 0)/fs; % ceil(innov_wlen_s*fs) in ecg_den_ekf_smoother gives back VarWinlen1 samples, free of rounding
r_adapt_wlen_s = max(VarWinlen2 - 0.5, 0)/fs; % same for VarWinlen2
[varargout{1:nargout}] = ecg_den_ekf_smoother(Y, X0, P0, Q, R0, Wmean, Vmean, Inits, innov_wlen_s, tau, gamma, r_adapt_wlen_s, varargin{:});
