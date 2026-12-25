function varargout = ECGSmoothnessPriorsDenoiserKF(varargin)
% ECGSmoothnessPriorsDenoiserKF - Deprecated: use ecg_den_smoothness_priors_kf instead.
%
%   ECGSmoothnessPriorsDenoiserKF(x, order, R, Q, gamma, Qadapt, wlen) keeps
%   the legacy initial values: state [x(1); 0; ...] and covariance
%   100*B*Q*B'.
%
% Revision History:
%   2026: Passes the legacy initial state and covariance (X0, P0), whose
%       defaults in ecg_den_smoothness_priors_kf changed.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('ECGSmoothnessPriorsDenoiserKF has been deprecated. Use ecg_den_smoothness_priors_kf instead.');
for k = numel(varargin) + 1 : 9
    varargin{k} = [];
end
% Legacy initial values (the original code), unless given
x = varargin{1};
order = varargin{2};
if isempty(order), order = 2; end
Q = varargin{4};
B = [zeros(order - 1, 1); 1];
if isempty(varargin{8})
    varargin{8} = [x(1); zeros(order - 1, 1)];
end
if isempty(varargin{9})
    varargin{9} = 100*(B*Q*B');
end
[varargout{1:nargout}] = ecg_den_smoothness_priors_kf(varargin{:});
