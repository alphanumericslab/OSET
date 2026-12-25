function varargout = KalmanSmoother(x, b, a, varargin)
% KalmanSmoother - Deprecated: use tf_filter_kalman instead.
%
%   KalmanSmoother(x, b, a, Q, R, gamma, VarWinlen, mode) keeps the legacy
%   default window, max(1, round(length(x)/10)) samples, and the legacy
%   initial state [x(1); 0; ...] and covariance 2*Q*diag([1, 0.01, ...]).
%
% Revision History:
%   2026: Passes the legacy default window (max(1, round(length(x)/10))
%       samples) that tf_filter_kalman requires (innov_wlen).
%   2026: Passes the legacy initial state X0 = [x(1); 0; ...] and
%       covariance P0 = 2*Q*diag([1, 0.01, ...]) (Q = var(x) by default):
%       tf_filter_kalman now defaults to pinv(H)*x(1) and a P0 independent
%       of Q. Outputs unchanged.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('KalmanSmoother has been deprecated. Use tf_filter_kalman instead.');
for k = numel(varargin) + 1 : 4
    varargin{k} = [];
end
if isempty(varargin{4})
    varargin{4} = max(1, round(length(x)/10)); % legacy default window
end
for k = numel(varargin) + 1 : 7
    varargin{k} = [];
end
L = length(a) - 1;
if isempty(varargin{6})
    varargin{6} = [x(1); zeros(L - 1, 1)]; % legacy initial state
end
if isempty(varargin{7})
    Q = varargin{1};
    if isempty(Q)
        Q = var(x); % the default Q of tf_filter_kalman
    end
    varargin{7} = 2.0*Q*diag([1 .01*ones(1, L - 1)]); % legacy initial covariance
end
[varargout{1:nargout}] = tf_filter_kalman(x, b, a, varargin{:});
