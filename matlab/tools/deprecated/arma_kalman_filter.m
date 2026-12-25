function varargout = arma_kalman_filter(y, b, a, varargin)
% arma_kalman_filter - Deprecated: use arma_filter_kalman instead.
%
%   arma_kalman_filter(y, b, a, q, r, gamma, wlen, mode, predict_forward)
%   keeps the legacy default window, ceil(0.01*length(y)) samples, and the
%   legacy initial state [median(y); 0; ...] and covariance
%   diag([1e2*q, q, ...]), and the legacy (non-recursive) adaptation of r.
%
% Revision History:
%   2026: Passes the legacy default window (ceil(0.01*length(y)) samples)
%       that arma_filter_kalman requires (innov_wlen).
%   2026: Passes the legacy initial state X0 = [median(y); 0; ...] (NaN
%       omitted) and covariance P0 = diag([1e2*q, q, ...]) (q = var(y) by
%       default): arma_filter_kalman now defaults to pinv(H)*median(y) and
%       a P0 independent of q. Outputs unchanged.
%   2026: Passes legacy = true: arma_filter_kalman now adapts r recursively
%       (gamma ~= 1; matlab_issues item 95). Outputs unchanged.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('arma_kalman_filter has been deprecated. Use arma_filter_kalman instead.');
for k = numel(varargin) + 1 : 4
    varargin{k} = [];
end
if isempty(varargin{4})
    varargin{4} = ceil(0.01*length(y)); % legacy default window
end
for k = numel(varargin) + 1 : 8
    varargin{k} = [];
end
L = length(a) - 1;
if isempty(varargin{7})
    varargin{7} = [median(y, "omitnan"); zeros(L - 1, 1)]; % legacy initial state
end
if isempty(varargin{8})
    q = varargin{1};
    if isempty(q)
        q = var(y); % the default q of arma_filter_kalman
    end
    varargin{8} = diag([1e2*q, q*ones(1, L - 1)]); % legacy initial covariance
end
varargin = varargin(1 : 8);
varargin{9} = true; % legacy adaptation of r (gamma ~= 1): blends the given r, not recursive
[varargout{1:nargout}] = arma_filter_kalman(y, b, a, varargin{:});
