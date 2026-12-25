function varargout = tvar_kalman_sys_identify(y, L, varargin)
% tvar_kalman_sys_identify - Deprecated: use tvar_identify_kalman_adaptive instead.
%
%   tvar_kalman_sys_identify(y, L, Q, R, gamma, wlen, mode, predict_forward)
%   keeps the legacy defaults: the window round(0.1*length(y)) samples, Q = var(y), zero
%   initial coefficients and the initial covariance 1e8 * Q.
%
% Revision History:
%   2026: Passes the legacy default window (round(0.1*length(y)) samples)
%       that tvar_identify_kalman_adaptive requires (innov_wlen).
%   2026: Passes the legacy Q = var(y) (now required by tvar_identify_kalman_adaptive), X0 = 0 and
%       P0 = 1e8 * Q (the default P0 no longer depends on Q) (matlab_issues item 110).
%   2026: The zero-Q warning of tvar_identify_kalman_adaptive is suppressed when the
%       legacy default Q = var(y) is used (zero for a constant signal): only a Q
%       given by the caller warns. Outputs unchanged.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('tvar_kalman_sys_identify has been deprecated. Use tvar_identify_kalman_adaptive instead.');
for k = numel(varargin) + 1 : 6
    varargin{k} = [];
end
if isempty(varargin{1})
    varargin{1} = var(y(:)', 'omitnan'); % legacy default Q
    ws = warning('off', 'tvar_identify_kalman_adaptive:zeroQ'); % an internal default, not the caller's Q
    restore = onCleanup(@() warning(ws));
end
if isempty(varargin{4})
    varargin{4} = round(0.1*length(y)); % legacy default window
end
if isscalar(varargin{1})
    P0 = 1e8 * varargin{1} * eye(L); % legacy initial covariance
else
    P0 = 1e8 * varargin{1};
end
varargin = [varargin(1 : 6), {zeros(L, 1), P0}]; % legacy initial coefficients and covariance
[varargout{1:nargout}] = tvar_identify_kalman_adaptive(y, L, varargin{:});
