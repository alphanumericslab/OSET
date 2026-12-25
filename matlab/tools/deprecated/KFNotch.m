function varargout = KFNotch(x, f0, fs, varargin)
% KFNotch - Deprecated: use notch_filter_kalman instead.
%
%   KFNotch(x, f0, fs, Q, R, gamma) keeps the legacy window of the
%   adaptation of R, ceil(fs/10) samples, and the legacy defaults
%   Q = 1e-4*max(abs(x)) and P0 = 1000*Q (initial state [x(2); x(1)]).
%
% Revision History:
%   2026: Passes the legacy window of the adaptation of R (ceil(fs/10)
%       samples, in seconds) that notch_filter_kalman requires
%       (r_adapt_wlen_s).
%   2026: Passes the legacy defaults Q = 1e-4*max(abs(x)) and P0 = 1000*Q
%       (notch_filter_kalman now defaults to 1e-4*max(abs(x))^2 and a P0
%       independent of Q); the zero-Q warning is suppressed when the legacy
%       default Q is zero (an all-zero x). Outputs unchanged.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('KFNotch has been deprecated. Use notch_filter_kalman instead.');
r_adapt_wlen_s = (ceil(fs/10) - 0.5)/fs; % ceil(r_adapt_wlen_s*fs) in notch_filter_kalman gives back ceil(fs/10) samples, free of rounding
for k = numel(varargin) + 1 : 5
    varargin{k} = [];
end
if isempty(varargin{1})
    varargin{1} = 1e-4*max(abs(x(:))); % legacy default Q
    if varargin{1} == 0
        ws = warning('off', 'notch_filter_kalman:zeroQ'); % an internal default, not the caller's Q
        restore = onCleanup(@() warning(ws));
    end
end
if isempty(varargin{5})
    varargin{5} = 1000*varargin{1}; % legacy default P0 (a scalar, times the identity)
end
[varargout{1:nargout}] = notch_filter_kalman(x, f0, fs, r_adapt_wlen_s, varargin{:});
