function varargout = KFNotch2(x, f0, fs, varargin)
% KFNotch2 - Deprecated: use notch_filter_kalman_adaptive instead.
%
%   KFNotch2(x, f0, fs, Qbar, Wlen) keeps the legacy arguments: the
%   innovation averaging window Wlen in samples, by default ceil(0.1*fs),
%   and the legacy defaults Qbar = 1e-4*max(abs(x)), P0 = 2*Qbar and R = 1.
%
% Revision History:
%   2026: Converts the legacy window Wlen (samples, default ceil(0.1*fs)) to
%       the seconds that notch_filter_kalman_adaptive requires
%       (q_adapt_wlen_s, 4th argument).
%   2026: Passes the legacy defaults Qbar = 1e-4*max(abs(x)) and
%       P0 = 2*Qbar (notch_filter_kalman_adaptive now defaults to
%       1e-4*max(abs(x))^2 and a P0 independent of Qbar); the zero-Q
%       warning is suppressed when the legacy default Qbar is zero (an
%       all-zero x). Outputs unchanged.
%   2026: Passes defaults = 'legacy', so R stays 1 (the default R of
%       notch_filter_kalman_adaptive is now var(x)). Outputs unchanged.
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('KFNotch2 has been deprecated. Use notch_filter_kalman_adaptive instead.');
Qbar = [];
if numel(varargin) > 0
    Qbar = varargin{1};
end
if numel(varargin) > 1 && ~isempty(varargin{2})
    Wlen = varargin{2};
else
    Wlen = ceil(0.1*fs);
end
q_adapt_wlen_s = max(Wlen - 0.5, 0)/fs; % ceil(q_adapt_wlen_s*fs) in notch_filter_kalman_adaptive gives back Wlen samples, free of rounding
if isempty(Qbar)
    Qbar = 1e-4*max(abs(x(:))); % legacy default Qbar
    if Qbar == 0
        ws = warning('off', 'notch_filter_kalman_adaptive:zeroQ'); % an internal default, not the caller's Qbar
        restore = onCleanup(@() warning(ws));
    end
end
P0 = 2*Qbar; % legacy default P0 (a scalar, times the identity)
% defaults = 'legacy': the legacy R = 1
[varargout{1:nargout}] = notch_filter_kalman_adaptive(x, f0, fs, q_adapt_wlen_s, Qbar, [], P0, [], 'legacy');
