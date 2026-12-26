function varargout = KalmanSmoothingPriorsFilter(varargin)
% KalmanSmoothingPriorsFilter - Deprecated: use smoothness_prior_filter_kalman instead.
%
%   KalmanSmoothingPriorsFilter(x, R, order, Q, gamma, Qadapt, wlen) keeps
%   the legacy defaults Q = 2e-5 and wlen = 100 samples, and the legacy
%   initial values: state [x(1); 0; ...] and covariance 100*B*Q*B' (and,
%   for the H-infinity filter, 100*B*Q*B' with the Q adapted at the last
%   sample of the Kalman filter, as in the original code), and the legacy
%   H-infinity output y3, the one-step prediction H*x(k+1|k).
%
% Revision History:
%   2026: Passes the legacy default window (100 samples) that
%       smoothness_prior_filter_kalman requires (q_adapt_wlen).
%   2026: Passes the legacy initial state and covariance (X0, P0), whose
%       defaults in smoothness_prior_filter_kalman changed.
%   2026: Passes y3_mode = 'one-step-prediction' (the legacy y3; the
%       default of smoothness_prior_filter_kalman is the a posteriori
%       estimate).
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET
warning('KalmanSmoothingPriorsFilter has been deprecated. Use smoothness_prior_filter_kalman instead.');
for k = numel(varargin) + 1 : 11
    varargin{k} = [];
end
if isempty(varargin{4})
    varargin{4} = 2e-5; % Q of the original (2e-8*fs, fs = 1000)
end
if isempty(varargin{7})
    varargin{7} = 100; % adaptation window of the original (samples)
end
% Legacy initial values (the original code), unless given
x = varargin{1};
order = varargin{3};
if isempty(order), order = 2; end
Q = varargin{4};
Qadapt = varargin{6};
if isempty(Qadapt), Qadapt = true; end
B = [zeros(order - 1, 1); 1];
if isempty(varargin{8})
    varargin{8} = [x(1); zeros(order - 1, 1)];
end
if isempty(varargin{9})
    QH = Q; % the H-infinity filter started from the Q adapted at the last sample
    if Qadapt
        wlen = varargin{7};
        indx = max(length(x) - wlen, 1) : length(x);
        QH = Q*(sqrt(length(x)/length(x(indx)))*norm(x(indx))/norm(x))^2;
    end
    varargin{9} = cat(3, 100*(B*Q*B'), 100*(B*QH*B'));
end
if isempty(varargin{10})
    varargin{10} = 'one-step-prediction'; % the legacy H-infinity output y3
end
if isempty(varargin{11})
    varargin{11} = 'legacy'; % the absolute H-infinity bound theta = 1 of the original
end
[varargout{1:nargout}] = smoothness_prior_filter_kalman(varargin{:});
