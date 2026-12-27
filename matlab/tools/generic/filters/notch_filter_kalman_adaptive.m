function [y1, y2, Pbar, Phat, PSmoothed, Kgain] = notch_filter_kalman_adaptive(x, f0, fs, q_adapt_wlen_s, varargin)
% notch_filter_kalman_adaptive - Powerline interference removal with a Kalman notch filter and smoother whose model-error variance adapts to the innovations.
%
%   The interference s(n) at f0 is modeled as a second-order resonator, the
%   sampled sinusoid recursion s(n+1) = 2*cos(w)*s(n) - s(n-1) (w =
%   2*pi*f0/fs) driven by a small model error, and is observed in the
%   recorded signal, which plays the role of observation noise:
%
%       [s(n+1); s(n)] = A*[s(n); s(n-1)] + [1; 0]*e(n),   A = [2*cos(w) -1; 1 0]
%       x(n) = H*[s(n); s(n-1)] + mean(x) + v(n),          H = [1 0]
%
%   with var(v) = R (default var(x)). The variance of the model error is adapted
%   at every sample from the innovations:
%
%       Q = Qbar * mean( innovation^2 / (H*P_prior*H' + R) )
%
%   over the last q_adapt_wlen_s seconds. When the innovations exceed their
%   nominal variance (e.g. the amplitude or phase of the interference
%   changes) Q grows and the notch widens to track the change; when they are
%   consistent with the model Q stays near Qbar and the notch stays narrow
%   (Sameni, 2007). Qbar/R sets the notch bandwidth and the adaptation
%   speed (a larger ratio gives a wider notch that tracks changes faster):
%   since Qbar and R are variances in the units of x^2, the ratio, and so
%   the filter, depends on the recording units (e.g. mV vs uV) unless both
%   scale with x^2. The defaults R = var(x) and Qbar = 1e-6*var(x) do, so
%   the filter is scale-invariant (x in uV instead of mV gives outputs
%   1000 times larger, the same filter); defaults = 'legacy' gives the
%   former defaults R = 1 and Qbar = 1e-4*max(abs(x))^2, which depend on
%   the units of x. A Kalman filter runs forward and a
%   Rauch-Tung-Striebel smoother backward; the interference estimates are
%   subtracted from x, so the outputs keep the signal of interest (e.g. ECG)
%   and its mean.
%
% Syntax:
%   [y1, y2, Pbar, Phat, PSmoothed, Kgain] = notch_filter_kalman_adaptive(x, f0, fs, q_adapt_wlen_s)
%   [y1, y2, Pbar, Phat, PSmoothed, Kgain] = notch_filter_kalman_adaptive(x, f0, fs, q_adapt_wlen_s, Qbar)
%   [y1, y2, Pbar, Phat, PSmoothed, Kgain] = notch_filter_kalman_adaptive(x, f0, fs, q_adapt_wlen_s, Qbar, X0, P0)
%   [y1, y2, Pbar, Phat, PSmoothed, Kgain] = notch_filter_kalman_adaptive(x, f0, fs, q_adapt_wlen_s, Qbar, X0, P0, R)
%   [y1, y2, Pbar, Phat, PSmoothed, Kgain] = notch_filter_kalman_adaptive(x, f0, fs, q_adapt_wlen_s, Qbar, X0, P0, R, defaults)
%
% Inputs:
%   x: Noisy signal (vector, row or column; the outputs are 1 x N rows), in
%       any units (e.g. mV or uV); the outputs are in the units of x.
%   f0: Notch (interference) frequency (Hz).
%   fs: Sampling frequency (Hz).
%   q_adapt_wlen_s: Innovation averaging window length of the adaptation of
%       Q (s; required), converted to ceil(q_adapt_wlen_s*fs) samples.
%   Qbar (optional): Nominal variance of the model errors, in the units of
%       x^2 (e.g. mV^2). Default ([]): 1e-6*max(var(x), eps), so Qbar/R =
%       1e-6 with the default R (see defaults); with defaults = 'legacy',
%       1e-4*max(abs(x))^2 (the original factor 1e-4, so for a
%       peak-normalized x, max(abs(x)) = 1, it is the original default
%       1e-4*max(abs(x))).
%   X0 (optional): Initial state (2 elements). Default ([]): [x(2); x(1)].
%   P0 (optional): Initial state covariance: a scalar (times the identity)
%       or a 2 x 2 matrix. Default ([]): 1e4*max(mean(x.^2), eps)*eye(2):
%       the state [s(n); s(n-1)] holds two samples of the interference
%       (units of x), so the prior standard deviation is 100 times the RMS
%       of x, uninformative relative to the signal (as in
%       smoothness_prior_filter_kalman); the first samples set the state.
%       It does not depend on Qbar; eps keeps it positive for a zero x.
%   R (optional): Observation noise variance, in the units of x^2 (e.g.
%       mV^2). Default ([]): max(var(x), eps), the variance of x (N - 1
%       normalization, as notch_filter_kalman; eps keeps it positive for a
%       constant x); with defaults = 'legacy', 1 (the original value).
%       Qbar/R sets the notch bandwidth and adaptation speed.
%   defaults (optional): Defaults of Qbar and R when they are not given
%       ([] or omitted for 'scale-invariant'):
%       'scale-invariant': R = var(x), Qbar = 1e-6*var(x); both scale with
%           x^2, so the filter does not depend on the units of x;
%       'legacy': R = 1, Qbar = 1e-4*max(abs(x))^2, the former defaults
%           (they depend on the units of x).
%       A given Qbar or R is used as given with either value.
%   A given Qbar of zero gives a warning (not an error): with Q = 0 the
%   states evolve deterministically and the measurements only correct the
%   initial uncertainty P0 (the gain tends to zero, unless the model is
%   unstable); a given R of zero gives a warning (the measurements are then
%   taken as exact).
%
% Outputs:
%   y1: Signal after the Kalman filter notch (1 x N).
%   y2: Signal after the Kalman smoother notch (1 x N).
%   Pbar, Phat, PSmoothed: A priori, filter and smoother state covariance
%       matrices (2 x 2 x N).
%   Kgain: Kalman gains (2 x N).
%
% Notes:
%   - Default pair: on a PTB sample ECG (leads I-III, 25 s, 1 kHz, mV, a
%     0.05 mV 50 Hz line added, 0.1 s window) the error of the output
%     against the clean lead was 0.11, 0.24, 0.37 % with the defaults,
%     0.09, 1.8, 0.95 % with the legacy defaults, and 100 % with the legacy
%     defaults and the same leads in uV (the legacy defaults depend on the
%     units). R = var(x) with the legacy Qbar gave 31-52 %: a very wide
%     notch (Qbar/R = 1e-4*(max(abs(x))/std(x))^2, 3e-3 to 8e-3 on ECG).
%   - The adapted Q may become zero internally (an all-zero innovation
%     window) without a warning.
%
% Example:
%   % Remove 50 Hz mains from an ECG sampled at fs, with a 0.5 s innovation
%   % averaging window for the adaptation of Q
%   [~, y2] = notch_filter_kalman_adaptive(ecg, 50, fs, 0.5);
%
% References:
%   R. Sameni, "A Kalman Notch Filter for Removing Power-Line Noise from
%   Biomedical Signals", Technical Report, GIPSA-LAB, October 15th 2007.
%   R. Sameni, "A linear Kalman notch filter for power-line interference
%   cancellation", 16th CSI International Symposium on Artificial
%   Intelligence and Signal Processing (AISP 2012), Shiraz, Iran,
%   2012, pp. 604-610, https://doi.org/10.1109/AISP.2012.6313817.
%   H. E. Rauch, F. Tung and C. T. Striebel, "Maximum likelihood estimates
%   of linear dynamic systems," AIAA Journal, vol. 3, no. 8,
%   pp. 1445-1450, 1965, doi:10.2514/3.3166.
%
% Revision History:
%   2008: First release.
%   2026: Renamed from KFNotch2 (snake_case); KFNotch2 remains as a
%       deprecated wrapper and keeps the legacy arguments and defaults.
%   2026: The innovation averaging window of the adaptation of Q is a
%       required input in seconds (q_adapt_wlen_s, 4th argument); it was the
%       optional 5th input Wlen in samples, by default ceil(0.1*fs). Row or
%       column input (a column returned N x N matrices).
%   2026: Optional initial state X0 and covariance P0 (6th and 7th inputs);
%       a warning when the given Qbar is zero. Default Qbar =
%       1e-4*max(abs(x))^2, a variance (was 1e-4*max(abs(x)), in amplitude
%       units), and default P0 = 1e4*max(mean(x.^2), eps)*eye(2),
%       independent of Qbar (was 2*Qbar, small).
%   2026: A scalar P0 is expanded to P0*eye(2), so the first a priori
%       covariance Pbar(:, :, 1) is P0*eye(2) (was P0*ones(2), singular).
%   2026: Optional observation noise variance R (8th input, units of x^2;
%       default 1, the former fixed value), with a warning when the given R
%       is zero; Qbar/R and its unit dependence documented.
%   2026: Scale-invariant defaults R = var(x) and Qbar = 1e-6*var(x) (were
%       R = 1 and Qbar = 1e-4*max(abs(x))^2, which depend on the units of
%       x); optional defaults (9th input), 'legacy' for the former
%       defaults. KFNotch2 passes 'legacy'.
%   2026 (v5.1.1): Help and warning text of a zero Qbar or R corrected: with
%       Qbar = 0 the measurements still correct the initial uncertainty P0.
%
% Authors:
%   Reza Sameni, 2008-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 4 || isempty(q_adapt_wlen_s)
    error('notch_filter_kalman_adaptive:q_adapt_wlen_s', 'q_adapt_wlen_s (the innovation averaging window length of the model-error variance adaptation, in seconds) is required');
end
x = x(:)'; % row or column input; the outputs are rows
if nargin > 8 && ~isempty(varargin{5})
    defaults = varargin{5};
else
    defaults = 'scale-invariant';
end
is_text = ischar(defaults) || (isstring(defaults) && isscalar(defaults));
if ~(is_text && any(strcmpi(defaults, {'scale-invariant', 'legacy'})))
    error('notch_filter_kalman_adaptive:defaults', 'defaults must be ''scale-invariant'' or ''legacy''');
end
legacy = strcmpi(defaults, 'legacy');
% Variance of x (units of x^2), floored at eps: the scale-invariant defaults of R and Qbar
VAR_X = max(var(x), eps);
if nargin > 4 && ~isempty(varargin{1})
    Qbar = varargin{1};
    if all(Qbar(:) == 0)
        warning('notch_filter_kalman_adaptive:zeroQ', 'notch_filter_kalman_adaptive: Qbar (process noise) is zero, so the states evolve deterministically and the measurements only correct the initial uncertainty P0 (the gain tends to zero, unless the model is unstable); give Qbar > 0');
    end
elseif legacy
    % Legacy default Qbar, a variance (units of x^2): Q_FACTOR times the squared peak of x.
    % Q_FACTOR = 1e-4 is the original factor, so for a peak-normalized x (max(abs(x)) = 1) Qbar
    % is the original 1e-4*max(abs(x)).
    Q_FACTOR = 1e-4;
    Qbar = Q_FACTOR*max(abs(x))^2;
else
    % Default Qbar: QBAR_R_RATIO times the variance of x, so Qbar/R = QBAR_R_RATIO with the default
    % R. 1e-6 gave the smallest error of the factors tried (1e-6, 1e-5, 1e-4) on PTB ECG leads
    % with a 50 Hz line (see Notes).
    QBAR_R_RATIO = 1e-6;
    Qbar = QBAR_R_RATIO*VAR_X;
end
Wlen = ceil(q_adapt_wlen_s*fs); % Q adaptation window (samples)

w = 2*pi*f0/fs; % interference frequency (rad/sample)
Vmean = mean(x); % offset of the observation: the interference model is zero-mean
if nargin > 5 && ~isempty(varargin{2})
    X0 = varargin{2}(:);
    if numel(X0) ~= 2
        error('notch_filter_kalman_adaptive:X0', 'X0 should be a vector of length 2');
    end
else
    X0 = [x(2) x(1)]'; % the first two samples as [s(n); s(n-1)]
end
if nargin > 6 && ~isempty(varargin{3})
    P0 = varargin{3}; % a scalar P0 acts as P0*eye(2)
    if ~isscalar(P0) && ~isequal(size(P0), [2 2])
        error('notch_filter_kalman_adaptive:P0', 'P0 should be a scalar or a 2 x 2 matrix');
    end
    if isscalar(P0)
        P0 = P0*eye(2); % the scalar means P0 times the identity
    end
else
    % Default P0, uninformative relative to the signal: the state [s(n); s(n-1)] holds two samples
    % of the interference (units of x), so P0 is P0_FACTOR times the power of x (a prior
    % standard deviation 100 times the RMS of x), as in smoothness_prior_filter_kalman. It does
    % not depend on Qbar; eps keeps it positive definite for an all-zero x.
    P0_FACTOR = 1e4;
    P0 = P0_FACTOR*max(mean(x.^2), eps)*eye(2);
end
% Observation noise variance (units of x^2); default var(x) (legacy: 1, the original fixed value)
if nargin > 7 && ~isempty(varargin{4})
    R = varargin{4};
    if all(R(:) == 0)
        warning('notch_filter_kalman_adaptive:zeroR', 'notch_filter_kalman_adaptive: R (observation noise) is zero, so the measurements are taken as exact; give R > 0');
    end
elseif legacy
    R = 1;
else
    R = VAR_X;
end
% Resonator model of the interference
Q = Qbar;
L = 2;
A = [2*cos(w) -1 ; 1 0];
H = [1 0];
B = [1 0]';
Xminus = X0;
Pminus = P0;
Samples = length(x);

% Innovation variances and squared innovations over the adaptation window (start: ratio 1, Q = Qbar)
mem1 = ones(1, Wlen);
mem2 = ones(1, Wlen);
Xhat = zeros(2, Samples);
Phat = zeros(2, 2, Samples);
Xbar = zeros(2, Samples);
Pbar = zeros(2, 2, Samples);
Kgain = zeros(2, Samples);

% Forward Kalman filtering
for k = 1 : Samples
    Xbar(:, k) = Xminus;
    Pbar(:, :, k) = Pminus';

    Yminus = H*Xminus + Vmean;
    K = Pminus*H'/(H*Pminus*H' + R);
    Pplus = (eye(L) - K*H)*Pminus*(eye(L) - K*H)' + K*R*K'; % Joseph form
    innovation = x(k) - Yminus;
    Xplus = Xminus + K*innovation;

    mem1 = [H*Pminus*H' + R, mem1(1 : end - 1)];       % innovation variances
    mem2 = [innovation.^2, mem2(1 : end - 1)];          % squared innovations

    Pplus = (Pplus + Pplus')/2; % keep the covariance symmetric against round-off

    Xminus = A*Xplus;
    Pminus = A*Pplus*A' + B*Q*B';

    % Model-error variance for the next step: Qbar times the mean normalized squared innovation
    Q = Qbar * mean(mem2 ./ mem1);

    Xhat(:, k) = Xplus;
    Phat(:, :, k) = Pplus';
    Kgain(:, k) = K;
end

% Backward Rauch-Tung-Striebel smoothing
PSmoothed = zeros(size(Phat));
X = zeros(size(Xhat));
PSmoothed(:, :, Samples) = Phat(:, :, Samples);
X(:, Samples) = Xhat(:, Samples);
for k = Samples - 1 : -1 : 1
    S = Phat(:, :, k) * A' / Pbar(:, :, k + 1);
    X(:, k) = Xhat(:, k) + S * (X(:, k + 1) - Xbar(:, k + 1));
    PSmoothed(:, :, k) = Phat(:, :, k) - S * (Pbar(:, :, k + 1) - PSmoothed(:, :, k + 1)) * S';
    PSmoothed(:, :, k) = (PSmoothed(:, :, k) + PSmoothed(:, :, k)')/2;
end

% Subtract the interference estimates (the first state)
y1 = x - Xhat(1, :);
y2 = x - X(1, :);
end
