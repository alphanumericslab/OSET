function [y1, y2, Pbar, Phat, PSmoothed, Kgain] = notch_filter_kalman(x, f0, fs, r_adapt_wlen_s, varargin)
% notch_filter_kalman - Power-line (single-frequency) noise removal with a linear Kalman filter and smoother.
%   The interference is modeled as a sinusoid of frequency f0: with
%   w = 2*pi*f0/fs, a pair of state components rotated by the angle w at
%   every sample, X(k+1) = A*X(k) + v(k), A = [cos(w) -sin(w); sin(w)
%   cos(w)], generates a sinusoid of frequency f0 whose amplitude and phase
%   can drift slowly through the process noise v (variance Q per state).
%   The observation is x(k) = H*X(k) + s(k), H = [1 1], where s, the
%   signal of interest (variance R), plays the role of the observation
%   noise. A Kalman filter tracks the interference, a Rauch-Tung-Striebel
%   smoother refines it with the future samples, and each estimate is
%   subtracted from x. The ratio Q/R sets the notch bandwidth: a small Q/R
%   gives a narrow notch that adapts slowly to amplitude changes of the
%   interference. Optionally R is adapted to the recent squared
%   innovations, for nonstationary signals.
%
% Syntax:
%   [y1, y2, Pbar, Phat, PSmoothed, Kgain] = notch_filter_kalman(x, f0, fs, r_adapt_wlen_s)
%   [y1, y2, Pbar, Phat, PSmoothed, Kgain] = notch_filter_kalman(x, f0, fs, r_adapt_wlen_s, Q, R, gamma)
%   [y1, y2, Pbar, Phat, PSmoothed, Kgain] = notch_filter_kalman(x, f0, fs, r_adapt_wlen_s, Q, R, gamma, X0, P0)
%
% Inputs:
%   x: Noisy signal (vector, row or column; any amplitude unit; the outputs
%       are 1 x N rows).
%   f0: Notch frequency (Hz).
%   fs: Sampling frequency (Hz).
%   r_adapt_wlen_s: Window length of the adaptation of R (s; required),
%       converted to ceil(r_adapt_wlen_s*fs) samples; R is the mean squared
%       innovation over this window, weighted by 1 - gamma (no effect with
%       gamma = 1).
%   Q (optional): Variance of the model errors (per state component).
%       Default ([]): 1e-4*max(abs(x))^2, in the units of x^2; for a
%       peak-normalized x (max(abs(x)) = 1) it equals the original default
%       1e-4*max(abs(x)), and with the default R = var(x) the ratio Q/R does
%       not depend on the units of x (the outputs scale with x).
%   R (optional): Variance of the signal of interest (the observation noise
%       of the sinusoid model; units of x^2). Default ([]): var(x).
%   gamma (optional): Adaptation rate of R, 0 < gamma <= 1 (1: fixed R).
%       Default ([]): 1. At each sample R <- gamma*R + (1 - gamma)*m, with
%       m the mean squared innovation over the window. The expected squared
%       innovation is H*P*H' + R (the prior part included), so the adapted
%       R is biased upward by H*P*H' (arma_filter_kalman subtracts it).
%   X0 (optional): Initial state (2 elements). Default ([]): [x(2); x(1)].
%   P0 (optional): Initial state covariance: a scalar (times the identity)
%       or a 2 x 2 matrix. Default ([]): 1e4*max(mean(x.^2), eps)*eye(2):
%       both state components are samples of the interference (units of
%       x), so the prior standard deviation is 100 times the RMS of x,
%       uninformative relative to the signal (as in
%       smoothness_prior_filter_kalman); the first samples set the state.
%       It does not depend on Q, so with Q = 0 the filter still adapts and
%       the smoother is not singular; eps keeps it positive for a zero x.
%   A given Q or R of zero gives a warning (not an error): with Q = 0 the
%   states evolve deterministically and the measurements only correct the
%   initial uncertainty P0 (the gain tends to zero, unless the model is
%   unstable); with R = 0 the measurements are taken as exact.
%
% Outputs:
%   y1: Signal after the Kalman filter notch (causal), 1 x N (units of x).
%   y2: Signal after the Kalman smoother notch (non-causal), 1 x N (units of x).
%   Pbar: A priori state covariance matrices (2 x 2 x N; units of x^2).
%   Phat: A posteriori state covariance matrices of the filter (2 x 2 x N;
%       units of x^2).
%   PSmoothed: State covariance matrices of the smoother (2 x 2 x N; units of
%       x^2).
%   Kgain: Kalman gains (2 x N; dimensionless).
%
% Notes:
%   1- The following are starting values, not validated settings. Q: for a
%      peak-normalized input (max(abs(x)) = 1), start between 1e-6 and 1e-3; for
%      another amplitude scale, multiply these values by max(abs(x))^2 (the default
%      Q is 1e-4*max(abs(x))^2).
%   2- R is the variance of the signal of interest, which is less than var(x):
%      depending on the amplitude of the power-line noise, start between
%      1e-6*var(x) and 0.1*var(x).
%   3- With gamma < 1, R is adapted in time; start with gamma between 0.7 and
%      0.99. To tune Q, R and gamma, inspect the residual spectral peak at f0 and
%      compare the neighboring frequencies before and after filtering.
%   4- Only the frequency f0 is removed, not its harmonics: apply the filter
%      to each harmonic separately if needed.
%   5- DC offset: the rotation state model has no DC mode (its eigenvalues
%      are exp(+-1j*w)), so an offset of x is not interference but part of the
%      observation noise (the signal of interest, modeled as zero mean); it
%      passes with the DC gain of the notch, which falls as Q/R grows. The
%      default Q scales with max(abs(x))^2, which includes the offset, while
%      the default R = var(x) does not, so for x dominated by an offset
%      (max(abs(x)) >> std(x)) the default notch is wide and removes most of
%      the offset: a channel at a level of about 1 with fluctuations of std
%      0.01 comes out at a level of about 0.05. The original KFNotch defaults
%      behave the same. To keep the offset, remove the mean (or the
%      baseline) first and add it back,
%        mu = mean(x); [y1, y2] = notch_filter_kalman(x - mu, f0, fs, wlen_s);
%        y1 = y1 + mu; y2 = y2 + mu;
%      or give Q and R for the notch bandwidth needed.
%
% Example:
%   % 50 Hz removal from an ECG (fs in Hz), with a 3 s adaptation window of R
%   [~, y2] = notch_filter_kalman(ecg, 50, fs, 3, [], [], 0.99);
%
% References:
%   R. Sameni, "A Kalman Notch Filter for Removing Power-Line Noise from
%   Biomedical Signals", Technical Report, GIPSA-LAB, October 15th 2007.
%   R. Sameni, "A linear Kalman notch filter for power-line interference
%   cancellation", 16th CSI International Symposium on Artificial
%   Intelligence and Signal Processing (AISP 2012), Shiraz, Iran,
%   2012, pp. 604-610, https://doi.org/10.1109/AISP.2012.6313817.
%
% Revision History:
%   2008: First release
%   2010: Rotation state model
%   2026: Renamed from KFNotch (snake_case); KFNotch remains as a deprecated
%       wrapper that passes the legacy defaults and window. Removed the
%       unused steady-state (dare) verification code, which needed the
%       Control System Toolbox (no change in the outputs).
%   2026: The window of the adaptation of R is a required input in seconds
%       (r_adapt_wlen_s, 4th argument; was fixed at ceil(fs/10) samples).
%       Optional initial state X0 and covariance P0 (8th and 9th inputs); a
%       warning when the given Q or R is zero. Row or column input.
%   2026: Default Q = 1e-4*max(abs(x))^2, a variance (was 1e-4*max(abs(x)),
%       in amplitude units), and default P0 = 1e4*max(mean(x.^2), eps)*eye(2),
%       independent of Q (was 1000*Q, zero with Q = 0). Help: the adapted R
%       is biased upward by H*P*H'.
%   2026: A scalar P0 is expanded to P0*eye(2), so the first a priori
%       covariance Pbar(:, :, 1) is P0*eye(2) (was P0*ones(2), singular).
%   2026: Help: a DC offset of x is removed with the notch for an
%       offset-dominated x (the model has no DC mode); the remedy (note 5).
%   2026 (v5.1.0): Help: the Q range is stated for a peak-normalized input; the
%       Q, R and gamma ranges are starting values, with the check to tune them.
%   2026 (v5.1.1): Help and warning text of a zero Q or R corrected: with Q
%       = 0 the measurements still correct the initial uncertainty P0.
%
% Authors:
%   Reza Sameni, 2008-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 4 || isempty(r_adapt_wlen_s)
    error('notch_filter_kalman:r_adapt_wlen_s', 'r_adapt_wlen_s (the observation covariance adaptation window length, in seconds) is required');
end
x = x(:)'; % row or column input; the outputs are rows
if nargin > 4 && ~isempty(varargin{1})
    Q = varargin{1};
    if all(Q(:) == 0)
        warning('notch_filter_kalman:zeroQ', 'notch_filter_kalman: Q (process noise) is zero, so the states evolve deterministically and the measurements only correct the initial uncertainty P0 (the gain tends to zero, unless the model is unstable); give Q > 0');
    end
else
    % Default Q, a variance (units of x^2): Q_FACTOR times the squared peak of x. Q_FACTOR = 1e-4
    % is the original factor, so for a peak-normalized x (max(abs(x)) = 1) Q is the original
    % 1e-4*max(abs(x)); with the default R = var(x), Q/R = 1e-4*(max(abs(x))/std(x))^2 does not
    % depend on the units of x (the notch bandwidth does not change with a rescaling of x).
    Q_FACTOR = 1e-4;
    Q = Q_FACTOR*max(abs(x))^2;
end
if nargin > 5 && ~isempty(varargin{2})
    R = varargin{2};
    if all(R(:) == 0)
        warning('notch_filter_kalman:zeroR', 'notch_filter_kalman: R (observation noise) is zero, so the measurements are taken as exact; give R > 0');
    end
else
    R = var(x);
end
if nargin > 6 && ~isempty(varargin{3})
    gamma = varargin{3};
else
    gamma = 1;
end

% Rotation angle per sample of the interference sinusoid
w = 2*pi*f0/fs;
if nargin > 7 && ~isempty(varargin{4})
    X0 = varargin{4}(:);
    if numel(X0) ~= 2
        error('notch_filter_kalman:X0', 'X0 should be a vector of length 2');
    end
else
    X0 = [x(2) x(1)]'; % the first two samples (original choice); the large default P0 lets the data correct it
end
if nargin > 8 && ~isempty(varargin{5})
    P0 = varargin{5}; % a scalar P0 acts as P0*eye(2)
    if ~isscalar(P0) && ~isequal(size(P0), [2 2])
        error('notch_filter_kalman:P0', 'P0 should be a scalar or a 2 x 2 matrix');
    end
    if isscalar(P0)
        P0 = P0*eye(2); % the scalar means P0 times the identity
    end
else
    % Default P0, uninformative relative to the signal: both state components are samples of the
    % interference sinusoid (units of x), so P0 is P0_FACTOR times the power of x (a prior
    % standard deviation 100 times the RMS of x), as in smoothness_prior_filter_kalman. It does
    % not depend on Q (with Q = 0 the filter still adapts to the data and the smoother is not
    % singular); eps keeps it positive definite for an all-zero x.
    P0_FACTOR = 1e4;
    P0 = P0_FACTOR*max(mean(x.^2), eps)*eye(2);
end
% State model: rotation by w per sample, the observation is the sum of the two
% components (H = [1 1]), independent process noise of variance Q on each
L = 2;
A = [cos(w) -sin(w) ; sin(w) cos(w)];
H = [1 1];
BQBT = [Q 0 ; 0 Q];

Xminus = X0;
Pminus = P0;
Samples = length(x);
VarWinlen = ceil(r_adapt_wlen_s*fs); % R adaptation window (samples)
mem2 = zeros(VarWinlen, 1) + R; % recent squared innovations, initialized at R
Xhat = zeros(2, Samples);
Phat = zeros(2, 2, Samples);
Xbar = zeros(2, Samples);
Pbar = zeros(2, 2, Samples);
Kgain = zeros(2, Samples);

% Forward Kalman filter: measurement update, adaptation of R, time update
for k = 1 : Samples
    Xbar(:, k) = Xminus;
    Pbar(:, :, k) = Pminus';

    Yminus = H*Xminus;
    K = Pminus*H'/(H*Pminus*H' + R);                            % Kalman gain
    Pplus = (eye(L) - K*H)*Pminus*(eye(L) - K*H)' + K*R*K';     % Joseph-form update (stays positive semidefinite)
    innovation = x(k) - Yminus;
    Xplus = Xminus + K*innovation;                              % a posteriori state

    mem2 = [innovation.^2 ; mem2(1 : end - 1)];                 % R tracks the mean squared innovation
    R = gamma*R + (1 - gamma)*mean(mem2);

    Pplus = (Pplus + Pplus')/2; % keeps the covariance symmetric against rounding

    Xminus = A*Xplus;                                           % state update
    Pminus = A*Pplus*A' + BQBT;                                 % covariance update

    Xhat(:, k) = Xplus;
    Phat(:, :, k) = Pplus';
    Kgain(:, k) = K;
end

% Rauch-Tung-Striebel smoother, backward from the last filtered state;
% pinv guards against a singular a priori covariance
PSmoothed = zeros(size(Phat));
X = zeros(size(Xhat));
PSmoothed(:, :, Samples) = Phat(:, :, Samples);
X(:, Samples) = Xhat(:, Samples);
for k = Samples - 1 : -1 : 1
    S = Phat(:, :, k) * A' * pinv(Pbar(:, :, k + 1));
    X(:, k) = Xhat(:, k) + S * (X(:, k + 1) - Xbar(:, k + 1));
    PSmoothed(:, :, k) = Phat(:, :, k) - S * (Pbar(:, :, k + 1) - PSmoothed(:, :, k + 1)) * S';
    PSmoothed(:, :, k) = (PSmoothed(:, :, k) + PSmoothed(:, :, k)')/2; % symmetric against rounding
end

% Signal minus the filtered and the smoothed interference estimates
y1 = x - H*Xhat;
y2 = x - H*X;
end
