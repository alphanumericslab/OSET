function [y1, y2, Pbar, Phat, PSmoothed, Kgain, alpha] = ecg_den_smoothness_priors_kf(x, order, R, Q, gamma, Qadapt, q_adapt_wlen, X0, P0)
% ecg_den_smoothness_priors_kf - ECG denoising by a Kalman filter and smoother with a smoothness prior.
%
%   The ECG is modeled as the output of 1/(1 - z^-1)^order driven by white
%   noise of variance Q, i.e. its order-th finite difference is white (a
%   random walk for order 1, an integrated random walk for order 2), and
%   is observed in white noise of variance R. The model is written in
%   observer state-space form, filtered by a Kalman filter (Joseph-form
%   covariance update) and smoothed by the Rauch-Tung-Striebel smoother.
%   Two adaptations make the filter follow the non-stationary ECG:
%   R tracks the mean squared innovation of the last q_adapt_wlen samples
%   with the rate gamma (R <- gamma*R + (1 - gamma)*mean), and, with
%   Qadapt, Q is scaled by the ratio of the local power of x over the last
%   q_adapt_wlen samples to its overall power, so the prior is relaxed on
%   the high-energy QRS complexes and tightened on the low-amplitude
%   segments. This is the stochastic (state-space) counterpart of the
%   penalized least-squares smoothness-prior filters
%   (ecg_den_lti_smoother, ecg_den_seg_wise_smoother). The computation is
%   done by smoothness_prior_filter_kalman, which also offers an
%   H-infinity filter of the same model.
%
% Syntax:
%   [y1, y2, Pbar, Phat, PSmoothed, Kgain, alpha] = ecg_den_smoothness_priors_kf(x, order, R, Q, gamma, Qadapt, q_adapt_wlen, X0, P0)
%
% Inputs:
%   x: Noisy ECG (vector; any amplitude unit).
%   order: Order of the smoothness prior (e.g. 2).
%   R: Initial observation noise variance (units of x^2).
%   Q: Variance of the driving noise (units of x^2). [] for the default of
%       smoothness_prior_filter_kalman, 1e-4*R (relative to the given R;
%       it was 1e-6).
%   gamma: Adaptation rate of R, 0 < gamma <= 1 (1: fixed R).
%   Qadapt: Adapt Q to the energy of the last q_adapt_wlen samples (true/false).
%   q_adapt_wlen: Window length (samples; required) of the adaptation of Q
%       and R and of the innovation whiteness monitor alpha.
%   X0: Initial state (order elements; [] or omitted for the default, the
%       state of a constant signal equal to x(1)).
%   P0: Initial state covariance (a scalar times the identity, or
%       order x order; [] or omitted for the default
%       1e4*max(mean(x.^2), eps)*eye(order), uninformative relative to the
%       signal). For a stable filter the effect of X0 and P0 vanishes over
%       time. See smoothness_prior_filter_kalman for the details.
%
% Outputs:
%   y1: Kalman filter output (denoised ECG, causal; units of x).
%   y2: Kalman smoother output (denoised ECG, non-causal; units of x).
%   Pbar, Phat, PSmoothed: A priori, filter and smoother state covariance
%       matrices (order x order x N; units of x^2).
%   Kgain: Kalman gains (order x N; dimensionless).
%   alpha: Normalized innovation power averaged over q_adapt_wlen samples
%       (1 x N; dimensionless); values near 1 indicate a consistent filter.
%
% Notes:
%   - A given Q or R of zero gives a warning (not an error): with Q = 0 the
%     states evolve deterministically and the measurements only correct the
%     initial uncertainty P0 (the gain tends to zero, unless the model is
%     unstable); with R = 0 the measurements are taken as exact. The same
%     warnings of smoothness_prior_filter_kalman are suppressed during the
%     call.
%
% Example:
%   % Second-order prior, 0.5 s adaptation window at the sampling frequency fs:
%   [~, y2] = ecg_den_smoothness_priors_kf(x, 2, 0.01, 1e-6, 0.9, true, round(0.5*fs));
%
% References:
%   Sameni, R. (2017). Online filtering using piecewise smoothness priors:
%   Application to normal and abnormal electrocardiogram denoising. Signal
%   Processing, 133, 52-63. https://doi.org/10.1016/j.sigpro.2016.10.019
%
% Revision History:
%   2015: First release
%   2026: Renamed from ECGSmoothnessPriorsDenoiserKF (snake_case);
%       ECGSmoothnessPriorsDenoiserKF remains as a deprecated wrapper that
%       passes the former initial values. The filter is computed by
%       smoothness_prior_filter_kalman (same code); the unused controller
%       and ad hoc model forms were removed. The adaptation window wlen is
%       renamed q_adapt_wlen (samples; required).
%   2026: Optional initial state X0 and covariance P0 (8th and 9th
%       inputs). Default X0: the state of a constant signal equal to x(1)
%       (was a ramp of slope x(1) per sample); default P0: large, diagonal
%       and full rank, relative to the signal power (was 100*Q on the last
%       state only, rank 1). This removes the start-up error and the
%       divergence of an offset signal, the NaN of a signal that starts
%       with exact zeros, and the order > 2 limit of the smoother. Warning
%       when the given Q or R is zero.
%   2026: Help: an empty Q takes the default of
%       smoothness_prior_filter_kalman, now 1e-4*R (was 1e-6).
%   2026 (v5.1.1): Help and warning text of a zero Q or R corrected: with Q
%       = 0 the measurements still correct the initial uncertainty P0.
%
% Authors:
%   Reza Sameni, 2015-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 7 || isempty(q_adapt_wlen)
    error('ecg_den_smoothness_priors_kf:q_adapt_wlen', 'q_adapt_wlen (the adaptation window length, in samples) is required');
end
if nargin < 8, X0 = []; end
if nargin < 9, P0 = []; end
if ~isempty(Q) && all(Q(:) == 0)
    warning('ecg_den_smoothness_priors_kf:zeroQ', 'ecg_den_smoothness_priors_kf: Q (process noise) is zero, so the states evolve deterministically and the measurements only correct the initial uncertainty P0 (the gain tends to zero, unless the model is unstable); give Q > 0');
end
if ~isempty(R) && all(R(:) == 0)
    warning('ecg_den_smoothness_priors_kf:zeroR', 'ecg_den_smoothness_priors_kf: R (observation noise) is zero, so the measurements are taken as exact; give R > 0');
end
% The warnings above replace those of smoothness_prior_filter_kalman (same
% inputs), so each zero input warns once, under this function's name
ws = warning('off', 'smoothness_prior_filter_kalman:zeroQ');
wr = warning('off', 'smoothness_prior_filter_kalman:zeroR');
restore = onCleanup(@() warning([ws, wr]));
[y1, y2, Pbar, Phat, PSmoothed, Kgain, alpha] = smoothness_prior_filter_kalman(x, R, order, Q, gamma, Qadapt, q_adapt_wlen, X0, P0);
end
