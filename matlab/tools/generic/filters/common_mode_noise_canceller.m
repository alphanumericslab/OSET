function [x_den, x_den_smoothed, s, alpha, bl] = common_mode_noise_canceller(x, fs, varargin)
% common_mode_noise_canceller - Estimates and removes common-mode noise from multichannel data.
%
%   Models the multichannel data X (N channels x T samples) as a common-mode
%   signal s (1 x T) seen by every channel with its own gain alpha (N x 1),
%   plus the channel-specific signals: X = alpha * s + X_den. The rank-one
%   term alpha * s is fitted by minimizing the Frobenius norm
%   ||X - alpha * s||^2 by alternating least squares, and subtracted. Typical
%   uses are the removal of a shared interference (powerline pickup,
%   reference-electrode noise, motion) from multichannel ECG/EEG/EMG
%   recordings. Optionally, the baseline of each channel is removed first,
%   and the denoised signals are smoothed by second-order Tikhonov
%   regularization.
%
% Syntax:
%   [x_den, x_den_smoothed, s, alpha, bl] = common_mode_noise_canceller(x, fs, fc, itr, lambda, optim_indexes, plot_results)
%
% Inputs:
%   x - A matrix representing multichannel data, with size N channels x T samples
%          (any amplitude unit, the same for all channels).
%   fs - Sampling frequency of the signal (Hz).
%   fc (optional) - Cutoff frequency (Hz) of the zero-phase low-pass filter
%          (lp_filter_zero_phase) that estimates the baseline removed
%          before the fit. If not specified or empty, no baseline is
%          removed. If set to 0, the mean of `x` is subtracted per channel.
%   itr (optional) - Number of iterations for the algorithm. Default is 10.
%   lambda (optional) - Regularization parameter (dimensionless) for a 2nd order Tikhonov
%          regularization (smoothness_prior_filter_tikhonov) of the
%          denoised signal. Default is 100. If set to 0, no regularization
%          is applied.
%   optim_indexes (optional) - Indices of the samples used to fit alpha
%          (e.g. a segment dominated by the common-mode noise). Default is
%          all samples.
%   plot_results (optional) - Boolean to enable/disable result plotting.
%          Default is false (no plotting).
%
% Outputs:
%   x_den - The denoised signal, with common-mode noise removed (N x T; units of x).
%          With `fc` set, the baseline `bl` is removed too (it is not added back).
%   x_den_smoothed - The denoised signal after smoothing with Tikhonov regularization (N x T;
%          units of x).
%   s - The estimated common-mode signal (1 x T; units of x).
%   alpha - The channel gains of the common-mode signal (N x 1; dimensionless).
%   bl - channel-wise average (N x 1, fc = 0) or baseline estimated by
%       low-pass filtering (N x T), or empty if no `fc` is set (units of x)
%
% Requirements:
%   Signal Processing Toolbox, optional (via lp_filter_zero_phase): only when fc > 0
%
% Method:
%   The algorithm initializes `s` as the median of `X` across channels
%   (restricted to `optim_indexes`) and alternates the two least-squares
%   updates
%       alpha = X(:, I) * s' / (s * s'),   s = (alpha' * alpha) \ alpha' * X(:, I),
%   with I = optim_indexes. This alternation is the power iteration of
%   X(:, I) * X(:, I)', so alpha converges to the dominant spatial direction
%   (first left singular vector) of the selected samples, i.e. the
%   best rank-one approximation of X(:, I). Only the product alpha * s is
%   unique (the scale may move between alpha and s). Once alpha is fixed,
%   s is re-estimated on all the samples by projecting every sample onto
%   alpha, so that x_den = (I - alpha * pinv(alpha)) * X: the component along
%   alpha is removed and every other spatial direction is kept unchanged.
%   Fitting alpha on a segment (`optim_indexes`) where the common-mode noise
%   dominates avoids removing the strongest physiological component instead.
%
% Example:
%   % Common-mode removal from a multichannel recording, with the channel
%   % gains fitted on samples 10 to 100, baseline removed with a 0.5 Hz
%   % low-pass filter, and plots
%   [x_den, x_den_smoothed, s, alpha] = common_mode_noise_canceller(x, fs, 0.5, 15, 200, 10:100, true);
%
% Revision History:
%   2024: First release
%
% Authors:
%   Reza Sameni, 2024
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Parse optional arguments
if nargin > 2 && ~isempty(varargin{1})
    fc = varargin{1};
else
    fc = [];
end

if nargin > 3 && ~isempty(varargin{2})
    itr = varargin{2};
else
    itr = 10;
end

if nargin > 4 && ~isempty(varargin{3})
    lambda = varargin{3};
else
    lambda = 100;
end

if nargin > 5 && ~isempty(varargin{4})
    optim_indexes = varargin{4};
else
    optim_indexes = 1:size(x, 2);
end

if nargin > 6 && ~isempty(varargin{5})
    plot_results = varargin{5};
else
    plot_results = false;
end

% Baseline subtraction or low-pass filtering, based on `fc`
if ~isempty(fc)
    if fc == 0
        bl = mean(x, 2);
        x = x - bl;
    else
        bl = lp_filter_zero_phase(x, fc/fs);
        x = x - bl;
    end
else
    bl = [];
end

% Initial estimate of common-mode signal `s`: the cross-channel median (robust to single-channel activity)
s = median(x, 1);
s = s(:, optim_indexes);

% Alternating least squares on the selected samples (power iteration towards the rank-one fit)
for k = 1 : itr
    alpha = x(:, optim_indexes) / s; % channel gains given s
    s = alpha \ x(:, optim_indexes); % common-mode signal given the gains
end

% Common-mode signal over the whole record (projection of every sample onto alpha), then its removal
s = alpha \ x;
x_den = x - alpha * s;

if lambda > 0
    smoothing_order = 2; % 2nd order Tikhonov regularization
    x_den_smoothed = smoothness_prior_filter_tikhonov(x_den, smoothing_order, lambda);
else
    x_den_smoothed = x_den;
end

% Optional plotting of results
if plot_results
    figure;
    plot(x');
    hold on;
    plot(s, 'k', 'linewidth', 2);
    grid on;
    xlabel('Samples');
    ylabel('Amplitude');
    title('Original Signals with Estimated Common-Mode Signal');
    set(gca, 'fontsize', 14)

    figure;
    subplot(211);
    plot(x');
    grid on;
    title('Original Signals');
    xlabel('Samples');
    ylabel('Amplitude');
    set(gca, 'fontsize', 14)

    subplot(212);
    plot(x_den');
    grid on;
    title('Denoised Signals');
    xlabel('Samples');
    ylabel('Amplitude');
    set(gca, 'fontsize', 14)
end

