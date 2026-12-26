function [qt_ml, qt_bys] = qt_analysis_gaussian_fit(ecg, fs, varargin)
% qt_analysis_gaussian_fit - QT interval of every beat and channel by Gaussian fits of the Q and T
%   waves, by maximum likelihood (ML) and Bayesian (BYS) estimation.
%
%   For each channel: the baseline is removed (median then moving-average
%   filters of 0.75 s and 0.9 s), the R-peaks are detected
%   (peak_det_amp_threshold), one Gaussian kernel is fitted to the Q and T
%   segments of every beat by maximum likelihood (qt_params_gaus_fit_cl),
%   and the fits are repeated as Bayesian (maximum a posteriori) estimates
%   with a prior given by the mean and covariance of the ML estimates of all
%   beats. The wave onset (offset) is the kernel center minus (plus) beta = 3
%   kernel widths, and the QT interval runs from the Q-wave onset to the
%   T-wave offset. The Bayesian fits use the per-beat segments returned by
%   the ML fits. qt_estimator_sum_of_gaussians is the later version of this
%   analysis, with more settings and the wave boundaries in its output.
%
% Syntax:
%   [qt_ml, qt_bys] = qt_analysis_gaussian_fit(ecg, fs)
%   [qt_ml, qt_bys] = qt_analysis_gaussian_fit(ecg, fs, soi, var_noise, plot_results)
%
% Inputs:
%   ecg: ECG, channels x samples (a vector is a single channel; any amplitude
%       unit).
%   fs: Sampling frequency (Hz).
%   soi (optional): Segments of interest (s, relative to the R-peak), a
%       structure with fields q = [q_start, q_end] and t = [t_start, t_end].
%       Default: q = [-0.080, -0.020], t = [0.1, 0.5].
%   var_noise (optional): Variance of the additive noise of the Bayesian fit
%       ((units of ecg)^2).
%       Default: the ECG variance divided by 1e10 (an SNR of 100 dB, as in
%       qt_estimator_sum_of_gaussians).
%   plot_results (optional): Plot the fitted kernels and the Q onsets and T
%       offsets of every channel (true/false). Default: false.
%
%   Any of soi and var_noise can be empty ([]) to use its default.
%
% Outputs:
%   qt_ml: 1 x C cell array: the ML QT intervals (s) of the beats of each
%       channel (NaN for the beats whose segments fall outside the record).
%   qt_bys: 1 x C cell array: the Bayesian QT intervals (s).
%
% Requirements:
%   Optimization Toolbox (via gaus_fit)
%
% Notes:
%   The Gaussian fits are unbounded (automatic initialization of
%   qt_params_gaus_fit_cl; kept as in the original):
%   a fitted width can be negative (about one beat-lead in three on QTDB and
%   LUDB), which swaps the onset and offset of that wave and shortens the
%   QT, and the QTs are not range-checked: they can be negative or longer
%   than 0.7 s. Callers should screen them (e.g. keep 0.2 to 0.6 s, as
%   qt_estimator_sum_of_gaussians does with shortest_qt and widest_qt).
%   MATLAB and Python can converge to different solutions of an unbounded
%   fit. See the notes of qt_params_gaus_fit_cl.
%
% References:
%   Fattahi, Davood, and Reza Sameni. "Cramér-Rao Lower Bounds of
%   Model-Based Electrocardiogram Parameter Estimation." IEEE Transactions
%   on Signal Processing 70 (2022): 3181-3192, doi:10.1109/TSP.2022.3182113.
%
% Revision History:
%   2021: First release
%   2026: Renamed from QT_analysis_GaussianFit (snake_case);
%       QT_analysis_GaussianFit remains as a deprecated wrapper. The ECG is
%       channels x samples (it was samples x channels; the deprecated wrapper
%       transposes). The second output is the Bayesian QT interval (it was
%       the ML QT interval of qtIntGausFit_v2, and the Bayesian estimates were
%       discarded); the prior ignores the beats without an ML estimate (NaN);
%       the default noise variance is var(ecg)/1e10 (it was 0: a singular
%       Bayesian fit). The ML QT interval is that of the ML fit over soi
%       (it was computed by qtIntGausFit_v1 with the default segments, so a
%       given soi was ignored; same values with the default soi). Removed
%       the unused qtIntGausFit_v2/v3 and ecgWavesSoI_RR/ecgWavesSoI_k
%       estimates.
%   2026: Help: the unbounded automatic Gaussian fits are documented
%       (negative widths swap the wave boundaries; the QTs are not
%       range-checked); kept unbounded
%   2026 (v5.1.0): a channel with one detected R-peak gives one QT (the R-peak
%       was read as a heart rate and the detector was run again); a channel
%       without R-peaks gives empty QTs without a second detection; with
%       fewer than two beats with an ML fit there is no prior, and the
%       Bayesian QTs are NaN (it stopped with an error)
%
% Authors:
%   Davood Fattahi, 2021
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Default segments of interest (s from the R-peak): Q wave 80 to 20 ms before, T wave 0.1 to 0.5 s after.
soi = struct('q', [-0.080, -0.020], 't', [.1, .5]);
if nargin > 2 && ~isempty(varargin{1})
    soi = varargin{1};
end
var_noise = [];
if nargin > 3
    var_noise = varargin{2};
end
plot_results = false;
if nargin > 4
    plot_results = varargin{3};
end

if isvector(ecg)
    ecg = ecg(:)';
end
num_ch = size(ecg, 1);
tst = (0 : size(ecg, 2) - 1) / fs; % time stamps

% Baseline removal: a median filter rejects the QRS and T waves, then a moving average smooths the baseline.
w1 = .75; % window length of the median filter (s)
w2 = .9;  % window length of the moving-average filter (s)
ecg = ecg - baseline_sliding_window(baseline_sliding_window(ecg, round(w1*fs), 'md'), round(w2*fs), 'mn');

beta = 3; % onset/offset at the kernel center -/+ 3 kernel widths
options = struct('SpecifyObjectiveGradient', true);
qt_ml = cell(1, num_ch);
qt_bys = cell(1, num_ch);
for ch = 1 : num_ch
    x = ecg(ch, :);
    [~, rpeaks] = peak_det_amp_threshold(x, 70/60/fs, .6, 2, 'MEDIAN');

    % Maximum likelihood: one Gaussian kernel per Q and T segment of every beat
    % (the level-corrected fits of qt_params_gaus_fit_cl, on the R-peaks detected here whatever their number)
    [ml_params, rpeaks, soi_ml, wave_ml, qt_ml{ch}] = qt_params_gaus_fit_engine(true, x, fs, ...
        {rpeaks, [], soi, [], [], beta, options}, true);

    % Bayesian (MAP), with a Gaussian prior on the kernel parameters: the mean and covariance of the ML estimates
    % of all beats, the beats without an ML fit (NaN) left out. The noise variance weighs the data against
    % the prior.
    pr_mu.q = mean(ml_params.q, 2, 'omitnan');
    pr_cov.q = cov(ml_params.q', 'omitrows');
    pr_mu.t = mean(ml_params.t, 2, 'omitnan');
    pr_cov.t = cov(ml_params.t', 'omitrows');
    if isempty(var_noise)
        vn = var(x) / 1e10;
    else
        vn = var_noise;
    end
    if min(sum(~any(isnan(ml_params.q(:, :)), 1)), sum(~any(isnan(ml_params.t(:, :)), 1))) < 2
        % Fewer than two beats with an ML fit: the prior covariance is not defined, so there is no Bayesian fit.
        bys_params = struct('q', nan(size(ml_params.q)), 't', nan(size(ml_params.t)));
        soi_bys = soi_ml;
        wave_bys = struct('q', nan(size(wave_ml.q)), 't', nan(size(wave_ml.t)));
        qt_bys{ch} = nan(size(qt_ml{ch}));
    else
        [bys_params, ~, soi_bys, wave_bys, qt_bys{ch}] = qt_params_gaus_fit_engine(true, x, fs, ...
            {rpeaks, [], soi_ml, [], [], beta, pr_mu, pr_cov, vn}, true);
    end

    if plot_results
        plot_fits(tst, x, fs, rpeaks, ml_params, soi_ml, wave_ml, sprintf('ML framework, channel %d', ch));
        plot_fits(tst, x, fs, rpeaks, bys_params, soi_bys, wave_bys, sprintf('BYS framework, channel %d', ch));
    end
end
end

function plot_fits(tst, x, fs, rpeaks, params, soi, wave, ttl)
% Plots one channel with the fitted Q and T kernels of every beat and the Q onsets and T offsets; beats without
% a fit (NaN segment) are skipped, and the legend lists only the items drawn.
figure;
p1 = plot(tst, x);
hold on;
p2 = []; p4 = [];
for j = 1 : length(rpeaks)
    if isnan(soi.q(j, 1)) || isnan(soi.t(j, 1)), continue; end
    tq = soi.q(j, 1) : 1/fs : soi.q(j, 2);
    tt = soi.t(j, 1) : 1/fs : soi.t(j, 2);
    t0 = tst(rpeaks(j));
    p2 = plot(tq + t0, gaus_val(tq, params.q(:, j)), 'r-');
    plot(tt + t0, gaus_val(tt, params.t(:, j)), 'r-');
    idx = rpeaks(j) + floor(fs * [wave.q(1, j), wave.t(2, j)]);
    idx = idx(~isnan(idx) & idx >= 1 & idx <= length(x));
    if ~isempty(idx)
        p4 = plot(tst(idx), x(idx), 'c*');
    end
end
handles = [p1, p2, p4];
legend(handles, [{'ecg'}, repmat({'Gaussians'}, 1, ~isempty(p2)), repmat({'Q onset / T offset'}, 1, ~isempty(p4))]);
xlabel('time (s)');
title(ttl);
grid on;
end
