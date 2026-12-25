% example_erp_nsca - ERP enhancement by nonstationary component analysis (NSCA):
%   spatial filters ranked by evoked SNR.
%
% Revision History:
%   2019: First release (testERPCalculation_using_NSCA)
%   2026: Renamed (snake_case). Python twin:
%       python/examples/eeg/example_erp_nsca.py
%   2026: Rewritten as a narrated tutorial: the NSCA contrasts the covariance
%       of the average target response with that of the record (the
%       target-window vs non-target-window energy contrast found nothing above
%       random stimulus labels on this record); artifact rejection, a
%       random-label reference for the eigenvalues, the components against
%       the best channel, the spatial patterns and the reconstruction. The
%       same highpass, notch and lowpass preprocessing as the other ERP
%       examples.
%   2026: Renamed from test_erp_nsca (the test_ prefix is reserved for the unit tests).
%
% References:
%   R. Sameni, C. Jutten and M. B. Shamsollahi, "A deflation procedure for
%   subspace decomposition," IEEE Transactions on Signal Processing,
%   58(4):2363-2374, 2010, doi:10.1109/TSP.2009.2037353.
%   R. Sameni and C. Gouy-Pailler, "An iterative subspace denoising algorithm
%   for removing electroencephalogram ocular artifacts," Journal of
%   Neuroscience Methods, 225:97-105, 2014, doi:10.1016/j.jneumeth.2014.01.024.
%   J. M. Leski, "Robust weighted averaging," IEEE Transactions on
%   Biomedical Engineering, 49(8):796-804, 2002, doi:10.1109/TBME.2002.800757.
%
% Reza Sameni, 2019-2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% ERP enhancement by nonstationary component analysis (NSCA): spatial filters ranked by evoked SNR
% An event-related potential (ERP) is spread over the electrodes with a fixed spatial pattern, while
% the background EEG that buries it has other patterns. A linear combination of the channels (a
% spatial filter) $y(t) = w^T x(t)$ can therefore raise the ERP above the background more than any
% single channel. Nonstationary component analysis (NSCA, `nsca`) finds such combinations by a
% generalized eigenvalue decomposition (GEVD) of two covariance matrices: it maximizes
%
% $$\lambda(w) = \frac{w^T B w}{w^T C w},$$
%
% the ratio of the energy of $y$ over one set of samples ($B$) to its energy over another ($C$).
% Here $B$ is the covariance of the average response to the target stimuli (the stimulus-locked,
% evoked part of the EEG, 0-800 ms after the stimuli) and $C$ the covariance of the whole record, so
% $\lambda_k$ is the evoked signal-to-noise ratio of component $k$ and the components come out ranked
% by it. Because the evoked part is averaged over the trials before the energy is measured, the
% components follow the activity that repeats at every stimulus, not the ongoing EEG that happens to
% be large after some stimuli. The same GEVD is the core of the deflation procedure of Sameni,
% Jutten and Shamsollahi (2010) and of the ocular artifact removal of `example_eog_removal`.
%
% What you will see: the data and the target windows; the generalized eigenvalues, the first three
% above what random stimulus labels give; the target and non-target ERPs of the first
% components against the best single channel; the spatial patterns of the components; and the ERP
% reconstructed from the first components in channel space. Try `m` (the number of components kept)
% or the non-target response as $B$.

clear
close all
clc

%% Data and preprocessing
% The whole P300 recording (16 EEG channels, 512 Hz, 262 s, 80 target and 400 non-target stimuli);
% the amplitude units of the record are not documented (amplitudes in $10^{-6}$ record units, see
% `example_erp_extractor_rwa`), and the electrode positions neither. As in the other ERP examples, zero-
% phase filters remove the drift (highpass at `f_highpass` = 0.1 Hz), the power line (notch at
% `f_line`: 50 Hz in Europe, Asia, Africa and Oceania, 60 Hz in the Americas; 50 Hz for this record)
% and the activity above the ERP band (lowpass at `f_lowpass` = 30 Hz).
%
% Artifact rejection: a stimulus whose response window (0-800 ms) has a peak amplitude above
% `k_reject` = 5 times the median peak of all the windows holds an electrode or movement artifact,
% not EEG (the ERPs are a few percent of the background). Such stimuli are discarded, and their
% windows are left out of the covariance of the record.
rec = load('eeg_0004.mat'); % Sample ERP data provided by Dr. Marco Congedo
fs = rec.fs;
x = rec.data(1:16, :);
target_indexes = find(rec.data(17, :) == 33285); % target stimuli
nontarget_indexes = find(rec.data(17, :) == 33286); % non-target stimuli
f_highpass = 0.1; % highpass cutoff (Hz)
f_line = 50.0;    % power-line frequency (Hz): 50 Hz (Europe, Asia, Africa, Oceania) or 60 Hz (Americas)
q_notch = 30.0;   % quality factor of the notch: -3 dB bandwidth f_line / q_notch = 1.7 Hz
f_lowpass = 30.0; % ERP lowpass cutoff (Hz)
x = x - mean(x, 2);
x = x - lp_filter_zero_phase(x, f_highpass / fs);
x = notch_filter_iir(x, fs, f_line, 'q', q_notch);
x = lp_filter_zero_phase_2nd(x, f_lowpass / fs);
[N, T] = size(x);
scale = 1e6;          % amplitudes in 1e-6 record units
t = (0 : T - 1) / fs;
post = round(0.8 * fs); % response window after the stimuli (samples)
pre = round(0.2 * fs);  % pre-stimulus part of the trials (samples)
k_reject = 5;           % artifact rejection: peak above k_reject times the median peak
stimuli = sort([target_indexes, nontarget_indexes]);
stimuli = stimuli(stimuli - pre >= 1 & stimuli + post - 1 <= T);
peak = zeros(1, numel(stimuli));
for k = 1 : numel(stimuli)
    peak(k) = max(max(abs(x(:, stimuli(k) : stimuli(k) + post - 1))));
end
rejected = stimuli(peak > k_reject * median(peak));
keep = true(1, T);
for i = rejected
    keep(i : i + post - 1) = false;
end
background = find(keep); % the samples of the record used for C
target_indexes = intersect(target_indexes, setdiff(stimuli, rejected));
nontarget_indexes = intersect(nontarget_indexes, setdiff(stimuli, rejected));
stimuli = sort([target_indexes, nontarget_indexes]);
fprintf('%d stimuli rejected (from %.1f to %.1f s); %d target and %d non-target trials kept\n', ...
    numel(rejected), min(t(rejected)), max(t(rejected)), numel(target_indexes), numel(nontarget_indexes));

%% The target windows
% The response window of each target stimulus (0 to 800 ms after it, shaded) on four seconds of the
% first channel; the non-target stimuli are marked in blue. The windows overlap the responses to
% the neighbouring stimuli: only the average over the trials isolates the target response.
t0 = 20.0; t1 = 24.0; % excerpt (s)
I = t >= t0 & t < t1;
figure('Units', 'inches', 'Position', [1 1 14 3.5]);
hold on
ti = t(target_indexes); ti = ti(ti >= t0 - 0.8 & ti < t1);
for k = 1 : numel(ti)
    hr = xregion(ti(k), ti(k) + post / fs, 'FaceColor', 'r', 'FaceAlpha', 0.15);
end
tn = t(nontarget_indexes); tn = tn(tn >= t0 & tn < t1);
for k = 1 : numel(tn)
    hb = xline(tn(k), 'b', 'linewidth', 1);
end
hk = plot(t(I), scale * x(1, I), 'k', 'linewidth', 0.8);
xlim([t0, t1]);
xlabel('Time (s)'); ylabel('10^{-6} record units');
title('Target response windows (0-800 ms after each target stimulus)');
legend([hr, hb, hk], 'target response window', 'non-target stimulus', 'EEG channel 1', 'Location', 'eastoutside');
grid on; box on

%% NSCA of the average target response against the record
% The average target response (robust weighted average of the trials, channel by channel) is
% appended to the record, so that `nsca` takes $B$ over the appended samples and $C$ over the
% record. `lambda(k)` is then the evoked SNR of component $k$: the energy of its average target
% response over its energy in the record. To tell a real evoked component from what averaging as
% many stimuli gives, NSCA is repeated with 20 random draws of the same number of stimuli as
% "targets" (`rand`, from MATLAB's default random state in both languages).
[y, W, A, B, C, lambda] = evoked_nsca(x, target_indexes, post, background);
y = y(:, 1 : T); % the components over the record (the appended samples dropped)
rng('default');
num_draws = 20;
lambda_null = zeros(num_draws, N);
for r = 1 : num_draws
    [~, perm] = sort(rand(1, numel(stimuli)));
    [~, ~, ~, ~, ~, lambda_null(r, :)] = evoked_nsca(x, sort(stimuli(perm(1 : numel(target_indexes)))), post, background);
end
null_max = max(lambda_null, [], 1);
fprintf('generalized eigenvalues 1-4: %s | largest of the random draws: %s\n', ...
    strjoin(compose('%.4f', lambda(1:4)), ' '), strjoin(compose('%.4f', null_max(1:4)), ' '));

%% The generalized eigenvalues
% The evoked SNR of the components, sorted, with the largest value of each rank over the random
% stimulus draws: the first three components exceed it and carry a response specific to the
% targets; from the fourth on, the eigenvalues are those of averaging any stimuli.
figure('Units', 'inches', 'Position', [1 1 14 4.5]);
semilogy(1 : N, lambda, 'ko-');
hold on
semilogy(1 : N, null_max, 's--', 'color', 0.5 * [1 1 1]);
xticks(1 : N);
xlabel('Component (sorted by generalized eigenvalue)'); ylabel('\lambda_k (evoked SNR)');
title('Generalized eigenvalues of the NSCA');
legend('target stimuli', sprintf('largest of %d random draws', num_draws), 'Location', 'eastoutside');
grid on; box on

%% Components against the best channel
% The target (red) and non-target (blue) ERPs, robust weighted averages from 200 ms before to 800 ms
% after the stimuli, of the first three components and of the channel with the largest evoked SNR
% (the same ratio as $\lambda$, computed per channel). Each signal is divided by its standard
% deviation over the record, so the curves are in the same, dimensionless units and their heights
% compare the evoked SNRs. The sign of a component is arbitrary. The first components separate the
% target and non-target responses far more than the best channel, whose evoked SNR is more than ten
% times lower (printed).
tt = 1000 * (-pre : post - 1) / fs;
avg_t = average_response(x, target_indexes, post);
snr_ch = var(avg_t, 1, 2) ./ var(x(:, background), 1, 2); % evoked SNR of each channel
[~, best] = max(snr_ch);
fprintf('evoked SNR: component 1 %.4f, best channel (%d) %.4f\n', lambda(1), best, snr_ch(best));
figure('Units', 'inches', 'Position', [1 1 14 4]);
tl = tiledlayout(1, 4, 'TileSpacing', 'compact');
sigs = {y(1, :), y(2, :), y(3, :), x(best, :)};
names = {'component 1', 'component 2', 'component 3', sprintf('channel %d', best)};
for i = 1 : 4
    s = sigs{i};
    sd = std(s(background), 1);
    nexttile;
    hold on
    xregion(250, 500, 'FaceColor', 0.9 * [1 1 1], 'HandleVisibility', 'off');
    plot(tt, erp(s, target_indexes, pre, post) / sd, 'r', 'linewidth', 2);
    plot(tt, erp(s, nontarget_indexes, pre, post) / sd, 'b', 'linewidth', 2);
    title(names{i});
    xlabel('Time after the stimulus (ms)');
    if i == 1, ylabel('ERP / SD of the signal'); lgd = legend('target', 'non-target'); lgd.Layout.Tile = 'east'; end
    grid on; box on; axis tight
end
title(tl, 'Target and non-target ERPs of the first NSCA components and of the best channel (shaded: 250-500 ms)');

%% Spatial patterns
% The columns of the mixing matrix $A = W^{-1}$: how much each component contributes to each channel
% (the electrode positions are not documented, so the patterns are drawn as bar charts over the
% channel numbers).
figure('Units', 'inches', 'Position', [1 1 14 3.8]);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact');
for k = 1 : 3
    nexttile;
    bar(1 : N, scale * A(:, k), 'FaceColor', 0.4 * [1 1 1]);
    xticks(1 : 3 : N);
    title(sprintf('Spatial pattern of component %d', k));
    xlabel('Channel');
    if k == 1, ylabel('10^{-6} record units'); end
    grid on; box on
end

%% ERP reconstructed from the first components
% Keeping the first `m` = 2 components and back-projecting them to the channels,
% $x_m(t) = A_{:,1:m}\, y_{1:m}(t)$, keeps the target-specific activity and removes the rest. The target
% ERPs of the raw channels (grey) and of the reconstruction (red) on four channels: the
% reconstruction keeps the evoked waves and drops the background that remains in the raw average.
% Channel 9, which the first two components hardly reach (see their spatial patterns), gets a flat
% reconstruction: its raw average is mostly background.
m = 2;
x_rec = A(:, 1 : m) * y(1 : m, :);
figure('Units', 'inches', 'Position', [1 1 14 4]);
tl = tiledlayout(1, 4, 'TileSpacing', 'compact');
chs = [1 5 9 13];
for i = 1 : 4
    c = chs(i);
    nexttile;
    hold on
    xregion(250, 500, 'FaceColor', 0.9 * [1 1 1], 'HandleVisibility', 'off');
    plot(tt, scale * erp(x(c, :), target_indexes, pre, post), 'color', 0.5 * [1 1 1], 'linewidth', 1.2);
    plot(tt, scale * erp(x_rec(c, :), target_indexes, pre, post), 'r', 'linewidth', 2);
    title(sprintf('Channel %d', c));
    xlabel('Time after the stimulus (ms)');
    if i == 1, ylabel('Target ERP (10^{-6} record units)'); lgd = legend('raw channel', sprintf('first %d components', m)); lgd.Layout.Tile = 'east'; end
    grid on; box on; axis tight
end

function avg = average_response(x, idx, post)
% Robust weighted average of the responses (0-800 ms) to the stimuli idx, channels x post.
avg = zeros(size(x, 1), post);
for c = 1 : size(x, 1)
    X = zeros(numel(idx), post);
    for k = 1 : numel(idx)
        X(k, :) = x(c, idx(k) : idx(k) + post - 1);
    end
    avg(c, :) = robust_weighted_average(X);
end
end

function [y, W, A, B, C, lambda] = evoked_nsca(x, idx, post, background)
% NSCA of the average response to the stimuli idx (B) against the record (C).
T = size(x, 2);
xa = [x, average_response(x, idx, post)];
[y, W, A, B, C, lambda] = nsca(xa, T + 1 : T + post, background);
end

function e = erp(s, idx, pre, post)
% RWA of the trials of s (one signal) from -200 to +800 ms, pre-stimulus mean removed.
X = zeros(numel(idx), pre + post);
for k = 1 : numel(idx)
    X(k, :) = s(idx(k) - pre : idx(k) + post - 1) - mean(s(idx(k) - pre : idx(k) - 1));
end
e = robust_weighted_average(X);
end
