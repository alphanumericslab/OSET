% example_ecg_derived_respiration - Respiration from the ECG: R-peak amplitude
%   modulation, fusion of the leads and breath detection.
%
% Revision History:
%   2026 (v5.1.0): First version. Python twin:
%       python/examples/ecg/example_ecg_derived_respiration.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Respiration from the ECG: R-peak amplitude modulation, fusion of the leads and breath detection
% Breathing moves the heart relative to the electrodes and changes the impedance of the thorax, so the
% amplitude of the R wave rises and falls with every breath. resp_est_ecg reads this modulation: one amplitude
% per beat, interpolated on a uniform time grid and band-pass filtered in the respiratory band. Each lead sees
% the modulation with its own depth and sign; resp_fusion_pca combines the estimates of the leads into their
% first principal component, and resp_features finds the breaths of the result and the breath-to-breath period.
%
% The example first checks the estimator on a synthetic ECG whose R amplitudes follow a known respiration, and
% then applies the three functions to the 12 standard leads of the PTB record ecg_0009 (60 s at 1000 Hz, in mV),
% which has no respiration channel: there the check is the agreement between the leads.
%
% What to look for: on the synthetic ECG the estimate follows the true respiration; on the real record the
% leads show the same wave (some upside down), their first principal component explains most of their variance,
% and the breaths found on it give a steady rate of about 19 breaths/min. Try a single lead instead of the
% fusion, a narrower respiratory band, or a respiration faster than half the heart rate in the synthetic ECG
% (the beats then sample it too slowly and the estimate is aliased).
%
% Reference: P. H. Charlton et al., "An assessment of algorithms to estimate respiratory rate from the
% electrocardiogram and photoplethysmogram," Physiol. Meas., 37(4):610-626, 2016,
% doi:10.1088/0967-3334/37/4/610.

clear
close all
clc
% matplotlib's default color cycle (tab10): the figures have the same colors as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% The record and its R peaks
% The 12 standard leads of ecg_0009 (mV). The baseline of every lead (a zero-phase lowpass at 0.5 Hz, below the
% heart rate) is removed, since the amplitude of a beat is read at its R peak. The R peaks are detected on lead II
% with `peak_det_likelihood` and used for all the leads (sample indexes: 0-based in Python, 1-based in MATLAB).
rec = load('ecg_0009.mat');
fs = rec.fs; % Hz
lead_names = strsplit(rec.channel_names, ',');
lead_names = lead_names(1 : 12);
f_baseline = 0.5; % Hz, cutoff of the baseline estimate
ecg = rec.data(1 : 12, :); % mV
ecg = ecg - lp_filter_zero_phase(ecg, f_baseline / fs);
lead = 2; % lead II (1-based)
[~, r_idx] = peak_det_likelihood(ecg(lead, :), fs);
t_ecg = (0 : size(ecg, 2) - 1) / fs; % s
heart_rate = 60 * fs / mean(diff(r_idx)); % beats/min
fprintf('%d R peaks, mean heart rate %.1f beats/min\n', numel(r_idx), heart_rate);

%% A synthetic ECG with a known respiration
% Every R peak of the record becomes a Gaussian R wave (width 10 ms) whose amplitude is 1 + 0.2 sin(2 pi 0.25 t) mV
% at the time t of the beat: a respiration of 15 breaths/min with a modulation depth of 20%, sampled by the real,
% irregular heart beats. Uniform white noise (standard deviation 0.02 mV, rand after rng(0): the same numbers in
% MATLAB and Python) is added. `resp_est_ecg` returns the estimate at 10 Hz, with zero mean and unit variance, so
% the true respiration is scaled in the same way before the comparison.
%
% What to look for in the figure: the R peaks (red) rise and fall slowly (top); the estimate read from them
% (bottom) lies on the true respiration, except in the first and last seconds, where the band-pass filter has no
% signal on one side.
f_true = 0.25; % Hz, true respiratory rate
depth = 0.2; % modulation depth of the R amplitude
w_r = 0.010; % s, width of the synthetic R wave
noise_sd = 0.02; % mV
rng(0);
ecg_syn = noise_sd * sqrt(12) * (rand(1, numel(t_ecg)) - 0.5); % mV
for r = r_idx(:)'
    seg = max(r - 50, 1) : min(r + 50, numel(t_ecg));
    ecg_syn(seg) = ecg_syn(seg) + (1 + depth * sin(2 * pi * f_true * t_ecg(r))) ...
        * exp(-((t_ecg(seg) - t_ecg(r)).^2) / (2 * w_r^2));
end
[resp_syn, t_resp] = resp_est_ecg(ecg_syn, fs, r_idx);
fs_resp = 10.0; % Hz, the default output rate of resp_est_ecg
resp_true = sin(2 * pi * f_true * t_resp);
resp_true = resp_true / std(resp_true);
inner = t_resp >= 5 & t_resp <= t_resp(end) - 5; % away from the two ends
c = corrcoef(resp_syn(inner), resp_true(inner));
corr_syn = c(1, 2);
fprintf('synthetic ECG: correlation of the estimate with the true respiration %.3f\n', corr_syn);

t_view = 30.0; % s shown
figure('Position', [50 50 1400 600]);
ax1 = subplot(2, 1, 1);
plot(t_ecg, ecg_syn, 'k', 'LineWidth', 0.6); hold on;
plot(t_ecg(r_idx), ecg_syn(r_idx), 'rv', 'MarkerSize', 5, 'MarkerFaceColor', 'r');
ylabel('amplitude (mV)');
title('Synthetic ECG: the R amplitudes follow a respiration of 15 breaths/min');
legend({'synthetic ECG', 'R peaks'}, 'Location', 'northeastoutside', 'FontSize', 8);
grid on; xlim([0 t_view]);
ax2 = subplot(2, 1, 2);
plot(t_resp, resp_true, 'Color', [0.5 0.5 0.5], 'LineWidth', 3); hold on;
plot(t_resp, resp_syn, 'Color', line_colors(1, :), 'LineWidth', 1.2);
ylabel('respiration (unit variance)'); xlabel('time (s)');
title(sprintf('The estimate follows the true respiration (correlation %.2f)', corr_syn));
legend({'true respiration', 'resp\_est\_ecg'}, 'Location', 'northeastoutside', 'FontSize', 8);
grid on; xlim([0 t_view]);
linkaxes([ax1 ax2], 'x');

%% One estimate per lead of the real record
% `resp_est_ecg` is applied to each of the 12 leads with the same R peaks. The sign of an estimate depends on the
% lead (the R wave of aVR is negative, for example), and so does its quality: a lead in which the R amplitude
% changes little with breathing gives a noisier estimate.
%
% What to look for in the figure: four of the leads, one below the other (each has unit variance; they are
% shifted by 4 for display). The same slow wave, of a period of about 3 s, is seen in all of them; some of them
% are inverted with respect to the others.
resp_leads = zeros(size(ecg, 1), numel(t_resp));
for k = 1 : size(ecg, 1)
    resp_leads(k, :) = resp_est_ecg(ecg(k, :), fs, r_idx);
end
shown = [1 2 7 11]; % leads I, II, V1 and V5 (1-based)
figure('Position', [50 50 1400 500]);
for j = 1 : numel(shown)
    plot(t_resp, resp_leads(shown(j), :) - 4 * (j - 1), 'Color', line_colors(j, :), 'LineWidth', 1.2); hold on;
end
set(gca, 'YTick', -4 * (numel(shown) - 1 : -1 : 0), 'YTickLabel', upper(lead_names(shown(end : -1 : 1))));
xlabel('time (s)'); ylabel('respiration estimate of the lead (unit variance, shifted)');
title('ecg\_0009: the R amplitudes of the leads carry the same respiratory wave');
legend(strcat({'lead '}, upper(lead_names(shown))), 'Location', 'northeastoutside', 'FontSize', 8);
grid on; xlim([0 t_resp(end)]);

%% Fusion of the leads
% `resp_fusion_pca` standardizes the estimates and returns their first principal component: the combination of
% the leads with the largest variance, in which the respiration (common to the leads) adds up and the errors
% (specific to each lead) do not. Lead II sets the sign. The fraction of the variance that the component explains
% measures how much the leads have in common: 1/12 for unrelated leads, 1 for identical ones.
%
% What to look for in the figure: the estimates of the 12 leads (gray, each with the sign that agrees with the
% component) scatter around the fused respiration (blue), which is smoother than any of them.
[resp_pc1, explained, channels] = resp_fusion_pca(resp_leads, lead);
signs = sign(resp_leads * resp_pc1(:))'; % +1 for the leads in phase with the component, -1 for the inverted ones
fprintf('%d leads used; the first principal component explains %.1f%% of the variance\n', numel(channels), ...
    100 * explained);
fprintf('inverted leads: %s\n', strjoin(upper(lead_names(signs < 0)), ', '));

figure('Position', [50 50 1400 450]);
h = plot(t_resp, (signs(:) .* resp_leads)', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.6); hold on;
h2 = plot(t_resp, resp_pc1, 'Color', line_colors(1, :), 'LineWidth', 2);
xlabel('time (s)'); ylabel('respiration (unit variance)');
title(sprintf('The first principal component of the leads explains %.0f%% of their variance', 100 * explained));
legend([h(1) h2], {'the 12 leads (sign aligned)', 'resp\_fusion\_pca'}, 'Location', 'northeastoutside', 'FontSize', 8);
grid on; xlim([0 t_resp(end)]);

%% Breaths and respiratory rate
% `resp_features` finds the breaths (the maxima of the respiration) and the breath-to-breath period. Its inputs
% are set for this signal: the fused respiration has unit variance and no spikes, so the spike threshold (in the
% unit of the signal) is set to 3; the signal is sampled at 10 Hz, so the smoothing cutoff is 1 Hz (it must be
% below 5 Hz, half the sampling frequency). The other inputs keep their defaults (an initial rate of 15
% breaths/min, which the function refines).
%
% What to look for in the figure: one mark per breath on the fused respiration (top) and the rate of each breath
% (bottom). From 10 s on the rate is steady around its median. In the first 10 s the R amplitudes change little
% (shallow breathing, or none): the marks there are far apart and the low rates they give are not reliable, which
% is why the median, and not the mean, summarizes the record.
spike_threshold = 3.0; % in the unit of the signal (here: standard deviations)
f_resp = 0.25; % Hz, initial respiratory rate
f_trend = 0.05; % Hz
f_smooth = 1.0; % Hz
feat = resp_features(resp_pc1, fs_resp, spike_threshold, f_resp, f_trend, f_smooth);
breaths = feat.breath_indexes;
rate = feat.rate; % breaths/min
rate_median = median(rate);
fprintf('%d breaths, median rate %.1f breaths/min\n', numel(breaths), rate_median);

figure('Position', [50 50 1400 600]);
ax1 = subplot(2, 1, 1);
plot(t_resp, resp_pc1, 'Color', line_colors(1, :), 'LineWidth', 1.2); hold on;
plot(t_resp(breaths), resp_pc1(breaths), 'rv', 'MarkerSize', 7, 'MarkerFaceColor', 'r');
ylabel('respiration (unit variance)');
title(sprintf('%d breaths in %.0f s', numel(breaths), t_resp(end)));
legend({'fused respiration', 'breaths (resp\_features)'}, 'Location', 'northeastoutside', 'FontSize', 8);
grid on; xlim([0 t_resp(end)]);
ax2 = subplot(2, 1, 2);
plot(t_resp(breaths), rate, 'o-', 'Color', line_colors(2, :)); hold on;
yline(rate_median, 'k--', 'LineWidth', 1);
ylabel('respiratory rate (breaths/min)'); xlabel('time (s)');
title('Breath-to-breath respiratory rate');
legend({'rate of each breath', sprintf('median %.1f breaths/min', rate_median)}, 'Location', 'northeastoutside', ...
    'FontSize', 8);
grid on; xlim([0 t_resp(end)]);
linkaxes([ax1 ax2], 'x');
