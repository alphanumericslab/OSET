% example_bp_features - Systolic, diastolic, mean and pulse pressure trends of a
%   continuous blood pressure waveform.
%
% Revision History:
%   2026 (v5.1.0): First version. Python twin:
%       python/examples/generic/example_bp_features.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Systolic, diastolic, mean and pulse pressure trends of a continuous blood pressure waveform
% A continuous blood pressure waveform (an arterial line, or a volume-clamp finger cuff) swings at every heart
% beat between the diastolic pressure (its trough) and the systolic pressure (its peak). bp_features finds the
% peak and the trough of every beat and returns the two pressures as smooth time series of the length of the
% waveform, with the mean arterial pressure MAP = SBP/3 + 2 DBP/3 and the pulse pressure PP = SBP - DBP.
%
% OSET has no blood pressure recording, so the waveform here is synthetic, with known systolic and diastolic
% pressures: each beat is a systolic wave followed by a smaller dicrotic wave, scaled between a diastolic
% pressure and a systolic pressure that change slowly, at a pulse rate that varies around 72 beats/min, with
% measurement noise.
%
% What to look for: one peak and one trough per beat, and envelopes that lie on the true systolic and diastolic
% pressures, within about 1 mmHg away from the two ends of the record. Try a faster change of the pressures
% (the envelopes follow only what is slower than f_trend), a pulse rate far from f_pulse, or a valid range that
% excludes part of the waveform.

clear
close all
clc
% matplotlib's default color cycle (tab10): the figures have the same colors as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% A synthetic blood pressure waveform with known pressures
% 120 s at 100 Hz, in mmHg. The pulse rate is 72 beats/min (1.2 Hz), modulated by +/-3 beats/min every 10 s.
% Within a beat (phase 0 to 1) the pulse is a systolic Gaussian wave at phase 0.25 followed by a dicrotic wave
% (0.35 of its height) at phase 0.55, scaled to span 0 to 1; the waveform is DBP(t) + (SBP(t) - DBP(t)) x pulse,
% with SBP(t) = 120 + 10 sin(2 pi t / 60) and DBP(t) = 80 + 5 sin(2 pi t / 90) mmHg. Uniform white noise of
% standard deviation 0.3 mmHg (rand after rng(0): the same numbers in MATLAB and Python) is added.
fs = 100.0; % Hz
t = (0 : floor(120 * fs) - 1) / fs; % s
f_pulse = 1.2; % Hz: 72 beats/min
phase = mod(f_pulse * t + 0.08 * sin(2 * pi * 0.1 * t), 1); % beat phase, 0 to 1
pulse = exp(-((phase - 0.25).^2) / (2 * 0.07^2)) + 0.35 * exp(-((phase - 0.55).^2) / (2 * 0.09^2));
pulse = (pulse - min(pulse)) / (max(pulse) - min(pulse)); % 0 at the trough, 1 at the peak
sbp_true = 120 + 10 * sin(2 * pi * t / 60); % mmHg
dbp_true = 80 + 5 * sin(2 * pi * t / 90); % mmHg
noise_sd = 0.3; % mmHg
rng(0);
bp = dbp_true + (sbp_true - dbp_true) .* pulse + noise_sd * sqrt(12) * (rand(1, numel(t)) - 0.5); % mmHg

%% The peak and the trough of every beat
% `bp_features` needs the expected pulse rate (here 1.2 Hz), which sets the window in which one maximum and one
% minimum are searched for; the trend cutoff keeps its default (0.05 Hz: changes slower than 20 s).
%
% What to look for in the figure (10 s of the record): one systolic peak (red) and one diastolic trough (blue) per
% beat; the dicrotic wave after each peak is not taken for a beat.
f_trend = 0.05; % Hz
feat = bp_features(bp, fs, f_pulse, f_trend);
i_sbp = feat.sbp_indexes;
i_dbp = feat.dbp_indexes;
num_beats_true = sum(diff(phase) < 0); % phase wraps: one per beat
fprintf('%d systolic peaks and %d diastolic troughs; %d beat starts in the record\n', numel(i_sbp), numel(i_dbp), ...
    num_beats_true);

t_lim = [30.0 40.0]; % s shown
figure('Position', [50 50 1400 450]);
plot(t, bp, 'k', 'LineWidth', 0.8); hold on;
plot(t(i_sbp), bp(i_sbp), 'rv', 'MarkerSize', 7, 'MarkerFaceColor', 'r');
plot(t(i_dbp), bp(i_dbp), 'b^', 'MarkerSize', 7, 'MarkerFaceColor', 'b');
xlim(t_lim);
xlabel('time (s)'); ylabel('pressure (mmHg)');
title('One systolic peak and one diastolic trough per beat');
legend({'blood pressure waveform', 'systolic peaks', 'diastolic troughs'}, 'Location', 'northeastoutside', ...
    'FontSize', 8);
grid on;

%% The pressure trends against the truth
% The systolic and diastolic series are the envelopes of the beat values, smoothed at `f_trend`. They are compared
% with the true pressures away from the first and last 20 s (1/`f_trend`), where the lowpass filter has signal on
% one side only.
%
% What to look for in the figure: the two envelopes (red and blue) lie on the true pressures (black dashes) and
% enclose the waveform (gray); the mean arterial pressure (green) is one third of the way from the diastolic to
% the systolic pressure.
sbp = feat.sbp;
dbp = feat.dbp;
inner = t >= 1 / f_trend & t <= t(end) - 1 / f_trend;
err_sbp = max(abs(sbp(inner) - sbp_true(inner))); % mmHg
err_dbp = max(abs(dbp(inner) - dbp_true(inner))); % mmHg
map_true = sbp_true / 3 + 2 * dbp_true / 3;
err_map = max(abs(feat.map(inner) - map_true(inner))); % mmHg
err_pp = max(abs(feat.pp(inner) - (sbp_true(inner) - dbp_true(inner)))); % mmHg
fprintf('largest errors from 20 s to 100 s: SBP %.2f, DBP %.2f, MAP %.2f, PP %.2f mmHg\n', err_sbp, err_dbp, ...
    err_map, err_pp);

figure('Position', [50 50 1400 500]);
plot(t, bp, 'Color', [0.8 0.8 0.8], 'LineWidth', 0.5); hold on;
plot(t, sbp, 'Color', line_colors(4, :), 'LineWidth', 2);
plot(t, dbp, 'Color', line_colors(1, :), 'LineWidth', 2);
plot(t, feat.map, 'Color', line_colors(3, :), 'LineWidth', 2);
plot(t, sbp_true, 'k--', 'LineWidth', 1);
plot(t, dbp_true, 'k--', 'LineWidth', 1, 'HandleVisibility', 'off');
xlim([0 t(end)]);
xlabel('time (s)'); ylabel('pressure (mmHg)');
err_max = max(err_sbp, err_dbp); % mmHg
title(sprintf('The envelopes follow the true pressures (largest error %.1f mmHg from 20 to 100 s)', err_max));
legend({'blood pressure waveform', 'systolic pressure (sbp)', 'diastolic pressure (dbp)', ...
    'mean arterial pressure (map)', 'true systolic and diastolic'}, 'Location', 'northeastoutside', 'FontSize', 8);
grid on;
