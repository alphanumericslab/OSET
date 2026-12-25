% example_ppg_fiducials - PPG fiducial points and pulse timing features,
%   guided by the R peaks of a simultaneous ECG.
%
% Revision History:
%   2026: First release. Python twin:
%       python/examples/ecg/example_ppg_fiducials.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% PPG fiducial points and pulse timing features, guided by the R peaks of a simultaneous ECG
% The photoplethysmogram (PPG) is the optical pulse wave of the blood volume at a finger or an ear. Each beat
% has an onset (foot), a systolic peak, a dicrotic notch (the closure of the aortic valve) and a diastolic
% peak. With a simultaneous ECG, every PPG beat is searched for after its R peak: fiducial_det_ppg finds the
% four points of every beat, and ppg_interval_features summarizes their timing (onset to systolic peak,
% systole, diastole and pulse interval: mean, RMSSD and SD, all in ms).
%
% OSET has no PPG recording, so the PPG here is synthetic, built on real heart beats: the R peaks of lead II of
% the PTB record ecg_0008 are moved to a 250 Hz PPG time base and every beat adds a systolic and a smaller
% diastolic Gaussian wave after its R peak. Unlike a fixed pulse, the synthetic beats vary: the pulse arrival
% time (R peak to systolic peak) and the delay of the diastolic wave change from beat to beat, as with blood
% pressure and respiration, and a respiratory baseline and white noise are added. Since every wave is known,
% the true fiducial points of every beat are known too, and the detector can be checked against them.
%
% What to look for: the detected points (coloured) against the true ones (black crosses). The dicrotic notch and
% the diastolic peak are within a few ms; the onset is about 35 ms later than the true foot, by the definition of
% the detector; the systolic peak is exact without noise, but with a little noise (1% of the pulse) it is moved
% onto the upstroke in many beats. The pulse arrival time follows the beat-to-beat changes of the synthetic
% pulse. Try a larger noise, a stronger baseline, or a diastolic wave closer to the systolic one.
%
% Reference: M. Elgendi, "On the analysis of fingertip photoplethysmogram signals," Curr. Cardiol. Rev.,
% 8(1):14-25, 2012, doi:10.2174/157340312801215782 (the PPG waveform and its fiducial points).

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% R peaks of the ECG
% The first 30 s of lead II of ecg_0008 (1000 Hz), converted to mV with the ADC gain and zero of the record; its
% baseline (a zero-phase lowpass at 0.5 Hz, below the heart rate) is removed so that the detector finds no false
% peaks at the edges. The R peaks of `peak_det_likelihood` are sample indexes (0-based in Python, 1-based in MATLAB).
rec = load('ecg_0008.mat');
fs = rec.fs; % Hz
dur_s = 30.0; % s of record used
lead = 2; % lead II (1-based)
ecg = (double(rec.data(lead, 1:floor(dur_s * fs))) - rec.adc_zero(lead)) / rec.adc_gain(lead); % mV
f_baseline = 0.5; % Hz, cutoff of the baseline estimate
ecg = ecg - lp_filter_zero_phase(ecg, f_baseline / fs);
[~, r_idx] = peak_det_likelihood(ecg, fs);
fprintf('%d R peaks, mean RR %.1f ms\n', numel(r_idx), mean(diff(r_idx)) / fs * 1000);

%% A synthetic PPG with known fiducial points
% 250 Hz, a common PPG rate, in arbitrary units (a.u.). Beat k adds a systolic Gaussian (amplitude 1, width 60 ms)
% at a pulse arrival time of 300 + 30 sin(2 pi k / 7) ms after its R peak, and a diastolic Gaussian (amplitude
% 0.4 + 0.05 cos(2 pi k / 5), width 80 ms) 250 + 20 cos(2 pi k / 5) ms after the systolic one. A respiratory
% baseline (0.25 Hz, amplitude 0.2 a.u.) and uniform white noise (standard deviation 0.01 a.u., rand after rng(0):
% the same numbers in MATLAB and Python) are added.
%
% The true points of every beat are read on its noiseless pulse: the systolic peak (maximum), the dicrotic notch
% (minimum between the two waves), the diastolic peak (maximum after the notch) and the onset (foot), defined as
% the last sample before the steepest upstroke where the slope is below 10% of that steepest slope. The detector
% uses the same 10% rule, but on a slope weighted by a ramp that rises from 0.05 (just after the R peak) to 1 (at
% the steepest upstroke): the early samples count less, so its onset is later than this definition.
fs_ppg = 250.0; % Hz
r_ppg = floor((r_idx - 1) * fs_ppg / fs) + 1; % R peaks in the PPG time base (1-based)
tt = (0 : floor(dur_s * fs_ppg) - 1) / fs_ppg; % s
k_beat = 0 : numel(r_ppg) - 1;
pat = 0.30 + 0.03 * sin(2 * pi * k_beat / 7); % s: R peak to systolic peak
dias_delay = 0.25 + 0.02 * cos(2 * pi * k_beat / 5); % s: systolic to diastolic wave
dias_amp = 0.4 + 0.05 * cos(2 * pi * k_beat / 5); % a.u.
w_sys = 0.06; w_dias = 0.08; % s: widths of the two waves
pulses = zeros(numel(r_ppg), numel(tt)); % one row per beat: its noiseless pulse
for k = 1 : numel(r_ppg)
    r = (r_ppg(k) - 1) / fs_ppg;
    pulses(k, :) = exp(-((tt - r - pat(k)).^2) / (2 * w_sys^2)) ...
        + dias_amp(k) * exp(-((tt - r - pat(k) - dias_delay(k)).^2) / (2 * w_dias^2));
end
f_resp = 0.25; a_resp = 0.2; noise_sd = 0.01; % Hz, a.u., a.u.
rng(0);
ppg_no_noise = sum(pulses, 1) + a_resp * sin(2 * pi * f_resp * tt); % a.u.: the baseline, no noise
ppg = ppg_no_noise + noise_sd * sqrt(12) * (rand(1, numel(tt)) - 0.5); % a.u.: the PPG analysed below

true_pts = struct('onset', nan(1, numel(r_ppg)), 'sys_peak', nan(1, numel(r_ppg)), ...
    'd_notch', nan(1, numel(r_ppg)), 'dias_peak', nan(1, numel(r_ppg)));
for k = 1 : numel(r_ppg)
    p = pulses(k, :); r = r_ppg(k);
    % (the windows are clipped at the end of the signal, as Python slices are)
    [~, j] = max(p(r : min(end, r + fix(0.6 * fs_ppg) - 1))); i_sys = r + j - 1;
    i_dias_wave = round(((r - 1) / fs_ppg + pat(k) + dias_delay(k)) * fs_ppg) + 1;
    [~, j] = min(p(i_sys : min(end, i_dias_wave - 1))); i_n = i_sys + j - 1;
    [~, j] = max(p(i_n : min(end, i_dias_wave + fix(0.1 * fs_ppg) - 1))); i_d = i_n + j - 1;
    dp = diff(p(r : i_sys));
    [~, i_u] = max(dp);
    i_on = r + find(dp(1 : i_u - 1) < 0.1 * dp(i_u), 1, 'last');
    true_pts.onset(k) = i_on; true_pts.sys_peak(k) = i_sys; true_pts.d_notch(k) = i_n; true_pts.dias_peak(k) = i_d;
end

%% Fiducial points
% The onset, systolic peak, dicrotic notch and diastolic peak of every beat (NaN where not found; the last beat,
% whose search window ends at the next R peak, has none). What to look for in the figure (the first 5 s): each R
% peak (dotted line) opens the search window of its pulse wave; the four detected points of every beat sit on the
% true points (black crosses), although the PPG rides on a respiratory baseline, except the onset (later, as
% explained above) and, in many beats, the systolic peak (on the upstroke, see the errors below).
[positions, exitflag] = fiducial_det_ppg(ppg, r_ppg, fs_ppg);
fprintf('exit flag: %s\n', exitflag.status);
t_view = 5.0; % s shown: about five beats
t_ecg = (0 : numel(ecg) - 1) / fs; % s
marks = {'onset', 'go', 'onset (foot)'; 'sys_peak', 'ro', 'systolic peak'; 'd_notch', 'bs', 'dicrotic notch'; ...
    'dias_peak', 'm^', 'diastolic peak'};
mcol = {line_colors(3, :), line_colors(4, :), line_colors(1, :), [0.75 0 0.75]};
figure('Position', [50 50 1400 600]);
ax1 = subplot(2, 1, 1);
plot(t_ecg, ecg, 'k', 'LineWidth', 0.8); hold on;
h1 = plot(t_ecg(r_idx), ecg(r_idx), 'rv', 'MarkerFaceColor', 'r');
ylabel('ECG lead II (mV)');
title('The R peaks of the ECG (top) guide the search of the PPG points of each beat (bottom)');
legend(h1, 'R peak (peak\_det\_likelihood)', 'Location', 'northeastoutside', 'FontSize', 8);
ax2 = subplot(2, 1, 2);
h = plot(tt, ppg, 'k', 'LineWidth', 0.8); hold on;
for k = 1 : size(marks, 1)
    i = positions.(marks{k, 1}); i = i(~isnan(i));
    h(end + 1) = plot(tt(i), ppg(i), marks{k, 2}(2), 'Color', mcol{k}, 'MarkerFaceColor', mcol{k}, 'MarkerSize', 7); %#ok<SAGROW>
end
it = [true_pts.onset, true_pts.sys_peak, true_pts.d_notch, true_pts.dias_peak];
h(end + 1) = plot(tt(it), ppg(it), 'kx', 'MarkerSize', 9, 'LineWidth', 1.5);
ylabel('PPG (a.u.)'); xlabel('time (s)');
legend(h, [{'synthetic PPG'}, marks(:, 3)', {'true points'}], 'Location', 'northeastoutside', 'FontSize', 8);
for a = [ax1 ax2]
    axes(a); %#ok<LAXES>
    for r = (r_ppg - 1) / fs_ppg
        xline(r, ':', 'Color', 'r', 'LineWidth', 0.6, 'HandleVisibility', 'off');
    end
    grid on; xlim([0 t_view]);
end
linkaxes([ax1 ax2], 'x');

% Caption: the notch and the diastolic peak lie on their true points; the onset is later than the true foot; in
% many beats (here four of the five shown) the systolic peak is placed on the upstroke, before the maximum.
%
%% Detection errors
% The error of every point (detected minus true, in ms) over all the beats, for the PPG without and with the
% noise: its mean (bias), its standard deviation, and the largest absolute error. Without noise every point but
% the onset is within two samples (8 ms). The noise (1% of the pulse) moves the systolic peak by up to tens of ms:
% the detector looks for a local minimum of the slope between the steepest upstroke and the maximum (the
% inflection of a systolic shoulder) and, on a pulse without a shoulder, the noise on the slope creates such
% minima. What to look for in the figure (the noisy PPG): the notch and diastolic-peak errors stay within a few
% samples; the onset errors sit at their bias; the systolic-peak errors are scattered below zero.
to_ms = 1000.0 / fs_ppg;
positions_no_noise = fiducial_det_ppg(ppg_no_noise, r_ppg, fs_ppg);
cases = {'without noise', positions_no_noise; 'with noise', positions};
for c = 1 : 2
    fprintf('%s: %-10s %5s %7s %6s %8s  (ms, detected - true)\n', cases{c, 1}, 'point', 'beats', 'mean', 'SD', 'max |e|');
    for k = 1 : size(marks, 1)
        e = (cases{c, 2}.(marks{k, 1}) - true_pts.(marks{k, 1})) * to_ms;
        err.(marks{k, 1}) = e; % the last case (with noise) is drawn
        ok = ~isnan(e);
        fprintf('%s %-10s %5d %7.1f %6.1f %8.1f\n', blanks(numel(cases{c, 1})), marks{k, 1}, sum(ok), mean(e(ok)), ...
            std(e(ok), 1), max(abs(e(ok))));
    end
end
figure('Position', [50 50 1400 350]);
h = gobjects(1, size(marks, 1));
for k = 1 : size(marks, 1)
    h(k) = plot(k_beat + (k - 2.5) * 0.12, err.(marks{k, 1}), marks{k, 2}(2), 'Color', mcol{k}, ...
        'MarkerFaceColor', mcol{k}, 'MarkerSize', 6); hold on;
end
yline(0, 'k', 'LineWidth', 0.8);
xlabel('beat number'); ylabel('detected - true (ms)');
title('Detection errors with noise: notch and diastolic peak within a few samples; systolic peak scattered');
legend(h, marks(:, 3), 'Location', 'northeastoutside', 'FontSize', 8);
grid on;

%% Pulse arrival time and systole, beat by beat
% The pulse arrival time (PAT) is measured here from the R peak to the PPG onset (the foot, less affected by the
% shape of the pulse than the systolic peak), and the systole from the onset to the dicrotic notch. What to look
% for: the detected PAT (markers) follows the true one (line), which varies with the synthetic pulse arrival time
% (period of 7 beats), shifted up by the onset bias of about 35 ms; the detected systole is shorter than the true
% one by the same bias, and the true systole hardly varies (the notch moves little with the diastolic wave).
pat_true = (true_pts.onset - r_ppg) * to_ms;
pat_det = (positions.onset - r_ppg) * to_ms;
sys_true = (true_pts.d_notch - true_pts.onset) * to_ms;
sys_det = (positions.d_notch - positions.onset) * to_ms;
figure('Position', [50 50 1400 550]);
ax1 = subplot(2, 1, 1);
plot(k_beat, pat_true, 'k-'); hold on;
plot(k_beat, pat_det, 'o', 'Color', mcol{1}, 'MarkerFaceColor', mcol{1});
ylabel('R to PPG onset (ms)');
title('Pulse arrival time (R peak to PPG onset): the detector follows the changes, about 35 ms late');
legend('true', 'fiducial\_det\_ppg', 'Location', 'northeastoutside', 'FontSize', 8); grid on;
ax2 = subplot(2, 1, 2);
plot(k_beat, sys_true, 'k-'); hold on;
plot(k_beat, sys_det, 's', 'Color', mcol{3}, 'MarkerFaceColor', mcol{3});
ylabel('onset to notch (ms)'); xlabel('beat number');
title('Systole (PPG onset to dicrotic notch): shorter by the onset bias');
legend('true', 'fiducial\_det\_ppg', 'Location', 'northeastoutside', 'FontSize', 8); grid on;
linkaxes([ax1 ax2], 'x');

%% Pulse timing features
% The 12 features (ms) of ppg_interval_features, computed from the same points of the noisy PPG: unlike a pulse
% of fixed shape, the systole now has a non-zero spread (SD and RMSSD), from the varying diastolic wave; the
% spread of the onset-to-systolic-peak time comes mostly from the misplaced systolic peaks.
[features, info] = ppg_interval_features(ppg, r_ppg, fs_ppg);
for k = 1:numel(features)
    fprintf('%-22s %8.1f %s\n', info.names{k}, features(k), info.units{k});
end
