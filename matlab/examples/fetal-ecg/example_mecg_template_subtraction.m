% example_mecg_template_subtraction - Maternal ECG cancellation by template
%   subtraction: a tutorial.
%
% Revision History:
%   2018: First release (testMECGTemplateSubtraction)
%   2026: Renamed (snake_case); peak_det_local_search and
%       plot_multichannel_data replace PeakDetection and PlotECG. Python
%       twin: python/examples/fetal-ecg/example_mecg_template_subtraction.py
%   2026: Rewritten as a tutorial: peak_det_likelihood replaces the local
%       search (which found two beats twice), the averaged and the
%       per-beat scaled templates are compared with the single-beat
%       template, with the fetal R-peaks and two quality measures.
%   2026: Renamed from test_mecg_template_subtraction (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2018-2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Maternal ECG cancellation by template subtraction: a tutorial.
% In an abdominal recording of a pregnant woman, the fetal ECG is mixed with the maternal ECG, which
% is usually ten times larger. The simplest way to reveal the fetal ECG is to cancel the maternal ECG
% beat by beat: the maternal R-peaks are detected (here on a thoracic channel, where the maternal ECG
% dominates), a window around every maternal R-peak is cut out of the abdominal channel, a maternal
% template is built from these aligned windows, and the template is subtracted at every maternal
% R-peak. What remains is the fetal ECG plus noise and whatever part of the maternal ECG the template
% did not capture.
%
% Three templates are compared:
%
% 1. a single maternal beat (the second one; the legacy script): it carries that beat's noise and
%    cannot follow the beat-to-beat changes of the other beats;
% 2. the average of all the aligned maternal beats: the noise and the fetal beats, which are not
%    synchronous with the maternal ones, average out;
% 3. the average beat, scaled for each beat by least squares (the scale that minimizes the energy of
%    the residual of that beat): it also follows the beat-to-beat amplitude changes (respiration,
%    electrode contact).
%
% The method assumes that the maternal beats have the same shape; the adaptive alternatives, which
% follow shape changes too, are in the examples fetal-ecg/example_mecg_cancellation_deflation_kf
% (deflation and Kalman filtering) and fetal-ecg/example_fecg_extraction_ekf (extended Kalman filter).
%
% What to look for: the maternal R-peaks; how closely the aligned beats follow their template; the
% residual of a few beats; the fetal ECG after the subtraction, and a fetal beat that falls on a
% maternal QRS complex; and the two quality measures, the maternal residual at the maternal QRS
% complexes and the fetal beat SNR, of the three templates: the single beat leaves about 20% of the
% maternal QRS energy (RMS), the average template about 12%, and the fetal beat SNR rises from
% -8.3 dB in the channel to about 1 dB (single beat) and 3 dB (average).
%
% Units: the DaISy recording does not document its amplitude units (a.u.).

clear
close all
clc

%% Maternal R-peaks
% The 8 channels of the DaISy recording (channels 1-5 abdominal, 6-8 thoracic), 10 s at 250 Hz. The
% maternal R-peaks are detected with `peak_det_likelihood` on the thoracic channel 8, where the
% maternal ECG dominates: `filter_type` 'WAVELET' (the QRS-band wavelet details, the detector's
% filter for raw ECG) and `PEAK_SIGN` 'AUTO' (the R-peak polarity is taken from the data). The
% consensus R-peaks (third output) are used. The legacy local-maximum search found two of the beats
% twice (one sample apart), so that its template was subtracted twice at these beats.
rec = load('fetal_ecg_0001.mat');
data = rec.data;
fs = rec.fs;
[L, N] = size(data);
t = (0 : N - 1) / fs;
mref = data(8, :);
[~, ~, I] = peak_det_likelihood(mref, fs, struct('filter_type', 'WAVELET', 'PEAK_SIGN', 'AUTO'));
I = I(:)';
ch = 2; % abdominal channel 2
x = data(ch, :);
fprintf('%d maternal R-peaks, median RR %.0f ms\n', length(I), 1000 * median(diff(I)) / fs);

%% The maternal R-peaks on the abdominal channel
% **Figure: the abdominal channel with the maternal R-peaks.** The large complexes are maternal;
% the small ones between them are fetal. The template is subtracted at each marked R-peak.
figure('Position', [100 100 1400 350]);
plot(t, x, 'k', 'LineWidth', 0.8); hold on;
plot(t(I), x(I), 'rv', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
xlabel('time (s)'); ylabel('amplitude (a.u.)'); title('Abdominal channel 2 and the maternal R-peaks');
legend('abdominal channel 2', 'maternal R-peaks (thoracic channel 8)', 'Location', 'eastoutside'); grid on;

%% The aligned maternal beats and the templates
% A window of 31 samples before and after each maternal R-peak (124 ms on each side: the maternal
% QRS complex and its surroundings; the legacy window) is cut out of every channel, and the three
% templates are built from these windows.
%
% **Figure: the aligned maternal beats of channel 2 and the templates.** The beats (grey) follow
% the average template (black) closely around the R-peak; their spread is the beat-to-beat
% variability that a fixed template cannot follow. The single-beat template (red, dashed) carries
% the noise of that one beat.
before_peak = 31; after_peak = 31; % samples
w = -before_peak : after_peak;
beats = zeros(length(I), L, length(w)); % beats x channels x window samples
for b = 1 : length(I)
    beats(b, :, :) = data(:, I(b) + w);
end
p = I(2); % the maternal beat used as the single-beat template
mtemplates = data(:, p + w);
avg_template = squeeze(mean(beats, 1));
figure('Position', [100 100 1000 500]); hold on;
hb = plot(1000 * w / fs, squeeze(beats(:, ch, :))', 'Color', 0.7 * [1 1 1], 'LineWidth', 1);
ha = plot(1000 * w / fs, avg_template(ch, :), 'k', 'LineWidth', 2.5);
hs = plot(1000 * w / fs, mtemplates(ch, :), 'r--', 'LineWidth', 1.5);
xlabel('time from the maternal R-peak (ms)'); ylabel('amplitude (a.u.)');
title('Maternal beats of channel 2, aligned on the R-peaks');
legend([hb(1), ha, hs], sprintf('aligned maternal beats (%d)', length(I)), 'average template', ...
    'single-beat template (beat 2)', 'Location', 'eastoutside'); grid on; box on;

%% Template subtraction
% The three maternal ECG estimates: the template (scaled, for the third) placed at every maternal
% R-peak, on every channel; `mECG` and `fECG` are those of the single-beat template.
mECG = zeros(size(data));
mECG_avg = zeros(size(data));
mECG_scaled = zeros(size(data));
scales = zeros(length(I), L);
for b = 1 : length(I)
    k = I(b);
    mECG(:, k + w) = mtemplates;
    mECG_avg(:, k + w) = avg_template;
    xb = squeeze(beats(b, :, :));
    scales(b, :) = sum(xb .* avg_template, 2)' ./ sum(avg_template.^2, 2)'; % least squares
    mECG_scaled(:, k + w) = scales(b, :)' .* avg_template;
end
fECG = data - mECG;
rnames = {'single beat', 'average', 'average, scaled'};
residuals = {fECG(ch, :), data(ch, :) - mECG_avg(ch, :), data(ch, :) - mECG_scaled(ch, :)};
fprintf('Least-squares scales of the average template (channel 2): %s\n', strjoin(compose('%.2f', scales(:, ch)'), ' '));

%% Channel, fitted template and residual
% **Figure: the channel, the fitted template and the residual, three beats.** On the same
% amplitude scale: the scaled average template (middle) reproduces the maternal complexes of the
% channel (top), and the residual (bottom) keeps the fetal beats.
z = t >= 1.5 & t <= 3.7;
figure('Position', [100 100 1400 750]);
ys = {x, mECG_scaled(ch, :), residuals{3}};
cs = {'k', [0.84 0.15 0.16], [0.12 0.47 0.71]};
ts = {'abdominal channel 2', 'fitted template (average, scaled)', 'residual (channel minus template)'};
yl = [min(x(z)) max(x(z))] + [-0.05 0.05] * (max(x(z)) - min(x(z)));
for i = 1 : 3
    subplot(3, 1, i);
    plot(t(z), ys{i}(z), 'Color', cs{i});
    ylim(yl); xlim(t(find(z, 1, 'first')) + [0 2.2]);
    title(ts{i}); ylabel('amplitude (a.u.)'); grid on;
end
xlabel('time (s)');

%% The fetal ECG and its R-peaks
% The fetal R-peaks serve as the reference of the fetal beat SNR below. They are detected with
% `peak_det_likelihood` on the fetal independent component of the recording (component 8 of
% `jade_r`), which does not depend on the cancellation: `filter_type` 'WAVELET', `PEAK_SIGN` 'AUTO'
% (the sign of an independent component is arbitrary) and `min_peak_distance` 0.15 s (the half
% window in which a candidate must be the envelope maximum; fetal RR intervals stay above 0.3 s, so
% two fetal beats cannot fall in one window, and the default, 0.2 s, is set for adult heart rates).
%
% **Figure: the fetal ECG of channel 2 after the subtraction (scaled average template), 0 to 5 s,
% with the fetal R-peaks (triangles above the trace).** A fetal beat appears under every triangle,
% including those that fell on a maternal complex (maternal R-peaks as dotted lines). The sharp
% spikes at the maternal R-peaks are the maternal residual: the steep maternal QRS complex is not
% reproduced exactly by a fixed template, sample by sample.
s0 = jade_r(data) * data;
[~, ~, F] = peak_det_likelihood(s0(8, :), fs, struct('filter_type', 'WAVELET', 'min_peak_distance', 0.15, ...
    'PEAK_SIGN', 'AUTO'));
F = F(:)';
fprintf('%d fetal R-peaks, median RR %.0f ms\n', length(F), 1000 * median(diff(F)) / fs);
res = residuals{3};
z = t <= 5;
figure('Position', [100 100 1400 400]); hold on;
Iz = I(t(I) <= 5);
for k = Iz
    xline(t(k), ':', 'Color', [0.84 0.15 0.16], 'LineWidth', 1.5, 'HandleVisibility', 'off');
end
h1 = plot(t(z), res(z), 'Color', [0.12 0.47 0.71], 'LineWidth', 1);
Fz = F(t(F) <= 5);
h2 = plot(t(Fz), 1.1 * max(abs(res(z))) * ones(1, length(Fz)), 'kv', 'MarkerSize', 7, 'MarkerFaceColor', 'k');
h3 = plot(nan, nan, ':', 'Color', [0.84 0.15 0.16]);
xlabel('time (s)'); ylabel('amplitude (a.u.)'); title('Fetal ECG of channel 2 after template subtraction');
legend([h1, h2, h3], 'fetal ECG (residual)', 'fetal R-peaks', 'maternal R-peaks', 'Location', 'eastoutside');
grid on; box on;

%% A fetal beat under a maternal QRS complex
% **Figure: the maternal beat closest to a fetal R-peak, 150 ms on each side.** In the channel
% (grey) the fetal beat is hidden by the maternal QRS complex; after the subtraction it appears at
% the fetal R-peak (dashed line). The single-beat template leaves the largest maternal residual
% around it; the steps at about 124 ms are the ends of the template window.
dist = zeros(1, length(I));
for b = 1 : length(I)
    dist(b) = min(abs(F - I(b)));
end
[~, bmin] = min(dist);
k = I(bmin); % the maternal R-peak with the closest fetal R-peak
[~, fmin] = min(abs(F - k));
f = F(fmin);
fprintf('Maternal R-peak at %.2f s, fetal R-peak %.0f ms from it\n', t(k), 1000 * (f - k) / fs);
h = floor(0.15 * fs + 0.5); % 150 ms in samples
zz = k - h : k + h;
colors = {[1 0.5 0.05], [0.17 0.63 0.17], [0.12 0.47 0.71]};
figure('Position', [100 100 1200 500]); hold on;
plot(1000 * (zz - k) / fs, x(zz), 'Color', 0.6 * [1 1 1], 'LineWidth', 2.5);
for i = 1 : 3
    plot(1000 * (zz - k) / fs, residuals{i}(zz), 'Color', colors{i});
end
xline(1000 * (f - k) / fs, 'k--');
xlabel('time from the maternal R-peak (ms)'); ylabel('amplitude (a.u.)');
title('A fetal beat on a maternal QRS complex, before and after the subtraction');
legend([{'abdominal channel 2'}, strcat('residual, ', rnames, ' template'), {'fetal R-peak'}], ...
    'Location', 'eastoutside'); grid on; box on;

%% Quality of the three templates
% Two measures on channel 2:
%
% - the maternal residual: the RMS of the signal within 50 ms of the maternal R-peaks (the maternal
%   QRS complexes), as a percentage of the same RMS of the channel before the subtraction;
% - the fetal beat SNR: the signal is cut in windows of 50 ms on each side of the fetal R-peaks; the
%   SNR is the power of the average fetal beat over the power of the deviations of the beats from
%   it (dB), so a residual maternal ECG, which is not synchronous with the fetal beats, lowers it.
h = floor(0.05 * fs + 0.5); % 50 ms in samples
qw = -h : h;
Fin = F(F + qw(1) >= 1 & F + qw(end) <= N);
names = [{'channel (no subtraction)'}, strcat(rnames, ' template')];
signals = [{x}, residuals];
mres = zeros(1, 4);
fsnr = zeros(1, 4);
for i = 1 : 4
    y = signals{i};
    mres(i) = 100 * sqrt(mean(y(I' + qw).^2, 'all') / mean(x(I' + qw).^2, 'all'));
    B = y(Fin' + qw);
    m = mean(B, 1);
    fsnr(i) = 10 * log10(mean(m.^2) / mean((B - m).^2, 'all'));
    fprintf('%-27s: maternal residual %5.1f%%, fetal beat SNR %5.1f dB\n', names{i}, mres(i), fsnr(i));
end

%% Maternal residual and fetal beat SNR
% **Figure: the maternal residual and the fetal beat SNR of the three templates.** Averaging the
% beats halves the maternal residual of the single-beat template and raises the fetal beat SNR by
% about 2 dB; per-beat scaling adds almost nothing here, since the maternal amplitude hardly changes
% in these 10 s (scales 0.96 to 1.04, printed above).
figure('Position', [100 100 1400 450]);
bcolors = [0.6 0.6 0.6; 1 0.5 0.05; 0.17 0.63 0.17; 0.12 0.47 0.71];
labels = strrep(strrep(names, ' template', '\newline template'), ' (', '\newline (');
subplot(1, 2, 1);
bar(1 : 4, mres, 'FaceColor', 'flat', 'CData', bcolors);
set(gca, 'XTickLabel', labels); ylabel('maternal residual (% of the channel RMS)');
title('Maternal residual at the maternal QRS complexes'); grid on;
subplot(1, 2, 2);
bar(1 : 4, fsnr, 'FaceColor', 'flat', 'CData', bcolors);
set(gca, 'XTickLabel', labels); ylabel('fetal beat SNR (dB)'); title('Fetal beat SNR'); grid on;
