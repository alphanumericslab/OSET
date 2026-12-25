% example_mecg_fecg_plot - How the maternal and fetal ECG appear across the
%   leads of a pregnant woman's recording.
%
% Revision History:
%   2018: First release (testMECGFECGPlot)
%   2026: Renamed (snake_case); rewritten as a narrated example on the DaISy
%       recording (all leads, maternal and fetal R-peaks, beat SNR by lead,
%       heart rates), keeping the legacy channel. Python twin:
%       python/examples/fetal-ecg/example_mecg_fecg_plot.py
%   2026: Renamed from test_mecg_fecg_plot (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2018-2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% How the maternal and fetal ECG appear across the leads of a pregnant woman's recording
% The legacy script (testMECGFECGPlot) plotted one abdominal channel in which the fetal ECG and
% residual maternal QRS complexes are both visible, to show what a fetal ECG extraction method has to
% deal with. This example makes that point with the full picture. A recording from the abdomen of a
% pregnant woman contains two independent hearts: the maternal ECG, large on every lead and dominant
% on the thoracic leads, and the fetal ECG, several times smaller, visible only on the abdominal
% leads, at a faster rate. The two rhythms are independent, so fetal beats regularly fall on top of
% maternal QRS complexes, where they are hidden.
%
% The example shows:
%
% 1. the 8 leads of the DaISy recording (5 abdominal, 3 thoracic) with the maternal and fetal R-peaks
%    marked across all of them, so that the reader sees which leads carry which heart;
% 2. a zoom on maternal beats of one abdominal lead, with the fetal beats annotated, one of them under
%    a maternal QRS;
% 3. the maternal and fetal beat SNR of every lead (bar chart): where the fetal ECG is strongest;
% 4. the maternal and fetal heart rates (bpm): two independent rhythms;
% 5. the legacy channel, an abdominal ECG after an incomplete maternal ECG cancellation, where the
%    residual maternal complexes disturb the fetal R-peak detection.
%
% The amplitudes are in the units of the records, which are not documented (a.u.).

clear
clc
close all;

%% Helper
% The beat SNR of a heart on a lead compares its beat with everything else in the windows of its
% beats. The windows of 100 ms centered on that heart's R-peaks are stacked (beats whose window leaves
% the record are skipped); the median beat (sample by sample) is the beat of that heart, since the
% other heart's beats fall at random positions in the windows; the SNR is the power of the median
% beat (its mean removed) divided by the mean power of the deviations of the windows from it, in dB.
% A negative SNR means that the other heart and the noise dominate the windows. (The local function
% beat_snr at the end of this script.)

%% Data and R-peaks of the two hearts
% The DaISy recording: 10 s at 250 Hz, channels 1-5 abdominal and 6-8 thoracic. Both hearts' R-peaks
% are detected with `peak_det_likelihood` (its consensus R-peaks, the third output):
%
% - maternal: on the thoracic channel 8, where the maternal ECG dominates, after baseline wander
%   removal (a zero-phase lowpass at 0.7 Hz subtracted), with `filter_type` 'WAVELET' (the QRS-band
%   wavelet details, the detector's filter for raw ECG) and `PEAK_SIGN` 'AUTO' (the R-peak polarity
%   taken from the data);
% - fetal: on the fetal independent component of the recording (JADE ICA, component 8), where the
%   maternal ECG is removed, with the same filter, `PEAK_SIGN` 'AUTO' (the sign of an independent
%   component is arbitrary) and `min_peak_distance` 0.15 s (fetal RR intervals stay above 0.3 s, so
%   two fetal beats cannot fall in one window; the default, 0.2 s, is set for adult heart rates).
rec = load('fetal_ecg_0001.mat');
data = rec.data;
fs = rec.fs;
names = [arrayfun(@(i) sprintf('abdominal %d', i), 1:5, 'UniformOutput', false), ...
    arrayfun(@(i) sprintf('thoracic %d', i), 6:8, 'UniformOutput', false)];
t = (0 : size(data, 2) - 1) / fs;
mref = data(8, :) - lp_filter_zero_phase(data(8, :), 0.7/fs);
[~, ~, mpk] = peak_det_likelihood(mref, fs, struct('filter_type', 'WAVELET', 'PEAK_SIGN', 'AUTO'));
s = jade_r(data) * data;
[~, ~, fpk] = peak_det_likelihood(s(8, :), fs, struct('filter_type', 'WAVELET', 'PEAK_SIGN', 'AUTO', ...
    'min_peak_distance', 0.15));
mpk = mpk(:)'; fpk = fpk(:)';
fprintf('Maternal R-peaks: %d, median RR %.0f ms; fetal R-peaks: %d, median RR %.0f ms\n', ...
    length(mpk), 1000 * median(diff(mpk)) / fs, length(fpk), 1000 * median(diff(fpk)) / fs);
red = [0.84 0.15 0.16]; blue = [0.12 0.47 0.71];

%% All leads, with both hearts marked
% **Figure: the 8 leads over 4 s, with the maternal (red, solid) and fetal (blue, dashed) R-peaks.**
% The thoracic leads show the maternal ECG only; the maternal QRS complexes are on every lead; the
% small fetal QRS complexes appear at the blue lines on some abdominal leads (clearest on channel 1),
% at a faster rate. (`plot_multichannel_data` draws the panels; the R-peaks and lead
% names are added on its axes.)
w = t < 4; % the first 4 s
plot_multichannel_data(data(:, w), 8, 'k', fs, 'DaISy recording: maternal (red) and fetal (blue) R-peaks');
set(gcf, 'Position', [100 100 1400 1100]);
axs = flipud(findobj(gcf, 'Type', 'axes')); % in the order of the channels
for i = 1 : 8
    ax = axs(i); hold(ax, 'on');
    for r = mpk(t(mpk) < 4), xline(ax, t(r), 'Color', red, 'LineWidth', 1); end
    for r = fpk(t(fpk) < 4), xline(ax, t(r), '--', 'Color', blue, 'LineWidth', 1); end
    ylabel(ax, {names{i}, '(a.u.)'}, 'Rotation', 0, 'HorizontalAlignment', 'right');
    xlim(ax, [0 4]);
    if i < 8, set(ax, 'XTickLabel', []); end
end
xlabel(axs(8), 'time (s)');

%% Zoom on one abdominal lead
% Abdominal channel 1, over three maternal beats around the fetal beat that falls closest to a
% maternal R-peak.
%
% **Figure: the maternal and fetal beats of abdominal channel 1.** The fetal QRS complexes (blue
% triangles) are several times smaller than the maternal ones (red triangles); the fetal beat that
% falls on a maternal QRS (shaded) is hidden in it, which is why the maternal ECG must be cancelled
% before the fetal ECG can be measured beat by beat.
x = data(1, :);
d = abs(fpk(:) - mpk(:)'); % distance of every fetal to every maternal R-peak (samples)
[dmin, idx] = min(d(:));
[jf, jm] = ind2sub(size(d), idx);
fprintf('Fetal beat closest to a maternal R-peak: %.0f ms apart, at %.2f s\n', 1000 * dmin / fs, t(fpk(jf)));
jm = min(max(jm, 2), length(mpk) - 1);
z = t >= t(mpk(jm - 1)) - 0.3 & t <= t(mpk(jm + 1)) + 0.3;
figure('Position', [100 100 1400 500]); hold on;
h = 0.06; % half width of the shaded span (s)
yl = [min(x(z)) max(x(z))] + [-0.05 0.05] * (max(x(z)) - min(x(z)));
hp = patch(t(fpk(jf)) + h * [-1 1 1 -1], yl([1 1 2 2]), blue, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
h1 = plot(t(z), x(z), 'k', 'LineWidth', 1);
mz = mpk(z(mpk)); fz = fpk(z(fpk));
h2 = plot(t(mz), x(mz), 'v', 'Color', red, 'MarkerFaceColor', red, 'MarkerSize', 10);
h3 = plot(t(fz), x(fz), '^', 'Color', blue, 'MarkerFaceColor', blue, 'MarkerSize', 9);
ylim(yl);
xlabel('time (s)'); ylabel('amplitude (a.u.)'); title('Maternal and fetal beats on abdominal channel 1');
legend([h1, h2, h3, hp], 'abdominal channel 1', 'maternal R-peaks', 'fetal R-peaks', ...
    'fetal beat under a maternal QRS', 'Location', 'eastoutside'); grid on; box on;

%% The maternal and fetal beat SNR of every lead
% The beat SNR (see the helper) of each heart on each lead, after baseline wander removal (a
% zero-phase lowpass at 0.7 Hz subtracted).
%
% **Figure: maternal and fetal beat SNR by lead.** The maternal beat is clear on every lead (SNR
% above 10 dB); the fetal beat is strongest on the abdominal leads, abdominal channel 1 above all,
% and is buried under the maternal ECG on the thoracic leads (about -20 dB).
half = floor(0.05 * fs); % 50 ms on each side of the R-peak (12 samples at 250 Hz)
snr = zeros(2, 8);
pks = {mpk, fpk};
for c = 1 : 8
    xc = data(c, :) - lp_filter_zero_phase(data(c, :), 0.7/fs);
    for k = 1 : 2
        snr(k, c) = beat_snr(xc, pks{k}, half);
    end
    fprintf('%-12s: maternal beat SNR %5.1f dB, fetal beat SNR %6.1f dB\n', names{c}, snr(1, c), snr(2, c));
end
figure('Position', [100 100 1200 450]);
b = bar(1 : 8, snr');
b(1).FaceColor = red; b(2).FaceColor = blue;
yline(0, 'k', 'HandleVisibility', 'off');
set(gca, 'XTick', 1 : 8, 'XTickLabel', names); xtickangle(20);
ylabel('beat SNR (dB)'); title('Maternal and fetal beat SNR by lead');
legend('maternal', 'fetal', 'Location', 'eastoutside'); grid on;

%% Two independent heart rates
% **Figure: the maternal and fetal heart rates (bpm), beat by beat.** The fetal heart beats about
% 1.7 times faster than the maternal heart, and each rate varies on its own: the maternal rate falls
% and recovers while the fetal rate drifts up, so the two rhythms are independent.
hr_m = 60 * fs ./ diff(mpk);
hr_f = 60 * fs ./ diff(fpk);
fprintf('Median heart rate: maternal %.0f bpm, fetal %.0f bpm\n', median(hr_m), median(hr_f));
figure('Position', [100 100 1400 450]);
subplot(1, 2, 1);
plot(t(mpk(2:end)), hr_m, 'o-', 'Color', red, 'MarkerFaceColor', red);
title('Maternal heart rate'); xlabel('time (s)'); ylabel('heart rate (bpm)'); grid on;
subplot(1, 2, 2);
plot(t(fpk(2:end)), hr_f, '^-', 'Color', blue, 'MarkerFaceColor', blue);
title('Fetal heart rate'); xlabel('time (s)'); ylabel('heart rate (bpm)'); grid on;

%% The legacy channel: after an incomplete maternal ECG cancellation
% A single abdominal channel (20 s at 1000 Hz), the record of the legacy script, which describes it
% as a channel after an incomplete cancellation of the maternal ECG. Its fetal R-peaks are detected
% with `peak_det_likelihood`, with the fetal settings above.
%
% **Figure: the fetal R-peaks of the channel over 3 s (top) and the fetal heart rate over the 20 s
% (bottom).** Between the fetal beats, the residual maternal complexes (the wider deflections not
% marked) have amplitudes close to the fetal QRS; where the detector takes one for a fetal beat or
% misses a fetal beat next to one, the fetal heart rate jumps away from its baseline. These
% residuals are typical of template subtraction methods.
rec3 = load('fetal_ecg_0003.mat');
fs3 = rec3.fs;
testdata = rec3.data(1, :);
t3 = (0 : length(testdata) - 1) / fs3;
[~, ~, fpk3] = peak_det_likelihood(testdata, fs3, struct('filter_type', 'WAVELET', 'PEAK_SIGN', 'AUTO', ...
    'min_peak_distance', 0.15));
fpk3 = fpk3(:)';
hr3 = 60 * fs3 ./ diff(fpk3);
fprintf('Legacy channel: %d fetal R-peaks, median fetal heart rate %.0f bpm, %d beats more than 20 bpm from the median\n', ...
    length(fpk3), median(hr3), sum(abs(hr3 - median(hr3)) > 20));
z = t3 >= 6 & t3 <= 9;
figure('Position', [100 100 1400 700]);
subplot(2, 1, 1); hold on;
plot(t3(z), testdata(z), 'k', 'LineWidth', 0.8);
fz = fpk3(z(fpk3));
plot(t3(fz), testdata(fz), '^', 'Color', blue, 'MarkerFaceColor', blue, 'MarkerSize', 9);
xlabel('time (s)'); ylabel('amplitude (a.u.)');
title('Abdominal channel after an incomplete maternal ECG cancellation, 6 to 9 s');
legend('abdominal channel', 'fetal R-peaks', 'Location', 'eastoutside'); grid on; box on;
subplot(2, 1, 2);
plot(t3(fpk3(2:end)), hr3, '^-', 'Color', blue, 'MarkerFaceColor', blue);
xlabel('time (s)'); ylabel('fetal heart rate (bpm)'); title('Fetal heart rate from the detected R-peaks'); grid on;

function snr = beat_snr(x, peaks, half)
% Beat SNR (dB) of x over the windows peaks +/- half (samples), around their median beat.
k = -half : half;
peaks = peaks(peaks - half >= 1 & peaks + half <= length(x));
beats = zeros(length(peaks), length(k));
for i = 1 : length(peaks)
    beats(i, :) = x(peaks(i) + k);
end
b = median(beats, 1);
snr = 10 * log10(mean((b - mean(b)).^2) / mean((beats - b).^2, 'all'));
end
