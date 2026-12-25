% example_acoustic_peak_detection - Heart beat detection in a seismocardiogram (SCG).
%
%   The beats of a seismocardiogram detected by peak_det_acoustic
%   (saturation, wavelet band-pass filter, power envelope, envelope peaks
%   and smoothed heart rate): the two humps of the envelope per beat, a
%   beat lost between two detections, and the smoothed heart rate over the
%   whole record.
%
%   Reference: O. T. Inan et al., "Ballistocardiography and
%   seismocardiography: a review of recent advances," IEEE J. Biomed.
%   Health Inform., 19(4):1414-1427, 2015, doi:10.1109/JBHI.2014.2361732
%   (the SCG waveform and its systolic and diastolic complexes).
%
% Revision History:
%   2026: First release. Python twin: python/examples/ecg/example_acoustic_peak_detection.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Heart beat detection in a seismocardiogram (SCG)
% A seismocardiogram records the chest vibrations of the heart beats with an accelerometer; each beat is a
% burst of low-frequency vibrations rather than a sharp wave, so the R-peak detectors of the ECG do not
% apply. `peak_det_acoustic` (also used for phonocardiograms and 1-D Doppler signals) detects the beats in
% five stages: a soft tanh saturation of the artefacts, a band-pass filter (here the wavelet filter, about
% 2 to 8 Hz at this sampling rate, the band of the SCG beat bursts), a power envelope (the geometric mean of
% three moving RMS envelopes), the peaks of the envelope, and the beat-to-beat heart rate, smoothed by a
% conditional median filter.
%
% What to look for: the envelope has two humps per beat (two vibration bursts), and the detector keeps one
% per beat; when it moves from one hump to the other, one beat-to-beat interval is lengthened and the
% next shortened, and with the minimum distance used here a beat can be lost; the smoothed heart rate
% replaces the largest of these jumps only. Try a smaller minimum
% distance between peaks (peaks_min_dist) for faster heart rates.

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];
green = line_colors(3, :);

%% Data
% scg_0001: a seismocardiogram, 100 s at 100 Hz (source and amplitude unit not documented: amplitudes
% are in arbitrary units, a.u.). The record has no simultaneous ECG, so the detected beats cannot be
% checked against R-peaks; the figures below rely on the regularity of the beats instead.
rec = load('scg_0001.mat');
fs = rec.fs; % Hz
x = rec.data(1, :); % a.u.
t = (0 : length(x)-1) / fs; % s

%% Beat detection
% The parameters are those recommended for SCG signals (the function's defaults, set here explicitly):
% the wavelet band-pass filter, a minimum of 0.6 s between beats (at most 100 bpm, a subject at rest),
% and a smoothed heart rate in which beats deviating by 20 bpm or more from the median of the +/-25
% neighbouring beats are replaced by that median. The function's own messages and figures are switched
% off. All the local maxima of the envelope (the humps) are also listed, to compare with the beats kept.
params = struct('verbose', false, 'plot_results', false, 'plot_inst_freq', false, ...
    'filter_type', 'WAVELET', ... % SCG/Doppler band, about 2 to 8 Hz
    'peaks_min_dist', 0.6, ... % s: at most 100 bpm
    'hr_max_jumps', 20.0, ... % bpm: outlier deviation of the smoothed heart rate
    'hr_smoothing_window', 25); % beats: half-width of the median window
[peak_indexes, hr, hr_smoothed, sat, sat_bp, env] = peak_det_acoustic(x, fs, params);
peak_indexes = peak_indexes(:)'; hr = hr(:)'; hr_smoothed = hr_smoothed(:)'; sat_bp = sat_bp(:)'; env = env(:)';
humps = find(env(2:end-1) > env(1:end-2) & env(2:end-1) >= env(3:end)) + 1; % envelope local maxima (1-based)
replaced = find(hr_smoothed ~= hr); % beats whose heart rate was replaced
fprintf('%d beats, median heart rate %.1f bpm (range of the smoothed rate %.1f to %.1f bpm)\n', ...
    length(peak_indexes), median(hr), min(hr_smoothed), max(hr_smoothed));
fprintf('%d envelope humps (%.1f per beat), median spacing %.2f s\n', length(humps), ...
    length(humps) / length(peak_indexes), median(diff(humps)) / fs);
fprintf('%d beat-to-beat values replaced by the smoothed rate\n', length(replaced));
fprintf('first beats at (s): %s\n', strtrim(sprintf('%.2f ', t(peak_indexes(1:5)))));

%% From the raw SCG to one envelope peak per beat
% The figure shows 10 s: (top) the raw SCG, in which the beats are hard to tell apart; (bottom) the
% band-passed signal and its power envelope, with the detected beats on envelope maxima. What to look
% for: the band-pass filter turns the vibrations into regular bursts, about one second apart.
t_show = 10.0; % s: span shown
shown = t <= t_show;
figure('Position', [100 100 1400 550]);
colororder(gcf, line_colors);
ax1 = subplot(2, 1, 1); plot(t, x, 'LineWidth', 0.6);
ylabel('SCG (a.u.)'); grid on
title('The raw seismocardiogram (scg\_0001, 100 Hz): the beats are hard to tell apart');
legend('raw SCG', 'Location', 'northeastoutside', 'FontSize', 9);
ylim([-1 1] * 1.1 * max(abs(x(shown))));
ax2 = subplot(2, 1, 2); plot(t, sat_bp, 'LineWidth', 0.6); hold on
plot(t, env, 'k', 'LineWidth', 1.5); plot(t(peak_indexes), env(peak_indexes), 'ro', 'MarkerFaceColor', 'r');
ylabel('band-passed SCG (a.u.)'); xlabel('time (s)'); grid on
title('After the band-pass filter: bursts about one second apart, the detected beats on envelope maxima');
legend('band-passed SCG', 'power envelope', 'detected beats', 'Location', 'northeastoutside', 'FontSize', 9);
ylim([-1 1] * 1.1 * max(abs(sat_bp(shown))));
linkaxes([ax1 ax2], 'x'); xlim([0 t_show]);
ax1.Position([1 3]) = ax2.Position([1 3]); % the same width for both panels

%% Two humps per beat
% A closer look at three regular beats (4.4 to 7.3 s). An SCG beat holds two groups of vibrations: a
% systolic complex, around the opening of the aortic valve, and a diastolic complex, around its closure,
% a few hundred ms later (Inan et al., 2015). What to look for: the envelope has two humps per beat
% (open circles), 0.2 to 0.3 s apart, and the detector keeps one of them (filled), the larger one within
% the 0.6 s minimum distance. Without a reference ECG one cannot tell here which hump is the systolic
% complex.
z1 = [4.4 7.3]; % s: three beats
in_z = t >= z1(1) & t <= z1(2);
hz = humps(t(humps) >= z1(1) & t(humps) <= z1(2));
pz = peak_indexes(t(peak_indexes) >= z1(1) & t(peak_indexes) <= z1(2));
figure('Position', [100 100 1400 400]);
colororder(gcf, line_colors);
h = plot(t, sat_bp, 'LineWidth', 0.8); hold on
h(2) = plot(t, env, 'k', 'LineWidth', 1.5);
h(3) = plot(t(hz), env(hz), 'o', 'Color', green, 'MarkerSize', 11, 'LineWidth', 1.5);
h(4) = plot(t(pz), env(pz), 'ro', 'MarkerSize', 7, 'MarkerFaceColor', 'r');
for k = 1 : length(hz) - 1
    if hz(k + 1) - hz(k) < 0.5 * fs % the two humps of one beat
        y = 1.15 * max(env(hz(k)), env(hz(k + 1)));
        plot(t(hz(k:k+1)), [y y], 'k|-', 'LineWidth', 1, 'MarkerSize', 10);
        text((t(hz(k)) + t(hz(k + 1))) / 2, 1.05 * y, sprintf('%.2f s', (hz(k + 1) - hz(k)) / fs), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 9);
    end
end
xlim(z1); ylim([-1 1.3] * 1.1 * max(abs(sat_bp(in_z))));
xlabel('time (s)'); ylabel('band-passed SCG (a.u.)'); grid on
title('Each beat has two vibration bursts, so the envelope has two humps; one is kept per beat');
legend(h, 'band-passed SCG', 'power envelope', 'envelope humps', 'detected beats', 'Location', 'northeastoutside', ...
    'FontSize', 9);

%%
% The bars above the humps give the spacing of the two humps of each beat.
%
%% The dip near 3 s: a beat lost between two detections
% Near 3 s the beat-to-beat heart rate drops to 48 bpm (intervals of 1.24 s and 1.17 s). What to look
% for: the envelope keeps its pairs of humps every 0.85 to 0.9 s, but the pair near 2.1 to 2.4 s gets no
% detection. The detections on either side sit on the facing humps of their beats (the second hump of
% the beat before, the first hump of the beat after), so the two humps of the beat between them are each
% within 0.6 s of a detection (peaks_min_dist) and both are rejected. With humps 0.2 to 0.3 s apart and
% beats about 0.85 s apart, the humps of one beat can all fall within 0.6 s of the detections of its
% neighbours, so this setting can lose a beat; a smaller minimum distance risks two detections per beat
% instead. A missed beat does not double one
% interval here because the detections also move between the two humps of their beats. Without a
% reference ECG this reading cannot be proven, but it is the one most consistent with the envelope. The
% labels are the intervals between detections.
z2 = [0.4 6.0]; % s
in_z = t >= z2(1) & t <= z2(2);
hz = humps(t(humps) >= z2(1) & t(humps) <= z2(2));
figure('Position', [100 100 1400 400]);
colororder(gcf, line_colors);
plot(t, sat_bp, 'LineWidth', 0.8); hold on
plot(t, env, 'k', 'LineWidth', 1.5);
plot(t(hz), env(hz), 'o', 'Color', green, 'MarkerSize', 11, 'LineWidth', 1.5);
plot(t(peak_indexes), env(peak_indexes), 'ro', 'MarkerSize', 7, 'MarkerFaceColor', 'r');
y_lab = 1.25 * max(env(in_z));
for k = find(t(peak_indexes(1:end-1)) >= z2(1) & t(peak_indexes(2:end)) <= z2(2))
    text((t(peak_indexes(k)) + t(peak_indexes(k + 1))) / 2, y_lab, ...
        sprintf('%.2f s', (peak_indexes(k + 1) - peak_indexes(k)) / fs), 'HorizontalAlignment', 'center', 'FontSize', 9);
end
xlim(z2); ylim([-1 1.4] * 1.1 * max(abs(sat_bp(in_z))));
xlabel('time (s)'); ylabel('band-passed SCG (a.u.)'); grid on
title('The 48 bpm dip near 3 s: the beat near 2.1 to 2.4 s is lost between two detections');
legend('band-passed SCG', 'power envelope', 'envelope humps', 'detected beats', 'Location', 'northeastoutside', ...
    'FontSize', 9);

%% Heart rate over the whole record
% The beat-to-beat heart rate (60 / interval between detections) and the smoothed rate over the 100 s.
% What to look for: the values replaced by the smoothed rate (red crosses, joined to their replacement)
% are the jumps of 20 bpm or more from the local median; they come with an opposite jump of the next
% beat (a short interval and a long one, as the detections move between the two humps of the beats).
tp = t(peak_indexes);
figure('Position', [100 100 1400 450]);
colororder(gcf, line_colors);
h = plot(tp, hr, 'o', 'Color', [0.6 0.6 0.6], 'MarkerFaceColor', [0.6 0.6 0.6], 'MarkerSize', 4); hold on
h(2) = plot(tp, hr_smoothed, 'LineWidth', 1.8);
h(3) = plot(tp(replaced), hr(replaced), 'rx', 'MarkerSize', 9, 'LineWidth', 2);
plot([tp(replaced); tp(replaced)], [hr(replaced); hr_smoothed(replaced)], 'r', 'LineWidth', 0.8);
xlim([0 t(end)]); xlabel('time (s)'); ylabel('heart rate (bpm)'); grid on
title('The smoothed heart rate replaces the jumps of 20 bpm or more from the local median');
legend(h, 'beat-to-beat', 'smoothed', sprintf('replaced (%d beats)', length(replaced)), ...
    'Location', 'northeastoutside', 'FontSize', 9);

%%
% In the second half of the record the beat-to-beat rate alternates between about 45 and 80 bpm: these
% jumps stay below 20 bpm from the local median and are kept, so the smoothed rate is not smooth there.
% They are a property of the detections (which hump of each beat is kept), not of the heart; a heart rate
% from this SCG is better read as an average over several beats, such as the median heart rate of the
% record (62.5 bpm).
