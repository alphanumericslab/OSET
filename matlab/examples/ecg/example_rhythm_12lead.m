% example_rhythm_12lead - The 12-lead ECG analysis chain: delineation, pacing, signal quality, atrial activity, beat classes and rhythm.
%
%   ecg_delineate_12lead, pacing_analysis_12lead, sqi_ecg_12lead,
%   atrial_activity_12lead, beat_classify_12lead and rhythm_analysis_12lead
%   on a normal 12-lead record and on a simulated sinus arrhythmia made
%   from it (TP segments stretched and compressed).
%
% Revision History:
%   2026: First release. Python twin: python/examples/ecg/example_rhythm_12lead.py
%   2026: Simulated sinus arrhythmia (TP stretching) instead of cut-out beats; SQI bar chart and RR tachogram
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% The 12-lead ECG analysis chain: delineation, pacing, signal quality, atrial activity, beat classes and rhythm
% Six functions analyse a 12-lead ECG from the raw record to a rhythm statement, each taking the outputs
% of the previous ones:
%
% * `ecg_delineate_12lead`: pre-filter, R-peaks, beat shapes, the average beat, its points (P, QRS, T
%   onsets, peaks and offsets) and those of every beat;
% * `pacing_analysis_12lead`: pacemaker spikes and paced rhythms;
% * `sqi_ecg_12lead`: the signal quality of every lead (flat segments, artefacts, baseline wander, SNR);
% * `atrial_activity_12lead`: the atrial activity (discrete P waves, flutter or fibrillation waves) and
%   the P waves of the record;
% * `beat_classify_12lead`: the class of every beat (dominant, premature, escape, ...);
% * `rhythm_analysis_12lead`: the rhythm (sinus, sinus arrhythmia, atrial fibrillation, ...), the AV
%   conduction and the regularity of the RR intervals.
%
% The chain is run on a normal record, then on a simulated sinus arrhythmia made from the same record: the
% TP segment of every beat (the quiet stretch between the end of the T wave and the next P wave) is
% stretched or compressed, so that the RR intervals rise and fall slowly as with breathing, while every
% beat keeps its own P wave, PR interval and QRS-T shape.
%
% What to look for: a sinus rhythm with 1:1 AV conduction and regular RR intervals on the normal record;
% on the simulated record, RR intervals that vary by more than 160 ms (irregular by the RR-range rule) but
% with a P wave before every QRS at a constant PR, which is a sinus arrhythmia, not atrial fibrillation.
% Try a larger or a faster modulation.

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];
LEADS = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};

%% The normal record
% ecg_0006 (PTB-XL: 12 leads x 10 s, 500 Hz, in uV: 1000 ADC units per mV, zero 0). The intervals are
% those of the global points of the average beat (in samples, converted to ms); the SNR is the
% ensemble signal quality index of each lead (dB): the power of the average dominant beat against the
% power of the beat-to-beat residual.
rec = load('ecg_0006.mat');
ecg = double(rec.data); % uV
fs = double(rec.fs);
ms = 1000.0 / fs; % ms per sample
[d, pacing, quality, atrial, beats, rhythm] = analyse(ecg, fs, LEADS);
g = d.global_points;
fprintf('%d beats; PR %.0f ms, QRS %.0f ms, QT %.0f ms\n', numel(d.r_peaks), (g.QRSon - g.Pon) * ms, ...
    (g.QRSoff - g.QRSon) * ms, (g.Toff - g.QRSon) * ms);
fprintf('paced rhythm: %s; technical problem: %s\n', flag(pacing.RV_paced_rhythm), quality.technical_problem);
fprintf('SNR per lead (dB): %s\n', strtrim(sprintf('%.1f ', quality.signal_quality_index)));
fprintf('atrial activity: %s, P waves %s, organised: %s\n', atrial.atrial_activity, atrial.P_waves, ...
    flag(atrial.organized_atrial_activity));
[classes, ~, k_class] = unique(beats.beat_class);
counts = accumarray(k_class(:), 1)';
fprintf('beat classes: %s\n', strjoin(cellfun(@(c, n) sprintf('%s %d', c, n), classes, num2cell(counts), ...
    'UniformOutput', false), ', '));
for k = {'rhythm', 'av_conduction', 'AV_conduction_ratio', 'RR_regular', 'RR_irregular', 'PVC_morphology'}
    fprintf('  %-20s %s\n', k{1}, flag(rhythm.(k{1})));
end

%% Signal quality per lead
% What to look for: the precordial leads V1-V5 have the highest SNR (17-20 dB) and lead III the lowest.
% The noise is about the same in all the leads, so the SNR roughly follows the size of the beat: lead III
% and aVF have the smallest beats of this record, so the same noise weighs more against them. No
% lead is low enough to count as a technical problem (`technical_problem` is "none").
sqi = double(quality.signal_quality_index(:)');
ptp = (max(d.ecg_filtered, [], 2) - min(d.ecg_filtered, [], 2))' / 1000; % mV: peak-to-peak amplitude of each filtered lead
[~, worst] = min(sqi);
figure('Position', [100 100 1000 380]);
colors = repmat(line_colors(1, :), 12, 1);
colors(worst, :) = line_colors(4, :);
b = bar(1 : 12, sqi, 'FaceColor', 'flat');
b.CData = colors;
for k = 1 : 12
    text(k, sqi(k) + 0.4, sprintf('%.2f mV', ptp(k)), 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', 'FontSize', 8);
end
set(gca, 'XTick', 1 : 12, 'XTickLabel', LEADS);
ylim([0 1.15 * max(sqi)]);
xlabel('lead'); ylabel('signal quality index (dB)');
title(sprintf('SNR of every lead (labels: peak-to-peak amplitude); lead %s is the noisiest', LEADS{worst}));
grid on
% The SNR roughly ranks the leads as their amplitudes do (labels above the bars): lead III, at 0.46 mV
% peak-to-peak, scores 4.1 dB, against 20 dB for V2 at almost 2 mV. The ranking is not exact (aVF is
% smaller than lead III but scores higher) because the noise of the leads is not exactly the same.

%% A simulated sinus arrhythmia
% In respiratory sinus arrhythmia, the sinus node itself speeds up and slows down with breathing: every
% beat is still a sinus beat (a normal P wave, then the QRS at the usual PR), only the time between the
% beats changes, mostly in the TP segment. The simulation does just that: the TP segment of every beat,
% from 400 ms after its R-peak (after the T wave, which ends about 360 ms after the R-peak in this
% record) to 250 ms before the next R-peak (before the P wave, which starts about 180 ms before it), is
% resampled by linear interpolation to its length plus 0.15 sin(2 pi k / 5) s at beat k: one slow
% "breath" every 5 beats, with RR intervals that swing by about +/-150 ms.
r = d.r_peaks;
tp_start = round(0.40 * fs); tp_end = round(0.25 * fs); % samples after the R-peak, before the next R-peak
modulation_s = 0.15; period_beats = 5.0; % s, beats: amplitude and period of the TP-length modulation
pieces = {ecg(:, 1 : r(1) + tp_start - 1)};
for k = 1 : numel(r) - 1
    a = r(k) + tp_start; b = r(k + 1) - tp_end; % the TP segment of beat k (samples a to b - 1)
    n_new = (b - a) + round(modulation_s * sin(2 * pi * k / period_beats) * fs);
    xi = linspace(1, b - a, n_new); % resampled positions within the segment
    pieces{end + 1} = interp1(1 : b - a, ecg(:, a : b - 1)', xi)'; %#ok<SAGROW>
    if k + 1 < numel(r)
        nxt = r(k + 1) + tp_start - 1;
    else
        nxt = size(ecg, 2);
    end
    pieces{end + 1} = ecg(:, b : nxt); %#ok<SAGROW> % P wave, QRS and T wave of the next beat, unchanged
end
ecg_sa = cat(2, pieces{:});
[dc, pc, qc, ac, bc, rc] = analyse(ecg_sa, fs, LEADS); %#ok<ASGLU>
fprintf('RR (ms): %s\n', strtrim(sprintf('%.0f ', diff(dc.r_peaks) * ms)));
fprintf('atrial activity: %s, %d P waves for %d beats\n', ac.atrial_activity, numel(ac.p_waves), numel(dc.r_peaks));
for k = {'rhythm', 'av_conduction', 'AV_conduction_ratio', 'RR_regular', 'RR_irregular', 'RR_clustered'}
    fprintf('  %-20s %s\n', k{1}, flag(rc.(k{1})));
end

%%
% What to look for: in the normal record (top), the beats are evenly spaced; in the simulated record
% (bottom), the gaps between the T waves and the next P waves grow and shrink, and every QRS still has its
% P wave (green) just before it: the beats are farther apart from 0 to 2.3 s and from 5 to 7 s than from
% 2.3 to 4 s and from 7 to 8.7 s.
figure('Position', [100 100 1400 600]);
ax = gobjects(1, 2);
cases = {d, atrial, 'normal record: evenly spaced beats'; ...
    dc, ac, 'simulated sinus arrhythmia: the TP segments stretch and shrink'};
for c = 1 : 2
    dd = cases{c, 1}; at = cases{c, 2};
    lead = dd.ecg_filtered(strcmp(LEADS, 'II'), :) / 1000; % mV
    tt = (0 : numel(lead) - 1) / fs;
    ax(c) = subplot(2, 1, c);
    plot(tt, lead, 'k', 'LineWidth', 0.7); hold on
    plot(tt(dd.r_peaks), 0.55 * ones(1, numel(dd.r_peaks)), 'bv', 'MarkerSize', 8, 'MarkerFaceColor', 'b');
    plot(tt(at.p_waves), lead(at.p_waves), 'o', 'Color', [0 0.5 0], 'MarkerSize', 7, ...
        'MarkerFaceColor', [0 0.5 0]);
    xlim([0 10]); % s: both records last 10 s (the TP changes add up to about zero)
    ylim([-0.3 0.7]); % mV: the span of lead II, with the R-peak marks above it
    ylabel('lead II (mV)');
    title(['Lead II, ' cases{c, 3}]);
    if c == 1
        legend('lead II (filtered)', 'R-peaks', 'P-wave onsets', 'Location', 'northeastoutside');
    end
    grid on
end
xlabel('time (s)');
pos = get(ax(1), 'Position'); pos2 = get(ax(2), 'Position');
set(ax(2), 'Position', [pos2(1) pos2(2) pos(3) pos2(4)]); % same width as the panel with the legend
% Each beat of the simulated record is a beat of the normal record, P wave included; only the quiet
% baseline between beats was resampled.

%% The RR tachogram of both records
% What to look for: the RR intervals of the normal record stay within about 50 ms, those of the simulated
% record follow the slow 5-beat modulation over a range of more than 300 ms, above the 160 ms (or 10 %)
% variation that defines a sinus arrhythmia (the default `sinus_arrhythmia_pp_ms` and
% `sinus_arrhythmia_pp_pct` of `rhythm_analysis_12lead`, measured on the PP intervals).
figure('Position', [100 100 1000 380]);
colororder(gcf, line_colors);
rp = double(d.r_peaks);
plot((rp(2 : end) - 1) / fs, diff(rp) * ms, 'o-'); hold on
rp = double(dc.r_peaks);
plot((rp(2 : end) - 1) / fs, diff(rp) * ms, 's-');
xlabel('time of the beat that ends the interval (s)'); ylabel('RR interval (ms)');
title('RR tachogram: a slow, smooth swing of the RR intervals in the simulated record');
legend('normal record', 'simulated sinus arrhythmia', 'Location', 'northeastoutside');
grid on
% The RR range of the simulated record is above the 120 ms limit of a regular ventricular rhythm, so
% `RR_irregular` is true; what makes the rhythm a sinus arrhythmia rather than atrial fibrillation is the
% atrial activity: one discrete P wave per beat, a 1:1 AV conduction and a PP range above 160 ms.

function [d, pacing, quality, atrial, beats, rhythm] = analyse(ecg, fs, leads)
% The 12-lead chain: delineation, pacing, quality, atrial activity, beat classes and rhythm.
d = ecg_delineate_12lead(ecg, fs, leads);
pacing = pacing_analysis_12lead(ecg, fs, d, leads);
quality = sqi_ecg_12lead(ecg, fs, d, leads, pacing=pacing);
atrial = atrial_activity_12lead(d, fs, pacing=pacing);
beats = beat_classify_12lead(ecg, fs, d, leads, atrial=atrial, pacing=pacing, quality=quality);
rhythm = rhythm_analysis_12lead(d, fs, atrial=atrial, beats=beats);
end

function s = flag(v)
% A flag as text.
if islogical(v)
    s = mat2str(v);
elseif isempty(v)
    s = 'None';
else
    s = char(string(v));
end
end
