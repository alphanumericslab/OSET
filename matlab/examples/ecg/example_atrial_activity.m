% example_atrial_activity - Atrial activity of a 12-lead ECG: QRS-T cancellation, P waves, atrial rhythm and AV conduction.
%
%   The beats of a 12-lead ECG and their points, the QRS-T cancellation,
%   the atrial peaks, the atrial rhythm, the selection of the P waves, the
%   AV conduction (ladder diagram) and the spectrum of the atrial activity.
%
% Revision History:
%   2026: First release. Python twin: python/examples/ecg/example_atrial_activity.py
%   2026: Lead II figures on one amplitude scale, ladder diagram, residual spectrum against a synthetic
%         fibrillatory wave; references
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Atrial activity of a 12-lead ECG: QRS-T cancellation, P waves, atrial rhythm and AV conduction
% The P waves are small and partly hidden by the QRS-T complexes. The atrial activity of a 12-lead ECG is
% analysed step by step:
%
% 1. the beats: R-peaks (`peak_det_likelihood`, refined on all the leads by `peak_det_refine_multilead`),
%    beat shapes by correlation (`beat_clustering_correlation`), the median beat of the dominant shape
%    (`avg_beat_multilead`), its points (`ecg_delineate_avg_beat`) and those of every beat, matched on the
%    median beat (`ecg_beat_points_template`);
% 2. `qrst_cancel_template`: subtracts from every beat the template of its shape between its QRS onset and
%    T offset (average beat subtraction), leaving the atrial activity (the residual) and a mask of the
%    cancelled QRS complexes;
% 3. `atrial_peak_detect`: the atrial peaks of the residual, matched on the P wave of the median beat;
% 4. `atrial_rhythm_march`: whether the atrial events form a regular rhythm ('marching out' the P waves);
% 5. `atrial_activity_spectrum`: the dominant frequency and organisation index of the residual (high and
%    organised in atrial flutter, spread in atrial fibrillation);
% 6. `atrial_event_select`: the atrial events kept as P waves (those of a beat, or on the rhythm);
% 7. `av_conduction_pattern`: the AV conduction (PR intervals, conduction ratio).
%
% Sample indexes are printed 1-based in both languages. The P waves are best seen in lead II (the atrial
% depolarisation runs from the right atrium down and to the left, towards lead II), so the figures show lead II.
%
% What to look for: a sinus rhythm, so one P wave per beat, a regular atrial rhythm with the cycle of the
% RR intervals, and 1:1 conduction with a constant PR (the ladder diagram). The dominant frequency and the
% organisation index are made for atrial fibrillation and flutter: in sinus rhythm they only measure the
% harmonics of the heart rate, as a synthetic fibrillation signal shows by contrast. Try the analysis on a
% record with an arrhythmia.
%
% References: average beat subtraction and its spatiotemporal refinement, Stridh M, Sornmo L,
% "Spatiotemporal QRST cancellation techniques for analysis of atrial fibrillation", IEEE Trans Biomed Eng
% 2001;48(1):105-111, doi:10.1109/10.900266; the organisation index, Everett TH et al., "Frequency domain
% algorithm for quantifying atrial fibrillation organization to increase defibrillation efficacy", IEEE
% Trans Biomed Eng 2001;48(9):969-978, doi:10.1109/10.942586.

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];
ints = @(v) strtrim(sprintf('%d ', v)); % sample indexes as text

%% Beats and their points
% ecg_0006 (PTB-XL: 12 leads x 10 s, 500 Hz, in uV) is pre-filtered for the diagnostic band. The median
% beat of the dominant shape (the first cluster: 0 in Python, 1 in MATLAB) spans 500 ms before to 700 ms after the R-peak (the P wave and
% the end of the T wave at a normal heart rate); its global points are found on the 8 independent leads
% (I, II, V1-V6), with the median RR interval bounding the T-wave search.
rec = load('ecg_0006.mat');
raw = double(rec.data); % uV
fs = double(rec.fs);
t = (0 : size(raw, 2)-1) / fs;
sv_leads = [1 2 7:12]; % leads I, II, V1-V6 (1-based)
x = ecg_prefilter_diagnostic(raw, fs);
[~, ~, cand] = peak_det_likelihood(x, fs);
r = peak_det_refine_multilead(x, fs, cand);
[labels, lags] = beat_clustering_correlation(x, fs, r);
pos = r + lags;
normal = labels == 1; % the dominant cluster (1 in MATLAB, 0 in Python)
pre = round(0.5 * fs); post = round(0.7 * fs); % samples: 500 ms before and 700 ms after the R-peak
use = pos(normal);
use = use(use - pre >= 1 & use + post <= size(x, 2));
avg = avg_beat_multilead(x, use, pre, post, method='median');
center = pre + 1; % the R-peak in the median beat (1-based)
rr_ms = median(diff(r)) * 1000.0 / fs;
dl = ecg_delineate_avg_beat(avg, fs, center, [], rr_ms=rr_ms, sv_leads=sv_leads, next_ms=rr_ms);
g = dl.global_points;
pts = ecg_beat_points_template(x, fs, pos, avg, center, g);
fprintf('%d beats (%d of the dominant shape), median RR %.0f ms\n', length(r), sum(normal), rr_ms);
fprintf('median beat: PR %.0f ms, QRS %.0f ms, QT %.0f ms\n', (g.qrs_onset - g.p_onset) * 1000 / fs, ...
    (g.qrs_offset - g.qrs_onset) * 1000 / fs, (g.t_offset - g.qrs_onset) * 1000 / fs);
% one point of every beat (1-based sample, NaN when absent)
per_beat = @(key) cellfun(@(p) point_or_nan(p, key), pts);
qon = per_beat('qrs_onset'); qoff = per_beat('qrs_offset'); toff = per_beat('t_offset'); pon = per_beat('p_onset');

%% QRS-T cancellation
% Each beat's template (the median beat of its shape, minus the straight line between its end points) is
% subtracted from its QRS onset to its T offset; the next beat's P onset limits the subtraction so that
% the P wave is not cancelled.
%
% What to look for: on two beats of lead II, all on the same amplitude scale, the subtracted template
% (blue) covers the QRS complex and the T wave; the residual (orange) keeps the P waves and the baseline
% between the beats, and runs flat at the baseline level over the QRS-T, except for small leftovers inside
% the masked QRS intervals (grey), which the later steps ignore.
next_pon = [pon(2:end), NaN];
[res, mask] = qrst_cancel_template(x, fs, pos, labels=labels, qrs_onsets=qon, qrs_offsets=qoff, ...
    t_offsets=toff, next_p_onsets=next_pon);
II = 2; V1 = 7; % lead indexes (1-based)
names = {'II', 'V1'}; chans = [II V1];
for c = 1 : 2
    fprintf('QRS-T cancelled: residual RMS of %s %.1f uV (ECG: %.1f uV)\n', names{c}, ...
        sqrt(mean(res(chans(c), ~mask).^2)), sqrt(mean(x(chans(c), :).^2)));
end
two = t >= 0.8 & t <= 2.9; % s: two beats
tt = t(two);
figure('Position', [100 100 1400 400]);
yl = [-0.2 0.5]; % mV: the span of lead II over the two beats
h1 = area(tt, (yl(2) - yl(1)) * mask(two) + yl(1), yl(1), 'FaceColor', [0.88 0.88 0.88], 'EdgeColor', 'none'); hold on
h2 = plot(tt, x(II, two) / 1000, 'k', 'LineWidth', 1.0);
h3 = plot(tt, (x(II, two) - res(II, two)) / 1000, 'b', 'LineWidth', 1.0);
h4 = plot(tt, res(II, two) / 1000, 'Color', line_colors(2, :), 'LineWidth', 1.2);
xlim([tt(1) tt(end)]); ylim(yl);
xlabel('time (s)'); ylabel('lead II (mV)');
title('Average beat subtraction on two beats of lead II: the QRS-T goes, the P waves stay');
legend([h1 h2 h3 h4], 'masked (QRS)', 'lead II (pre-filtered)', 'subtracted template', ...
    'residual (atrial activity)', 'Location', 'northeastoutside');
grid on
% The P waves (about 1.0 s and 1.95 s) are in the ECG and in the residual alike, and absent from the
% template. The residual is not centred on zero: the template is detrended, so the residual keeps the
% baseline level of the lead (here about -0.05 mV) and its noise.

%% Atrial peaks and rhythm
% The atrial peaks are searched outside the mask, near the P peaks of the beats, and correlated with the
% P wave of the median beat. The rhythm march uses the default range of atrial cycles (300 to 2000 ms).
%
% What to look for: over the 10 s of the record, one atrial event (onset and peak) in the residual of lead
% II before every QRS complex (grey), evenly spaced.
tpl = avg(:, g.p_onset : g.p_offset);
tp = [1, g.p_peak - g.p_onset + 1, g.p_offset - g.p_onset + 1]; % P onset, peak and offset in tpl
ref = per_beat('p_peak');
[peaks, info] = atrial_peak_detect(res, fs, mask=mask, ref_peaks=ref(isfinite(ref)), p_template=tpl, ...
    template_points=tp);
onsets = info.onset;
march = atrial_rhythm_march(onsets, fs, size(x, 2), hidden=mask);
fprintf('atrial event onsets: %s\n', ints(onsets));
fprintf('regular atrial rhythm: %s, cycle %.0f ms\n', mat2str(logical(march.accepted)), march.cycle_ms);
figure('Position', [100 100 1400 340]);
yl = [-0.22 0.16]; % mV: the span of the residual of lead II
h1 = area(t, (yl(2) - yl(1)) * mask + yl(1), yl(1), 'FaceColor', [0.88 0.88 0.88], 'EdgeColor', 'none'); hold on
h2 = plot(t, res(II, :) / 1000, 'Color', line_colors(2, :), 'LineWidth', 0.8);
h3 = plot(t(onsets), res(II, onsets) / 1000, '>', 'Color', [0 0.5 0], 'MarkerSize', 8, 'MarkerFaceColor', [0 0.5 0]);
h4 = plot(t(peaks), res(II, peaks) / 1000, 'ro', 'MarkerSize', 8);
xlim([0 t(end)]); ylim(yl);
xlabel('time (s)'); ylabel('residual, lead II (mV)');
title(sprintf('atrial\\_peak\\_detect: one atrial event per beat, a regular atrial cycle of %.0f ms', march.cycle_ms));
legend([h1 h2 h3 h4], 'masked (QRS)', 'residual of lead II', 'atrial event onsets', 'atrial peaks', ...
    'Location', 'northeastoutside');
grid on

%% P waves and AV conduction
% Each atrial event within 20 ms of a beat's P onset is that beat's P wave; `atrial_event_select` keeps
% those and the events on the atrial rhythm, and `av_conduction_pattern` pairs the kept P waves with the
% QRS onsets of the dominant beats.
match_ms = 20.0; % ms: an event this close to a beat's P onset is its P wave
beat_of = zeros(1, numel(onsets));
for j = 1 : numel(pon)
    if isfinite(pon(j))
        k = find(abs(onsets - pon(j)) <= round(match_ms / 1000 * fs), 1);
        if ~isempty(k)
            beat_of(k) = j;
        end
    end
end
on_rhythm = false(1, numel(onsets));
if march.accepted
    [~, order] = sort(onsets);
    on_rhythm(order) = logical(march.on_grid);
end
[keep, reason] = atrial_event_select(onsets, info.corr, beat_of, qon, qoff, toff, fs, size(x, 2), ...
    on_rhythm=on_rhythm, hidden=mask);
fprintf('%d of %d events kept, as: %s\n', sum(keep), numel(onsets), strjoin(unique(reason(keep)), ', '));
q = qon;
q(~isfinite(q)) = r(~isfinite(q)) - round(0.04 * fs); % QRS onsets (40 ms before R when unknown)
av = av_conduction_pattern(sort(onsets(keep)), q, fs, eligible=normal);
fprintf('AV conduction: ratio %s, PR %.0f to %.0f ms\n', av.ratio, min(av.pr_ms), max(av.pr_ms));

%% A ladder diagram of the AV conduction
% A ladder diagram draws the atrial events (A row) and the ventricular events (V row) on one time axis,
% with a line from each P wave to the QRS complex it conducts; the slope of the line is the PR interval.
%
% What to look for: one P wave per QRS, parallel lines (a constant PR of about 140 ms) and no P wave left
% without a line: a 1:1 conduction. In a 2:1 block every second P wave would have no line; in a
% Wenckebach block the lines would lean more and more until one P wave is left alone.
pk = sort(onsets(keep));
pob = av.p_of_beat;
figure('Position', [100 100 1400 260]);
h1 = plot(pk / fs, ones(size(pk)), '|', 'Color', [0 0.5 0], 'MarkerSize', 20, 'LineWidth', 3); hold on
h2 = plot(q / fs, zeros(size(q)), 'b|', 'MarkerSize', 20, 'LineWidth', 3);
for i = find(isfinite(pob))
    p_on = pk(pob(i));
    plot([p_on q(i)] / fs, [1 0], 'k-', 'LineWidth', 1.2);
    text((p_on + q(i)) / 2 / fs + 0.04, 0.5, sprintf('%.0f', av.pr_ms(i)), 'FontSize', 8);
end
set(gca, 'YTick', [0 1], 'YTickLabel', {'V', 'A'});
ylim([-0.4 1.4]); xlim([0 t(end)]);
xlabel('time (s)');
title('Ladder diagram (PR in ms): every P wave conducted at a constant PR, a 1:1 AV conduction');
legend([h1 h2], 'P-wave onsets (A)', 'QRS onsets (V)', 'Location', 'northeastoutside');

%% The spectrum of the atrial activity
% `atrial_activity_spectrum` fills the masked samples by linear interpolation, removes a straight line,
% applies a Hann window and takes the power spectrum; the dominant frequency (DF) is its largest peak in
% 3-12 Hz and the organisation index (OI) the share of the 3-12 Hz power within 0.5 Hz of the DF and of
% its harmonics. In atrial fibrillation the residual holds fibrillatory waves at 4-9 Hz, and a high OI
% means an organised fibrillation (or a flutter). For contrast, a synthetic fibrillatory wave, 100 uV at
% about 6 Hz with a slowly drifting frequency (6 +/- 0.5 Hz, changing over 10 s), is added to the residual
% of lead II.
%
% What to look for: the sinus residual (orange) has no peak of its own in 3-12 Hz, only the harmonics of the
% heart rate (dotted lines), so its DF falls on one of them and means nothing; with the fibrillatory wave
% (purple) the DF moves to about 6 Hz, the atrial rate of the fibrillation.
[df, oi] = atrial_activity_spectrum(res, fs, mask=mask, original=x);
f_af_hz = 6.0; f_dev_hz = 0.5; f_mod_hz = 0.1; a_af_uv = 100.0; % synthetic fibrillatory wave: Hz, Hz, Hz, uV
f_inst = f_af_hz + f_dev_hz * sin(2 * pi * f_mod_hz * t); % Hz: instantaneous frequency
af = res(II, :) + a_af_uv * sin(2 * pi * cumsum(f_inst) / fs);
[df_af, oi_af] = atrial_activity_spectrum(af, fs, mask=mask);
hr_hz = 1000.0 / rr_ms;
fprintf('heart rate %.2f Hz\n', hr_hz);
cases = {'II', df(II), oi(II); 'V1', df(V1), oi(V1); 'II + fibrillatory wave', df_af(1), oi_af(1)};
for c = 1 : 3
    fprintf('%s: dominant frequency %.2f Hz (%.1f x the heart rate), organisation index %.2f\n', cases{c, 1}, ...
        cases{c, 2}, cases{c, 2} / hr_hz, cases{c, 3});
end
figure('Position', [100 100 1000 400]);
h = gobjects(1, 6);
h(1) = patch([3 12 12 3], [0 0 1.3 1.3], [0.93 0.93 0.93], 'EdgeColor', 'none'); hold on
for k = 1 : 14
    hk = xline(k * hr_hz, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 0.8);
    if k == 1, h(2) = hk; end
end
sig = {res(II, :), af}; cols = {line_colors(2, :), line_colors(5, :)}; dfs = [df(II) df_af(1)];
for c = 1 : 2
    [f, P] = power_spectrum(sig{c}, mask, fs);
    band = f >= 3 & f <= 12;
    h(1 + 2 * c) = plot(f, P / max(P(band)), 'Color', cols{c}, 'LineWidth', 1.0);
    h(2 + 2 * c) = plot(dfs(c), 1.0, 'v', 'Color', cols{c}, 'MarkerFaceColor', cols{c}, 'MarkerSize', 9);
end
xlim([0 15]); ylim([0 1.3]);
xlabel('frequency (Hz)'); ylabel('power (normalised to the band maximum)');
title('The dominant frequency: a heart-rate harmonic in sinus rhythm, the atrial rate in fibrillation');
legend(h, 'analysis band (3-12 Hz)', 'heart-rate harmonics', 'sinus residual, lead II', sprintf('DF %.2f Hz', dfs(1)), ...
    'with a synthetic fibrillatory wave', sprintf('DF %.2f Hz', dfs(2)), 'Location', 'northeastoutside');
grid on
% The power below 3 Hz (P waves at the heart rate and the baseline) is left out of the band. In sinus
% rhythm the DF (here the 4th harmonic in lead II, the 3rd in V1) and the OI depend on the noise and on
% which harmonic happens to be largest: they describe fibrillatory or flutter waves, not discrete P waves,
% whose analysis is the time-domain one above (atrial events, rhythm march, ladder diagram). The OI of the
% sinus residual of V1 (0.50) is as high as that of the synthetic fibrillation (0.49): an OI alone does not
% tell sinus rhythm from fibrillation.

function [f, P] = power_spectrum(y, mask, fs)
% Power spectrum as in atrial_activity_spectrum: mask filled, line removed, Hann window, zero padding.
y = double(y(:)');
idx = 1 : numel(y);
y(mask) = interp1(idx(~mask), y(~mask), idx(mask), 'linear', 'extrap');
y = y - polyval(polyfit(idx, y, 1), idx);
nfft = 2 ^ ceil(log2(max(numel(y), fs / 0.05))); % 0.05 Hz bins, the default nfft_hz
w = 0.5 - 0.5 * cos(2 * pi * (0 : numel(y) - 1) / (numel(y) - 1)); % Hann window (numpy.hanning)
Y = fft(y .* w, nfft);
P = abs(Y(1 : nfft / 2 + 1)) .^ 2;
f = (0 : nfft / 2) * fs / nfft;
end

function v = point_or_nan(p, key)
% A point of a beat (1-based sample), NaN when absent.
if isfield(p, key) && ~isempty(p.(key))
    v = double(p.(key));
else
    v = NaN;
end
end
