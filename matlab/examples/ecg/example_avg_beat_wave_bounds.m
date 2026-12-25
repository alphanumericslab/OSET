% example_avg_beat_wave_bounds - Wave boundaries on the 12-lead average beat: half Gaussians, the tangent method, the ST level, NSCA and wavedet.
%
% On the median beat of the PTB-XL sample record ecg_0006, refines the T wave
% boundaries with half_gaussian_bounds and the tangent method
% (tangent_baseline_bound, segment_line, model_curve, envelope_poly_peak),
% reads the ST level (st_level_model), extracts one NSCA component per wave
% (ecg_wave_components_nsca) and runs the wavedet port (ecg_delineate_wavedet).
%
% Revision History:
%   2026: First release. Python twin: python/examples/ecg/example_avg_beat_wave_bounds.py
%   2026: Figures of the ST reading, the T-wave tangents, the beat-synchronous NSCA averages and the per-lead
%       wavedet QRS; citations
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Overview
% The waves of a 12-lead ECG are measured on its average beat, where the noise is low. Beyond the delineator of the
% average beat (`ecg_delineate_avg_beat`), OSET has the tools it is built from, which can be used on their own:
%
% - `half_gaussian_bounds` refines a wave's onset and offset by fitting half Gaussians to its two sides (the boundary
%   is the center -/+ 3 widths, as in the QT estimators);
% - the tangent method (`tangent_baseline_bound`; Lepeschkin and Surawicz, Circulation 1952;6(3):378-388,
%   doi:10.1161/01.CIR.6.3.378): the T end is where the tangent at the steepest descent of the T wave meets the
%   baseline, given as a level, as a straight line (`segment_line`, a line fitted to a segment) or computed on a smooth
%   model of the wave's side (`model_curve`); `envelope_poly_peak` finds the peak of a wave's envelope by a polynomial
%   fit;
% - `st_level_model` measures the ST level at J + 80 ms with a sample, a line or a quadratic model;
% - `ecg_wave_components_nsca` extracts one component per wave with nonstationary component analysis (NSCA; Sameni,
%   Jutten and Shamsollahi, IEEE Trans. Signal Process. 2010;58(4):2363-2374, doi:10.1109/TSP.2009.2037353): the
%   combination of the leads that maximizes the energy of the wave against the rest of the record;
% - `ecg_delineate_wavedet` is the port of the wavelet delineator wavedet of ecg-kit (Martinez et al., IEEE Trans.
%   Biomed. Eng. 2004;51(4):570-581, doi:10.1109/TBME.2003.821031), which delineates every beat of every lead (in
%   third_party/wavedet).
%
% Data: sample record ecg_0006, a PTB-XL 12-lead ECG (10 s, 500 Hz); the samples are ADC counts, 1000 per mV
% (description field of the record), converted here to uV. The chain of `ecg_delineate_12lead` (filters, R peaks,
% dominant beats, median beat) gives the average beat.
%
% What to look for: the tangents of the T wave and where they cross the baseline (before the half-Gaussian end, which
% follows the slow tail of the wave); the three ST readings at J + 80 ms and the references they subtract; the NSCA
% components averaged over the beats (a clear QRS and T, a weak P); why wavedet's multilead QRS is longer than that of
% the average beat. What to try: `struct('shape', 'sigmoid')` as the params of `half_gaussian_bounds`, the ST level at
% J + 60 ms, or wavedet with `struct('faithful', true)`.
%
% The points are sample indexes (0-based in Python, 1-based in MATLAB); they are printed in ms from the R peak of the
% average beat, the same in both languages.

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% The average beat and its points
% `ecg_delineate_12lead` (with the points of the average beat only: fiducial_source "average") filters the leads,
% detects the R peaks, selects the dominant beats and computes their median beat; `ecg_delineate_avg_beat` then
% delineates that beat over the eight independent leads (I, II, V1-V6, so that the limb leads do not count twice),
% with the median RR interval as the limit of the T search. What to look for in the figure: one set of points for
% all the leads (onsets solid, ends dashed), the same in leads II and V2.
rec = load('ecg_0006.mat');
fs = rec.fs;
ecg = 1000 * (double(rec.data) - rec.adc_zero') ./ rec.adc_gain'; % uV
leads = strsplit(rec.channel_names, ',');
out = ecg_delineate_12lead(ecg, fs, leads, fiducial_source='average');
avg = out.avg_beat; center = out.avg_center;
sv = find(ismember(leads, {'I', 'II', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'}));
rr = out.info.rr_ms;
dl = ecg_delineate_avg_beat(avg, fs, center, [], rr_ms=rr, sv_leads=sv, next_ms=out.info.rr_next_ms);
g = dl.global_points;
ms = @(k) (k - center) * 1000 / fs; % ms from the R peak of the average beat
fprintf('%d beats, %d dominant, median RR %.0f ms\n', numel(out.r_peaks), sum(out.dominant), rr);
names = fieldnames(g); txt = {};
for i = 1 : numel(names)
    if ~isempty(g.(names{i})), txt{end + 1} = sprintf('%s %.0f', names{i}, ms(g.(names{i}))); end %#ok<SAGROW>
end
fprintf('average-beat points (ms from the R peak): %s\n', strjoin(txt, ', '));
tb = ms(1 : size(avg, 2)); % ms from the R peak
waves = {'p', 'g'; 'qrs', 'b'; 't', 'r'};
figure('Position', [100 100 1400 550]);
colororder(gcf, line_colors);
show_leads = {'II', 'V2'};
for i = 1 : 2
    subplot(2, 1, i);
    plot(tb, avg(strcmp(leads, show_leads{i}), :), 'k'); hold on; grid on;
    for w = 1 : 3
        xline(ms(g.([waves{w, 1} '_onset'])), waves{w, 2}, 'LineWidth', 1.2);
        xline(ms(g.([waves{w, 1} '_offset'])), [waves{w, 2} '--'], 'LineWidth', 1.2);
    end
    ylabel(sprintf('lead %s (uV)', show_leads{i}));
end
subplot(2, 1, 1);
legend({'median beat', 'P onset', 'P end', 'QRS onset', 'QRS end', 'T onset', 'T end'}, 'Location', 'eastoutside');
title('One set of global points for all the leads: the median beat of leads II and V2');
subplot(2, 1, 2); xlabel('ms from the R peak');
% The points are common to the leads: each wave starts at its earliest lead and ends at its latest. 0 ms is the R
% peak of the average beat (the point the beats are aligned on), not the peak of each lead: lead II peaks about 20 ms
% earlier, V2 has its deep S wave there.

%% Half-Gaussian bounds of the T wave, and the ST level
% On lead II, the T peak is the largest deviation from the T onset level; the search range extends half the T
% duration on both sides (but not before the QRS end). `st_level_model` reads the ST level at J + 80 ms (the usual
% reading point; J is the QRS end) in three ways: the sample at J + 80 ms against the mean of the 10 ms before the QRS
% onset; a straight line fitted to the ST segment (J to the T onset) against the PR line (a line fitted to the PR
% segment, P end to QRS onset, read at the QRS onset); a quadratic fitted to the ST segment against the mean. What to
% look for in the figure: the reference levels (left) and the ST models (right) whose difference at J + 80 ms is the
% ST level.
y = avg(strcmp(leads, 'II'), :);
a = g.t_onset; b = g.t_offset;
[~, i_pk] = max(abs(y(a : b) - y(a)));
pk = a + i_pk - 1;
half = floor((b - a) / 2); % samples: half the T duration
lo = max(g.qrs_offset, a - half); hi = min(numel(y), b + half);
pol = sign(y(pk) - y(a)) + (y(pk) == y(a)); % polarity of the T wave (+1 or -1)
hg = half_gaussian_bounds(y, fs, pk, lo, hi, pol=pol);
fprintf('T wave, lead II: onset %.0f ms, peak %.0f ms, end %.0f ms (average beat); half-Gaussian onset %.1f ms, end %.1f ms\n', ...
    ms(a), ms(pk), ms(b), ms(hg.onset), ms(hg.offset));
at_ms = 80; % ms after the J point (QRS end)
ref_ms = 10; % ms: window of the "mean" reference before the QRS onset
st_models = {'sample', 'mean'; 'line', 'pr_line'; 'quad', 'mean'};
st = zeros(1, 3);
for i = 1 : 3
    st(i) = st_level_model(y, fs, g.qrs_onset, g.qrs_offset, t_onset=g.t_onset, p_offset=g.p_offset, ...
        at_ms=at_ms, model=st_models{i, 1}, reference=st_models{i, 2}, ref_ms=ref_ms);
    fprintf('ST level at J + %.0f ms, %s model, %s reference: %.1f uV\n', at_ms, st_models{i, 1}, st_models{i, 2}, st(i));
end
% The fits st_level_model reads, drawn: the PR line and the ST line and quadratic (least squares, as in the function)
on = g.qrs_onset; j_pt = g.qrs_offset; t_on = g.t_onset; p_off = g.p_offset;
at = j_pt + round(at_ms * fs / 1000); % the reading point (sample)
ref_mean = mean(y(on - round(ref_ms * fs / 1000) : on));
i_pr = p_off : on;
pr_fit = polyfit(i_pr - p_off, y(i_pr), 1);
i_st = j_pt : t_on;
st_line = polyfit(i_st - j_pt, y(i_st), 1);
st_quad = polyfit(i_st - j_pt, y(i_st), 2);
ref_pr = polyval(pr_fit, on - p_off);
fprintf('references: mean of the %.0f ms before the QRS onset %.1f uV, PR line at the QRS onset %.1f uV\n', ...
    ref_ms, ref_mean, ref_pr);
y_win = [y(p_off : on), y(j_pt : t_on)]; % the PR and ST segments
yl = [min(y_win) - 30, max(y_win) + 30];
figure('Position', [100 100 1400 450]);
colororder(gcf, line_colors);
subplot(1, 2, 1); hold on; grid on;
plot(tb, y, 'k', 'LineWidth', 1.2);
plot(tb(i_pr), polyval(pr_fit, i_pr - p_off), 'm', 'LineWidth', 2.5);
plot(ms(on), ref_pr, 'ms', 'MarkerSize', 8, 'MarkerFaceColor', 'm');
plot([ms(on) - ref_ms, ms(on)], ref_mean * [1 1], 'c', 'LineWidth', 4);
xline(ms(on), 'b');
xlim([ms(p_off) - 30, ms(on) + 20]); ylim(yl);
xlabel('ms from the R peak'); ylabel('uV');
legend('lead II, median beat', 'PR line (P end to QRS onset)', 'PR line at the QRS onset', ...
    sprintf('mean of the %.0f ms before the QRS', ref_ms), 'QRS onset', 'Location', 'southeast', 'FontSize', 8);
title('References: the PR line and the mean before the QRS onset');
subplot(1, 2, 2); hold on; grid on;
plot(tb, y, 'k', 'LineWidth', 1.2);
plot(tb(i_st), polyval(st_line, i_st - j_pt), 'Color', line_colors(2, :), 'LineWidth', 2);
plot(tb(i_st), polyval(st_quad, i_st - j_pt), 'Color', line_colors(3, :), 'LineWidth', 2);
plot(ms(at), y(at), 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'k');
yline(ref_mean, 'c:', 'LineWidth', 1.5); yline(ref_pr, 'm:', 'LineWidth', 1.5);
xline(ms(j_pt), 'b--'); xline(ms(at), 'k--');
xlim([ms(j_pt) - 20, ms(t_on) + 30]); ylim(yl);
xlabel('ms from the R peak');
legend('lead II, median beat', 'ST line (J to T onset)', 'ST quadratic (J to T onset)', 'sample at J + 80 ms', ...
    'mean reference', 'PR-line reference', 'J point (QRS end)', 'J + 80 ms', 'Location', 'southeast', 'FontSize', 8);
title(sprintf('ST models: sample %.1f uV, line %.1f uV, quad %.1f uV', st));
sgtitle('ST level of lead II at J + 80 ms: an ST reading minus a reference level');
% The two references agree within 1 uV here (the PR segment is flat), so the three ST levels differ by their ST
% reading: the sample at J + 80 ms falls on a dip of the residual noise of the median beat (14 uV); the line and the
% quadratic, fitted over the whole ST segment, average that noise (20 to 24 uV); the line, which cannot bend with the
% segment rising into the T wave, reads highest. All three are far below the 100 uV (0.1 mV) of the usual ST
% elevation thresholds.

%% The tangent method: envelope peak, baseline line, model and tangent
% The T end where the tangent at the steepest descent meets the baseline: from the recorded samples with the
% right level of the half-Gaussian fit, from the half-Gaussian model of the right side (`model_curve`), and with
% the straight TP baseline fitted to the 60 ms after the T end (`segment_line`). `envelope_poly_peak` gives the
% peak of the T envelope (the RMS curve of the leads) by a fourth-order polynomial fit. What to look for in the
% figure (a zoom on the end of the T wave of lead II): the tangents (thin lines, drawn as `tangent_baseline_bound`
% computes them, at the steepest point of the samples or of the model) meet the baseline where the steep descent
% ends, before the half-Gaussian end and the end of the average-beat delineator, which follow the slow tail.
t_env_peak = envelope_poly_peak(dl.curves.t_rms, a, b);
tp = segment_line(y, b, b + round(0.06 * fs)); % the 60 ms after the T end
model = model_curve(y, numel(y), hg=hg, side='right');
end_names = {'samples', 'model', 'TP line'};
ends = [tangent_baseline_bound(y, fs, pk, lo, hi, pol=pol, side='right', level=hg.level_right), ...
    tangent_baseline_bound(y, fs, pk, pk, hi, pol=pol, side='right', level=hg.level_right, curve=model), ...
    tangent_baseline_bound(y, fs, pk, lo, hi, pol=pol, side='right', line=tp)];
fprintf('T peak: lead II %.0f ms, envelope polynomial %.1f ms\n', ms(pk), ms(t_env_peak));
fprintf('TP baseline slope: %.3f uV/ms\n', tp(1) * fs / 1000);
fprintf('T end by the tangent (ms): %s\n', strjoin(compose('%s %.1f', string(end_names'), ms(ends')), ', '));
i_tp = b : b + round(0.06 * fs); % the TP segment of segment_line
figure('Position', [100 100 1400 500]);
colororder(gcf, line_colors);
plot(tb, y, 'k', 'LineWidth', 1.2); hold on; grid on; plot(tb, model, 'g');
yline(hg.level_right, 'g:');
plot(tb(i_tp), tp(1) * i_tp + tp(2), 'm', 'LineWidth', 2.5);
srcs = {y, model}; tcol = {line_colors(1, :), line_colors(2, :)};
for i = 1 : 2
    [it, slope] = steepest_descent(srcs{i}, pk, hi, pol);
    kk = linspace(it - 0.02 * fs, ends(i) + 0.01 * fs, 50);
    plot(ms(kk), srcs{i}(it) + slope * (kk - it), 'Color', tcol{i});
end
for i = 1 : 2
    [it, ~] = steepest_descent(srcs{i}, pk, hi, pol);
    plot(ms(it), srcs{i}(it), 'o', 'Color', tcol{i}, 'MarkerFaceColor', tcol{i}, 'HandleVisibility', 'off');
end
col = {line_colors(1, :), line_colors(2, :), 'm'};
for i = 1 : 3, xline(ms(ends(i)), '--', 'Color', col{i}); end
xline(ms(hg.offset), 'g-.'); xline(ms(b), 'r-.');
xlim([ms(pk) - 20, ms(hi) + 20]);
win_y = y(pk - round(0.02 * fs) : hi);
ylim([min(win_y), max(win_y)] + [-0.1 0.1] * (max(win_y) - min(win_y)));
xlabel('ms from the R peak'); ylabel('uV');
legend([{'lead II, median beat', 'half-Gaussian model (right side)', 'baseline level of the fit', ...
    'TP line (segment\_line)', 'tangent at the steepest point (samples)', 'tangent at the steepest point (model)'}, ...
    strcat('T end, tangent (', end_names, ')'), {'T end, half-Gaussian', 'T end, average-beat delineator'}], ...
    'FontSize', 8, 'Location', 'eastoutside');
title('T end of lead II: the tangents reach the baseline before the half-Gaussian and average-beat ends');
% The samples and the TP line share the tangent of the recorded beat (they differ only in the baseline it meets);
% the model's tangent is a little less steep, so its T end is later. The spread of the T ends (about 45 ms between
% the tangent and the half-Gaussian end) is the spread of the T-end definitions, not a measurement error.

%% NSCA components of the waves
% One component per wave from the eight independent leads, over the dominant beats; the window of each wave is that
% of the average beat (samples from the R peak). The first generalized eigenvalue is the ratio maximized by NSCA:
% the power of the component inside the wave windows relative to its power over the whole record (1: no
% concentration in the windows). What to look for in the first figure (3 s of the three components, in uV, scaled
% to their largest lead, with the windows of their wave shaded): the QRS component, with the largest eigenvalue, is
% large only inside its windows; the T component shows its T waves above the noise; the P component, with an
% eigenvalue of about 2, is mostly noise beat by beat.
pos = out.r_peaks(out.dominant) + out.beat_lags(out.dominant);
win = struct('p', [g.p_onset, g.p_offset] - center, 'qrs', [g.qrs_onset, g.qrs_offset] - center, ...
    't', [g.t_onset, g.t_offset] - center);
comp = ecg_wave_components_nsca(out.ecg_filtered(sv, :), pos, win);
t = (0 : size(ecg, 2) - 1) / fs; % s
show_s = [0.5 3.5]; % s: 3 s, three beats
figure('Position', [100 100 1400 750]);
colororder(gcf, line_colors);
for i = 1 : 3
    w = waves{i, 1}; c = comp.(w);
    fprintf('%-4s component: window %.0f to %.0f ms, first eigenvalue %.2f\n', w, 1000 * win.(w)(1) / fs, ...
        1000 * win.(w)(2) / fs, c.eig(1));
    subplot(3, 1, i); hold on;
    yl = [min(c.y), max(c.y)] + [-0.1 0.1] * (max(c.y) - min(c.y));
    for k = pos(:)'
        patch((k - 1 + win.(w)([1 2 2 1])) / fs, yl([1 1 2 2]), waves{i, 2}, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
    end
    plot(t, c.y, waves{i, 2}, 'LineWidth', 0.8);
    xlim(show_s); ylim(yl); ylabel('uV');
    title(sprintf('%s component (first eigenvalue %.2f); shaded: the %s windows', upper(w), c.eig(1), upper(w)));
end
xlabel('time (s)');
sgtitle('NSCA components beat by beat: the QRS and T components stand out, the P component is noisy');

% A wave hidden in the noise of single beats can still be found by averaging. What to look for in the second figure
% (each component cut around every dominant beat that has 300 ms before and 500 ms after its R peak in the record;
% the mean and the +/- 1 SD band over those beats): each component has its wave inside its own window.
seg_ms = [-300 500]; % ms around the R peak
ks = round(seg_ms(1) * fs / 1000) : round(seg_ms(2) * fs / 1000);
in_rec = pos(pos + ks(1) >= 1 & pos + ks(end) <= size(ecg, 2));
tk = 1000 * ks / fs;
figure('Position', [100 100 1400 400]);
for i = 1 : 3
    w = waves{i, 1}; c = comp.(w);
    beats = zeros(numel(in_rec), numel(ks));
    for n = 1 : numel(in_rec), beats(n, :) = c.y(in_rec(n) + ks); end
    mu = mean(beats, 1); sd = std(beats, 0, 1);
    subplot(1, 3, i); hold on; grid on;
    lim = [min(mu - sd), max(mu + sd)] + [-0.05 0.05] * (max(mu + sd) - min(mu - sd));
    patch(1000 * win.(w)([1 2 2 1]) / fs, lim([1 1 2 2]), waves{i, 2}, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
    fill([tk, fliplr(tk)], [mu - sd, fliplr(mu + sd)], waves{i, 2}, 'FaceAlpha', 0.3, 'EdgeColor', 'none');
    plot(tk, mu, waves{i, 2}, 'LineWidth', 1.5);
    ylim(lim); xlabel('ms from the R peak');
    if i == 1, ylabel('uV'); end
    legend(sprintf('%s window', upper(w)), '+/- 1 SD over the beats', sprintf('mean of %d beats', numel(in_rec)), ...
        'FontSize', 8, 'Location', 'northeast');
    title(sprintf('%s component, beat-synchronous average', upper(w)));
end
% Averaged, the P component does carry the P wave (a deflection of about 50 uV in the P window, against about
% +/- 20 uV of noise elsewhere): NSCA found the combination of the leads where the P wave is largest, but beat by beat
% that wave is about as large as the noise, hence the first figure and the low eigenvalue. The QRS component is clean
% (narrow band, eigenvalue 9); the T component holds the inverted T wave and a small spike at the R peak, where a
% little of the QRS leaks into it.

%% wavedet (ecg-kit)
% The wavelet delineator delineates every beat of every lead of the filtered ECG, at the R peaks of the chain, and
% combines the leads into multilead marks; its median QRS duration is compared with that of the average beat. What
% to look for in the figure (3 s of lead II with the wavedet marks of every beat): the multilead marks are placed
% beat by beat; the QRS onset and end marks enclose the whole QRS of lead II, with some margin.
wd = ecg_delineate_wavedet(out.ecg_filtered, fs, out.r_peaks);
qrs_wd = (wd.QRSoff - wd.QRSon) * 1000 / fs;
fprintf('QRS duration: wavedet median %.0f ms, average beat %.0f ms\n', median(qrs_wd, 'omitnan'), ...
    (g.qrs_offset - g.qrs_onset) * 1000 / fs);
qt_wd = (wd.Toff - wd.QRSon) * 1000 / fs;
fprintf('QT interval: wavedet median %.0f ms, average beat %.0f ms\n', median(qt_wd, 'omitnan'), ...
    (g.t_offset - g.qrs_onset) * 1000 / fs);
x_ii = out.ecg_filtered(strcmp(leads, 'II'), :);
figure('Position', [100 100 1400 380]);
colororder(gcf, line_colors);
plot(t, x_ii, 'k', 'LineWidth', 0.8); hold on;
marks = {'Pon', 'g>'; 'QRSon', 'b>'; 'QRSoff', 'b<'; 'Toff', 'r<'};
for i = 1 : 4
    v = wd.(marks{i, 1}); v = v(isfinite(v));
    plot(t(v), x_ii(v), marks{i, 2}, 'MarkerFaceColor', marks{i, 2}(1));
end
xlim(show_s); xlabel('time (s)'); ylabel('uV');
legend('lead II (filtered)', 'P onset', 'QRS onset', 'QRS end', 'T end', 'Location', 'eastoutside');
title('wavedet multilead marks of every beat on lead II');

% Why is wavedet's QRS (about 110 ms) longer than that of the average beat (92 ms)? wavedet delineates each lead of
% each beat, then its multilead rule keeps, beat by beat, about the earliest QRS onset and the latest QRS end of the
% leads. What to look for in the figure: left, the 12 leads of the median beat around the QRS with both sets of QRS
% bounds; right, the median QRS of each lead by wavedet (onset to end, over the beats) against the multilead and
% average-beat bounds. The multilead onset (-60 ms) is at or before the earliest leads (III and aVF, -58 ms), the
% multilead end (52 ms) is later than most leads (36 to 48 ms), towards aVF (62 ms); the average-beat delineator
% reads the eight independent leads of one low-noise median beat, so its bounds
% fall inside the spread of the per-lead wavedet bounds. Both are valid conventions; durations measured by different
% delineators should not be mixed.
r = out.r_peaks(:)';
nl = numel(leads);
lead_on = zeros(1, nl); lead_off = zeros(1, nl);
for i = 1 : nl
    lead_on(i) = median(double(wd.per_lead{i}.QRSon(:)') - r, 'omitnan') * 1000 / fs;
    lead_off(i) = median(double(wd.per_lead{i}.QRSoff(:)') - r, 'omitnan') * 1000 / fs;
end
ml_on = median(wd.QRSon(:)' - r, 'omitnan') * 1000 / fs; ml_off = median(wd.QRSoff(:)' - r, 'omitnan') * 1000 / fs;
fprintf('wavedet per-lead median QRS (ms from the R peak): %s\n', ...
    strjoin(compose('%s %.0f to %.0f', string(leads'), lead_on', lead_off'), ', '));
fprintf('wavedet multilead median QRS: %.0f to %.0f ms; average beat: %.0f to %.0f ms\n', ml_on, ml_off, ...
    ms(g.qrs_onset), ms(g.qrs_offset));
figure('Position', [100 100 1400 500]);
subplot(1, 5, 1 : 3); hold on; grid on;
for i = 1 : nl
    if ismember(i, sv), lc = 0.2 * [1 1 1]; else, lc = 0.6 * [1 1 1]; end
    plot(tb, avg(i, :), 'Color', lc, 'LineWidth', 0.9, 'HandleVisibility', 'off');
end
xline(ml_on, 'b', 'LineWidth', 1.5); xline(ml_off, 'b', 'LineWidth', 1.5, 'HandleVisibility', 'off');
xline(ms(g.qrs_onset), 'c--', 'LineWidth', 1.5); xline(ms(g.qrs_offset), 'c--', 'LineWidth', 1.5, 'HandleVisibility', 'off');
xlim([-120 120]); xlabel('ms from the R peak'); ylabel('uV');
legend('wavedet multilead (median)', 'average-beat delineator', 'Location', 'southwest', 'FontSize', 9);
title('The 12 leads of the median beat (dark: the 8 independent leads)');
subplot(1, 5, 4 : 5); hold on; grid on;
for i = 1 : nl, plot([lead_on(i), lead_off(i)], [i i], 'k', 'LineWidth', 4); end
xline(ml_on, 'b', 'LineWidth', 1.5); xline(ml_off, 'b', 'LineWidth', 1.5);
xline(ms(g.qrs_onset), 'c--', 'LineWidth', 1.5); xline(ms(g.qrs_offset), 'c--', 'LineWidth', 1.5);
set(gca, 'YTick', 1 : nl, 'YTickLabel', leads, 'YDir', 'reverse'); ylim([0.5, nl + 0.5]);
xlim([-120 120]); xlabel('ms from the R peak');
title('wavedet QRS of each lead (median over the beats)');
sgtitle(sprintf(['wavedet QRS %.0f ms (multilead) against %.0f ms (average beat): earliest onset and latest end ' ...
    'of the leads'], median(qrs_wd, 'omitnan'), ms(g.qrs_offset) - ms(g.qrs_onset)));

function [i, slope] = steepest_descent(src, pk, hi, pol)
% Steepest point (sample) and slope (uV per sample) of the descent of src after the T peak.
d = gradient(pol * src);
[~, k] = min(d(pk : hi));
i = pk + k - 1;
slope = pol * d(i);
end
