% example_rhythm_measures - Rhythm measures from beat and P-wave times: intervals, rates, pairing, regularity, runs and AV conduction.
%
%   The rhythm functions of ecg/rhythm on a synthetic rhythm with a stretch
%   of atrial bigeminy, on two synthetic AV blocks and on a rhythm with a
%   premature and an escape ventricular beat, drawn as ladder diagrams.
%
% Revision History:
%   2026: First release. Python twin: python/examples/ecg/example_rhythm_measures.py
%   2026: Atrial (not ventricular) bigeminy, as the P waves show; RR ratio against the median RR; ladder
%       diagrams of the bigeminy and of both AV blocks; beat-class timeline
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Rhythm measures from beat and P-wave times: intervals, rates, pairing, regularity, runs and AV conduction
% The rhythm functions of `ecg/rhythm` work on event times (R-peaks, QRS onsets, P-wave onsets), whatever
% detector gave them. On a short synthetic rhythm with a stretch of atrial bigeminy (a premature, conducted P
% wave after every normal beat) and one non-conducted premature P wave, on two synthetic AV blocks, and on a
% rhythm with a premature and an escape ventricular beat, the example shows:
%
% * `rr_interval_series`: RR, PP and PR interval series (ms) and the RR ratios (each interval against the
%   median of all intervals), each value with the beat it belongs to;
% * `ecg_rate`: heart rates (bpm) from intervals, or from the number of beats over a span;
% * `p_qrs_pairing`: the P waves of each RR interval and the P wave of each beat (within a PR range);
% * `rhythm_regularity`: the means, deviations and ranges of the PP and RR intervals, and the atrial and
%   ventricular rates;
% * `rhythm_runs`: runs of flagged beats (here premature beats), repeating patterns (bigeminy), monotone
%   runs and the runs followed by a flagged beat;
% * `rhythm_repeat_period`: the period of a repeating series;
% * `av_conduction_pattern`: the AV conduction ratio and pattern (2:1 block, Wenckebach / Mobitz I);
% * `beat_class_rhythm`: the class of each beat from its timing and its QRS and PR (dominant, premature,
%   escape).
%
% The rhythms are drawn as ladder diagrams, the classic way of reading AV conduction: one row of atrial
% events (P waves), one row of ventricular events (QRS complexes), and a line from each P wave to the QRS it
% conducts, labelled with its PR interval. A P wave with no line is not conducted. Beat numbers are printed
% 1-based in both languages.
%
% What to look for: every premature beat of the bigeminy has its own early P wave (an atrial, not a
% ventricular, premature beat); the RR ratios below 0.8 mark the premature beats, which form one bigeminy
% stretch of 3 cycles; the 2:1 block is recognised by its conduction ratio and the Wenckebach periods by the
% PR that lengthens before each blocked P wave. Try other event times.

clear
close all
clc
ints = @(v) strtrim(sprintf('%d ', v)); % integers as text
num = @(v, fmt) strtrim(sprintf([fmt ' '], v)); % numbers as text
tab_blue = [0.122 0.467 0.706]; tab_red = [0.839 0.153 0.157]; tab_orange = [1.000 0.498 0.055];

%% A synthetic rhythm
% Twelve R-peaks and thirteen P-wave onsets (samples at 500 Hz, given as 0-based sample positions in
% Python and as the same positions plus one in MATLAB). The normal beats come every 800 ms (75 bpm); beats
% 4, 6 and 8 come 560 ms after the previous beat and are followed by a 1040 ms pause: a stretch of
% bigeminy. Every beat, premature or not, has a P wave 160 ms before its R-peak, so each premature beat is
% started by a premature P wave: an atrial (not a ventricular) premature beat. One more premature P wave
% (sample 1300, 240 ms after beat 4, where it would hide in the T wave of a real ECG) is not conducted: no
% QRS follows it, a blocked atrial premature beat.
fs = 500.0; % Hz
r = [100 500 900 1180 1700 1980 2500 2780 3300 3700 4100 4500] + 1;
p = [20 420 820 1100 1300 1620 1900 2420 2700 3220 3620 4020 4420] + 1;
[rr, beat] = rr_interval_series(r, fs);
pp = rr_interval_series(p, fs, kind='events');
[ratio, rbeat] = rr_interval_series(r, fs, kind='rr_ratio', reference='median_all');
fprintf('RR (ms): %s  ending beats %s\n', num(rr, '%.0f'), ints(beat));
fprintf('PP (ms): %s\n', num(pp, '%.0f'));
fprintf('RR ratio (to the median RR): %s\n', num(ratio, '%.2f'));

%% Rates, P-QRS pairing and regularity
% A P wave belongs to a beat when it precedes its R-peak by 120 to 220 ms (a PR range around the 160 ms
% of this rhythm). The pairing gives the PR of every paired beat, the P waves of every RR interval (two in
% the interval that holds the blocked P wave) and the unpaired P waves (the blocked one, P wave 5). The
% atrial rate is higher than the ventricular rate because of that extra P wave.
%
% What to look for in the ladder diagram: every QRS (square) has a line from its own P wave (circle) with
% the same PR of 160 ms, the premature beats (red) included, and the crossed P wave after beat 4 has no
% line: it did not reach the ventricles.
fprintf('rates (bpm): %s ; by count %.1f bpm\n', num(ecg_rate(rr), '%.1f'), ecg_rate(r, fs, kind='count'));
pr_min = 120.0; pr_max = 220.0; % ms
pq = p_qrs_pairing(p, r, fs, pr_min, pr_max);
fprintf('PR (ms): %s of beats %s\n', num(pq.pr, '%.0f'), ints(pq.pr_beat));
fprintf('P waves per RR interval: %s ; unpaired P waves: %s ; beats without a P wave: %d\n', ...
    ints(pq.p_per_rr), ints(pq.unpaired_p), numel(pq.beats_without_p));
reg = rhythm_regularity(r, p, fs);
fprintf('RR mean %.1f ms, SD %.1f ms, range %.0f ms; atrial rate %.1f bpm, ventricular rate %.1f bpm\n', ...
    reg.rr_mean, reg.rr_sd, reg.rr_range, reg.atrial_rate, reg.ventricular_rate);
premature_ratio = 0.8; % RR ratio below which a beat is premature
premature = false(1, length(r));
premature(rbeat(ratio < premature_ratio)) = true;
beat_color = repmat([0 0 0], numel(r), 1);
beat_color(premature, :) = repmat(tab_red, nnz(premature), 1);
figure('Units', 'inches', 'Position', [1 1 14 3.2]);
ladder(gca, p, r, pq.p_of_beat, fs, beat_color, tab_blue, ...
    'Ladder diagram: each premature beat (red) is conducted from its own early P wave; the crossed P wave is blocked');

% The ladder diagram: P waves (circles: conducted, cross: not conducted) on the atrial row, QRS complexes
% (squares, numbered; red: premature) on the ventricular row, the PR (ms) on each conduction line.
%
%% Runs of premature beats
% A beat is premature when its RR ratio is below 0.8: its RR interval is 20 % shorter than the median RR
% of the record (800 ms here). The median of all intervals is a robust reference for a short record with
% one dominant rhythm; a running reference (`reference="median_before"` with a `window` of a few intervals)
% follows rate changes but is pulled by the bigeminy itself: after the 1040 ms pauses the normal 800 ms
% intervals would look premature. `rhythm_runs` gives the runs of premature beats, the bigeminy stretches
% (every second beat premature, period 2), the lengthening runs of a series (here a series of five
% intervals, in ms) and those followed by a flagged beat. A bigeminy cycle is a normal beat followed by a
% premature one, so the stretch starts at the normal beat 3. `rhythm_repeat_period` finds the period of the
% RR intervals of the bigeminy stretch (phases within 20 ms; periods up to 3 beats).
%
% What to look for in the RR tachogram (each RR interval at the beat that ends it): the premature beats
% (red) are the 560 ms intervals, each followed by a 1040 ms pause; over the shaded stretch the intervals
% alternate short-long, which is what period 2 means.
[starts, lengths] = rhythm_runs(premature);
fprintf('premature beats: %s (runs of %s beats)\n', ints(starts), ints(lengths));
[b_start, b_cycles] = rhythm_runs(premature, kind='repeating', period=2);
fprintf('bigeminy from beat %d, %d cycles\n', b_start(1), b_cycles(1));
series = [150.0 160.0 175.0 190.0 150.0]; % ms
[m_start, m_len] = rhythm_runs(series, kind='monotone');
f_start = rhythm_runs([false false false false true], kind='followed_by', runs={m_start, m_len});
fprintf('lengthening run from value %d (%d values), followed by a flagged beat: %s\n', m_start(1), ...
    m_len(1), mat2str(numel(f_start) == 1));
tol = 20.0; max_period = 3; % ms, beats
last_beat = b_start(1) + 2 * b_cycles(1) - 1; % last beat of the bigeminy stretch (1-based)
figure('Units', 'inches', 'Position', [1 1 12 4]);
yl = [0.9 * min(rr), 1.1 * max(rr)];
patch([b_start(1) - 0.5, last_beat + 0.5, last_beat + 0.5, b_start(1) - 0.5], yl([1 1 2 2]), ...
    [0.9 0.9 0.9], 'EdgeColor', 'none'); hold on
plot(beat, rr, 'o-', 'Color', tab_blue, 'MarkerFaceColor', tab_blue);
plot(beat(premature(beat)), rr(premature(beat)), 'o', 'Color', 'r', 'MarkerFaceColor', 'r', 'MarkerSize', 10);
yline(median(rr), 'k--', 'LineWidth', 1);
xlim([0.5, beat(end) + 0.5]); xticks(1:numel(r)); ylim(yl);
xlabel('beat number'); ylabel('RR interval (ms)');
title('RR tachogram: three premature beats, each followed by a pause, form a bigeminy stretch');
legend('bigeminy stretch (rhythm\_runs)', 'RR interval', 'premature beats (RR ratio < 0.8)', ...
    'median RR (reference)', 'Location', 'eastoutside');
grid on
fprintf('repeat period of the bigeminy RR intervals: %.0f beats\n', rhythm_repeat_period(rr(3:8), tol, max_period));

% The bigeminy stretch (shaded) covers beats 3 to 8: three normal-premature cycles.
%
%% AV conduction
% Two synthetic AV blocks at 500 Hz: P waves every 0.4 s with every second one conducted at a PR of 160 ms
% (2:1 block), and P waves every 0.8 s whose PR lengthens (160, 220, 260 ms) until one is blocked
% (Wenckebach, or Mobitz I).
%
% `av_conduction_pattern` reports the 2:1 block through its conduction ratio ("2:1": two P waves in every
% RR interval). Its pattern is "other" by design: with only one conducted beat between two blocked P waves
% no PR can lengthen, so a 2:1 block cannot be told Mobitz I from Mobitz II (the guideline definition of
% Mobitz II excludes 2:1 block, Kusumoto et al. 2019, doi:10.1161/CIR.0000000000000628). In the
% Wenckebach rhythm the PR before each drop is longer than the first PR after it: Mobitz I.
%
% What to look for in the ladder diagrams: in the 2:1 block every second P wave is crossed and the PR of
% the conducted ones is constant; in the Wenckebach rhythm the PR labels grow 160, 220, 260 ms, then a P
% wave is crossed and the cycle restarts at 160 ms.
p1 = (0.5 : 0.4 : 9.3) * fs + 1;
q1 = p1(1:2:end) + 0.16 * fs;
out1 = av_conduction_pattern(p1, q1, fs);
fprintf('2:1 block : ratio %s, pattern %s, blocked P waves %s\n', out1.ratio, out1.pattern, ints(out1.blocked_p));
p2 = (0.4 : 0.8 : 9.2) * fs + 1;
pr2 = repmat([0.16 0.22 0.26 NaN], 1, 4); pr2 = pr2(1:numel(p2)) * fs; % samples; NaN: blocked
q2 = p2 + pr2; q2 = q2(isfinite(pr2));
out2 = av_conduction_pattern(p2, q2, fs);
fprintf('Wenckebach: ratio %s, pattern %s, PR before a drop %s, blocked P waves %s\n', out2.ratio, ...
    out2.pattern, out2.pr_before_drop, ints(out2.blocked_p));
fprintf('Wenckebach PR (ms): %s\n', num(out2.pr_ms, '%.0f'));
figure('Units', 'inches', 'Position', [1 1 14 5.6]);
ax1 = subplot(2, 1, 1);
ladder(ax1, p1, q1, out1.p_of_beat, fs, zeros(numel(q1), 3), tab_blue, ...
    '2:1 AV block: every second P wave is blocked, the PR of the conducted ones is constant');
xlabel(ax1, '');
ax2 = subplot(2, 1, 2);
ladder(ax2, p2, q2, out2.p_of_beat, fs, zeros(numel(q2), 3), tab_blue, ...
    'Wenckebach (Mobitz I): the PR lengthens until a P wave is blocked');
linkaxes([ax1 ax2], 'x');

% Both rhythms on the same time axis: the atrial rate is regular in both; only the conduction differs. The
% last P wave of the Wenckebach rhythm comes after the last QRS: whether it would have been conducted cannot
% be told, and `av_conduction_pattern` does not count it as blocked.
%
%% Beat classes
% Eleven beats with RR intervals of 0.8 s, a premature wide beat (beat 5: after 0.5 s, QRS 150 ms, no P
% wave) and a late wide beat (beat 9, after 1.3 s); the dominant beats have a QRS of 90 ms and a PR of
% 160 ms. `beat_class_rhythm` classes each non-dominant beat from its timing (premature or late against the
% dominant RR) and its QRS and P wave (a wide QRS without a P wave is ventricular): beat 5 is a ventricular
% premature beat, beat 9 a ventricular escape beat. Unlike the atrial premature beats of the first rhythm,
% these have no P wave of their own.
%
% What to look for in the beat-class timeline: the RR interval of each beat, coloured by its class; the
% premature beat ends a short interval, the escape beat a long one.
rr_s = [0.8 0.8 0.8 0.5 1.1 0.8 0.8 1.3 0.8 0.8]; % s
rs = round(cumsum([150, rr_s * fs])) + 1;
dom = true(1, numel(rs));
dom([5 9]) = false; % beats 5 and 9
qrs = 90 * ones(1, numel(rs)); qrs(~dom) = 150; % ms
prs = 160 * ones(1, numel(rs)); prs(~dom) = NaN; % ms
classes = beat_class_rhythm(rs, fs, dom, qrs_ms=qrs, pr_ms=prs);
for k = find(~dom)
    fprintf('beat %d: %s\n', k, classes{k});
end
names = {'dominant', 'ventricular_premature', 'ventricular_escape'};
cols = [0 0 0; tab_red; tab_orange];
rr_ms = 1000 * diff(rs) / fs;
figure('Units', 'inches', 'Position', [1 1 12 3.6]);
plot(2:numel(rs), rr_ms, '-', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off'); hold on
for c = 1:numel(names)
    sel = find(strcmp(classes, names{c}));
    sel = sel(sel > 1);
    plot(sel, rr_ms(sel - 1), 's', 'Color', cols(c, :), 'MarkerFaceColor', cols(c, :), 'MarkerSize', 9, ...
        'LineStyle', 'none', 'DisplayName', strrep(names{c}, '_', ' '));
end
xticks(1:numel(rs)); xlim([0.5, numel(rs) + 0.5]);
xlabel('beat number'); ylabel('RR interval ending at the beat (ms)');
title('Beat classes from timing and QRS width: a ventricular premature beat (5) and an escape beat (9)');
legend('Location', 'eastoutside');
grid on
% Beat 5 ends a 500 ms interval and is followed by a compensatory pause; beat 9 comes 1300 ms after the
% previous beat, when the next sinus beat failed to appear in time.


function ladder(ax, p, q, p_of_beat, fs, beat_color, p_color, ttl)
% Ladder diagram: P waves on the atrial row (y = 1), QRS complexes on the ventricular row (y = 0), a line
% from each conducting P wave to its QRS labelled with the PR (ms); non-conducted P waves are crossed.
axes(ax); hold(ax, 'on');
conducted = p_of_beat(isfinite(p_of_beat));
for i = 1:numel(q)
    j = p_of_beat(i);
    if isfinite(j)
        plot(ax, [p(j) q(i)] / fs, [1 0], 'Color', [0.5 0.5 0.5]);
        text(ax, (p(j) + q(i)) / (2 * fs) + 0.02, 0.5, sprintf('%.0f ms', 1000 * (q(i) - p(j)) / fs), 'FontSize', 8);
    end
end
for j = 1:numel(p)
    if ismember(j, conducted)
        plot(ax, p(j) / fs, 1, 'o', 'Color', p_color, 'MarkerFaceColor', p_color, 'MarkerSize', 8);
    else
        plot(ax, p(j) / fs, 1, 'x', 'Color', p_color, 'MarkerSize', 10, 'LineWidth', 2);
    end
end
for i = 1:numel(q)
    plot(ax, q(i) / fs, 0, 's', 'Color', beat_color(i, :), 'MarkerFaceColor', beat_color(i, :), 'MarkerSize', 8);
    text(ax, q(i) / fs, -0.22, sprintf('%d', i), 'HorizontalAlignment', 'center', 'FontSize', 8);
end
yticks(ax, [0 1]); yticklabels(ax, {'V (QRS)', 'A (P waves)'});
ylim(ax, [-0.4 1.3]);
xlabel(ax, 'time (s)'); title(ax, ttl);
grid(ax, 'on'); ax.YGrid = 'off';
end
