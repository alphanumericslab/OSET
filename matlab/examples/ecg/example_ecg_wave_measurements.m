% example_ecg_wave_measurements - Measuring the waves of one ECG beat: levels,
%   amplitudes, areas, slopes, timings, QRS labels and axis.
%
% Revision History:
%   2026: First release. Python twin:
%       python/examples/ecg/example_ecg_wave_measurements.py
%   2026: The median beat of the record, delineated by ecg_delineate_avg_beat, replaces the
%       hand-given points of one beat; terminal-wave (rule 5), QTc-vs-RR and hexaxial figures
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Measuring the waves of one ECG beat
% Once a beat is delineated (P, QRS and T onsets, peaks and offsets), the clinical ECG measurements are
% simple operations on the samples between those points: a reference level (the PR segment), an amplitude
% against it (ST elevation at J + 80 ms, the QRS peak-to-peak), an area (in uV ms, 4000 uV ms = 1 Ashman
% unit, a 1 mm x 1 mm square of ECG paper), a slope (uV/ms, or degrees on paper), a time between two points
% (PR, QT in ms) and its heart-rate correction (QTc). The QRS complex is cut into its waves (Q, R, S, R',
% named by sign and order) and the frontal QRS axis follows from the net QRS areas of two limb leads.
%
% The record is the PTB-XL 12-lead ECG ecg_0006 (500 Hz, stored as integers of 1 uV, i.e. 1000 per mV). The
% beat measured is its median beat, delineated by `ecg_delineate_avg_beat`: the same chain (prefilter,
% R-peaks of `peak_det_likelihood`, dominant beats, median beat) as the other 12-lead examples of this
% record, so the QRS duration and the QT agree with theirs. Fractional points are allowed: the
% measurements interpolate between samples.
%
% What to look for: the PR level used by all the measurements, the rS pattern of V1, the small terminal s
% wave of V5 that rule 5 of `ecg_qrs_wave_labels` removes, the QTc of the four correction formulas (they
% agree at RR = 1000 ms and part at faster and slower rates) and the QRS axis inside the normal range.
% Try other leads.
%
% References: H. C. Bazett, Heart 1920;7:353-370, reprinted in Ann Noninvasive Electrocardiol 1997;2:177-194,
% doi:10.1111/j.1542-474X.1997.tb00325.x; L. S. Fridericia, Acta Med Scand 1920;53:469-486, English
% translation in Ann Noninvasive Electrocardiol 2003;8:343-351, doi:10.1046/j.1542-474X.2003.08413.x;
% A. Sagie et al. (Framingham), Am J Cardiol 1992;70:797-801, doi:10.1016/0002-9149(92)90562-D; M. Hodges et
% al., J Am Coll Cardiol 1983;1:694 (abstract); P. Kligfield et al., Circulation 2007;115:1306-1324,
% doi:10.1161/CIRCULATIONAHA.106.180200 (hexaxial reference system); B. Surawicz et al., J Am Coll Cardiol
% 2009;53:976-981, doi:10.1016/j.jacc.2008.12.013 (axis deviation beyond -30 and +90 degrees).

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];
purple = line_colors(5, :);
red = line_colors(4, :);

%% Data, median beat and the points of the beat
% The prefilter (its defaults: 0.5 Hz zero-phase high-pass, automatic mains notch) removes the baseline;
% the R-peaks of `peak_det_likelihood` are refined on all leads, the beats are clustered and the dominant
% ones averaged into a median beat (500 ms before to 700 ms after the R-peak). `ecg_delineate_avg_beat`
% gives its P, QRS and T points, which are sample indexes of the median beat (0-based in Python, 1-based
% in MATLAB: the MATLAB values are one larger; the R-peak is sample 250 in Python, 251 in MATLAB). The
% median RR interval is the RR of the beat. Leads I, II, aVF, V1 and V5 are used below (uV).
rec = load('ecg_0006.mat');
fs = double(rec.fs); % Hz
ecg = ecg_prefilter_diagnostic(double(rec.data), fs); % uV
[~, ~, cand] = peak_det_likelihood(ecg, fs);
r = peak_det_refine_multilead(ecg, fs, cand);
[labels, lags] = beat_clustering_correlation(ecg, fs, r);
pos = r + lags;
pos = pos(labels == 1); % alignment samples of the dominant beats
pre = round(0.5*fs); post = round(0.7*fs); % samples: 500 ms before and 700 ms after the R-peak
use = pos(pos - pre >= 1 & pos + post <= size(ecg, 2));
avg = avg_beat_multilead(ecg, use, pre, post, 'method', 'median');
rr_ms = median(diff(r))*1000/fs; % ms
center = pre + 1; % 1-based alignment sample (the R-peak) of the median beat
out = ecg_delineate_avg_beat(avg, fs, center, rr_ms);
g = out.global_points;
p = struct('pon', g.p_onset, 'poff', g.p_offset, 'qrson', g.qrs_onset, 'r', center, ...
    'qrsoff', g.qrs_offset, 'ton', g.t_onset, 'toff', g.t_offset);
leads = struct('I', avg(1, :), 'II', avg(2, :), 'aVF', avg(6, :), 'V1', avg(7, :), 'V5', avg(11, :)); % uV
fprintf('%d beats averaged, median RR %.0f ms\n', numel(use), rr_ms);
fn = fieldnames(p);
fprintf('points (samples of the median beat): %s\n', strjoin(cellfun(@(k) sprintf('%s %g', k, p.(k)), fn', ...
    'UniformOutput', false), ', '));
fprintf('QRS duration %.0f ms\n', ecg_wave_timing(fs, p.qrson, p.qrsoff));
x = leads.V1;

%% Reference level
% The isoelectric reference is the PR segment (P offset to QRS onset): its mean, median or the line
% through its two ends (value v0 at sample t0 and slope, a baseline that follows a drift), or the sample at the
% QRS onset. The mean is used below.
for k = {'mean', 'median'}
    fprintf('PR level %-6s %8.2f uV\n', k{1}, ecg_reference_level(x, fs, p.poff, p.qrson, kind=k{1}));
end
ln = ecg_reference_level(x, fs, p.poff, p.qrson, kind='line');
fprintf('PR line: %.2f uV at sample %.0f, slope %.3f uV/sample\n', ln(1), ln(2), ln(3));
fprintf('QRS onset    %8.2f uV\n', ecg_reference_level(x, fs, p.qrson, kind='point'));
pr = ecg_reference_level(x, fs, p.poff, p.qrson, kind='mean');

%% Amplitudes, areas and slopes
% The ST level 80 ms after the J point (the QRS offset), the QRS extreme and peak-to-peak amplitudes,
% the QRS areas (signed and absolute, in Ashman units of 4000 uV ms) and the ST slope (uV/ms, and its
% angle on paper at 10 mm/mV and 25 mm/s, the standard ECG paper; the amplitudes are in uV, 1000 per mV).
st_offset_ms = 80; % ms after the J point: the usual ST measurement point
ashman = 4000; % uV ms per Ashman unit
fprintf('ST at J + 80 ms   %8.1f uV\n', ecg_wave_amplitude(x, fs, p.qrsoff, kind='value', ref=pr, offset_ms=st_offset_ms));
fprintf('QRS extreme       %8.1f uV\n', ecg_wave_amplitude(x, fs, p.qrson, p.qrsoff, kind='extreme', ref=pr));
fprintf('QRS peak-to-peak  %8.1f uV\n', ecg_wave_amplitude(x, fs, p.qrson, p.qrsoff, kind='peak_to_peak'));
for m = {'signed', 'absolute'}
    fprintf('QRS area %-8s %8.2f Ashman\n', m{1}, ecg_wave_area(x, fs, p.qrson, p.qrsoff, mode=m{1}, ref=pr) / ashman);
end
fprintf('ST slope          %8.3f uV/ms\n', ecg_wave_slope(x, fs, p.qrsoff, p.ton));
fprintf('ST slope on paper %8.1f deg\n', ecg_wave_slope(x, fs, p.qrsoff, p.ton, kind='angle', mm_per_mv=10, mm_per_s=25, amplitude_per_mv=1000));

%% The waves of the QRS complex
% The QRS complex of V1 is split at its crossings of the PR level into waves of at least 20 uV
% (smaller deflections are noise at this resolution). The "names" are the canonical labels (Q, R, S, R',
% upper case); the "pattern" writes the waves below 150 uV in lower case, the clinical notation (here rS:
% a small r and a deep S, the usual V1 of a normal heart). The negative peaks of the complex are counted
% separately (a dip of at least 30 uV separates two peaks).
%
% What to look for in the figure (the median beat of V1, ms from the R-peak): every measurement is read
% against the PR level (dashed), set by the PR segment (grey); the QRS waves are filled against it; the
% J point, the ST point at J + 80 ms and the T peak are marked.
min_amp_uv = 20; % uV, smallest wave
small_uv = 150; % uV, below which a wave is written in lower case in the pattern
min_dip_uv = 30; % uV, dip between two separate peaks
w = ecg_qrs_wave_labels(x, fs, p.qrson, p.qrsoff, ref=pr, min_amp=min_amp_uv, small_below=small_uv);
fprintf('pattern %s  polarity code %g\n', w.pattern, w.polarity_code);
for i = 1:numel(w.names)
    fprintf('  %-3s amplitude %8.1f uV, duration %5.1f ms\n', w.names{i}, w.amp(i), w.dur(i));
end
[n_s, ~, a_s] = ecg_wave_peaks(x, fs, p.qrson, p.qrsoff, sign=-1, ref=pr, min_dip=min_dip_uv);
fprintf('negative QRS peaks: %g  amplitudes (uV): %s\n', n_s, mat2str(round(a_s, 1)));
% the label of every wave as written in the pattern: lower case below small_uv
wave_case = @(ww) arrayfun(@(i) lower_if(ww.names{i}, abs(ww.amp(i)) < small_uv), 1:numel(ww.names), ...
    'UniformOutput', false);
ms = @(k) (k - p.r) * 1000 / fs; % sample index of the median beat -> ms from the R-peak

win = round(p.pon) - 20:round(p.toff) + 39; % samples: before the P wave to after the T wave
j80 = ecg_wave_point(fs, p.qrsoff, kind='shift', ms=st_offset_ms);
st80 = ecg_wave_amplitude(x, fs, p.qrsoff, kind='value', ref=pr, offset_ms=st_offset_ms);
t_pk = ecg_wave_point(fs, p.ton, p.toff, kind='extreme_index', ecg=x, ref=pr, extreme='max');
yl = [min(x(win)), max(x(win))] + [-50, 50]; % uV, the beat with a margin
figure('Position', [100 100 1200 450]);
h = patch(ms([p.poff p.qrson p.qrson p.poff]), yl([1 1 2 2]), [0.85 0.85 0.85], 'EdgeColor', 'none');
hold on
h(2) = plot(ms(win), x(win), 'k');
h(3) = yline(pr, '--', 'Color', [0.4 0.4 0.4]);
lgd = {'PR segment (reference)', 'V1 (median beat)', sprintf('PR level (%.1f uV)', pr)};
labs = wave_case(w);
for i = 1:numel(w.names)
    kk = ceil(w.onset(i)):floor(w.offset(i));
    h(end + 1) = patch(ms([kk, fliplr(kk)]), [x(kk), pr * ones(size(kk))], line_colors(i, :), 'FaceAlpha', 0.4, 'EdgeColor', 'none'); %#ok<SAGROW>
    lgd{end + 1} = sprintf('QRS wave %s (name %s)', labs{i}, w.names{i}); %#ok<SAGROW>
end
h(end + 1) = xline(ms(p.qrsoff), ':', 'Color', purple);
h(end + 1) = plot(ms(j80), pr + st80, 'o', 'Color', purple, 'MarkerFaceColor', purple);
h(end + 1) = plot(ms(t_pk), x(t_pk), 'v', 'Color', red, 'MarkerFaceColor', red);
lgd = [lgd, {'J point (QRS offset)', sprintf('ST at J + 80 ms (%.1f uV)', st80), 'T peak'}];
ylim(yl);
grid on
xlabel('time from the R-peak (ms)');
ylabel('V1 (uV)');
title(sprintf('V1: an %s complex, every measurement read against the PR level', w.pattern));
legend(h, lgd, 'Location', 'eastoutside', 'FontSize', 8);
fprintf('In V1 the r wave (%.0f uV) is small and the S wave (%.0f uV) deep; the ST point stands %.0f uV above the PR level.\n', ...
    w.amp(1), w.amp(2), st80);

%% A terminal deflection that does not turn back (V5)
% In V5 the QRS window ends a little below the PR level and the signal stays there into the ST segment:
% split by the crossings alone, the complex reads Rs, with a small "s" that is the signal settling into
% a slightly low J point rather than a wave. Rule 5 of `ecg_qrs_wave_labels` (terminal_return) keeps a
% last wave only when its peak stands at least the given amplitude (here 50 uV) beyond the J level (the
% mean of the 20 ms after the QRS offset).
%
% What to look for in the figure (V5, the end of the QRS complex): the s piece hardly departs from the J
% level (dotted), so with terminal_return it joins the R wave and the pattern is R.
x6 = leads.V5;
pr6 = ecg_reference_level(x6, fs, p.poff, p.qrson, kind='mean');
terminal_uv = 50; % uV, smallest return of a last wave beyond the J level
w6 = ecg_qrs_wave_labels(x6, fs, p.qrson, p.qrsoff, ref=pr6, min_amp=min_amp_uv, small_below=small_uv);
w6t = ecg_qrs_wave_labels(x6, fs, p.qrson, p.qrsoff, ref=pr6, min_amp=min_amp_uv, small_below=small_uv, ...
    terminal_return=terminal_uv);
fprintf('V5 pattern without rule 5: %s (amplitudes %s uV); with terminal_return = %g uV: %s\n', w6.pattern, ...
    mat2str(round(w6.amp(:)', 1)), terminal_uv, w6t.pattern);
j0 = round(p.qrsoff);
j_level = mean(x6(j0:j0 + round(0.02*fs))); % uV, the mean of the 20 ms after the QRS offset
zw = round(p.r) - 10:round(p.qrsoff) + 39;
figure('Position', [100 100 1300 400]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
runs = {w6, w6t};
ttl = {'crossings only', sprintf('terminal_return = %g uV', terminal_uv)};
for a = 1:2
    ww = runs{a};
    nexttile;
    h = plot(ms(zw), x6(zw), 'k', 'LineWidth', 1.2); hold on
    h(2) = yline(pr6, '--', 'Color', [0.4 0.4 0.4]);
    h(3) = yline(j_level, ':', 'Color', purple, 'LineWidth', 1.2);
    xline(ms(p.qrsoff), 'Color', purple);
    lgd = {'V5 (median beat)', 'PR level', 'J level (20 ms after J)'};
    labs = wave_case(ww);
    for i = 1:numel(ww.names)
        kk = max(ceil(ww.onset(i)), zw(1)):floor(ww.offset(i));
        h(end + 1) = patch(ms([kk, fliplr(kk)]), [x6(kk), pr6 * ones(size(kk))], line_colors(i, :), ...
            'FaceAlpha', 0.4, 'EdgeColor', 'none'); %#ok<SAGROW>
        lgd{end + 1} = ['wave ', labs{i}]; %#ok<SAGROW>
    end
    ylim([pr6 - 120, pr6 + 250]);
    grid on
    title(sprintf('V5, %s: pattern %s', ttl{a}, ww.pattern), 'Interpreter', 'none');
    xlabel('time from the R-peak (ms)');
    if a == 1, ylabel('V5 (uV)'); end
    legend(h, lgd, 'Location', 'northeast', 'FontSize', 8);
end
disp('The amplitude axis is clipped to show the end of the R wave and the J point.');

%% Points, timings and the QT correction
% A point 80 ms after J, the midpoint of the ST segment, the T-wave peak (the largest sample against the
% PR level between T onset and offset), then the QT interval and its heart-rate corrections (ms): Bazett
% (QT / RR^(1/2), RR in s), Fridericia (QT / RR^(1/3)), Framingham (QT + 154 ms (1 - RR), Sagie et al.
% 1992) and Hodges (QT + 1.75 ms/bpm (HR - 60 bpm)).
%
% What to look for in the figure: the QTc that each formula would give for this QT at other RR intervals.
% All four equal the QT at RR = 1000 ms (60 bpm) and agree within a few ms at this beat's RR; at fast
% rates (short RR) Bazett corrects most.
fprintf('J + 80 ms at sample %g\n', j80);
fprintf('ST midpoint at sample %g\n', ecg_wave_point(fs, p.qrsoff, p.ton, kind='fraction'));
fprintf('T peak at sample %g\n', t_pk);
qt = ecg_wave_timing(fs, p.qrson, p.toff);
fprintf('QT %.1f ms, PR %.1f ms\n', qt, ecg_wave_timing(fs, p.pon, p.qrson));
methods = {'bazett', 'fridericia', 'framingham', 'hodges'};
for m = methods
    fprintf('QTc %-10s %6.1f ms\n', m{1}, qt_correction(qt, rr_ms, method=m{1}));
end
rr_grid = linspace(500, 1400, 181); % ms, 43 to 120 bpm
figure('Position', [100 100 800 500]);
h = gobjects(0);
for i = 1:numel(methods)
    h(end + 1) = plot(rr_grid, arrayfun(@(v) qt_correction(qt, v, method=methods{i}), rr_grid), ...
        'Color', line_colors(i, :), 'LineWidth', 1.5); %#ok<SAGROW>
    hold on
end
h(end + 1) = xline(rr_ms, '--k');
h(end + 1) = yline(qt, ':', 'Color', [0.5 0.5 0.5]);
xlabel('RR interval (ms)');
ylabel('QTc (ms)');
title(sprintf('QTc of a QT of %.0f ms against the RR interval: four formulas', qt));
grid on
legend(h, [cellfun(@(s) [upper(s(1)), s(2:end)], methods, 'UniformOutput', false), ...
    {sprintf('RR of the beat (%.0f ms)', rr_ms), sprintf('measured QT (%.0f ms)', qt)}], 'Location', 'northeast');
disp('The four curves cross at RR = 1000 ms; Bazett''s rises most steeply at short RR intervals.');

%% Frontal QRS axis
% The net QRS areas of leads I and aVF (each against its PR level) give the frontal axis (degrees, in
% (-180, 180], clockwise positive as in the hexaxial reference system: I at 0, aVF at +90 degrees); leads
% I and II give it too. The normal adult axis lies between -30 and +90 degrees (left axis deviation below
% -30, right axis deviation beyond +90; Surawicz et al. 2009). ecg_axis_angle normalizes, compares and
% averages axis angles.
%
% What to look for in the hexaxial figure: the six limb-lead axes, the normal range (green) and the QRS
% axis of this beat (red arrow).
net = struct();
for ld = {'I', 'II', 'aVF'}
    y = leads.(ld{1});
    net.(ld{1}) = ecg_wave_area(y, fs, p.qrson, p.qrsoff, ref=ecg_reference_level(y, fs, p.poff, p.qrson, kind='mean'));
end
ax1 = ecg_frontal_axis(net.I, net.aVF);
ax2 = ecg_frontal_axis(net.I, net.II, lead_b='II');
fprintf('net QRS areas (uV ms): I %.0f, II %.0f, aVF %.0f\n', net.I, net.II, net.aVF);
fprintf('QRS axis from I and aVF %.1f deg, from I and II %.1f deg\n', ax1, ax2);
fprintf('300 deg normalized: %.1f deg; separation of 350 and 10 deg: %.1f deg; circular mean of the two axes: %.2f deg\n', ...
    ecg_axis_angle(300), ecg_axis_angle(350, 10, kind='separation'), ecg_axis_angle([ax1, ax2], kind='circular_mean'));
hexaxial_figure({'QRS'}, ax1, red, 'Hexaxial reference system and the QRS axis of the median beat', ...
    {sprintf('QRS axis %.0f deg (I and aVF)', ax1)}, line_colors(3, :));
fprintf('The QRS axis (%.0f deg) lies inside the normal range (-30 to +90 deg): no axis deviation.\n', ax1);

function s = lower_if(s, flag)
% LOWER_IF  The name in lower case when flag is true.
if flag
    s = lower(s);
end
end

function hexaxial_figure(~, angles, colors, ttl, labels, green)
% HEXAXIAL_FIGURE  The six limb-lead axes (clockwise positive, lead I at 0 degrees), the normal QRS axis
% range (-30 to +90 degrees) and one arrow per axis angle (degrees), with a legend.
lead_names = {'I', 'II', 'aVF', 'III', 'aVR', 'aVL'};
lead_deg = [0, 60, 90, 120, -150, -30]; % deg, hexaxial system
figure('Position', [100 100 650 650]);
pax = polaraxes;
pax.ThetaZeroLocation = 'right'; % 0 degrees (lead I) to the right
pax.ThetaDir = 'clockwise'; % clockwise positive: aVF (+90) points down
hold(pax, 'on');
th = deg2rad(linspace(-30, 90, 61));
h = polarplot(pax, [0, th, 0], [0, ones(size(th)), 0], 'Color', green, 'LineWidth', 1);
for i = 1:numel(lead_names)
    polarplot(pax, deg2rad([lead_deg(i), lead_deg(i) + 180]), [1, 1], 'Color', [0.6 0.6 0.6]);
    text(pax, deg2rad(lead_deg(i)), 1.1, lead_names{i}, 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
end
for i = 1:numel(angles)
    h(end + 1) = polarplot(pax, deg2rad([angles(i), angles(i)]), [0, 0.9], 'Color', colors(i, :), 'LineWidth', 2.5); %#ok<AGROW>
    polarplot(pax, deg2rad(angles(i)), 0.9, 'o', 'Color', colors(i, :), 'MarkerFaceColor', colors(i, :));
end
pax.ThetaTick = 0:30:330;
pax.ThetaTickLabel = arrayfun(@(d) sprintf('%d', d - 360 * (d > 180)), 0:30:330, 'UniformOutput', false);
pax.RTick = [];
rlim(pax, [0, 1.2]);
title(pax, ttl);
legend(h, [{'normal axis (-30 to +90 deg)'}, labels], 'Location', 'southoutside');
end
