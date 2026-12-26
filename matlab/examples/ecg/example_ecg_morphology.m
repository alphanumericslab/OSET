% example_ecg_morphology - ECG wave morphology: QRS waves, notches and slurs,
%   delta and epsilon waves, ST and T shapes, 12-lead summaries.
%
% Revision History:
%   2026: First release. Python twin:
%       python/examples/ecg/example_ecg_morphology.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% ECG wave morphology
% The morphology of an ECG beat is described by the shape of its waves rather than by their timing: the
% sequence of QRS waves (Q, R, S, R', ...) of each lead, the notches (a dip between two maxima) and slurs (a
% change of slope on a limb) of a wave, a slow initial QRS upstroke (the delta wave of ventricular
% pre-excitation), small terminal deflections after the QRS (the epsilon wave), the slope and curvature of
% the ST segment and the amplitude and polarity of the T wave. Across the six chest leads, the lead where R
% becomes as large as S is the precordial transition.
%
% Every function works on one lead of a beat (here the median beat of each lead) and the fiducial points of
% that beat. The 12-lead functions (ecg_morphology_p_12lead, ecg_morphology_qrs_12lead,
% ecg_morphology_st_t_12lead) run them on every lead of a 12-lead delineation (ecg_delineate_12lead) and
% summarize the results in the terms of the ECG criteria (notched P waves, monophasic R, broad S, J waves,
% ST shapes, ...).
%
% The record is the PTB-XL 12-lead ECG ecg_0006 (10 s, 500 Hz; ADC counts at 1000 per mV, that is uV), a normal
% ECG: it has no notch, slur, delta or epsilon wave to show, so a set of synthetic beats (one abnormality each) shows
% what each detector looks for and what it returns. The few flags raised on the record are small candidates (20 to
% 77 uV) that the narration examines one by one.
%
% The definitions follow the AHA/ACCF/HRS recommendations on intraventricular conduction disturbances (Surawicz et
% al., Circulation 2009;119:e235-e240, doi:10.1161/CIRCULATIONAHA.108.191095: notched or slurred R waves, the delta
% wave of pre-excitation) and the early-repolarization consensus (Macfarlane et al., J Am Coll Cardiol
% 2015;66:470-477, doi:10.1016/j.jacc.2015.05.033: the end-QRS notch or slur and its peak Jp).
%
% What to look for: the QRS wave sequence of V1 (small r, deep S) against V5 (tall R), the R/S balance that moves from
% S-dominant to R-dominant across V1 to V6 (the precordial transition), and in the synthetic beats where each
% detector marks its finding. Try the synthetic R and S amplitudes of the transition section, or the size of a
% synthetic notch, with other values.

clear
close all
clc
% matplotlib's default color cycle (tab10): the figures have the same colors as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% Data and 12-lead delineation
% ecg_delineate_12lead filters the record, detects the beats, builds the median beat of every lead and
% delineates it; own_points are the fiducial points of the median beat (sample indexes in the beat,
% 0-based in Python, 1-based in MATLAB). The samples of the record are ADC counts at 1000 counts per mV (the
% description of the sample file), so one count is one uV.
LEADS = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
rec = load('ecg_0006.mat');
fs = rec.fs; % Hz
d = ecg_delineate_12lead(rec.data, fs, LEADS); % data in uV
avg = d.avg_beat; % leads x samples, uV
g = d.own_points;
fprintf('%d beats; median-beat points: Pon %g, QRSon %g, QRSoff %g, Ton %g, Toff %g\n', numel(d.r_peaks), ...
    g.Pon, g.QRSon, g.QRSoff, g.Ton, g.Toff);

%% QRS waves of every lead
% qrs_wave_segments splits the QRS complex of each lead into waves (named by sign and order, amplitude in uV
% against the level at the QRS onset); rs_interval is the RS interval of Brugada et al. 1991
% (doi:10.1161/01.CIR.83.5.1649): the time from the onset of the R wave to the nadir of the S wave (ms), of a
% complex that begins with an R wave followed by an S wave only. A complex with a Q wave before the R wave (qRS),
% a QS complex, a monophasic R or an rSR' complex is not an RS complex and has no RS interval (NaN).
waves = cell(1, numel(LEADS));
for i = 1:numel(LEADS)
    waves{i} = qrs_wave_segments(avg(i, :), fs, g.QRSon, g.QRSoff);
    rs = rs_interval(waves{i}.waves, g.QRSon, fs);
    s = '';
    for w = waves{i}.waves
        s = [s, sprintf(' %s(%.0f)', w.name, w.amp_uV)]; %#ok<AGROW>
    end
    fprintf('%-4s%s  RS interval %.0f ms\n', LEADS{i}, s, rs.interval_ms);
end

%%
% The figure zooms on the QRS complex of V1, V2 and V5, with every wave found by qrs_wave_segments labeled by its
% name and its amplitude against the QRS-onset level (the dotted line). What to look for: V1 is a small r followed
% by a deep S (rS), V2 a larger r and the deepest S of the record, V5 a single tall R: the R wave grows and the S
% wave shrinks from V1 to V5.
c = d.avg_center; % sample of the R peak in the median beat
ms = @(k) (k - c) * 1000 / fs; % sample of the median beat -> ms from the R peak
figure('Position', [100 100 1400 420]);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact');
ax3 = gobjects(1, 3);
names = {'V1', 'V2', 'V5'};
for m = 1:3
    ax3(m) = nexttile;
    hold on
    i = find(strcmp(LEADS, names{m}));
    y = avg(i, :) / 1000; % mV
    k = (g.QRSon - 25):(g.QRSoff + 25); % 50 ms around the QRS
    plot(ms(k), y(k), 'k', 'LineWidth', 1.2);
    yline(waves{i}.level / 1000, ':', 'Color', [0.5 0.5 0.5]);
    xline(ms(g.QRSon), '--', 'Color', line_colors(1, :));
    xline(ms(g.QRSoff), '--', 'Color', line_colors(1, :));
    lbl = '';
    for w = waves{i}.waves
        plot(ms(w.peak), y(w.peak), 'o', 'Color', line_colors(4, :), 'MarkerFaceColor', line_colors(4, :), ...
            'MarkerSize', 5);
        dy = 0.06 * sign(w.sign + 0.5);
        text(ms(w.peak) + 3, y(w.peak) + dy, sprintf('%s %.0f uV', w.name, w.amp_uV), 'FontSize', 9);
        lbl = [lbl, ' ', w.name]; %#ok<AGROW>
    end
    title(sprintf('%s:%s', names{m}, lbl));
    xlabel('ms from the R peak');
    grid on
end
linkaxes(ax3, 'y');
ylabel(ax3(1), 'median beat (mV)');
title(tl, ['QRS waves of V1, V2 and V5: the R wave grows and the S wave shrinks across the chest leads ', ...
    '(dashed: QRS onset and offset)']);

%%
% The S wave of V1 and V2 is the deepest deflection of the beat (-659 and -1357 uV), the R of V5 the tallest of the
% chest leads (583 uV); no wave of these leads has a notch.

%% Notches, slurs, delta, epsilon and P-wave notches
% For leads II, V2 and V5: the notches and slurs of the largest QRS wave, the delta wave, the terminal QRS
% notch or slur (a J wave), the epsilon wave (between the QRS offset and the T onset) and the notches of
% the P wave. On this normal record every flag is false except the epsilon wave of lead II: a 20 uV deflection,
% exactly the smallest height the detector accepts (min_uV), in a lead where an epsilon wave is not expected (it
% is a sign of arrhythmogenic right ventricular cardiomyopathy, seen in V1 to V3); it is shown in the last
% figure.
for name = {'II', 'V2', 'V5'}
    i = find(strcmp(LEADS, name{1}));
    y = avg(i, :);
    ws = waves{i}.waves;
    [~, k] = max(abs([ws.amp_uV]));
    w = ws(k);
    n = wave_notches(y, fs, w.start, w.end, w.sign, waves{i}.level);
    fprintf('%s: largest wave %s, notches %d, slurs %d; delta wave %d; terminal %s; epsilon wave %d; notched P %d\n', ...
        name{1}, w.name, numel(n.notches), numel(n.slurs), qrs_delta_wave(y, fs, g.QRSon, g.QRSoff).present, ...
        terminal_qrs_notch_slur(y, fs, g.QRSon, g.QRSoff).kind, ...
        epsilon_wave_detect(y, fs, g.QRSoff, st_end=g.Ton).present, p_wave_notches(y, fs, g.Pon, g.Poff).any_notch);
end

%% What each detector finds: synthetic beats
% A synthetic beat at 500 Hz, in uV, is a sum of Gaussian waves (amplitude a, center c in s from the R peak, width
% w in s): P (120 uV), q (-60 uV), R (1000 uV), S (-200 uV) and T (300 uV), with its QRS from -44 to +44 ms. Four
% variants add one abnormality each:
%
% * notched R: the R wave split into two peaks 20 ms apart by a dip (wave_notches);
% * delta wave: a slow ramp of 250 uV from 80 ms before the R peak (a short PR and a slurred upstroke; the QRS onset
%   moves to -80 ms), tested by qrs_delta_wave at Start + 16 ms and Start + 28 ms;
% * J wave: a terminal R without S, with a 120 uV bump on its downslope, 40 ms after the R peak
%   (terminal_qrs_notch_slur: Jo the start, Jp the peak of the end-QRS notch);
% * epsilon wave: an 80 uV bump 75 ms after the R peak, after the QRS offset and before the T wave
%   (epsilon_wave_detect).
%
% What to look for: each detector returns False on the normal beat and True on its own abnormality, and the points
% it reports (red) sit on the abnormality.
tb = (-150:249) / fs; % s from the R peak (sample 151, 1-based, is the R peak)
gw = @(a, c0, w) a * exp(-(tb - c0).^2 / (2 * w^2)); % one Gaussian wave (uV)
base = gw(120, -0.17, 0.02) + gw(-60, -0.025, 0.006) + gw(1000, 0, 0.009) + gw(-200, 0.025, 0.007) ...
    + gw(300, 0.25, 0.045);
i0 = 151; % sample of the R peak (1-based)
qrs_on_s = i0 - round(0.044 * fs);
qrs_off_s = i0 + round(0.044 * fs);
t_on_s = i0 + round(0.15 * fs);
ramp = 250 * min(max((tb + 0.08) / 0.06, 0), 1);
ramp(tb > 0) = 250 * exp(-tb(tb > 0) / 0.01);
syn_names = {'normal', 'notched R', 'delta wave', 'J wave', 'epsilon wave'};
syn_beats = {base, ...
    base - gw(1000, 0, 0.009) + gw(1000, -0.008, 0.008) + gw(500, 0.012, 0.008) - gw(250, 0.002, 0.004), ...
    base + gw(60, -0.025, 0.006) + ramp, ...
    base + gw(200, 0.025, 0.007) + gw(120, 0.04, 0.006), ...
    base + gw(80, 0.075, 0.005)};
syn_qon = [qrs_on_s, qrs_on_s, qrs_on_s - round(0.036 * fs), qrs_on_s, qrs_on_s];
figure('Position', [100 100 1500 380]);
tl = tiledlayout(1, 5, 'TileSpacing', 'compact');
ax5 = gobjects(1, 5);
red = line_colors(4, :);
for m = 1:5
    y = syn_beats{m};
    qo = syn_qon(m);
    ws = qrs_wave_segments(y, fs, qo, qrs_off_s);
    [~, kmax] = max(abs([ws.waves.amp_uV]));
    w = ws.waves(kmax);
    nt = wave_notches(y, fs, w.start, w.end, w.sign, ws.level);
    dw = qrs_delta_wave(y, fs, qo, qrs_off_s);
    jw = terminal_qrs_notch_slur(y, fs, qo, qrs_off_s);
    ew = epsilon_wave_detect(y, fs, qrs_off_s, st_end=t_on_s);
    tf = {'False', 'True'};
    fprintf('%-12s: notches %d, delta %s, terminal %s, epsilon %s\n', syn_names{m}, numel(nt.notches), ...
        tf{1 + isequal(dw.present, true)}, jw.kind, tf{1 + isequal(ew.present, true)});
    ax5(m) = nexttile;
    hold on
    k = (i0 - round(0.1 * fs)):(i0 + round(0.15 * fs) - 1);
    yl = [-0.25 1.32];
    patch(1000 * tb([qo qrs_off_s qrs_off_s qo]), yl([1 1 2 2]), line_colors(1, :), 'FaceAlpha', 0.12, ...
        'EdgeColor', 'none');
    plot(1000 * tb(k), y(k) / 1000, 'k', 'LineWidth', 1.2);
    found = {};
    for n_ = nt.notches
        plot(1000 * tb(n_.index), y(n_.index) / 1000, 'v', 'Color', red, 'MarkerFaceColor', red, 'MarkerSize', 8);
        found{end + 1} = 'notch'; %#ok<SAGROW>
    end
    if isequal(dw.present, true)
        j = dw.start + round([0 0.016 0.028] * fs); % Start, Start + 16 ms, Start + 28 ms
        plot(1000 * tb(j), y(j) / 1000, 'o', 'Color', red, 'MarkerFaceColor', red, 'MarkerSize', 5);
        found{end + 1} = 'delta (Start, +16, +28 ms)'; %#ok<SAGROW>
    end
    if any(strcmp(jw.kind, {'notch', 'slur'}))
        plot(1000 * tb([jw.jo jw.jp]), y([jw.jo jw.jp]) / 1000, 's', 'Color', red, 'MarkerFaceColor', red, ...
            'MarkerSize', 6);
        found{end + 1} = sprintf('J %s (Jo, Jp)', jw.kind); %#ok<SAGROW>
    end
    if isequal(ew.present, true)
        plot(1000 * tb(ew.index), y(ew.index) / 1000, '^', 'Color', red, 'MarkerFaceColor', red, 'MarkerSize', 8);
        found{end + 1} = 'epsilon'; %#ok<SAGROW>
    end
    if isempty(found)
        found = {'nothing'};
    end
    title({syn_names{m}, ['found: ', strjoin(found, ', ')]}, 'FontSize', 10, 'FontWeight', 'normal');
    xlabel('ms from the R peak');
    grid on
    ylim(yl);
end
ylabel(ax5(1), 'synthetic beat (mV)');
title(tl, 'Each detector fires on its own abnormality only (red: the points it reports; blue: the QRS)');

%%
% The normal beat raises no flag. The notched R gives one notch (its dip); the delta wave passes the 12SL test (the
% upstroke is still below 1/8 and 1/4 of the R peak 16 and 28 ms after Start); the J wave is an end-QRS notch, and
% wave_notches also counts it as a notch of the R wave, as it is inscribed on the R downslope; the epsilon wave is
% the bump after the QRS offset. The limits of the detectors (depths, slopes, heights) are parameters: the
% literature describes these waves qualitatively.

%% ST segment and T wave
% The ST segment from the J point (QRS offset) to the T onset, and the T wave, both against the level at
% the QRS onset: the J-point level (uV), the ST slope and curvature labels, the T amplitude (uV) and its
% upright, flat and biphasic flags.
for name = {'II', 'V2', 'V5'}
    y = avg(strcmp(LEADS, name{1}), :);
    lvl = y(g.QRSon);
    st = st_segment_shape(y, fs, g.QRSoff, st_end=g.Ton, t_peak=g.T, level=lvl);
    tw = t_wave_morphology(y, fs, g.QRSoff, g.T, g.Toff, level=lvl);
    fprintf('%-3s ST: J %.0f uV, %s, %s;  T: %.0f uV, upright %d, flat %d, biphasic %d\n', name{1}, st.j_uV, ...
        st.slope, st.curvature, tw.amp_uV, tw.upright, tw.flat, tw.biphasic);
end

%% Precordial transition
% The largest R and the deepest S of V1 to V6 (uV) give the transition lead; two synthetic sets of amplitudes
% (uV) show an early and a late transition.
r_uv = zeros(1, 6);
s_uv = zeros(1, 6);
for v = 1:6
    a = [waves{6 + v}.waves.amp_uV];
    r_uv(v) = max([a(a > 0), 0]);
    s_uv(v) = min([a(a < 0), 0]);
end
fprintf('R (uV): %s  S (uV): %s\n', sprintf('%.0f ', r_uv), sprintf('%.0f ', s_uv));
fprintf('this record: %s\n', precordial_transition(r_uv, s_uv));
fprintf('early: %s\n', precordial_transition([800 900 1000 1100 1200 1300], [-100 -100 -100 -80 -50 -50]));
fprintf('late : %s\n', precordial_transition([50 60 80 100 400 900], [-900 -900 -900 -800 -300 -100]));

%%
% The figure shows the R amplitude and the S depth of V1 to V6. What to look for: |S| is larger than R in V1 and V2,
% the two are about equal in V3 (509 and 554 uV: equiphasic within the tolerance of precordial_transition), and R
% dominates from V4 on: the transition is at V3, a normal position.
tr = split(precordial_transition(r_uv, s_uv));
it = find(strcmp(LEADS(7:12), tr{end}));
figure('Position', [100 100 900 400]);
hold on
hs = patch(it + [-0.5 0.5 0.5 -0.5], [0 0 1 1] * 1.05 * max([r_uv, -s_uv]) / 1000, [0.85 0.85 0.85], ...
     'EdgeColor', 'none');
hb = bar(1:6, [r_uv; -s_uv]' / 1000, 1);
hb(1).FaceColor = line_colors(1, :);
hb(2).FaceColor = line_colors(2, :);
xticks(1:6);
xticklabels(LEADS(7:12));
ylabel('amplitude (mV)');
title('Precordial transition: S dominates in V1-V2, R from V4 on; R equals S in V3');
legend([hs, hb], {'transition lead', 'R amplitude', '|S| depth'}, 'Location', 'northeast');
grid on

%% 12-lead summaries
% The P, QRS and ST-T morphology of the whole delineation, in the terms of the ECG criteria. The figure shows
% the median beat of every lead with the windows that the morphology functions read (P wave, QRS, ST segment,
% T wave, from the points of the delineation) and, in each title, the ST shape of that lead: horizontal in
% the limb leads, upsloping in V2 to V5 (the normal rise of the ST segment into the T wave); none (-) in V1, where it
% is not classified.
%
% The QRS summary reports J waves in aVF (a notch) and V6 (a slur). They are not an early-repolarization pattern:
% that needs a Jp of at least 0.1 mV (Macfarlane et al., 2015), and these are 59 and 77 uV (the last figure).
mp = ecg_morphology_p_12lead(d, fs);
notched = mp.leads(cellfun(@(f) isequal(f, true), mp.P_notch));
fprintf('P: notched in [%s]; terminal P axis %.0f deg; low amplitude %d\n', strjoin(notched, ' '), ...
    mp.P_terminal_axis_deg, mp.P_low_amplitude);
mq = ecg_morphology_qrs_12lead(d, fs);
mono = mq.leads(cellfun(@(f) isequal(f, true), mq.monophasic_R));
jw = mq.leads(cellfun(@(k) ~isempty(k) && ~strcmp(k, 'none'), mq.J_wave_kind));
fprintf('QRS: monophasic R in [%s]; J waves in [%s]; transition %s; terminal QRS axis %.0f deg\n', ...
    strjoin(mono, ' '), strjoin(jw, ' '), mq.qrs_transition, mq.QRS_terminal_axis_deg);
mst = ecg_morphology_st_t_12lead(d, fs);
s = '';
for i = 1:numel(mst.leads)
    sh = mst.ST_shape{i};
    if isempty(sh)
        sh = '-';
    end
    s = [s, sprintf(' %s:%s', mst.leads{i}, sh)]; %#ok<AGROW>
end
fprintf('ST shape:%s\n', s);

t = ((1:size(avg, 2)) - c) * 1000 / fs; % ms from the R peak
spans = {'P wave', 'Pon', 'Poff', [0.17 0.63 0.17]; 'QRS', 'QRSon', 'QRSoff', [0.12 0.47 0.71]; ...
    'ST segment', 'QRSoff', 'Ton', [1 0.84 0]; 'T wave', 'Ton', 'Toff', [0.84 0.15 0.16]};
t_view = [-250 450]; % ms: from before the P onset to after the T offset
figure('Position', [100 100 1300 800]);
colororder(gcf, line_colors);
tl = tiledlayout(3, 4, 'TileSpacing', 'compact');
for i = 1:12
    nexttile;
    hold on
    y = avg(i, :) / 1000;
    yl = [min(y), max(y)] + [-0.05, 0.05] * (max(y) - min(y)); % mV, the beat with a 5 % margin
    h = gobjects(1, 5);
    for k = 1:size(spans, 1)
        x0 = (g.(spans{k, 2}) - c) * 1000 / fs;
        x1 = (g.(spans{k, 3}) - c) * 1000 / fs;
        h(k) = patch([x0 x1 x1 x0], yl([1 1 2 2]), spans{k, 4}, 'FaceAlpha', 0.18, 'EdgeColor', 'none');
    end
    h(5) = plot(t, y, 'k');
    sh = mst.ST_shape{i};
    if isempty(sh)
        sh = '-';
    end
    title(sprintf('%s: ST %s', LEADS{i}, sh), 'FontSize', 10);
    grid on
    xlim(t_view);
    ylim(yl);
    if mod(i, 4) == 1
        ylabel('mV');
    end
    if i > 8
        xlabel('ms from the R peak');
    end
end
lg = legend(h, [spans(:, 1)', {'median beat'}], 'Orientation', 'horizontal');
lg.Layout.Tile = 'south';
title(tl, 'Median beat of every lead: the windows the morphology functions read, and the ST shape found');

%% The candidates of the record
% The last figure zooms on the three small findings of the record: the end-QRS notch of aVF and the slur of V6
% (Jo and Jp of terminal_qrs_notch_slur, levels against the QRS onset) and the epsilon-wave candidate of lead II
% (epsilon_wave_detect). What to look for: the Jp of aVF and V6 are 59 and 77 uV, below the 0.1 mV of early
% repolarization; the notch of aVF sits on the ragged R wave of the smallest QRS of the record (133 uV), and the
% lead II bump is 20 uV, the size of the ripples of the median beat around it.
figure('Position', [100 100 1400 380]);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact');
names = {'aVF', 'V6', 'II'};
for m = 1:3
    nexttile;
    hold on
    y = avg(strcmp(LEADS, names{m}), :);
    k = (g.QRSon - 10):(g.Ton + 9);
    yl = [min(y(k)), max(y(k))] + [-0.05 0.05] * (max(y(k)) - min(y(k)));
    patch(ms([g.QRSon g.QRSoff g.QRSoff g.QRSon]), yl([1 1 2 2]), line_colors(1, :), 'FaceAlpha', 0.12, ...
        'EdgeColor', 'none');
    plot(ms(k), y(k), 'k', 'LineWidth', 1.2);
    jt = terminal_qrs_notch_slur(y, fs, g.QRSon, g.QRSoff);
    ep = epsilon_wave_detect(y, fs, g.QRSoff, st_end=g.Ton);
    if any(strcmp(jt.kind, {'notch', 'slur'}))
        plot(ms([jt.jo jt.jp]), y([jt.jo jt.jp]), 's', 'Color', red, 'MarkerFaceColor', red, 'MarkerSize', 6);
        what = sprintf('end-QRS %s, Jp %.0f uV (Jo, Jp: squares)', jt.kind, jt.jp_uV);
    else
        plot(ms(ep.index), y(ep.index), '^', 'Color', red, 'MarkerFaceColor', red, 'MarkerSize', 8);
        what = sprintf('epsilon candidate, %.0f uV (triangle)', ep.height_uV);
    end
    title(sprintf('%s: %s', names{m}, what), 'FontSize', 10, 'FontWeight', 'normal');
    xlabel('ms from the R peak');
    ylim(yl);
    grid on
    if m == 1
        ylabel('median beat (uV)');
    end
end
title(tl, ['Small candidates of a normal ECG: J waves below the 0.1 mV of early repolarization, and a 20 uV ', ...
    'bump (blue: QRS)']);

%%
% None of the three is a finding: the J waves are below 0.1 mV and the epsilon candidate is at the detection limit
% in a lead where an epsilon wave is not expected. The flags of the 12-lead summaries are measurements; their
% clinical reading (thresholds, lead groups, QRS duration) is the caller's.
