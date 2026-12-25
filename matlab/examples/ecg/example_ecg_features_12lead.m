% The diagnostic measurement set of a 12-lead ECG (ecg_features_12lead) of the
% PTB-XL sample record ecg_0006 (12 leads, 10 s, 500 Hz).
%
% Revision History:
%   2026: Renamed from test_ecg_features_12lead (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

%% Overview
% `ecg_features_12lead` delineates a 12-lead ECG with `ecg_delineate_12lead` (the default fusion of the
% delineators), runs the 12-lead detectors (pacing, signal quality, atrial activity, beat classes,
% rhythm, P, QRS and ST-T morphology) and measures a struct of named features on the average beat of
% every lead: rate and rhythm, the global intervals and QTc, the frontal axes, the QRS waves, the P
% wave, the ST segment, the T and U waves, the QRS loop of the vectorcardiogram, and the measurements
% of the GE 12SL measurement matrix (ST at J + RR/16 and J + RR/8, the areas of the P, P', QRS and T
% waves, the P' and T' components, the per-lead QRS duration, the level at P onset). The unit of every
% feature is in its name (_ms, _uV, _uVms, _deg, _bpm, _pct, _s); a per-lead feature "<name>[<lead>]"
% of the Python version is the field <name>_<lead>_ (matlab.lang.makeValidName).
%
% What to look for: the global intervals of the sample record (a sinus rhythm, RR about 0.94 s), the
% per-lead ST levels at the J point, J + RR/16 and J + RR/8 and the QRS and T areas; and the plot of
% the average beat of V2 with the QRS onset (the reference level of the amplitudes), the J point and
% the two ST measurement points.

close all
clear
clc

%% Data
% The PTB-XL sample record ecg_0006: 12 leads, 10 s at 500 Hz; its integer samples are 1000 per mV,
% that is, microvolts, the unit ecg_features_12lead takes.
leads = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
rec = load('ecg_0006.mat');
ecg = double(rec.data);                         % uV (1000 per mV)
fs = 500.0;                                     % Hz

%% The measurement set
% The default call delineates the record and runs every detector; the second output holds the
% delineation and the detector outputs.
[f, info] = ecg_features_12lead(ecg, fs, leads);
fprintf('%d features\n', numel(fieldnames(f)));
keys = {'ventricular_rate_bpm', 'RR_mean_ms', 'PR_interval_ms', 'P_dur_ms', 'QRS_dur_ms', 'QT_interval_ms', ...
    'QTc_bazett_ms', 'P_axis_deg', 'QRS_axis_deg', 'T_axis_deg'};
for i = 1 : numel(keys)
    fprintf('%-22s %8.1f\n', keys{i}, f.(keys{i}));
end
fprintf('rhythm: %s | P waves: %s\n', f.rhythm, f.P_waves);

%% The 12SL measurement-matrix keys of every lead
% ST at the J point, J + RR/16 and J + RR/8 (uV, against the level at QRS onset), the lead's QRS
% duration (ms), and the QRS and T areas (uV x ms). NaN is a value not measured: a wave not delineated
% in that lead.
fprintf('%-5s %7s %8s %7s %7s %9s %8s\n', 'lead', 'STJ', 'ST_RR16', 'ST_RR8', 'QRS_ms', 'QRS_area', 'T_area');
for i = 1 : numel(leads)
    v = @(name) f.([name '_' leads{i} '_']);
    fprintf('%-5s %7.1f %8.1f %7.1f %7.1f %9.0f %8.0f\n', leads{i}, v('STJ_uV'), v('ST_RR16_uV'), ...
        v('ST_RR8_uV'), v('QRS_lead_dur_ms'), v('QRS_area_uVms'), v('T_area_uVms'));
end

%% The ST measurement points on the average beat of V2
% The amplitudes and ST levels are read against the level of the lead at its QRS onset; the ST levels
% at the J point (QRS end) and RR/16 and RR/8 after it, RR being the mean RR interval.
%
% What to look for in the figure: (left) the whole average beat of V2, with the window of the zoom shaded;
% (right) the zoom from 350 to 800 ms, with the QRS-onset level (dashed), the J point and the three ST
% measurement points, each with its level against the QRS-onset level (STJ_uV, ST_RR16_uV, ST_RR8_uV). In
% V2 the ST segment rises from the J point into the T wave: an upsloping ST, so the three levels differ.
d = info.delineation;
k = find(strcmp(d.leads, 'V2'), 1);
x = double(d.avg_beat(k, :));                   % uV
p = d.named_points.leads{k};
t = (0 : numel(x) - 1) / fs * 1000.0;           % ms
q_on = p.qrs_onset; j = p.qrs_offset;          % samples of the average beat (1-based)
rr = f.RR_mean_ms;
zoom = [350.0 800.0];                           % ms: QRS onset to the T peak
st_pts = {'STJ_uV', 0.0, [0.839 0.153 0.157]; 'ST_RR16_uV', 1 / 16, [1.000 0.498 0.055]; ...
    'ST_RR8_uV', 1 / 8, [0.173 0.627 0.173]};
figure('Position', [50 50 1400 450]);
tl = tiledlayout(1, 2.3 * 10, 'TileSpacing', 'compact');
ax1 = nexttile(tl, [1 10]);
plot(t, x, 'k', 'LineWidth', 1); hold on
yl = ylim;
patch([zoom(1) zoom(2) zoom(2) zoom(1)], [yl(1) yl(1) yl(2) yl(2)], [0.122 0.467 0.706], 'FaceAlpha', 0.1, ...
    'EdgeColor', 'none');
ylim(yl);
title('Average beat of V2 (shaded: the zoom)')
ax2 = nexttile(tl, [1 13]);
h = plot(t, x, 'k', 'LineWidth', 1.2, 'DisplayName', 'average beat, V2'); hold on
h(2) = yline(x(q_on), '--', 'Color', [0.5 0.5 0.5], 'DisplayName', sprintf('QRS-onset level (%.0f uV)', x(q_on)));
xline(t(q_on), ':', 'QRS onset', 'LabelVerticalAlignment', 'bottom', 'FontSize', 8, 'HandleVisibility', 'off');
xline(t(j), ':', 'J point', 'LabelVerticalAlignment', 'bottom', 'FontSize', 8, 'HandleVisibility', 'off');
for i = 1 : size(st_pts, 1)
    tm = t(j) + rr * st_pts{i, 2};             % ms
    lev = f.([st_pts{i, 1} '_V2_']);           % uV against the QRS-onset level
    plot([tm tm], [x(q_on) x(q_on) + lev], 'Color', st_pts{i, 3}, 'LineWidth', 2, 'HandleVisibility', 'off');
    h(end + 1) = plot(tm, x(q_on) + lev, 'o', 'Color', st_pts{i, 3}, 'MarkerFaceColor', st_pts{i, 3}, ...
        'MarkerSize', 7, 'DisplayName', sprintf('%s: %.0f uV', st_pts{i, 1}, lev)); %#ok<SAGROW>
end
xlim(zoom);
inz = t >= zoom(1) & t <= zoom(2);
ylo = min(x(inz & t > t(j))); yhi = max(x(inz));
ylim([min(ylo, x(q_on)) - 60, yhi + 60]);
title(sprintf('ST levels against the QRS-onset level: %.0f uV at J, %.0f uV at J + RR/8', f.STJ_uV_V2_, f.ST_RR8_uV_V2_))
legend(h, 'Interpreter', 'none', 'FontSize', 8, 'Location', 'northeastoutside');
for a = [ax1 ax2]
    xlabel(a, 'time in the average beat (ms)'); ylabel(a, 'amplitude (uV)'); grid(a, 'on');
end
title(tl, 'ecg\_0006, lead V2: an upsloping ST segment, measured at J, J + RR/16 and J + RR/8')

%%
% Caption: the vertical bars are the ST levels of V2 (the per-lead keys of the table above); the QRS (its
% deep S wave) is cut off by the zoom, whose amplitude axis starts just below the ST segment.
