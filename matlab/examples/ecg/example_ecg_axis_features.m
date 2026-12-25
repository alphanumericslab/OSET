% example_ecg_axis_features - ECG polarity, electrical axes and the feature
%   tables of a 12-lead record.
%
% Revision History:
%   2026: First release. Python twin:
%       python/examples/ecg/example_ecg_axis_features.py
%   2026: Normal QRS axis -30 to +90 degrees (was 0 to 90); the beat-to-beat swing of the two-lead angle shown
%       against time; hexaxial figure of the P, QRS and T axes; the three axis formulas explained
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% ECG polarity, electrical axes and the feature tables of a 12-lead record
% The electrical axis of a wave is the direction of the heart's electrical vector during that wave, in the
% frontal plane, from two leads (degrees). ecg_angles gives the angle of the vector whose components are the
% values of two leads at one instant; ecg_angle_features delineates a multilead record and returns the axes
% of the P, QRS and T waves (preprocessing it first with preprocess_for_ecg_angle_features: band-pass and
% baseline removal). ecg_polarity tells whether a lead is upright (true) or inverted (false), from the sign of its
% largest deflections.
%
% For a whole record, load_and_preprocess_ecg reads an ECG file (an OSET MAT-file record or a WFDB record) with
% its lead names in a given order, and two drivers write the features to CSV files:
% extract_ecg_features_leadwise (the lead-wise features: intervals, amplitudes, HRV, SNR, SVD, Hjorth, ...) and
% extract_ecg_features_multileads (the axes). The CSV files go to a temporary folder here.
%
% The records are ecg_0005 (QT Database Holter ECG, 2 leads, 250 Hz, mV) for the angles of two leads and
% ecg_0006 (PTB-XL, 12 leads, 10 s, 500 Hz, uV) for the 12-lead features.
%
% What to look for: the angle between the two leads of ecg_0005 at the R peaks, which swings between two
% groups of beats; the P, QRS and T axes of ecg_0006 on the hexaxial reference system, with the QRS axis
% inside the normal adult range of -30 to +90 degrees (Surawicz et al. 2009); and the size of the lead-wise feature table. Try
% another set of leads in the lead-wise table.
%
% References: P. Kligfield et al., Circulation 2007;115:1306-1324, doi:10.1161/CIRCULATIONAHA.106.180200
% (hexaxial reference system); B. Surawicz et al., J Am Coll Cardiol 2009;53:976-981,
% doi:10.1016/j.jacc.2008.12.013 (left axis deviation below -30, right axis deviation beyond +90 degrees);
% D. Novosel, G. Noll and T. F. Luescher, Croat Med J 1999;40:77-79 (the corrected axis formula, Form 2).

clear
close all
clc
tab_blue = [0.122 0.467 0.706]; tab_orange = [1.000 0.498 0.055]; tab_red = [0.839 0.153 0.157];

%% Polarity and angles of two leads
% The segment of ecg_0005 that holds its 30 annotated beats (1 s before the first to 1 s after the last):
% the polarity of each lead, then the angle of the (lead 1, lead 2) vector at the annotated R peaks (1-based
% in the record; 0-based in Python). The preprocessing keeps 0.5 to 40 Hz (the ECG band) and
% removes the baseline by median and moving-average windows of 0.2 and 0.3 s (shorter than a beat, longer
% than a QRS). ecg_angles(lead 1, lead 2) is the angle of the vector whose components are the two leads
% (lead 2 horizontal, lead 1 vertical) from the horizontal axis. The two Holter leads are not limb leads,
% so this angle is not the frontal axis; it shows how the direction of the heart vector projected on two
% leads moves from beat to beat.
%
% What to look for in the figure: (left) the vector at every R peak, coloured by time: all point up and to
% the left (lead 1 positive, lead 2 negative); (right) the angle of every beat against time: it is not
% constant but swings between two groups, near 130 degrees (beats 5 to 10, 17 and 30) and near
% 150-158 degrees (the others), a slow change of the QRS direction (as with breathing) rather than noise.
rec = load('ecg_0005.mat');
fs = rec.fs; % Hz
margin = floor(fs); % samples: 1 s before the first and after the last annotated beat
n0 = min(rec.ann_p_on) - margin;
n1 = max(rec.ann_t_off) + margin;
data = rec.data(:, n0 + 1:n1); % mV
fprintf('polarity (1 upright, 0 inverted): %s\n', strtrim(sprintf('%d ', ecg_polarity(data, fs))));
f_low = 0.5; f_high = 40; med_s = 0.2; mean_s = 0.3; % Hz, Hz, s, s
ya = preprocess_for_ecg_angle_features(data, fs, f_low, f_high, med_s, mean_s);
r = rec.ann_r(:)' - n0; % 1-based R peaks, in the segment
angles = zeros(size(r));
for k = 1:numel(r)
    angles(k) = ecg_angles(ya(1, r(k)), ya(2, r(k)));
end
fprintf('angle at the %d R peaks: median %.1f deg, range %.1f to %.1f deg\n', numel(r), median(angles), min(angles), max(angles));
split_deg = 140.0; % deg, between the two groups of beats
low = angles < split_deg;
fprintf('%d beats below %g deg (median %.1f deg), %d above (median %.1f deg)\n', nnz(low), split_deg, ...
    median(angles(low)), nnz(~low), median(angles(~low)));
t_r = (r - 1) / fs; % s, in the segment (as the 0-based Python times)
figure('Units', 'inches', 'Position', [1 1 13 5.5]);
subplot('Position', [0.06 0.12 0.32 0.78]); hold on
cmap = parula(256);
ci = 1 + round(255 * (t_r - t_r(1)) / (t_r(end) - t_r(1)));
for k = 1:numel(r)
    plot([0, ya(2, r(k))], [0, ya(1, r(k))], 'Color', cmap(ci(k), :), 'LineWidth', 0.8);
end
scatter(ya(2, r), ya(1, r), 25, t_r, 'filled');
colormap(gca, cmap); cb = colorbar; cb.Label.String = 'time of the R peak (s)';
xline(0, 'Color', [0.5 0.5 0.5]); yline(0, 'Color', [0.5 0.5 0.5]);
axis equal; grid on
xlabel('lead 2 (mV)'); ylabel('lead 1 (mV)');
title('The two-lead vector at every R peak');
subplot('Position', [0.50 0.12 0.47 0.78]); hold on
plot(t_r, angles, 'o-', 'Color', tab_blue, 'MarkerFaceColor', tab_blue);
yline(median(angles), '--', 'Color', tab_red);
yline(split_deg, ':', 'Color', [0.5 0.5 0.5]);
xlabel('time of the R peak (s)'); ylabel('angle (deg)');
title('The angle swings between two groups of beats');
grid on
legend('angle of each beat', sprintf('median %.1f deg', median(angles)), ...
    sprintf('%g deg (between the two groups)', split_deg), 'Location', 'southeast');
fprintf('The angle spans %.0f deg over the 30 beats: the direction is not fixed.\n', max(angles) - min(angles));

%% Electrical axes of a 12-lead record
% load_and_preprocess_ecg reads ecg_0006 with its leads in the standard order (uV). The axes use the same
% band and baseline windows as above, except a mean window of 0.15 s (half the QRS-free stretch of a beat at
% this rate); the post-processing flag 1 regularizes the fiducial points across beats. The delineation
% behind the axes starts from random fuzzy c-means memberships: the random state is set (seed 0) so that both
% languages give the same axes.
%
% Each axis is the angle of a vector built from the mean or median amplitude of the wave in leads I, II and
% aVF over the beats, by three formulas: Form 1, atan2(aVF, I), treats I and aVF as an orthogonal pair of
% equal gain; Form 2, atan2(2 aVF, sqrt(3) I), corrects the smaller gain of the augmented lead aVF (sqrt(3)/2
% of a limb lead in the Einthoven model; Novosel et al. 1999); Form 3, atan2(2 II - I, sqrt(3) I), gives the
% same angle from the limb leads I and II only. Forms 2 and 3 agree when the Einthoven model holds; Form 1
% is pulled towards lead I. The amplitudes are those of the wave peaks (the R peak for the QRS axis), so
% the QRS axis here can differ by tens of degrees from the axis of the net QRS area (as in
% example_ecg_wave_measurements).
%
% What to look for in the hexaxial figure: the six limb-lead axes (clockwise positive, lead I at 0, aVF at
% +90 degrees), the normal adult QRS axis range of -30 to +90 degrees (green) and the P, QRS and T axes
% (Form 2, median amplitudes) of this record. The QRS axis lies inside the normal range; the P axis is
% near 0 degrees and its three forms disagree most (a small P wave read at its peak is the most sensitive
% to noise and to the lead gains); the T axis points between the QRS axis and aVF.
rng(0)
LEADS = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
record = which('ecg_0006.mat');
[data12, fs12, name] = load_and_preprocess_ecg(record, LEADS);
fprintf('%s (%d, %d) %.1f Hz\n', name, size(data12), fs12);
mean12_s = 0.15; post_processing = 1; % s, regularized fiducial points
[axes_f, axes_info] = ecg_angle_features(data12, fs12, f_low, f_high, med_s, mean12_s, LEADS, post_processing);
names = cellfun(@(n) char(string(n)), axes_info.names, 'UniformOutput', false);
feat = @(n) axes_f(strcmp(names, n));
fprintf('%-18s %7s %7s %7s   (deg)\n', 'median amplitudes', 'Form 1', 'Form 2', 'Form 3');
waves = {'P', 'P axis'; 'R', 'QRS (R) axis'; 'T', 'T axis'};
for w = 1:3
    fprintf('%-18s %7.0f %7.0f %7.0f\n', waves{w, 2}, feat(sprintf('%saxis_median.Form_1', waves{w, 1})), ...
        feat(sprintf('%saxis_median.Form_2', waves{w, 1})), feat(sprintf('%saxis_median.Form_3', waves{w, 1})));
end
wave_axes = [feat('Paxis_median.Form_2'), feat('Raxis_median.Form_2'), feat('Taxis_median.Form_2')]; % deg
wave_labels = {sprintf('P axis %.0f deg', wave_axes(1)), sprintf('QRS axis %.0f deg', wave_axes(2)), ...
    sprintf('T axis %.0f deg', wave_axes(3))};
hexaxial_figure(wave_axes, [tab_orange; tab_red; tab_blue], ...
    'Hexaxial reference system: the P, QRS and T axes of ecg\_0006', wave_labels);
fprintf('P, QRS and T axes (Form 2): %.0f, %.0f, %.0f deg; QRS axis inside -30 to +90 deg: %s; QRS-T angle %.0f deg\n', ...
    wave_axes, mat2str(wave_axes(2) >= -30 && wave_axes(2) <= 90), abs(wave_axes(3) - wave_axes(2)));

%% Feature tables
% The lead-wise features of leads I, II and III (in mV; beats from 0.3 s before to 0.7 s after the R peak,
% a beat-length factor of 1.2, 50 beats per mean beat, no baseline alignment, 5 singular values) and the
% multilead axes, written to CSV files in a temporary folder.
out = tempname;
mkdir(out);
beat_factor = 1.2; pre_s = 0.3; post_s = 0.7; n_mean = 50; align = 0; n_svd = 5;
tbl = extract_ecg_features_leadwise(name, data12(1:3, :) / 1000, fs12, beat_factor, post_processing, pre_s, post_s, ...
    n_mean, align, n_svd, LEADS(1:3), out);
fprintf('lead-wise table: %d leads x %d features, first features: %s\n', height(tbl) - 2, width(tbl) - 1, ...
    strjoin(tbl.Properties.VariableNames(2:5), ', '));
extract_ecg_features_multileads(name, data12, fs12, f_low, f_high, med_s, mean12_s, LEADS, post_processing, out);
files = dir(fullfile(out, '**', '*.csv'));
fprintf('CSV files: %s\n', strjoin(sort({files.name}), ', '));


function hexaxial_figure(angles, colors, ttl, labels)
% The six limb-lead axes (clockwise positive, lead I at 0 degrees), the normal QRS axis range (-30 to +90
% degrees) and one arrow per axis angle (degrees), with a legend. A direction of d degrees is drawn at
% (cos d, -sin d): +90 (aVF) points down.
lead_names = {'I', 'II', 'aVF', 'III', 'aVR', 'aVL'};
lead_deg = [0 60 90 120 -150 -30]; % deg, hexaxial system
xy = @(d, rr) [rr * cosd(d); -rr * sind(d)];
figure('Units', 'inches', 'Position', [1 1 6.5 7]); hold on
th = linspace(-30, 90, 61);
s = xy(th, 1);
h = patch([0 s(1, :)], [0 s(2, :)], [0.173 0.627 0.173], 'FaceAlpha', 0.12, 'EdgeColor', 'none');
c = xy(0:360, 1);
plot(c(1, :), c(2, :), 'k', 'HandleVisibility', 'off');
for k = 1:numel(lead_deg)
    e = [xy(lead_deg(k), 1), xy(lead_deg(k) + 180, 1)];
    plot(e(1, :), e(2, :), 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8, 'HandleVisibility', 'off');
    t = xy(lead_deg(k), 1.1);
    text(t(1), t(2), lead_names{k}, 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 10);
end
for d = 0:30:330
    t = xy(d, 1.22);
    text(t(1), t(2), sprintf('%d', d - 360 * (d > 180)), 'HorizontalAlignment', 'center', 'FontSize', 8);
end
for k = 1:numel(angles)
    e = xy(angles(k), 0.9);
    h(end + 1) = quiver(0, 0, e(1), e(2), 0, 'Color', colors(k, :), 'LineWidth', 2.5, 'MaxHeadSize', 0.3); %#ok<AGROW>
end
axis equal off
xlim([-1.3 1.3]); ylim([-1.3 1.3]);
title(ttl);
legend(h, [{'normal axis (-30 to +90 deg)'}, labels], 'Location', 'southoutside');
end
