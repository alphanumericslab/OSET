% example_baseline_wander_curve_fitting - Beat-wise amplitude/offset curve
%   fitting for baseline wander and gain drift correction.
%
% Revision History:
%   2005: First release (testBaselineWanderRemovalCurveFitting)
%   2026: Renamed (snake_case). The gain/offset curves use 'pchip' (what
%       interp1 'cubic' meant when the example was written; since R2024b
%       'cubic' is a spline). R-peaks by peak_det_likelihood (the legacy
%       record-specific thresholds removed); the fit is a local function;
%       the gain and offset at the record ends are those of the nearest beat
%       (the legacy gain 1 / offset 0 is shown for comparison); figures in s
%       and mV with the gain/offset curves, a 3-beat zoom and the norm.
%       Python twin: python/examples/ecg/example_baseline_wander_curve_fitting.py
%   2026: Renamed from test_baseline_wander_curve_fitting (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2005
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Beat-wise amplitude/offset curve fitting for baseline wander and gain drift correction
% A legacy method for the correction of both baseline wander and gain drifts: for each R-peak, a
% beat segment is matched to a reference beat by a gain $\alpha$ and an offset $\beta$ (least squares,
% with a small search over time shifts), and the beat-wise gains and offsets are interpolated
% between the R-peaks (shape-preserving piecewise cubic interpolation). The corrected channel is
% $\alpha(t) x(t) + \beta(t)$.
%
% The method equalizes every beat to the reference beat: it removes the baseline wander and the
% gain drifts of the electrodes, but also the physiological beat-to-beat changes of the QRS amplitude,
% such as the respiratory modulation of the R-peaks. It suits records where such changes are
% artefacts (or are not of interest), not the study of amplitude modulations.
%
% What to look for: the gains change by a few percent from beat to beat and the offsets drift by up
% to 0.5 mV; after the correction every R-peak has the height of the reference beat and the baseline
% is flat; the norm of the multichannel
% vector (last figure) no longer varies from beat to beat. The values at the two ends of the record
% are a choice of the method (see the last section).

clear
close all
clc

%% Data and R-peaks
% Five leads (I, II, III, aVR, aVL) of a PTB record (sample record ecg_0009, 40 s at 1 kHz, in mV).
% The R-peaks of each lead are detected by `peak_det_likelihood` (single-lead mode, which takes the
% polarity of the lead: aVR and aVL have negative QRS complexes here). The offset `mn` of each lead is
% its mean over 0.4-0.6 s, subtracted after the correction.
rec = load('ecg_0009.mat');
fs = rec.fs;
data = rec.data(1:5, 1:40000);
lead_names = {'I', 'II', 'III', 'aVR', 'aVL'};
[n_ch, datalen] = size(data);
t = (0 : datalen - 1)/fs;
mn = mean(data(:, 400:600), 2);
data2 = zeros(size(data));
AA = ones(size(data)); BB = zeros(size(data)); % gain and offset curves
r_peaks = cell(1, n_ch);
for ch = 1 : n_ch
    [~, ~, r_peaks{ch}] = peak_det_likelihood(data(ch, :), fs);
end
fprintf('R-peaks per lead: %s\n', mat2str(cellfun(@numel, r_peaks)));

%% Beat-wise gain and offset fitting
% For each lead, the gain and offset of each beat (a segment of $\pm 20$ samples, $\pm 20$ ms, around
% the R-peak, with the best of the shifts of -3 to 3 samples) relative to the second beat, and their
% interpolation over the whole record. At the two ends of the record (before the first and after the
% last R-peak), the gain and offset of the nearest beat are kept (`end_rule` = "nearest"); the legacy
% example forced a gain of 1 and an offset of 0 there (`end_rule` = "legacy"), compared in the last
% section.
winlen = 20; % half-length of the beat segments (samples)
shift = -3:3; % time shifts searched (samples)
refined = cell(1, n_ch);
for ch = 1 : n_ch
    [AA(ch, :), BB(ch, :), refined{ch}] = curve_fit_baseline(data(ch, :), r_peaks{ch}, winlen, shift, 'nearest');
    data2(ch, :) = AA(ch, :).*data(ch, :) + BB(ch, :) - mn(ch);
end

%% The gain and offset curves
% (a) The gain $\alpha(t)$ and (b) the offset $\beta(t)$ of each lead, interpolated between the
% beats (dots).
%
% What to look for: the gains change by a few percent from beat to beat (up to about 8 % in lead I),
% partly together in all the leads (e.g. near 10, 16 and 34 s), as a respiratory or postural change
% of the QRS amplitude would; the offsets drift slowly, by up to 0.5 mV in leads II and III. The
% correction removes both.
figure('Position', [50 50 1400 700]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile; hold on; ax2 = nexttile; hold on;
co = get(groot, 'defaultAxesColorOrder');
h = gobjects(1, n_ch);
for ch = 1 : n_ch
    I = refined{ch};
    h(ch) = plot(ax1, t, AA(ch, :), 'Color', co(ch, :), 'LineWidth', 1.5);
    plot(ax1, t(I), AA(ch, I), '.', 'Color', co(ch, :), 'MarkerSize', 12);
    plot(ax2, t, BB(ch, :), 'Color', co(ch, :), 'LineWidth', 1);
    plot(ax2, t(I), BB(ch, I), '.', 'Color', co(ch, :), 'MarkerSize', 12);
end
ylabel(ax1, 'gain \alpha (dimensionless)'); title(ax1, '(a) Beat-wise gain relative to the second beat');
legend(ax1, h, strcat('lead', {' '}, lead_names), 'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');
ylabel(ax2, 'offset \beta (mV)'); title(ax2, '(b) Beat-wise offset'); xlabel(ax2, 'time (s)');
grid(ax1, 'on'); grid(ax2, 'on'); xlim(ax1, [t(1) t(end)]); linkaxes([ax1 ax2], 'x');
title(tl, 'Beat-wise gains change by a few percent, offsets drift by up to 0.5 mV');

%% Before and after, two leads
% Leads II and aVR over the first 20 s, original and corrected, with the R-peaks.
%
% What to look for: the original baseline wanders and the R-peaks change slightly from beat to beat;
% after the correction the baseline is flat and every R-peak has the same height.
first = t <= 20;
figure('Position', [50 50 1400 700]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
chs = [2 4];
for p = 1 : 2
    ch = chs(p);
    I = refined{ch}(t(refined{ch}) <= 20);
    ax(p) = nexttile; %#ok<SAGROW>
    plot(t(first), data(ch, first), 'Color', [0.55 0.55 0.55], 'LineWidth', 0.8); hold on;
    plot(t(first), data2(ch, first), 'r', 'LineWidth', 0.8);
    plot(t(I), data(ch, I), 'ko', 'MarkerSize', 4);
    plot(t(I), data2(ch, I), 'ro', 'MarkerSize', 4, 'HandleVisibility', 'off');
    ylabel('amplitude (mV)'); title(['Lead ' lead_names{ch}]); grid on; xlim([0 20]);
    if p == 1, legend('original', 'corrected', 'R-peaks (peak\_det\_likelihood)', 'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off'); end
end
linkaxes(ax, 'x'); xlabel('time (s)');
title(tl, 'Baseline and gain correction: flat baseline, equal R-peaks');

%% Zoom on three beats
% Lead II between 6 and 9 s.
%
% What to look for: the corrected beats are the original ones scaled and shifted: the waves keep
% their shape, but the R-peak and the baseline of each beat take the values of the reference beat.
zoom = t >= 6 & t <= 9;
figure('Position', [50 50 1400 450]);
plot(t(zoom), data(2, zoom), 'Color', [0.55 0.55 0.55], 'LineWidth', 1.2); hold on;
plot(t(zoom), data2(2, zoom), 'r', 'LineWidth', 1.2);
grid on; xlabel('time (s)'); ylabel('amplitude (mV)');
title('Lead II, three beats: the corrected beats are scaled and shifted copies of the original ones');
legend('original', 'corrected', 'Location', 'northeast', 'Orientation', 'horizontal');

%% The norm of the five leads
% The norm of the vector of the five leads, before and after the correction.
%
% What to look for: the beat-to-beat changes of the peak norm disappear: whatever their cause
% (electrode gain drift or a physiological, e.g. respiratory, amplitude modulation), the method
% removes them.
figure('Position', [50 50 1400 450]);
plot(t, sqrt(sum(data.^2, 1)), 'Color', [0.55 0.55 0.55], 'LineWidth', 0.8); hold on;
plot(t, sqrt(sum(data2.^2, 1)), 'r', 'LineWidth', 0.8);
grid on; xlim([t(1) t(end)]); xlabel('time (s)'); ylabel('norm of the five leads (mV)');
title('Norm of the five leads: the beat-to-beat amplitude changes are removed');
legend('original', 'corrected', 'Location', 'northeast', 'Orientation', 'horizontal');

%% The ends of the record
% Lead III over the last 1.5 s with the two end rules (the lead with the largest last-beat offset,
% -0.24 mV). The legacy rule pins the gain to 1 and the
% offset to 0 at the last sample, whereas the gain and offset of the last beat are those needed to
% match the reference beat; the interpolation then bends from the last beat's values to (1, 0) in
% the few hundred milliseconds after the last R-peak.
%
% What to look for: after the last R-peak (39.1 s) the legacy correction drifts away from the level of
% the corrected beats, by up to the last-beat offset at the last sample (printed); with the
% nearest-beat rule it stays at that level. The record ends in a QRS complex (40 s), whose segment is
% incomplete, so it is not one of the fitted beats.
ch = 3; % lead III
[A_leg, B_leg, I_leg] = curve_fit_baseline(data(ch, :), r_peaks{ch}, winlen, shift, 'legacy');
data2_leg = A_leg.*data(ch, :) + B_leg - mn(ch);
fprintf('lead III, last sample: corrected %.3f mV (nearest-beat ends), %.3f mV (legacy ends); last-beat gain %.3f, offset %.3f mV\n', ...
    data2(ch, end), data2_leg(end), AA(ch, I_leg(end)), BB(ch, I_leg(end)));
e = t >= t(end) - 1.5;
figure('Position', [50 50 1400 450]);
plot(t(e), data(ch, e), 'Color', [0.55 0.55 0.55], 'LineWidth', 1.2); hold on;
plot(t(e), data2_leg(e), 'b', 'LineWidth', 1.2);
plot(t(e), data2(ch, e), 'r', 'LineWidth', 1.2);
xline(t(I_leg(end)), 'k:', 'LineWidth', 1);
grid on; xlabel('time (s)'); ylabel('amplitude (mV)');
title('Lead III, the end of the record: the legacy end rule bends the correction after the last beat');
legend('original', 'corrected, legacy ends (gain 1, offset 0)', 'corrected, nearest-beat ends', 'last R-peak', 'Location', 'northwest', 'NumColumns', 2);

% Any extrapolation beyond the first and last beats is a guess; keeping the nearest beat's gain and
% offset avoids inventing a change that the data do not show.


function [A, B, I] = curve_fit_baseline(x, peaks, winlen, shift, end_rule)
% Beat-wise gain and offset curves of one lead x (see the text): returns A, B and the refined peaks.
n = length(x);
I = peaks(:);
I = I(I - winlen + shift(1) >= 1 & I + winlen + shift(end) <= n); % whole segments only
Alpha = ones(size(I)); Beta = zeros(size(I));
xref = x(I(2) - winlen : I(2) + winlen);
for i = 1 : length(I)
    al = zeros(1, length(shift)); be = al; er = al;
    for j = 1 : length(shift)
        seg = x(I(i) - winlen + shift(j) : I(i) + winlen + shift(j));
        al(j) = (mean(xref.*seg) - mean(xref)*mean(seg))/(mean(seg.^2) - mean(seg)^2);
        be(j) = mean(xref - al(j)*seg);
        er(j) = sum((xref - al(j)*seg - be(j)).^2);
    end
    [~, k] = min(er);
    Alpha(i) = al(k); Beta(i) = be(k);
    I(i) = I(i) + shift(k);
end
if strcmp(end_rule, 'legacy')
    ends_a = [1 1]; ends_b = [0 0];
else
    ends_a = [Alpha(1) Alpha(end)]; ends_b = [Beta(1) Beta(end)];
end
A = interp1([1 ; I ; n], [ends_a(1) ; Alpha ; ends_a(2)], 1:n, 'pchip');
B = interp1([1 ; I ; n], [ends_b(1) ; Beta ; ends_b(2)], 1:n, 'pchip');
end
