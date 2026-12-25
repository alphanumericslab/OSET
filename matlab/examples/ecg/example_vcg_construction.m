% A script to test the vcg_construction.m function for generating VCG with
% physical coordinates from multilead ECG data
%
% Revision History:
%   2026: Renamed from test_vcg_construction (the test_ prefix is reserved for the unit tests).

%% Vectorcardiogram (VCG) reconstruction from the 12 standard ECG leads, compared with the measured Frank leads
% The vectorcardiogram (VCG) is the trajectory of the heart's electrical vector in three dimensions,
% usually recorded with the Frank lead system (X toward the subject's left, Y toward the feet, Z
% toward the back). Most clinical recordings only have the 12 standard leads, so the VCG is often
% derived from them. Each lead is the projection of the heart vector on its lead vector, and
% `vcg_construction` offers four derivations:
%
% * "lead_vectors" (default): the least-squares estimate of the heart vector through the lead
%   vectors of Dower et al. (1980); for the 12 leads it equals the inverse Dower matrix;
% * "inverse_dower": the published inverse Dower matrix (Edenbrandt and Pahlm, 1988);
% * "kors": the Kors regression matrix (Kors et al., 1990), fitted to Frank VCGs;
% * "quasi_orthogonal": three single leads, X = V6, Y = II, Z = -0.5 V2 (Kors et al., 1990).
%
% The PTB records contain both the 12 leads and the Frank leads, so every derivation can be compared
% with the measured VCG.
%
% What to look for: the 12-lead input; the measured and derived X, Y and Z on two beats, with the
% correlation and RMS error of each method and lead; the measured loops of one beat in the three
% planes and in 3-D, with the P, QRS and T loops in colour; and the derived loops against the
% measured ones. All derivations reproduce the timing of the waves and X closely, but on this record
% their Y and Z are too large, so their loops point more inferiorly and posteriorly than the measured
% ones. The Kors matrix is the closest; a derived VCG is an estimate, and amplitude- and
% direction-based VCG features should be read with that in mind.

clear; close all; clc;

%% Data
% A PTB record (1 kHz), converted to mV with the ADC gains of the record and bandpass filtered
% between 0.25 Hz (baseline wander) and 80 Hz (high-frequency noise); the R-peaks are detected on
% lead II, with an expected heart rate of 70 beats per minute.
% 2026: the original looped over a private PTB database copy; the PTB record ecg_0008 in
% datasets/sample-data is used (12 leads + Frank X, Y, Z).
rec = load('ecg_0008.mat');
fs = rec.fs;
fl = 0.25; % lower cut-off frequency (Hz)
fh = 80.0; % upper cut-off frequency (Hz)
data = (rec.data - rec.adc_zero') ./ rec.adc_gain'; % mV
lead_names = strrep(upper(strsplit(rec.channel_names, ',')), 'AV', 'aV'); % I, II, ..., aVR, ..., V6, VX, ...
data = data - lp_filter_zero_phase(data, fl/fs);
data = lp_filter_zero_phase(data, fh/fs);
ecg = data(1:12, :);
vcg = data(13:15, :);
t = (0 : size(data, 2) - 1) / fs;
[~, rpeaks] = peak_det_amp_threshold(ecg(2, :), 70/60/fs, 0.6, 2, 'MEDIAN');
fprintf('%.1f s, %d beats, median RR %.0f ms\n', size(data, 2) / fs, length(rpeaks), 1000 * median(diff(rpeaks)) / fs);

%% The 12-lead input
% **Figure: the 12-lead input, 2.5 s.** The standard layout (columns: limb leads, augmented limb
% leads, chest leads V1-V3 and V4-V6): these are the only inputs of the derivations.
w0 = rpeaks(5) - floor(0.4 * fs); % the window starts 0.4 s before the fifth R-peak
win = w0 : w0 + floor(2.5 * fs) - 1;
figure('Position', [100 100 1600 700]);
tl = tiledlayout(3, 4, 'TileSpacing', 'compact');
yl = [min(min(ecg(:, win))), max(max(ecg(:, win)))];
for k = 1 : 12
    col = ceil(k / 3);
    row = k - 3 * (col - 1);
    nexttile((row - 1) * 4 + col);
    plot(t(win), ecg(k, win), 'k', 'LineWidth', 0.8);
    ylim(yl); xlim(t(win([1 end])));
    text(0.01, 0.85, lead_names{k}, 'Units', 'normalized', 'FontWeight', 'bold');
    grid on;
    if col == 1, ylabel('mV'); end
    if row == 3, xlabel('time (s)'); end
end
title(tl, '12-lead ECG (input of the VCG derivations)');

%% The four derivations
% The correlation and the RMS error of each derived lead against the measured Frank lead, over the
% whole record.
methods = {'lead_vectors', 'inverse_dower', 'kors', 'quasi_orthogonal'};
vcg_rec = vcg_construction(ecg, lead_names(1:12), [], false); % default method: Dower lead vectors
derived = cell(1, 4);
corr_ = zeros(4, 3);
rmse = zeros(4, 3);
for k = 1 : 4
    derived{k} = vcg_construction(ecg, lead_names(1:12), [], false, method=methods{k});
    for i = 1 : 3
        c = corrcoef(vcg(i, :), derived{k}(i, :));
        corr_(k, i) = c(1, 2);
        rmse(k, i) = sqrt(mean((vcg(i, :) - derived{k}(i, :)).^2));
    end
    fprintf('%-17s: correlation X %.2f, Y %.2f, Z %.2f; RMS error X %.3f, Y %.3f, Z %.3f mV\n', ...
        methods{k}, corr_(k, :), rmse(k, :));
end
mlabels = strrep(methods, '_', '\_');

%% Measured and derived leads on two beats
% **Figure: measured and derived X, Y and Z on two beats.** All four derivations follow the timing
% of the measured leads and match X closely; in Y and Z the R waves of the derived leads are larger
% than the measured ones (the lead-vector and inverse Dower curves coincide: the same lead vectors).
z = rpeaks(5) - floor(0.4 * fs) : rpeaks(7) - floor(0.4 * fs) - 1; % two beats
figure('Position', [100 100 1400 900]);
xyz = 'XYZ';
for i = 1 : 3
    subplot(3, 1, i); hold on;
    plot(t(z), vcg(i, z), 'k', 'LineWidth', 2.5);
    for k = 1 : 4
        plot(t(z), derived{k}(i, z));
    end
    ylabel(sprintf('%s (mV)', xyz(i))); grid on; box on; xlim(t(z([1 end])));
    if i == 1
        legend([{'measured Frank lead'}, mlabels], 'Location', 'northeast', 'NumColumns', 5);
        title('Measured and derived VCG leads');
    end
end
xlabel('time (s)');

%% Correlation and RMS error by lead
% **Figure: correlation and RMS error of each derivation, by lead.** X is derived well by every
% method; Y and Z separate them, and on this record the Kors regression matrix has the highest
% correlations and the lowest errors.
figure('Position', [100 100 1400 450]);
subplot(1, 2, 1);
bar(1 : 3, corr_');
set(gca, 'XTickLabel', {'X', 'Y', 'Z'}); ylim([0 1]);
xlabel('Frank lead'); ylabel('correlation with the measured lead'); grid on;
legend(mlabels, 'Location', 'southwest');
subplot(1, 2, 2);
bar(1 : 3, rmse');
set(gca, 'XTickLabel', {'X', 'Y', 'Z'});
xlabel('Frank lead'); ylabel('RMS error (mV)'); grid on;

%% The loops of one beat
% The fifth beat, split into the P loop (250 to 80 ms before the R-peak), the QRS loop (60 ms
% before to 60 ms after it) and the T loop (60 to 450 ms after it); the windows were checked on this
% beat. Each plane uses equal axis scaling, so that the loop shapes are not distorted, and Y
% (inferior) points down, as in the clinical display; the arrows mark the direction of rotation of
% the QRS loop.
%
% **Figure: the measured VCG loops of one beat.** The QRS loop is the large loop, the T loop the
% smaller one pointing in the same general direction (to the left), and the P loop is the small loop
% near the origin. The direction of rotation of the QRS loop in each plane, as displayed, is printed
% below (from the sign of the area the loop encloses).
r = rpeaks(5);
wnames = {'P', 'QRS', 'T'};
wlims = [-0.25 -0.08; -0.06 0.06; 0.06 0.45];
wcolors = [0.17 0.63 0.17; 0.84 0.15 0.16; 0.12 0.47 0.71];
planes = {'frontal', 1, 2; 'transverse', 1, 3; 'sagittal', 3, 2};
beat = r - floor(0.25 * fs) : r + floor(0.45 * fs);
q = r - floor(0.06 * fs) : r + floor(0.06 * fs);
for p = 1 : 3
    a = planes{p, 2}; b = planes{p, 3};
    u = vcg(a, q); v = vcg(b, q);
    if b == 2, v = -v; end % display coordinates (Y downward)
    area = 0.5 * sum(u(1:end-1) .* v(2:end) - u(2:end) .* v(1:end-1));
    if area > 0, rot = 'counterclockwise'; else, rot = 'clockwise'; end
    fprintf('QRS loop, %s plane: %s as displayed\n', planes{p, 1}, rot);
end
lim = 1.1 * max(max(abs(vcg(:, beat))));
figure('Position', [100 100 1800 500]);
for p = 1 : 3
    a = planes{p, 2}; b = planes{p, 3};
    subplot(1, 4, p); hold on;
    for wv = 1 : 3
        seg = r + floor(wlims(wv, 1) * fs) : r + floor(wlims(wv, 2) * fs);
        plot(vcg(a, seg), vcg(b, seg), 'Color', wcolors(wv, :), 'LineWidth', 2);
    end
    rotation_arrows(vcg, a, b, q, wcolors(2, :));
    plane_axes(a, b, lim);
    title(sprintf('measured VCG, %s plane', planes{p, 1}));
    if p == 1, legend('P loop', 'QRS loop', 'T loop', 'Location', 'southwest'); end
end
subplot(1, 4, 4); hold on;
for wv = 1 : 3
    seg = r + floor(wlims(wv, 1) * fs) : r + floor(wlims(wv, 2) * fs);
    plot3(vcg(1, seg), vcg(3, seg), vcg(2, seg), 'Color', wcolors(wv, :), 'LineWidth', 2);
end
xlim([-lim lim]); ylim([-lim lim]); zlim([-lim lim]); daspect([1 1 1]);
set(gca, 'ZDir', 'reverse'); % Y (inferior) downward
view(3); grid on;
xlabel('X (mV)'); ylabel('Z (mV)'); zlabel('Y (mV)'); title('measured VCG, 3-D');

%% Derived loops against the measured loops
% **Figure: the QRS (solid) and T (dashed) loops of each derivation against the measured loops
% (black), plane by plane.** The derived loops agree with each other and with the measured loop in
% X, but they are elongated in Y and Z: on this record the least-squares and inverse Dower loops
% (identical) reach two to three times the measured Y and Z, so the derived QRS loops point more
% inferiorly and posteriorly. The Kors loops are the closest, as their errors above.
seg_t = r + floor(0.06 * fs) : r + floor(0.45 * fs);
lim = 1.1 * max([max(abs(vcg(:, beat)), [], 'all'), cellfun(@(d) max(abs(d(:, beat)), [], 'all'), derived)]);
colors = lines(4);
figure('Position', [100 100 1800 600]);
for p = 1 : 3
    a = planes{p, 2}; b = planes{p, 3};
    subplot(1, 3, p); hold on;
    h = plot(vcg(a, q), vcg(b, q), 'k', 'LineWidth', 3);
    plot(vcg(a, seg_t), vcg(b, seg_t), 'k--', 'LineWidth', 2);
    for k = 1 : 4
        h(k + 1) = plot(derived{k}(a, q), derived{k}(b, q), 'Color', colors(k, :));
        plot(derived{k}(a, seg_t), derived{k}(b, seg_t), '--', 'Color', colors(k, :));
    end
    plane_axes(a, b, lim);
    title(sprintf('%s plane', planes{p, 1}));
    if p == 1, legend(h, [{'measured'}, mlabels], 'Location', 'southwest'); end
end

function plane_axes(a, b, lim)
% Equal scaling, common limits, Y (inferior) downward, axis labels.
xyz = 'XYZ';
xlim([-lim lim]); ylim([-lim lim]); daspect([1 1 1]);
if b == 2, set(gca, 'YDir', 'reverse'); end
xlabel(sprintf('%s (mV)', xyz(a))); ylabel(sprintf('%s (mV)', xyz(b))); grid on; box on;
end

function rotation_arrows(v, a, b, q, color)
% Arrows along the QRS loop, in the direction of rotation.
for k = 3 : floor(length(q) / 6) : length(q) - 4
    quiver(v(a, q(k)), v(b, q(k)), v(a, q(k + 3)) - v(a, q(k)), v(b, q(k + 3)) - v(b, q(k)), 0, ...
        'Color', color, 'LineWidth', 1.5, 'MaxHeadSize', 2, 'HandleVisibility', 'off');
end
end
