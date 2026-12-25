% example_vcg_features - Vectorcardiographic (VCG) features of a 12-lead ECG,
%   and the T-wave alternans index.
%
% Revision History:
%   2026: First release. Python twin:
%       python/examples/ecg/example_vcg_features.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Vectorcardiographic (VCG) features of a 12-lead ECG, and the T-wave alternans index
% The vectorcardiogram is the heart's electrical activity seen as one vector in 3-D (the Frank leads X: left,
% Y: inferior, Z: posterior), reconstructed here from the 12 leads by the Kors regression matrix (Kors et al.,
% "Reconstruction of the Frank vectorcardiogram from standard electrocardiographic leads: diagnostic comparison of
% different methods", Eur Heart J 1990;11:1083-1092, doi:10.1093/oxfordjournals.eurheartj.a059647). During the
% QRS complex and the T wave, the tip of the vector draws a loop; its features are the largest vector (its
% magnitude in uV and its angle in a plane), the mean vector, the speed of the tip (spatial velocity, uV/s),
% the vector at any time (interpolated between samples) and the sense of rotation of the loop in a plane
% (the rotation index, -100 to 100 %: +-100 when the whole loop turns one way, positive counterclockwise).
%
% T-wave alternans is a beat-to-beat ABAB alternation of the T-wave amplitude, a marker of arrhythmic risk;
% t_wave_alternans_index measures it per lead from the per-beat points of a delineation: half the difference
% (uV) between the mean T-wave amplitudes (over the T window) of the even and the odd beats, and the share of
% successive differences whose sign alternates. It is the time-domain, even/odd-beat view of microvolt T-wave
% alternans of the consensus guideline (Verrier et al., J Am Coll Cardiol 2011;58:1309-1324,
% doi:10.1016/j.jacc.2011.06.029).
%
% The record is the PTB-XL 12-lead ECG ecg_0006 (10 s, 500 Hz; ADC counts at 1000 per mV, that is uV); its median
% beat and fiducial points come from ecg_delineate_12lead. A synthetic ECG with an imposed alternans of +-40 uV
% checks the alternans index.
%
% What to look for: the QRS loop is larger and faster than the T loop, the direction arrows of each loop agree with
% its rotation index, and the alternans of the record is far below that of the synthetic ECG. Try another plane in
% vcg_rotation_index, or another alternans amplitude in the synthetic signal.

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% Median beat and VCG
% The 12-lead delineation gives the median beat of every lead and its points (sample indexes in the beat,
% 0-based in Python, 1-based in MATLAB); the Kors matrix turns the median beat into the X, Y, Z leads (uV). The
% vector is measured against the isoelectric level: the mean of each lead over the PR segment (P offset to QRS
% onset) is subtracted, so that the vector is zero when the heart is electrically at rest. Without it the loops
% would start away from the origin and the magnitude would carry an offset of about 50 uV outside the waves.
LEADS = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
rec = load('ecg_0006.mat');
fs = rec.fs; % Hz
d = ecg_delineate_12lead(rec.data, fs, LEADS); % data in uV
avg = d.avg_beat;
center = d.avg_center;
g = d.own_points;
vcg_raw = vcg_construction(avg, LEADS, method='kors'); % 3 x samples: X, Y, Z (uV)
qon = g.QRSon; qoff = g.QRSoff; ton = g.Ton; toff = g.Toff;
pr_level = mean(vcg_raw(:, g.Poff:qon), 2); % uV: isoelectric level of X, Y, Z (PR segment)
vcg = vcg_raw - pr_level;
fprintf('QRS %g-%g, T %g-%g (samples of the median beat); PR level (X, Y, Z): %s uV\n', qon, qoff, ton, toff, ...
    strtrim(sprintf('%.0f ', pr_level)));

%% Loop features
% For the QRS and T loops: the largest vector (magnitude in uV, sample index, frontal angle in degrees), the
% frontal angle of the mean vector and the mean spatial velocity (mV/s); then the vector 30 % of the way
% through the QRS (a fractional sample, interpolated) and the rotation index (%) of the QRS loop in each plane.
%
% The first figure draws the QRS and T loops in the three planes, with their largest vectors as thick arrows from
% the origin. A dot marks every 4 ms of the loop, a small arrow every 8 ms its direction, and a square its first
% sample: far-apart dots mean a fast tip. The Y and Z axes point down (inferior, posterior), as in the usual VCG
% displays. The rotation index is computed in the plane's own axes (first axis to the right, second axis up), so
% on these flipped panels a positive (counterclockwise) index is drawn clockwise. What to look for: the QRS loop
% is more than twice as large as the T loop (715 and 316 uV); in the frontal plane both point to the left and down
% (inferior), their largest vectors within 20 deg of each other (29 and 46 deg, a normal ECG); in the horizontal
% and sagittal planes the QRS loop is a wide loop traced in one
% direction (index about +-100 %), while the frontal QRS loop is narrow and crosses itself (a smaller index).
waves = {'QRS', qon, qoff; 'T', ton, toff};
for w = 1:2
    a = waves{w, 2};
    b = waves{w, 3};
    [k, v] = vcg_max_vector(vcg, a, b);
    m = vcg_mean_vector(vcg, a, b);
    fprintf('%s: max vector %.0f uV at sample %g, frontal angle %.0f deg; mean vector angle %.0f deg; mean spatial velocity %.1f mV/s\n', ...
        waves{w, 1}, vcg_magnitude(v), k, vcg_plane_angle(v), vcg_plane_angle(m), vcg_mean_spatial_velocity(vcg, fs, a, b) / 1000);
end
frac = 0.3; % fraction of the QRS duration
t30 = qon + frac * (qoff - qon);
fprintf('vector 30%% into the QRS (sample %.1f): %s uV (X, Y, Z)\n', t30, strtrim(sprintf('%.0f ', vcg_at(vcg, t30))));
for plane = {'frontal', 'horizontal', 'sagittal'}
    fprintf('QRS loop rotation index, %s: %.2f %%\n', plane{1}, vcg_rotation_index(vcg, qon, qoff, plane=plane{1}));
end

loops = {'QRS', qon, qoff, line_colors(1, :); 'T', ton, toff, line_colors(2, :)};
axis_name = {'X, left', 'Y, inferior', 'Z, posterior'};
planes = {1, 2, 'frontal'; 1, 3, 'horizontal'; 3, 2, 'sagittal'};
figure('Position', [100 100 1500 540]);
tl = tiledlayout(1, 3, 'TileSpacing', 'compact');
for p = 1:3
    nexttile;
    hold on
    i = planes{p, 1};
    j = planes{p, 2};
    h = gobjects(1, 2);
    for w = 1:2
        a = loops{w, 2};
        b = loops{w, 3};
        col = loops{w, 4};
        [~, v] = vcg_max_vector(vcg, a, b);
        seg = vcg(:, a:b);
        h(w) = plot(seg(i, :), seg(j, :), 'Color', col, 'LineWidth', 1.2);
        plot(seg(i, 1:2:end), seg(j, 1:2:end), '.', 'Color', col, 'MarkerSize', 8); % every 4 ms (2 samples)
        plot(seg(i, 1), seg(j, 1), 's', 'Color', col, 'MarkerSize', 7); % first sample
        m = 1:4:size(seg, 2) - 1; % direction every 8 ms
        quiver(seg(i, m), seg(j, m), seg(i, m + 1) - seg(i, m), seg(j, m + 1) - seg(j, m), 0, 'Color', col, ...
            'MaxHeadSize', 2, 'LineWidth', 1);
        quiver(0, 0, v(i), v(j), 0, 'Color', col, 'LineWidth', 2.5, 'MaxHeadSize', 0.2);
    end
    plot(0, 0, 'k+', 'MarkerSize', 10);
    ri = vcg_rotation_index(vcg, qon, qoff, plane=planes{p, 3});
    title(sprintf('%s plane: QRS rotation index %+.0f %%', planes{p, 3}, ri), 'FontSize', 11, 'FontWeight', 'normal');
    xlabel([axis_name{i}, ' (uV)']);
    ylabel([axis_name{j}, ' (uV)']);
    axis equal
    set(gca, 'YDir', 'reverse');
    grid on
    if p == 1
        legend(h, 'QRS loop', 'T loop', 'Location', 'northwest');
    end
end
title(tl, ['QRS and T loops (dots every 4 ms, arrows: direction; thick arrows: largest vectors; ', ...
    'squares: first sample)']);

%%
% The QRS loop starts near the origin (square), leaves it slowly (close dots: the initial forces are small), sweeps
% fast around its largest vector (far-apart dots) and comes back slowly; the T loop is small, slow (dense dots) and
% narrow, and points in nearly the same direction as the QRS loop in the frontal plane.
%
% The second figure follows the vector in time: its magnitude (uV, against the PR level, which is shaded) and the
% speed of its tip (mV/s). What to look for: both are large during the QRS and small during the slow T wave; the
% magnitude is near zero in the PR segment, shows the P wave (about 140 uV) before it, and stays at 20 to 60 uV in
% the ST segment and after the T wave: the residual noise of the three leads and small ST and baseline offsets (a
% vector length is never negative, so noise does not average to zero in it).
speed = vcg_spatial_velocity(vcg, fs); % uV/s
tb = ((1:size(avg, 2)) - center) / fs * 1000; % ms from the R peak
figure('Position', [100 100 1400 550]);
curves = {vcg_magnitude(vcg), 'magnitude (uV)'; speed / 1000, 'spatial velocity (mV/s)'};
for p = 1:2
    subplot(2, 1, p);
    hold on
    y = curves{p, 1};
    yl = [min(y), max(y)] + [-0.05, 0.05] * (max(y) - min(y)); % the curve with a 5 % margin
    h = gobjects(1, 3);
    for w = 1:2
        x0 = (loops{w, 2} - center) / fs * 1000;
        x1 = (loops{w, 3} - center) / fs * 1000;
        h(w) = patch([x0 x1 x1 x0], yl([1 1 2 2]), loops{w, 4}, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    end
    x0 = (g.Poff - center) / fs * 1000;
    x1 = (qon - center) / fs * 1000;
    h(3) = patch([x0 x1 x1 x0], yl([1 1 2 2]), [0.6 0.6 0.6], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
    plot(tb, y, 'k');
    ylim(yl);
    xlim([-300 500]);
    ylabel(curves{p, 2});
    grid on
    if p == 1
        title('The heart vector in time: large and fast during the QRS, smaller and slow during the T wave');
        legend(h, 'QRS', 'T', 'PR segment (reference)', 'Location', 'northeast');
    else
        xlabel('ms from the R peak');
    end
end

%% T-wave alternans
% On the record, from the per-beat QRS onsets, T onsets and offsets of the delineation (at least 4 dominant
% beats, enough for two A and two B beats); then on a synthetic ECG of 12 beats (Gaussian R waves of
% 1000 uV and T waves of 300 +- 40 uV alternating, 400 samples per beat at 500 Hz). The index averages the
% T window, so the +-40 uV alternation of the T peaks gives a smaller amplitude (about 16 uV), with a share of
% 1 (every successive difference alternates); on the record, the amplitudes per lead are a few uV.
%
% The figure shows, left, the A (even) and B (odd) beats of the synthetic ECG overlaid on their R peaks, with the
% T window of the index shaded, and, right, the alternans amplitude of every lead of the record against that of
% the synthetic ECG. What to look for: the A and B T waves differ by 80 uV at their peak but by much less on
% average over the window; every lead of the record stays well below the synthetic value (no alternans).
bp = d.beat_points;
min_beats = 4; % two ABAB pairs
[amp, share, n_beats] = t_wave_alternans_index(d.ecg_filtered, fs, bp.QRSon, bp.Ton, bp.Toff, ...
    usable=d.dominant, min_beats=min_beats);
fprintf('record: alternans amplitude (uV) %s ; beats %d\n', strtrim(sprintf('%.1f ', amp)), n_beats);
n_b = 12; rr = 400; fs_s = 500; % beats, samples per beat, Hz
n = 0:(n_b * rr + 200 - 1); % 0-based sample times of the synthetic signal
xs = zeros(1, numel(n));
for k = 0:n_b - 1
    r0 = 100 + k * rr;
    xs = xs + 1000 * exp(-0.5 * ((n - r0) / 4).^2) + (300 + 40 * (2 * mod(k, 2) - 1)) * exp(-0.5 * ((n - r0 - 150) / 25).^2);
end
starts = 100 + (0:n_b - 1) * rr + 1; % R peaks (1-based)
[amp_s, share_s] = t_wave_alternans_index(xs, fs_s, starts - 20, starts + 80, starts + 230);
fprintf('synthetic ABAB T waves (300 +- 40 uV): amplitude %.1f uV, share %.2f\n', amp_s(1), share_s(1));
figure('Position', [100 100 1400 450]);
tl = tiledlayout(1, 5, 'TileSpacing', 'compact');
nexttile([1 2]);
hold on
lag = -50:299; % samples from the R peak
hs = patch(1000 * [80 230 230 80] / fs_s, [-50 -50 450 450], [0.85 0.85 0.85], 'EdgeColor', 'none');
hab = gobjects(1, 2);
for k = 0:n_b - 1
    col = line_colors(1 + 3 * mod(k, 2), :); % A (even): blue, B (odd): red
    hk = plot(1000 * lag / fs_s, xs(starts(k + 1) + lag), 'Color', col);
    if k < 2
        hab(k + 1) = hk;
    end
end
ylim([-50 450]);
xlabel('ms from the R peak');
ylabel('synthetic ECG (uV)');
title('Synthetic ABAB: T peaks alternate by +-40 uV (R peaks clipped)', 'FontWeight', 'normal');
legend([hab, hs], {'A beats (even)', 'B beats (odd)', 'T window of the index'}, 'Location', 'northeast');
grid on
nexttile([1 3]);
hold on
hb = bar(1:numel(LEADS), amp(:), 'FaceColor', [0.4 0.4 0.4]);
hl = yline(amp_s(1), '--', 'Color', line_colors(4, :), 'LineWidth', 1.2);
xticks(1:numel(LEADS));
xticklabels(LEADS);
ylabel('alternans amplitude (uV)');
title(sprintf('Record ecg_0006 (%d beats): every lead far below the synthetic alternans', n_beats), ...
    'Interpreter', 'none', 'FontWeight', 'normal');
legend([hb, hl], {'record, per lead', sprintf('synthetic ABAB (%.1f uV)', amp_s(1))}, 'Location', 'northwest');
grid on

%%
% The record's amplitudes (0.2 to 7.6 uV) are those of noise and beat-to-beat variability over ten beats; the index
% gives only the amplitudes and the alternation shares, and the decision (limits, number of beats) is the
% caller's.
