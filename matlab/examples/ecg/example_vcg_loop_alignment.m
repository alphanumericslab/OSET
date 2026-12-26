% example_vcg_loop_alignment - Beat-to-beat VCG loop alignment: time shift,
%   rotation and scaling per beat, and the per-beat parameters as markers
%   of beat-to-beat variability.
%
% Revision History:
%   2005: First release (testVCGLoopAlignment)
%   2026: Renamed (snake_case). Python twin:
%       python/examples/ecg/example_vcg_loop_alignment.py
%   2026-12-22: The shift error vector er has one entry per searched shift;
%       indexing of Sornmo (1998), eq. 1; dual form of the aligned loops;
%       [2], [3] cited.
%   2026-12-23: The alignment is the toolbox function vcg_loop_alignment;
%       the whole record in mV, with a sliding-window baseline removal and
%       the R-peaks of the vector magnitude (peak_det_local_search) instead
%       of the local maxima of vx above 1 ADC unit; proper-rotation fit for
%       the angles; loops side by side with common axes, a close-up of the
%       loop apex, the per-beat parameters and their spectra; [4], [5] cited.
%   2026: Renamed from test_vcg_loop_alignment (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2005-2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Beat-to-beat VCG loop alignment: time shift, rotation and scaling per beat, and the per-beat parameters as markers of beat-to-beat variability
% The QRS loops of successive beats of a vectorcardiogram (VCG) are never identical. Part of the
% variability is morphologic, and part is a change of position: according to the abstract of [1],
% respiration-induced movements of the heart complicate the measurement of beat-to-beat morphologic
% variations, and the method of [1] accounts for them by scaling, rotation and time synchronization
% of the loops. Each observed segment $Y$ (3 leads by $N$ samples) is modeled as
% $Y = \alpha Q \tilde Y_R J_\tau + W$ ([1], eq. 2), where $\tilde Y_R$ is a reference loop
% augmented by $\Delta$ samples on each side, $J_\tau$ selects $N$ samples of it shifted by $\tau$
% samples ($\tau = -\Delta, \dots, \Delta$), $Q$ is a 3-by-3 orthonormal matrix, $\alpha$ a scale
% and $W$ noise. For each $\tau$, $Q = U V^T$ from the SVD $U \Sigma V^T$ of $Y (\tilde Y_R
% J_\tau)^T$ (the orthogonal Procrustes solution, [1], eqs. 12-15) and $\alpha = \mathrm{tr}((\tilde
% Y_R J_\tau)^T Q^T Y) / \|\tilde Y_R J_\tau\|_F^2$ ([1], eq. 16); the $\tau$ with the smallest
% residual $\|Y - \alpha Q \tilde Y_R J_\tau\|_F$ is kept ([1], eq. 17). The toolbox function
% `vcg_loop_alignment` implements this estimator: it cuts the windows around given centers (here,
% the R-peaks), aligns every window with the reference and returns, per beat, the aligned loop,
% $\hat\tau$, $\hat\alpha$, $\hat Q$, the residual, the rotation angle $\theta$ of $\hat Q$ and its
% angles about the X, Y and Z axes. The noise performance of the estimator is studied in [2] and [3].
%
% The aligned loops are only half of the result: the per-beat parameters $\hat\theta$, $\hat\alpha$
% and $\hat\tau$ form time series sampled once per beat. They are markers of beat-to-beat
% variability that can serve as features for classification, next to the residual morphologic
% variability that remains after the alignment ([1]). The rotation angles of the loop alignment also
% follow respiration: [4] estimates the respiratory frequency from them.
%
% Reflections: as in [1], $Q$ is only constrained to be orthonormal ($Q^T Q = I$), so it can include
% a reflection ($\det Q = -1$); [1] (Sec. V) notes that this may give erroneous 180-degree rotations
% in serial analysis. A reflection has no rotation angles, so for the angle features the example also
% fits the proper rotation ($\det Q = +1$, the correction of Kabsch [5]: the sign of the last
% singular vector is flipped when $\det(U V^T) < 0$). The alignment itself keeps the unconstrained
% estimate of [1].
%
% What to look for: the R-peaks and the cut segments on an excerpt; the loops before and after the
% alignment, side by side with the same axes, and a close-up of their far end; the standard
% deviation across beats of each lead, before and after; the per-beat parameters over the whole
% record; their spectra, with a common peak near 0.36 Hz; and an excerpt of the series with their
% respiratory-band component.
%
% References:
% [1] L. Sörnmo, "Vectorcardiographic loop alignment and morphologic beat-to-beat variability", IEEE
% Trans. Biomed. Eng., 45(12):1401-1413, 1998, doi:10.1109/10.730434.
% [2] M. Åström, E. Carro Santos, L. Sörnmo, P. Laguna, B. Wohlfart, "Vectorcardiographic loop
% alignment and the measurement of morphologic beat-to-beat variability in noisy signals", IEEE
% Trans. Biomed. Eng., 47(4):497-506, 2000, doi:10.1109/10.828149.
% [3] E. Carro, M. Åström, L. Sörnmo, B. Wohlfart, "VCG loop alignment, morphologic beat-to-beat
% variability and the presence of noise", Proc. 19th Int. Conf. IEEE/EMBS, Chicago, 1997,
% pp. 278-279.
% [4] R. Bailón, L. Sörnmo, P. Laguna, "A robust method for ECG-based estimation of the respiratory
% frequency during stress testing", IEEE Trans. Biomed. Eng., 53(7):1273-1285, 2006,
% doi:10.1109/TBME.2006.871888.
% [5] W. Kabsch, "A solution for the best rotation to relate two sets of vectors", Acta Cryst. A,
% 32(5):922-923, 1976, doi:10.1107/S0567739476001873.

clear;
close all;

%% Data and preprocessing
% Channels 13 to 15 of sample record ecg_0008 (PTB Diagnostic ECG Database) are the Frank leads vx,
% vy, vz (X toward the subject's left, Y toward the feet, Z toward the back); $f_s$ = 1000 Hz. The
% whole record (115.2 s) is used, converted from ADC units to mV with the gain and offset of the
% sample file. The baseline is removed with a sliding median of 0.75 s followed by a moving average
% of 0.9 s (`baseline_sliding_window`). In the DFT domain, narrow bands of roughly +/-0.3 Hz around
% 50 Hz and its multiples up to 450 Hz are set to zero, with their mirror bins, to remove the
% powerline frequency and its harmonics. (The legacy version of this example also set the bins below
% 0.5 Hz to zero. On this record, whose two ends do not match, that created transients at both ends,
% and the first and last beats then showed large residuals and rotations.)
rec = load('ecg_0008.mat');
fs = rec.fs; % Hz
leads = 13 : 15; % vx, vy, vz
gain = reshape(rec.adc_gain(leads), [], 1); % ADC units per mV
vcg = (double(rec.data(leads, :)) - reshape(rec.adc_zero(leads), [], 1)) ./ gain; % mV
baseline_median_win = 0.75; baseline_mean_win = 0.9; % s
vcg = vcg - baseline_sliding_window(baseline_sliding_window(vcg, round(baseline_median_win * fs), 'md'), ...
    round(baseline_mean_win * fs), 'mn');
powerline = 50; half_band = 0.3; % Hz
T = size(vcg, 2);
S = fft(vcg, [], 2);
for i = 1 : 9 % 50 Hz and its harmonics up to 450 Hz
    k = floor((i * powerline - half_band) * T / fs) : ceil((i * powerline + half_band) * T / fs);
    S(:, k) = 0;
    S(:, T - k + 2) = 0;
end
vcg = real(ifft(S, [], 2));
t = (0 : T - 1) / fs; % s
lead_names = {'vx', 'vy', 'vz'};

%% R-peaks and segments
% The R-peaks are the local maxima of the vector magnitude $\|v(t)\|$ found by
% `peak_det_local_search`, started from an expected heart rate of 1 Hz and refined in a second round
% from the median RR interval. Around each R-peak, the segment $Y$ is the QRS complex: $N$ = 100
% samples (100 ms, from 50 ms before to 49 ms after the R-peak). The shifts are searched up to
% $\Delta$ = 10 samples (10 ms) on each side, so each window spans $N + 2\Delta$ = 120 samples.
%
% *Figure: R-peaks and segments.* Five seconds of the three leads and of the vector magnitude, with
% the detected R-peaks (dots), the segments $Y$ (dark bands) and the margins of the shift search
% (light bands). Every beat is detected once, on the R wave.
hr_guess = 1.0; % Hz, expected heart rate for the first detection round
mag = sqrt(sum(vcg.^2, 1)); % mV
[~, rpeaks] = peak_det_local_search(mag, hr_guess / fs, 1, 2);
seg_len = round(0.100 * fs); % samples (100 ms, the QRS complex)
max_shift = round(0.010 * fs); % samples (10 ms)
num_beats = length(rpeaks);
rr = diff(rpeaks) / fs; % s
fprintf('%d R-peaks in %.1f s; RR from %.3f to %.3f s (mean heart rate %.3f Hz)\n', num_beats, T / fs, ...
    min(rr), max(rr), 1 / mean(rr));
excerpt = [10.0, 15.0]; % s
z = t >= excerpt(1) & t < excerpt(2);
names = [lead_names, {'|v|'}];
figure('Position', [50 50 1400 800]);
for i = 1 : 4
    ax = subplot(4, 1, i); hold(ax, 'on');
    if i < 4, y = vcg(i, :); else, y = mag; end
    rz = rpeaks(t(rpeaks) >= excerpt(1) & t(rpeaks) < excerpt(2));
    yl = [min(y(z)), max(y(z))] + [-0.05 0.05] * (max(y(z)) - min(y(z)));
    for r = rz
        s0 = r - floor(seg_len / 2);
        patch(ax, t([s0 - max_shift, s0 + seg_len + max_shift - 1]) * [1 1 0 0; 0 0 1 1], yl([1 2 2 1]), ...
            [1 0.5 0], 'FaceAlpha', 0.15, 'EdgeColor', 'none');
        patch(ax, t([s0, s0 + seg_len - 1]) * [1 1 0 0; 0 0 1 1], yl([1 2 2 1]), [1 0.5 0], ...
            'FaceAlpha', 0.4, 'EdgeColor', 'none');
    end
    plot(ax, t(z), y(z), 'k', 'LineWidth', 0.8);
    plot(ax, t(rz), y(rz), 'o', 'Color', [0.84 0.15 0.16], 'MarkerFaceColor', [0.84 0.15 0.16], 'MarkerSize', 4);
    ylim(ax, yl); xlim(ax, excerpt);
    ylabel(ax, [names{i} ' (mV)']);
    grid(ax, 'on');
    if i == 1, title(ax, 'Frank leads and vector magnitude: R-peaks (dots), segments (dark), shift margins (light)'); end
end
xlabel(ax, 'time (s)');

%% Alignment
% `vcg_loop_alignment` aligns every segment with the reference, here its default: the mean of all
% the windows. The first fit is the unconstrained estimator of [1], whose aligned loops are shown
% below. The second constrains $Q$ to a proper rotation ($\det Q = +1$, [5]) and gives the rotation
% angles. The alignment is a single pass against this fixed reference; the multipass alignment of
% [1] (the reference recomputed from the aligned loops) is not used.
%
% On this record no unconstrained $\hat Q$ is a reflection, so the two fits coincide. In the legacy
% version of this example, the segments were centered on small local maxima of vx rather than on the
% R-peaks, and 77 of its 104 unconstrained $\hat Q$ had $\det Q = -1$: the best orthonormal fit
% between dissimilar segments was a reflection. The shift is quantized to the sampling period: at
% 1 kHz, $\hat\tau$ takes only a few values, and [1] notes in its abstract that 1 kHz is too low a
% sampling rate for an accurate time synchronization.
[aligned, tau, alpha, Q, residual] = vcg_loop_alignment(vcg, rpeaks, seg_len, max_shift);
[~, tau_p, alpha_p, Q_p, residual_p, theta, euler] = vcg_loop_alignment(vcg, rpeaks, seg_len, max_shift, ...
    [], true);
valid = isfinite(tau);
reflections = sum(arrayfun(@(k) det(Q(:, :, k)), find(valid)) < 0);
reflections_proper = sum(arrayfun(@(k) det(Q_p(:, :, k)), find(valid)) < 0);
fprintf('det Q = -1: %d of %d beats (unconstrained, [1]); %d (proper rotation, [5])\n', reflections, ...
    sum(valid), reflections_proper);
fprintf(['tau from %.0f to %.0f ms; alpha from %.3f to %.3f; theta median %.2f deg ' ...
    '(from %.2f to %.2f deg)\n'], min(tau_p) / fs * 1e3, max(tau_p) / fs * 1e3, min(alpha_p), max(alpha_p), ...
    rad2deg(median(theta, 'omitnan')), rad2deg(min(theta)), rad2deg(max(theta)));

%% The loops before and after the alignment
% The segments before the alignment are the central $N$ samples of the cut windows. The aligned
% segments are each window mapped onto the reference with the inverse of its estimated
% transformation, $(1/\hat\alpha) \hat Q^T \tilde Y J_{-\hat\tau}$ (the dual form of [1], eqs. 18
% and 22). The planar projections use the frontal, transverse and sagittal planes, with Y (inferior)
% pointing down as in the clinical display. The 3-D view looks along the normal of the principal
% plane of the mean aligned loop (its third principal direction), so that the loops are seen
% face-on.
%
% *Figure: the QRS loops of all the beats, before (top) and after (bottom) the alignment.* Same
% axis limits and equal scaling in every panel (every axis spans the same range, centered on the
% loops). At this scale the bundle of loops is thin, before and after; the next figure zooms in.
rv = rpeaks(valid);
before = zeros(3, seg_len, numel(rv));
for k = 1 : numel(rv)
    s0 = rv(k) - floor(seg_len / 2);
    before(:, :, k) = vcg(:, s0 : s0 + seg_len - 1);
end
after = aligned(:, :, valid);
mean_loop = mean(after, 3);
[U, ~, ~] = svd(mean_loop);
normal = U(:, 3);
[~, im] = max(abs(normal));
normal = normal * sign(normal(im)); % sign convention: largest component > 0
both = reshape(cat(3, before, after), 3, []);
centre = (max(both, [], 2) + min(both, [], 2)) / 2; % mV, per axis
half = 0.55 * max(max(both, [], 2) - min(both, [], 2)); % mV, common half-range of every axis
planes = {'frontal', 1, 2; 'transverse', 1, 3; 'sagittal', 3, 2};
axes_names = 'XYZ';
sets = {'before alignment', before; 'after alignment', after};
figure('Position', [50 50 1800 900]);
for row = 1 : 2
    loops = sets{row, 2};
    for col = 1 : 3
        a = planes{col, 2}; b = planes{col, 3};
        ax = subplot(2, 4, 4 * (row - 1) + col);
        plot(ax, squeeze(loops(a, :, :)), squeeze(loops(b, :, :)), 'Color', [0.12 0.47 0.71 0.5], 'LineWidth', 0.4);
        xlim(ax, centre(a) + [-half half]); ylim(ax, centre(b) + [-half half]);
        axis(ax, 'square'); daspect(ax, [1 1 1]);
        if b == 2, set(ax, 'YDir', 'reverse'); end
        xlabel(ax, [axes_names(a) ' (mV)']); ylabel(ax, [axes_names(b) ' (mV)']);
        grid(ax, 'on');
        title(ax, sprintf('%s, %s plane', sets{row, 1}, planes{col, 1}));
    end
    ax = subplot(2, 4, 4 * row);
    plot3(ax, reshape(loops(1, :, :), 1, []), reshape(loops(2, :, :), 1, []), reshape(loops(3, :, :), 1, []), ...
        'Color', [0.12 0.47 0.71 0.5], 'LineWidth', 0.4);
    xlim(ax, centre(1) + [-half half]); ylim(ax, centre(2) + [-half half]); zlim(ax, centre(3) + [-half half]);
    daspect(ax, [1 1 1]);
    view(ax, normal');
    xlabel(ax, 'X (mV)'); ylabel(ax, 'Y (mV)'); zlabel(ax, 'Z (mV)');
    grid(ax, 'on');
    title(ax, sprintf('%s, 3-D, face-on', sets{row, 1}));
end

%%
% *Figure: close-up of the far end of the QRS loops, in the plane of the loop.* The loops are
% projected on the first two principal directions $u_1$, $u_2$ of the mean aligned loop (the face-on
% view of the previous figure), and only the 20 ms around the R-peak are shown, where the loop is
% the farthest from the origin. Same axis limits and equal scaling in both panels. Before the
% alignment the loops fan out, and after it they form a narrower bundle.
apex_half = round(0.010 * fs); % samples (10 ms on each side of the R-peak)
apex = floor(seg_len / 2) - apex_half + 1 : floor(seg_len / 2) + apex_half + 1; % samples of the segment
basis = U(:, 1 : 2);
for c = 1 : 2
    [~, im] = max(abs(basis(:, c)));
    basis(:, c) = basis(:, c) * sign(basis(im, c)); % largest component > 0
end
proj = cell(1, 2);
for s = 1 : 2
    loops = sets{s, 2}(:, apex, :);
    proj{s} = reshape(basis' * reshape(loops, 3, []), 2, numel(apex), []);
end
pts = [reshape(proj{1}, 2, []), reshape(proj{2}, 2, [])];
pc = (max(pts, [], 2) + min(pts, [], 2)) / 2; % mV
ph = 0.55 * max(max(pts, [], 2) - min(pts, [], 2)); % mV
figure('Position', [50 50 1400 650]);
for s = 1 : 2
    ax = subplot(1, 2, s);
    plot(ax, squeeze(proj{s}(1, :, :)), squeeze(proj{s}(2, :, :)), 'Color', [0.12 0.47 0.71 0.5], 'LineWidth', 0.6);
    xlim(ax, pc(1) + [-ph ph]); ylim(ax, pc(2) + [-ph ph]);
    axis(ax, 'square'); daspect(ax, [1 1 1]);
    xlabel(ax, 'u_1 (mV)'); ylabel(ax, 'u_2 (mV)');
    grid(ax, 'on');
    title(ax, sprintf('%s: the 20 ms around the R-peak, in the plane of the loop', sets{s, 1}));
end

%% Variability across beats, per lead
% The standard deviation across beats of each sample of the segment, before and after the alignment,
% as in Fig. 1(c) of [1]. The ratio of the mean standard deviations (after / before) is printed per
% lead; on its data, [1] reports in its abstract a reduction of the morphologic variability by a
% factor of 0.53.
%
% *Figure: standard deviation across beats, per lead.* The alignment lowers the spread most where
% the loop is large, from about 20 ms before to 25 ms after the R-peak, and most of all in vx. At both
% ends of the segment the spread is the noise floor of each lead (about 20 uV in vy), which no
% alignment can remove, and in places it rises slightly after the alignment.
sd_before = std(before, 0, 3); % mV
sd_after = std(after, 0, 3); % mV
seg_ms = ((0 : seg_len - 1) - floor(seg_len / 2)) / fs * 1e3; % ms from the R-peak
figure('Position', [50 50 1600 450]);
for i = 1 : 3
    ax = subplot(1, 3, i); hold(ax, 'on');
    plot(ax, seg_ms, sd_before(i, :), 'Color', [0.84 0.15 0.16]);
    plot(ax, seg_ms, sd_after(i, :), 'Color', [0.12 0.47 0.71]);
    title(ax, lead_names{i});
    xlabel(ax, 'time from the R-peak (ms)');
    grid(ax, 'on');
    fprintf('%s: mean SD %.1f uV before, %.1f uV after (ratio %.2f)\n', lead_names{i}, ...
        mean(sd_before(i, :)) * 1e3, mean(sd_after(i, :)) * 1e3, mean(sd_after(i, :)) / mean(sd_before(i, :)));
    if i == 1
        ylabel(ax, 'SD across beats (mV)');
        legend(ax, 'before alignment', 'after alignment');
    end
end
linkaxes(findobj(gcf, 'Type', 'axes'), 'y');

%% The per-beat parameters
% The proper-rotation fit gives, per beat, the rotation angle $\theta = \arccos((\mathrm{tr}\,Q - 1)
% / 2)$ of $\hat Q$ and its angles $\varphi_x$, $\varphi_y$, $\varphi_z$ about the X, Y and Z axes
% ($Q = R_x(\varphi_x) R_y(\varphi_y) R_z(\varphi_z)$, see the help of `vcg_loop_alignment`). It also
% gives the scale $\hat\alpha$ (unitless), the shift $\hat\tau$ (samples; here 1 sample = 1 ms) and
% the residual (mV).
%
% *Figure: the per-beat parameters over the whole record, against the beat index.* The rotation is
% small (a few degrees) and the scale stays within a few percent of 1, but neither is constant: the
% scale and the angles oscillate with a period of about three beats, and the shift is mostly 0, with
% isolated beats at +/-1 ms. These series, and their spread, are the beat-to-beat variability
% markers.
beat = 1 : num_beats;
euler_colors = [0.12 0.47 0.71; 1 0.5 0.05; 0.17 0.63 0.17];
figure('Position', [50 50 1400 1200]);
ax = subplot(5, 1, 1);
plot(ax, beat, rad2deg(theta), '.-k'); ylabel(ax, '\theta (deg)'); grid(ax, 'on');
title(ax, 'per-beat parameters of the alignment (proper rotation)');
ax = subplot(5, 1, 2); hold(ax, 'on');
for i = 1 : 3
    plot(ax, beat, rad2deg(euler(i, :)), '.-', 'Color', euler_colors(i, :));
end
ylabel(ax, 'angle (deg)'); grid(ax, 'on');
legend(ax, '\phi_x', '\phi_y', '\phi_z', 'NumColumns', 3, 'Location', 'northeast');
ax = subplot(5, 1, 3);
plot(ax, beat, alpha_p, '.-k'); ylabel(ax, '\alpha (unitless)'); grid(ax, 'on');
ax = subplot(5, 1, 4);
plot(ax, beat, tau_p / fs * 1e3, '.-k'); ylabel(ax, '\tau (ms)'); grid(ax, 'on');
ax = subplot(5, 1, 5);
plot(ax, beat, residual_p, '.-k'); ylabel(ax, 'residual (mV)'); grid(ax, 'on');
xlabel(ax, 'beat index');
linkaxes(findobj(gcf, 'Type', 'axes'), 'x');

%% A respiratory rhythm in the per-beat parameters
% The record has no respiration signal, so the respiratory rhythm is looked for in the series
% themselves. Each series, sampled at the R-peak times, is interpolated linearly on a uniform grid of
% 4 Hz, its mean is removed, and its periodogram is computed with a Hann window. The series are
% sampled once per beat, so only frequencies below half the mean heart rate (dashed line) are
% meaningful. The frequency of the largest peak of each series in the band 0.1 to 0.5 Hz is printed.
% The respiratory frequency is taken as the peak of the mean of the normalized spectra of
% $\varphi_x$, $\varphi_y$, $\varphi_z$ and $\alpha$. It is consistent with a respiratory rate, but
% without a respiration reference it is not verified on this record. The rotation angle $\theta$ is
% left out: it is a magnitude ($\theta \ge 0$), so a rotation that swings to both sides once per
% breath makes $\theta$ oscillate twice per breath. That frequency, about 0.71 Hz, is above half the
% heart rate, and the once-per-beat sampling folds it to the heart rate minus it, about 0.26 Hz.
%
% *Figure: spectra of the per-beat parameters.* Each spectrum is normalized to its maximum. The
% angles about the X and Y axes, the scale and the shift share a peak near 0.36 Hz (about 21 breaths
% per minute). $\theta$ and $\varphi_z$ peak near 0.26 Hz, and the RR series (bottom right, for
% comparison) peaks at a lower frequency.
fs_series = 4.0; % Hz, uniform grid of the interpolated series
resp_band = [0.1, 0.5]; % Hz, band searched for the respiratory peak
t_beat = t(rpeaks); % s
grid_t = t_beat(1) + (0 : floor((t_beat(end) - t_beat(1)) * fs_series)) / fs_series; % s
M = numel(grid_t);
f = (0 : floor(M / 2)) * fs_series / M; % Hz
band = f >= resp_band(1) & f <= resp_band(2);
series_names = {'theta', 'phi_x', 'phi_y', 'phi_z', 'alpha', 'tau', 'residual', 'RR'};
series = {theta, euler(1, :), euler(2, :), euler(3, :), alpha_p, tau_p, residual_p, [rr, NaN]};
% linear interpolation (NaN beats left out), held constant beyond the first and last valid beats
clamp = @(tb) min(max(grid_t, tb(1)), tb(end));
interpolated = @(x) interp1(t_beat(isfinite(x)), x(isfinite(x)), clamp(t_beat(isfinite(x))), 'linear');
hann_win = 0.5 - 0.5 * cos(2 * pi * (0 : M - 1) / (M - 1));
spectra = zeros(numel(series), numel(f));
for s = 1 : numel(series)
    u = interpolated(series{s});
    p = abs(fft((u - mean(u)) .* hann_win)).^2;
    p = p(1 : numel(f));
    spectra(s, :) = p / max(p);
end
fb = f(band);
f_peak = zeros(1, numel(series)); % Hz
for s = 1 : numel(series)
    [~, im] = max(spectra(s, band));
    f_peak(s) = fb(im);
    fprintf('%s: largest peak in %g to %g Hz at %.3f Hz\n', series_names{s}, resp_band(1), resp_band(2), f_peak(s));
end
mean_spectrum = mean(spectra(2 : 5, :), 1); % phi_x, phi_y, phi_z, alpha
[~, im] = max(mean_spectrum(band));
f_resp = fb(im); % Hz
fprintf('respiratory frequency (mean spectrum of phi_x, phi_y, phi_z and alpha): %.3f Hz (%.1f per minute)\n', ...
    f_resp, 60 * f_resp);
figure('Position', [50 50 1400 1000]);
for s = 1 : numel(series)
    ax = subplot(4, 2, 2 * mod(s - 1, 4) + 1 + floor((s - 1) / 4)); hold(ax, 'on');
    patch(ax, resp_band([1 2 2 1]), [0 0 1.05 1.05], [0.17 0.63 0.17], 'FaceAlpha', 0.1, 'EdgeColor', 'none');
    plot(ax, f, spectra(s, :), 'k', 'LineWidth', 1);
    xline(ax, f_resp, 'Color', [0.84 0.15 0.16], 'LineWidth', 1);
    xline(ax, 0.5 / mean(rr), '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1);
    xlim(ax, [0 0.7]); ylim(ax, [-0.05 1.05]);
    ylabel(ax, [series_names{s} ' (normalized)'], 'Interpreter', 'none');
    grid(ax, 'on');
    if s == 1, title(ax, 'band searched (green), respiratory peak (red), half the mean heart rate (dashed)'); end
    if s == 4 || s == 8, xlabel(ax, 'frequency (Hz)'); end
end

%% The respiratory component of the series
% On a 30 s excerpt, the series against time, with their respiratory-band component: the
% interpolated series band-passed in the DFT domain to the respiratory frequency +/- 0.05 Hz, added
% to the mean of the series.
%
% *Figure: 30 s of the per-beat parameters (dots) and their respiratory component (line).* The scale
% and the angle about the X axis follow their respiratory component closely, with about one cycle
% every three beats. The angles about the Y and Z axes follow it less, and the shift, quantized to
% 1 ms, only loosely.
resp_half_band = 0.05; % Hz
zoom = [0.0, 30.0]; % s
fk = min(0 : M - 1, M - (0 : M - 1)) * fs_series / M; % |DFT frequencies| (Hz)
zb = t_beat >= zoom(1) & t_beat <= zoom(2);
zg = grid_t >= zoom(1) & grid_t <= zoom(2);
panels = {'angle (deg)', {rad2deg(euler(1, :)), rad2deg(euler(2, :)), rad2deg(euler(3, :))}, euler_colors; ...
    '\alpha (unitless)', {alpha_p}, [0 0 0]; ...
    '\tau (ms)', {tau_p / fs * 1e3}, [0 0 0]};
figure('Position', [50 50 1400 800]);
for p = 1 : 3
    ax = subplot(3, 1, p); hold(ax, 'on');
    xs = panels{p, 2}; colors = panels{p, 3};
    h = gobjects(1, numel(xs));
    for i = 1 : numel(xs)
        x = xs{i};
        u = interpolated(x);
        Uf = fft(u - mean(u));
        Uf(abs(fk - f_resp) > resp_half_band) = 0;
        comp = real(ifft(Uf)) + mean(u);
        h(i) = plot(ax, t_beat(zb), x(zb), 'o', 'Color', colors(i, :), 'MarkerFaceColor', colors(i, :), 'MarkerSize', 4);
        plot(ax, grid_t(zg), comp(zg), 'Color', colors(i, :), 'LineWidth', 1.2);
    end
    ylabel(ax, panels{p, 1});
    grid(ax, 'on');
    if numel(xs) == 3
        legend(ax, h, '\phi_x', '\phi_y', '\phi_z', 'NumColumns', 3, 'Location', 'northeast');
        title(ax, sprintf('per-beat parameters (dots) and their component at %.3f +/- %g Hz (line)', f_resp, resp_half_band));
    end
end
xlabel(ax, 'time (s)');
linkaxes(findobj(gcf, 'Type', 'axes'), 'x');

%% Things to try
% A single beat as the reference instead of the average, or the multipass alignment of [1]
% (Sec. II-B); the legacy segmentation (peaks of vx above 1 ADC unit, 70-sample segments), to see
% the reflections of the unconstrained fit appear and the proper-rotation fit avoid them; the P or T
% loops instead of the QRS loop (another `seg_len` and other centers); a record upsampled before the
% alignment, to refine the quantized shift; the per-beat series of another record (ecg_0009 is
% another record of the same subject), as features to compare.
