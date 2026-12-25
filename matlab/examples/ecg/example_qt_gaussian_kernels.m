% example_qt_gaussian_kernels - QT intervals from Gaussian kernels: the kernel fit, the segments of interest, the estimator and the QT/RR prior.
%
% Fits one Gaussian kernel to a T wave (gaus_fit, gaus_grad), runs
% qt_estimator_sum_of_gaussians against the expert annotations of sample
% record ecg_0005 beat by beat, shows the fitted kernels of one beat
% (qt_params_gaus_fit_cl) and a sweep of beta, the segment-of-interest
% finders ecg_waves_soi_rrt and ecg_waves_soi_crr and the bounded fits of
% qt_params_gaus_fit on the PTB record ecg_0010, and computes the QT/RR prior
% of the long-record LSIM delineator (compute_qt_rr_prior,
% hr_smoother_conditional_z_score).
%
% Revision History:
%   2026: First release. Python twin: python/examples/ecg/example_qt_gaussian_kernels.py
%   2026: Beat-by-beat comparison with the experts, the kernels of one beat per lead, a beta sweep, the
%       bounded kernels on ecg_0010 (R-peaks by peak_det_likelihood), the expert QT on the prior figure
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Overview
% The QT interval, from the onset of the Q wave to the end of the T wave, measures the duration of ventricular
% depolarization and repolarization; its prolongation is a marker of the risk of ventricular arrhythmias. The
% model-based approach of OSET (Fattahi and Sameni, "Cramer-Rao lower bounds of model-based electrocardiogram
% parameter estimation", IEEE Trans. Signal Process., 2022) fits a Gaussian kernel to the Q and to the T wave of each
% beat, inside segments of interest (SOI) relative to the R-peak, and defines the Q onset and the T offset as the
% kernel center -/+ beta kernel widths (beta = 3).
%
% This example shows the pieces of that chain that the other QT example (example_qt_interval_gaussian_fit) does not:
%
% 1. one Gaussian kernel fitted to one T wave (`gaus_fit`, with the analytic Jacobian of `gaus_grad`);
% 2. the whole estimator, `qt_estimator_sum_of_gaussians`, compared beat by beat with the expert annotations of
%    sample record ecg_0005 (QT Database, 250 Hz, mV);
% 3. the fitted Q and T kernels of one beat of each lead (`qt_params_gaus_fit_cl`), which show where the estimator
%    goes wrong, and a sweep of beta;
% 4. two of the segment-of-interest finders, `ecg_waves_soi_rrt` (RR fractions and fixed durations) and
%    `ecg_waves_soi_crr` (the Q segment bounded by its zero crossings), on lead II of the PTB record ecg_0010
%    (1 kHz), and the per-beat fits of raw segments with bounds (`qt_params_gaus_fit`);
% 5. the QT/RR prior of the long-record LSIM delineator (`compute_qt_rr_prior`), with the smoothed RR intervals of
%    `hr_smoother_conditional_z_score`.
%
% What to look for: the fitted T kernel on the T wave; the QT of both leads against the expert QT, too long in lead
% 1 and scattered in lead 2, and the kernels that explain it (no Q wave in lead 1, diverged unbounded fits in lead
% 2); the QT errors as beta changes; the segments of interest of both finders and the bounded kernels; the QT/RR
% prior of the clean beats. The model is only as good as the match between one Gaussian and the wave in its
% segment: a lead without a Q wave, or a flat, biphasic T wave, gives biased or diverged boundaries. What to try:
% other segments of interest; widen the bounds of `qt_params_gaus_fit`.
%
% Reference: D. Fattahi and R. Sameni, IEEE Trans. Signal Process. 2022;70:3181-3192,
% doi:10.1109/TSP.2022.3182113.
%
% The MATLAB version fits with lsqnonlin and the Python version with SciPy's least_squares (both trust-region
% reflective, with the same Jacobian): the single fits agree to 0.1 ms, but on noisy beats the solvers can stop at
% different solutions (including widths of opposite signs), so the medians of the estimator differ by a few ms and
% those of the beta sweep by 10 to 25 ms (see docs/language_gaps.csv).

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% One Gaussian kernel on one T wave
% Lead 1 of sample record ecg_0005 (mV), its baseline removed by a zero-phase lowpass filter at 0.5 Hz (below the
% heart rate). The first annotated T wave, from its expert onset to its expert offset, minus the straight line
% between its end points (the local baseline), is fitted by one kernel g(t) = a exp(-(t - c)^2 / (2 b^2)); the
% initial width is 40 ms, a typical T-wave width, and the initial amplitude and center are those of the largest
% sample. `gaus_grad` is the Jacobian of the kernel with respect to (a, b, c): one row per parameter, one column per
% sample. The figure shows the fit and the boundary it defines: the T end is the kernel center + 3 widths, compared
% with the expert T end (the last sample of the segment).
rec = load('ecg_0005.mat');
fs = rec.fs;
x = rec.data(1, :) - lp_filter_zero_phase(rec.data(1, :), 0.5 / fs);
r = rec.ann_r(1);              % the first annotated R-peak (1-based)
t_on = rec.ann_t_on(1) - r;    % expert T wave, samples from the R-peak
t_off = rec.ann_t_off(1) - r;
k = t_on : t_off;
tk = k / fs;                   % s from the R-peak
seg = x(r + k) - linspace(x(r + t_on), x(r + t_off), numel(k)); % local baseline removed
[~, i_max] = max(abs(seg));
width0 = 0.04;                 % s, a typical T-wave width
p = gaus_fit(tk, seg, [seg(i_max), width0, tk(i_max)], [], []);
fprintf('T kernel: amplitude %.4f mV, width %.1f ms, center %.1f ms after the R-peak\n', p(1), 1000 * p(2), 1000 * p(3));
jac = gaus_grad(tk, p);
fprintf('Jacobian: %d parameters x %d samples\n', size(jac, 1), size(jac, 2));
beta = 3; % kernel widths from the center to the wave boundary (Fattahi and Sameni, 2022)
figure('Units', 'inches', 'Position', [1 1 10 4]);
colororder(gcf, line_colors);
plot(1000 * tk, seg, 'k'); hold on; plot(1000 * tk, gaus_val(tk, p), 'r');
xline(1000 * p(3), 'r:'); xline(1000 * (p(3) + beta * p(2)), 'r--'); xline(1000 * tk(end), 'k--');
xlabel('ms after the R-peak'); ylabel('mV');
legend('T wave (local baseline removed)', 'Gaussian kernel', 'kernel center', 'T end = center + 3 widths', ...
    'expert T end', 'Location', 'southeast');
title('One Gaussian kernel fits the first T wave of ecg\_0005 and defines its end');

%% The estimator against the expert annotations
% `qt_estimator_sum_of_gaussians` removes the baseline (a 750 ms median filter, then a 900 ms moving
% average), detects the R-peaks and fits one Q and one T kernel to every beat of both leads (maximum
% likelihood only: BayesianEstimation false, to keep the example fast). The Q segment is 80 to 20 ms before
% the R-peak and the T segment 100 to 500 ms after it; the Q kernel is fitted after the isoelectric level
% (the mean of the 40 ms before the Q segment) is subtracted, the T kernel after the ST level (the mean of
% 40 to 100 ms after the R-peak). The segment of the record starts 5 s before the first annotated beat and
% lasts 60 s (about 80 beats); the 30 annotated beats are matched to the nearest detected R-peak. The Q
% onset (compared with the expert QRS onset) and the T offset are in ms relative to the R-peak.
%
% The estimator cleans each of its outputs on its own: a QT outside 0.2 to 0.6 s is NaN, Q boundaries
% earlier than 150 ms before the R-peak are NaN, T boundaries later than 400 ms after it are NaN. A beat can
% therefore keep its QT while its T offset is removed: in lead 1 every T offset falls after 400 ms and is
% removed, but the QTs stay. The table counts the finite estimates of the 30 annotated beats.
%
% What to look for in the figure: the QT of every annotated beat against the expert QT of the same beat.
% Lead 1 is about 100 ms too long on every beat, a steady bias; lead 2 is mostly too short, scattered, and
% has gaps (QTs outside 0.2 to 0.6 s). The next two sections show why.
n0 = min(rec.ann_r) - round(5 * fs); % 5 s before the first annotated beat
seg60 = rec.data(:, n0 + 1 : n0 + round(60 * fs));
fid = qt_estimator_sum_of_gaussians(seg60, fs, struct('BayesianEstimation', false));
r_ann = rec.ann_r(:)' - n0; % annotated R-peaks, 1-based in the segment
exp_q = 1000 * (rec.ann_qrs_on(:)' - rec.ann_r(:)') / fs; % ms from the R-peak
exp_t = 1000 * (rec.ann_t_off(:)' - rec.ann_r(:)') / fs;
exp_qt = exp_t - exp_q;
match = cell(1, 2);
for ch = 1 : 2
    [~, match{ch}] = min(abs(fid.R_peaks{ch}(:) - r_ann), [], 1);
end
fprintf('%-26s %14s %14s %8s\n', '(ms, 30 annotated beats)', 'lead 1', 'lead 2', 'expert');
names = {'Q onset', 'T offset', 'QT'}; keys = {'Q_onsets_ML', 'T_offsets_ML', 'QT_ML'}; refs = {exp_q, exp_t, exp_qt};
for i = 1 : 3
    cells = cell(1, 2);
    for ch = 1 : 2
        e = 1000 * fid.(keys{i}){ch}(match{ch});
        cells{ch} = sprintf('%6.0f (%2d ok)', median(e, 'omitnan'), nnz(isfinite(e)));
    end
    fprintf('%-26s %14s %14s %8.0f\n', [names{i} ' (median)'], cells{1}, cells{2}, median(refs{i}));
end
beat_no = 1 : numel(r_ann);
figure('Units', 'inches', 'Position', [1 1 14 4]); hold on;
colororder(gcf, line_colors);
for ch = 1 : 2
    plot(beat_no, 1000 * fid.QT_ML{ch}(match{ch}), 'o-', 'MarkerSize', 5, 'MarkerFaceColor', line_colors(ch, :));
end
plot(beat_no, exp_qt, 'k--s', 'MarkerSize', 4, 'MarkerFaceColor', 'k');
xlabel('annotated beat'); ylabel('QT (ms)'); xlim([0.5, numel(r_ann) + 0.5]); grid on
legend('lead 1 (estimator)', 'lead 2 (estimator)', 'expert QT', 'Location', 'eastoutside');
title('QT of every annotated beat (ML fits, beta = 3): lead 1 steadily too long, lead 2 scattered');

% Gaps in lead 2 are beats whose QT fell outside 0.2 to 0.6 s.
%
%% Inside one beat: the kernels behind the boundaries
% The same fits, made visible: `qt_params_gaus_fit_cl` (the fit inside the estimator) on the
% baseline-removed segment, at the R-peaks the estimator detected, returns the kernel parameters of every
% beat. The figure shows annotated beat 3 of each lead, the Q and T kernels (each added back to the level it
% was fitted from), the derived Q onset and T offset (kernel center -/+ 3 widths, red dashed) and the expert
% QRS onset and T offset (black dashed).
%
% What to look for: in lead 1 the Q wave is tiny; the Q kernel fits a shallow dip before the R wave, and its
% onset, 3 widths before its center, falls about 60 ms before the expert QRS onset. The inverted T
% wave is fitted well, but center + 3 widths ends after the expert T end. In lead 2 the fits of the low,
% biphasic T wave and of the Q segment are ill-posed: the fits are unbounded (see the help of
% `qt_params_gaus_fit`), and on many beats a kernel drifts outside its segment, with an absurd amplitude.
win_med = round(0.75 * fs); win_mean = round(0.9 * fs); % samples, the estimator's baseline windows
y60 = seg60 - baseline_sliding_window(baseline_sliding_window(seg60, win_med, 'md'), win_mean, 'mn');
soi_est = struct('q', [-0.08, -0.02], 't', [0.1, 0.5]); % s, the estimator's segments of interest
fits = cell(1, 2);
for ch = 1 : 2
    fits{ch} = qt_params_gaus_fit_cl(y60(ch, :), fs, fid.R_peaks{ch}, [], soi_est, [], [], beta);
end
show_beat = 3; % annotated beat 3
figure('Units', 'inches', 'Position', [1 1 14 4.5]);
for ch = 1 : 2
    subplot(1, 2, ch); hold on
    g = fits{ch};
    i = match{ch}(show_beat);
    rk = fid.R_peaks{ch}(i);
    tw = round(-0.3 * fs) : round(0.6 * fs); % samples from the R-peak
    hh = plot(1000 * tw / fs, y60(ch, rk + tw), 'k', 'LineWidth', 1);
    q_on = floor(soi_est.q(1) * fs);
    lev_q = mean(y60(ch, rk + (q_on - floor(0.04 * fs) : q_on))); % isoelectric level
    lev_t = mean(y60(ch, rk + (floor(0.04 * fs) : floor(0.1 * fs)))); % ST level
    tq = soi_est.q(1) : 1 / fs : soi_est.q(2) + 0.5 / fs;
    tt = soi_est.t(1) : 1 / fs : soi_est.t(2) + 0.5 / fs;
    hh(2) = plot(1000 * tq, lev_q + gaus_val(tq, g.q(:, i)), 'Color', line_colors(1, :), 'LineWidth', 2);
    hh(3) = plot(1000 * tt, lev_t + gaus_val(tt, g.t(:, i)), 'Color', line_colors(2, :), 'LineWidth', 2);
    q_est = 1000 * (g.q(3, i) - beta * g.q(2, i));
    t_est = 1000 * (g.t(3, i) + beta * g.t(2, i));
    for v = [q_est, t_est]
        if v >= -300 && v <= 600
            hh(4) = xline(v, 'r--');
        end
    end
    hh(5) = xline(exp_q(show_beat), 'k--'); xline(exp_t(show_beat), 'k--');
    w = y60(ch, rk + tw); lo = min(w); hi = max(w);
    ylim([lo - 0.15 * (hi - lo), hi + 0.15 * (hi - lo)]);
    xlabel('ms from the R-peak'); ylabel(sprintf('lead %d (mV)', ch)); grid on
    title(sprintf('Lead %d, annotated beat %d: kernel Q onset %.0f ms, T offset %.0f ms', ch, show_beat, q_est, t_est));
end
legend(hh, 'ECG (baseline removed)', 'Q kernel', 'T kernel', 'Q onset / T offset (kernels)', ...
    'expert QRS onset / T offset', 'Location', 'eastoutside');
for ch = 1 : 2
    a = abs(fits{ch}.q(1, match{ch}));
    fprintf('lead %d: %d of 30 Q kernels with |amplitude| > 10 mV (diverged fits)\n', ch, nnz(a > 10));
end

% The expert marks are those of the annotated beat; the kernel boundaries lie off the plotted window when
% the fit diverged.
%
%% How many widths? A sweep of beta
% The boundary factor beta only moves the boundaries of the fitted kernels (onset = center - beta widths,
% offset = center + beta widths), so the fits above give the QT of every beta. The figure shows the median
% error (estimate - expert) of the Q onset, the T offset and the QT of the 30 annotated beats, for beta =
% 2, 2.5 and 3 (QTs outside 0.2 to 0.6 s left out, as in the estimator).
%
% What to look for: in lead 1, beta = 2 puts the T offset within 10 ms of the expert, but the Q onset stays
% about 40 ms early because there is no Q wave to fit; a smaller beta shortens the QT. In lead 2 no beta
% fixes diverged fits. The 3-width rule holds 99.7 % of a Gaussian's mass, not the point where a cardiologist
% sees the wave end; the right factor depends on the lead and the wave shape. The kernel depends on its width
% only through the width squared, so a fit can return a negative width, which swaps the onset and the offset
% of that wave (see the help of `qt_params_gaus_fit`); Python and MATLAB can land on opposite signs for the
% same beat, so these medians differ by 10 to 25 ms between the two languages.
betas = [2.0, 2.5, 3.0];
err = zeros(2, 3, numel(betas)); % lead x (Q onset, T offset, QT) x beta, ms
for ch = 1 : 2
    g = fits{ch};
    i = match{ch};
    for kb = 1 : numel(betas)
        b = betas(kb);
        qon = 1000 * (g.q(3, i) - b * g.q(2, i));
        toff = 1000 * (g.t(3, i) + b * g.t(2, i));
        qt_b = toff - qon;
        ok = qt_b > 200 & qt_b < 600; % ms, the estimator's QT range
        err(ch, :, kb) = [median(qon - exp_q), median(toff - exp_t), median(qt_b(ok) - exp_qt(ok))];
    end
end
figure('Units', 'inches', 'Position', [1 1 12 4.2]);
mk = {'o', 's', 'd'};
for ch = 1 : 2
    ax(ch) = subplot(1, 2, ch); hold on %#ok<SAGROW>
    for kk = 1 : 3
        plot(betas, squeeze(err(ch, kk, :)), ['-' mk{kk}], 'Color', line_colors(kk, :), 'MarkerFaceColor', line_colors(kk, :));
    end
    yline(0, 'k');
    xticks(betas); xlabel('beta (kernel widths)'); grid on
    title(sprintf('Lead %d: median error against the expert', ch));
end
linkaxes(ax, 'y');
ylabel(ax(1), 'estimate - expert (ms)');
legend(ax(2), 'Q onset', 'T offset', 'QT', 'Location', 'eastoutside');
for ch = 1 : 2
    fprintf('lead %d: QT error %.0f ms (beta 2), %.0f ms (beta 2.5), %.0f ms (beta 3)\n', ch, squeeze(err(ch, 3, :)));
end

%% Segments of interest and bounded fits of raw segments
% Lead II of the PTB record ecg_0010 (1 kHz), 10 s from 10 s on, in mV (the ADC zero subtracted and divided by the
% ADC gain), its baseline removed by a 750 ms median filter then a 900 ms moving average. The R-peaks are detected
% by `peak_det_likelihood` on all 15 leads (the consensus peaks): on lead II alone its large T waves can be
% taken for R-peaks. `ecg_waves_soi_rrt` and `ecg_waves_soi_crr` give the Q and T
% segments of every beat (first and last columns: segment start and end, ms from the R-peak).
%
% What to look for in the first two panels: 3 s of lead II with the Q (blue) and T (red) segments of both
% finders: `ecg_waves_soi_crr` narrows the Q segment to the Q wave and starts the T segment later, after the S
% wave.
%
% `qt_params_gaus_fit` then fits fixed segments (Q: 80 to 20 ms before the R-peak; T: 100 to 500 ms after it)
% without referring them to the isoelectric level, within bounds: amplitudes within +/-10 mV (more than any ECG
% wave), Q widths of 1 to 50 ms, T widths of 5 to 200 ms, and centers inside the segments. The third panel shows
% the fitted kernels of every beat on the ECG, with the Q onset and T offset they give (center -/+ 3 widths). The
% Q kernel fits the Q dip, about 22 ms wide, so its onset lies 3 widths (about 65 ms) before its center, well
% before the start of the QRS: the QT is the T offset minus that early Q onset (the printed medians add up), and
% it is longer than the QT a cardiologist would read.
ptb = load('ecg_0010.mat');
fs_p = ptb.fs;
i0 = round(10 * fs_p); i1 = round(20 * fs_p); % 10 s from 10 s on
ecg_p = (ptb.data(:, i0 + 1 : i1) - ptb.adc_zero') ./ ptb.adc_gain'; % mV
ecg_p = ecg_p - baseline_sliding_window(baseline_sliding_window(ecg_p, round(0.75 * fs_p), 'md'), ...
    round(0.9 * fs_p), 'mn');
x2 = ecg_p(2, :); % lead II
[~, ~, rp] = peak_det_likelihood(ecg_p, fs_p); % consensus R-peaks of all 15 leads (1-based)
fprintf('%d beats in lead II\n', numel(rp));
fprintf('%5s %18s %18s   (medians, from the R-peak)\n', '', 'Q segment (ms)', 'T segment (ms)');
t2 = (0 : numel(x2) - 1) / fs_p; % s
show_s = [1 4]; % s: 3 s of lead II
soi = struct('q', [-0.08, -0.02], 't', [0.1, 0.5]);       % s from the R-peak
lb = struct('q', [-10 0.001 -0.08], 't', [-10 0.005 0.1]); % [amplitude (mV), width (s), center (s)]
ub = struct('q', [10 0.05 -0.02], 't', [10 0.2 0.5]);
[g_raw, ~, ~, wave_raw, qt_raw] = qt_params_gaus_fit(x2, fs_p, rp, [], soi, lb, ub);
finders = {'rrt', @() ecg_waves_soi_rrt(x2, rp, fs_p, true); 'crr', @() ecg_waves_soi_crr(x2, rp, true)};
figure('Units', 'inches', 'Position', [1 1 14 8]);
for i = 1 : 2
    [P, Q, R, S, T] = finders{i, 2}();
    q = 1000 * median(Q(:, [1 3]), 1, 'omitnan') / fs_p;
    t = 1000 * median(T(:, [1 3]), 1, 'omitnan') / fs_p;
    fprintf('%-5s %8.0f %8.0f   %8.0f %8.0f\n', finders{i, 1}, q(1), q(2), t(1), t(2));
    sp(i) = subplot(3, 1, i); hold on; %#ok<SAGROW>
    yl = [min(x2), max(x2)] + [-0.1 0.1] * (max(x2) - min(x2));
    W = {Q, 'b'; T, 'r'};
    for j = 1 : numel(rp)
        for w = 1 : 2
            seg_j = W{w, 1}(j, [1 3]);
            if all(isfinite(seg_j))
                patch((rp(j) - 1 + seg_j([1 2 2 1])) / fs_p, yl([1 1 2 2]), W{w, 2}, 'FaceAlpha', 0.2, 'EdgeColor', 'none');
            end
        end
    end
    plot(t2, x2, 'k', 'LineWidth', 0.8);
    xlim(show_s); ylim(yl); ylabel('lead II (mV)');
    title(sprintf('ecg_waves_soi_%s: Q segments (blue) and T segments (red)', finders{i, 1}), 'Interpreter', 'none');
end
sp(3) = subplot(3, 1, 3); hold on
hh = plot(t2, x2, 'k', 'LineWidth', 0.8);
wv = {'q', 't'};
for j = 1 : numel(rp)
    for w = 1 : 2
        tk_j = soi.(wv{w})(1) : 1 / fs_p : soi.(wv{w})(2) + 0.5 / fs_p;
        if all(isfinite(g_raw.(wv{w})(:, j)))
            hh(1 + w) = plot((rp(j) - 1) / fs_p + tk_j, gaus_val(tk_j, g_raw.(wv{w})(:, j)), ...
                'Color', line_colors(w, :), 'LineWidth', 2);
        end
    end
    for v = [wave_raw.q(1, j), wave_raw.t(2, j)]
        if isfinite(v)
            hh(4) = xline((rp(j) - 1) / fs_p + v, 'r--');
        end
    end
end
xlim(show_s); ylabel('lead II (mV)'); xlabel('time (s)');
title('qt_params_gaus_fit (raw segments, bounded): 3 widths before the narrow Q kernel, the Q onset is early', ...
    'Interpreter', 'none');
legend(hh, 'lead II', 'Q kernel', 'T kernel', 'Q onset / T offset', 'Location', 'eastoutside');
linkaxes(sp, 'x');
qm = median(g_raw.q, 2); tm = median(g_raw.t, 2);
fprintf('Q kernel (median): amplitude %.3f mV, width %.1f ms, center %.1f ms\n', qm(1), 1000 * qm(2), 1000 * qm(3));
fprintf('T kernel (median): amplitude %.3f mV, width %.1f ms, center %.1f ms\n', tm(1), 1000 * tm(2), 1000 * tm(3));
fprintf('median Q onset %.1f ms, median T offset %.1f ms, median QT %.1f ms\n', ...
    1000 * median(wave_raw.q(1, :), 'omitnan'), 1000 * median(wave_raw.t(2, :), 'omitnan'), 1000 * median(qt_raw, 'omitnan'));

% The bounds keep every kernel inside its segment, but they cannot make one Gaussian describe a segment that
% holds more than one wave.
%
% %% [markdown]
%% The QT/RR prior of clean beats
% `compute_qt_rr_prior` (part of the long-record LSIM delineator) selects the clean, slow beats of each morphology
% cluster and returns their QT and RR statistics (ms). Here the annotated beats of ecg_0005 form one cluster, all
% of good quality (quality 1); the smoothed RR intervals come from `hr_smoother_conditional_z_score` (samples),
% and the T-offset features use a 40 ms window. The prior finds its own T offsets (where a slope-and-activity
% feature after the T peak falls below 20 % of its peak), not the expert ones, so its median QT can differ from
% the expert QT.
%
% What to look for in the figure: the QT and RR intervals of the clean beats and their medians, the prior (the
% values are multiples of 4 ms, the sampling period at 250 Hz), against the expert median QT of the same
% record: the prior's T offset is about 25 ms later than the expert's on this record.
r_idx = rec.ann_r(:); % 1-based
qrs_on = rec.ann_qrs_on(:);
qrs_off = rec.ann_qrs_off(:);
nb = numel(r_idx);
rr = [diff(r_idx); r_idx(end) - r_idx(end - 1)]; % samples; the last RR repeated
avg_rr = hr_smoother_conditional_z_score([r_idx; r_idx(end) + rr(end)]);
clusters = [(1 : nb - 2)', ones(nb - 2, 1)]; % [inner beat (1-based), cluster 1]
win_T = round(0.04 * fs); % samples
prior = compute_qt_rr_prior(x, r_idx, qrs_on, qrs_off, ones(nb, 1), avg_rr(:), rr, clusters, 1, fs, win_T);
c = prior(1);
fprintf('smoothed RR: median %.1f ms\n', 1000 * median(avg_rr) / fs);
fprintf('prior: %d clean beats, median QT %.1f ms, median RR %.1f ms\n', c.num_beats, c.median_QT, c.median_RR);
figure('Units', 'inches', 'Position', [1 1 7 5]);
colororder(gcf, line_colors);
plot(c.RR, c.QT, 'o'); hold on; plot(c.median_RR, c.median_QT, 'rx', 'MarkerSize', 12, 'LineWidth', 2);
yline(median(exp_qt), 'k--');
xlabel('RR (ms)'); ylabel('QT (ms)');
legend('clean beats', 'prior (medians)', sprintf('expert median QT (%.0f ms)', median(exp_qt)));
title(sprintf('QT/RR prior from %d clean beats of ecg\\_0005: its QT is longer than the expert''s', c.num_beats));
