% example_ecg_delineation - LSIM-based ECG delineation (ecg_delineate_lsim) of
%   sample record ecg_0005 (QT Database), compared with the expert
%   annotations of 30 beats: mean absolute and signed errors (ms) of every
%   fiducial point against the CSE tolerances, three annotated beats and the
%   beat with the largest T-offset error.
%
%   The legacy version ran on every .mat record of a folder in the legacy
%   format (ecg, fs, t_second, true_position); this example uses the sample
%   record datasets/sample-data/ecg_0005.mat (annotations ann_*, 1-based).
%   Python twin: python/examples/ecg/example_ecg_delineation.py
%
% Revision History:
%   2026: Renamed from test_ecg_delineation (the test_ prefix is reserved for the unit tests).
%
% Sajjad Karimi, Reza Sameni, 2024
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% LSIM-based ECG delineation (ecg_delineate_lsim) of sample record ecg_0005 (QT Database), compared with the expert annotations of 30 beats
% ECG delineation finds the fiducial points of each beat: the onsets, peaks and offsets of the P wave,
% the QRS complex and the T wave. `ecg_delineate_lsim` (LSIM-Deli) models the beats with a latent
% structure influence model (LSIM, a network of coupled hidden Markov models) fitted to features of
% the ECG around each R-peak, and refines the fiducials with RR-interval priors.
%
% This example delineates sample record ecg_0005 (QT Database) and compares the results with the expert
% annotations of 30 beats.
%
% What to look for: the LSIM fiducials (solid lines) next to the expert annotations (dashed) on three
% beats; the signed errors of every fiducial (the experts annotated the P wave too) against the CSE
% tolerances; and the beat with the largest T-wave offset error.
%
% References: the QT Database: P. Laguna, R. G. Mark, A. Goldberger and G. B. Moody, "A database for
% evaluation of algorithms for measurement of QT and other waveform intervals in the ECG," Computers in
% Cardiology 1997, 24:673-676, doi:10.1109/CIC.1997.648140. The LSIM model: S. Karimi and M. B.
% Shamsollahi, "Tractable maximum likelihood estimation for latent structure influence models with
% applications to EEG & ECoG processing," IEEE Trans. Pattern Anal. Mach. Intell., 45(8):10466-10477,
% 2023, doi:10.1109/TPAMI.2023.3244130. The tolerances: CSE Working Party, "Recommendations for
% measurement standards in quantitative electrocardiography," Eur. Heart J., 6:815-825, 1985,
% doi:10.1093/oxfordjournals.eurheartj.a061766, as tabulated by J. P. Martinez et al., "A wavelet-based
% ECG delineator: evaluation on standard databases," IEEE Trans. Biomed. Eng., 51(4):570-581, 2004,
% doi:10.1109/TBME.2003.821031.

clear
close all
clc

%% Data and expert annotations
% The annotated stretch of sample record ecg_0005 (QT Database, 250 Hz, in mV), with 2 s of margin.
% The experts annotated 30 beats: the onset, peak and offset of the P wave, the QRS onset, R peak and
% QRS offset, and the onset, peak and offset of the T wave.
rec = load('ecg_0005.mat');
fs = rec.fs;
n0 = min(rec.ann_p_on) - 2*fs; n1 = max(rec.ann_t_off) + 2*fs; % annotated stretch
ecg = rec.data(1, n0+1:n1);
t_second = (0 : length(ecg) - 1)/fs;
true_position = struct('Pon', rec.ann_p_on - n0, 'P', rec.ann_p - n0, 'Poff', rec.ann_p_off - n0, ...
    'QRSon', rec.ann_qrs_on - n0, 'R', rec.ann_r - n0, 'QRSoff', rec.ann_qrs_off - n0, ...
    'Ton', rec.ann_t_on - n0, 'T', rec.ann_t - n0, 'Toff', rec.ann_t_off - n0);

%% Preprocessing
% A 50 Hz notch filter, baseline removal (moving median then moving mean) and a 30 Hz lowpass filter.
fc = 50.0; Qfactor = 45;
[b, a] = scipy_iirnotch(fc, Qfactor, fs); % = iirnotch(fc/(fs/2), fc/(fs/2)/Qfactor) (DSP System Toolbox)
ecg_denoised = filtfilt(b, a, ecg);
ecg_denoised = ecg_denoised - movmean(movmedian(ecg_denoised, [round(0.3*fs), round(0.3*fs)]), [round(0.15*fs), round(0.15*fs)]);
ecg_denoised = lp_filter_zero_phase(ecg_denoised, 30/fs);

%% R-peak detection
% `peak_det_likelihood_long_recs` processes the record in 10-s segments with 1-s overlaps.
peak_detector_params.RETURN_SIGNAL_PEAKS = true;
peak_detector_params.PLOT_RESULTS = false;
peak_detector_params.PLOT_DIAGNOSTIC = false;
peak_detector_params.verbose = false;
peak_detector_params.REFINE_PEAKS = true;
[~, ~, ecg_rpeaks_index] = peak_det_likelihood_long_recs(ecg_denoised, fs, 10.0, 1.0, peak_detector_params);

%% Delineation
% Post-processing with the RR-interval priors is on; the other parameters take their defaults.
flag_post_processing = 1;           % use RR-interval priors to refine LSIM fiducials
flag_prune_P         = 0;           % prune low-quality P-waves using P_score
win_qrs              = [];          % feature window (s) for QRS on/off, default 0.01
win_T                = [];          % feature window (s) for T on/off, default 0.02
win_P                = [];          % feature window (s) for P on/off, default 0.01
max_clusters         = [];          % max FCM clusters, default adaptive (3..6)
twave_shape          = 'none';      % 'none', 'bi-phasic', 'min', 'max'
time_prior_mode      = 'disabled';  % 'disabled' or 'normalized'
[lsim_positions, EXITFLAG] = ecg_delineate_lsim(ecg_denoised, fs, ecg_rpeaks_index, ...
    flag_post_processing, flag_prune_P, win_qrs, win_T, win_P, max_clusters, twave_shape, time_prior_mode);
disp(EXITFLAG.status)
QRSon = lsim_positions.QRSon; Toff = lsim_positions.Toff; P = lsim_positions.P;

%% Errors against the expert annotations
% For each annotated point, the nearest detected point (within 150 ms) gives the error. The mean
% absolute errors of the QRS and T fiducials are printed first, then the signed errors (LSIM minus
% expert) of all the fiducials, P wave included, are collected for the figures.
fiducial_names = {'QRSon', 'QRSoff', 'Ton', 'T', 'Toff'};
mae = nan(1, numel(fiducial_names));
for k = 1:length(fiducial_names)
    fn = fiducial_names{k};
    ref = true_position.(fn)(:); ref(isnan(ref)) = [];
    det = lsim_positions.(fn)(:); det(isnan(det)) = [];
    err_ms = 1000*min(abs(ref - det'), [], 2)/fs;
    err_ms(err_ms > 150) = [];
    mae(k) = mean(err_ms);
    fprintf('   %-7s MAE = %6.2f ms  (%d / %d matched)\n', fn, mae(k), length(err_ms), length(ref));
end

fns = {'Pon', 'P', 'Poff', 'QRSon', 'QRSoff', 'Ton', 'T', 'Toff'};
signed_err = struct(); % LSIM minus expert (ms), per annotated beat (NaN: no LSIM point within 150 ms)
for k = 1 : numel(fns)
    ref = true_position.(fns{k})(:);
    det = lsim_positions.(fns{k})(:); det(isnan(det)) = [];
    [~, j] = min(abs(ref - det'), [], 2);
    e = 1000*(det(j) - ref)/fs;
    e(abs(e) > 150) = NaN;
    signed_err.(fns{k}) = e;
end
cse_tol = struct('Pon', 10.2, 'Poff', 12.7, 'QRSon', 6.5, 'QRSoff', 11.6, 'Toff', 30.6); % 2 s_CSE (ms)
disp('fiducial  mean (ms)  SD (ms)  within the CSE tolerance');
for k = 1 : numel(fns)
    e = signed_err.(fns{k});
    if isfield(cse_tol, fns{k})
        tol = sprintf('%5.1f %% (+/-%g ms)', 100*mean(abs(e(~isnan(e))) <= cse_tol.(fns{k})), cse_tol.(fns{k}));
    else
        tol = '  (none)';
    end
    fprintf('%-8s %9.1f %8.1f   %s\n', fns{k}, mean(e, 'omitnan'), std(e, 1, 'omitnan'), tol);
end

%% Three beats: LSIM against the experts
% Three annotated beats (the 10th to the 12th), with the LSIM fiducials (solid lines) and the expert
% annotations (dashed lines), coloured by wave: P (blue), QRS (red) and T (magenta); the peaks are
% marked by dots (LSIM) and circles (experts).
%
% What to look for: in this lead the T wave is negative; the QRS onsets, the P peaks and the T peaks
% coincide within a few milliseconds, the LSIM T offsets (solid magenta, right of each T wave) come
% before the expert ones, and the LSIM QRS offsets slightly before the expert ones. The expert R marks
% fall a few milliseconds after the maximum of the preprocessed ECG (the experts annotated the
% original record).
bounds = {'Pon', 'b'; 'Poff', 'b'; 'QRSon', 'r'; 'QRSoff', 'r'; 'Ton', 'm'; 'Toff', 'm'};
pks = {'P', 'b'; 'R', 'r'; 'T', 'm'};
r_ann = true_position.R;
w0 = (r_ann(10) - 1 - 0.45*fs)/fs; w1 = (r_ann(12) - 1 + 0.6*fs)/fs;
win = t_second >= w0 & t_second <= w1;
figure('Position', [50 50 1400 550]);
h0 = plot(t_second(win), ecg_denoised(win), 'k', 'LineWidth', 1.2); hold on;
for k = 1 : size(bounds, 1)
    for src = 1 : 2
        if src == 1, pos = lsim_positions.(bounds{k, 1}); ls = '-'; else, pos = true_position.(bounds{k, 1}); ls = '--'; end
        v = (pos(~isnan(pos)) - 1)/fs;
        for vv = v(v >= w0 & v <= w1)
            xline(vv, ls, 'Color', bounds{k, 2}, 'LineWidth', 1.2);
        end
    end
end
for k = 1 : size(pks, 1)
    idx = lsim_positions.(pks{k, 1}); idx = idx(~isnan(idx)); idx = idx(t_second(idx) >= w0 & t_second(idx) <= w1);
    plot(t_second(idx), ecg_denoised(idx), 'o', 'Color', pks{k, 2}, 'MarkerFaceColor', pks{k, 2}, 'MarkerSize', 5);
    idx = true_position.(pks{k, 1}); idx = idx(t_second(idx) >= w0 & t_second(idx) <= w1);
    plot(t_second(idx), ecg_denoised(idx), 'o', 'Color', pks{k, 2}, 'MarkerSize', 8, 'LineWidth', 1.5);
end
hl = [plot(nan, nan, 'b-', 'LineWidth', 1.5), plot(nan, nan, 'r-', 'LineWidth', 1.5), plot(nan, nan, 'm-', 'LineWidth', 1.5), ...
    plot(nan, nan, '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.5), plot(nan, nan, '--', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.5)];
grid on; xlim([w0 w1]); xlabel('time (s)'); ylabel('amplitude (mV)');
legend([h0 hl], {'ECG (preprocessed)', 'P wave', 'QRS complex', 'T wave', 'LSIM (solid)', 'expert (dashed)'}, 'Location', 'northoutside', 'Orientation', 'horizontal', 'Box', 'off');
title('Three beats of ecg\_0005: LSIM fiducials (solid) and expert annotations (dashed)');

%% Errors of all the fiducials
% Box plots of the signed errors (LSIM minus expert, ms) over the 30 annotated beats, with the CSE
% tolerances (twice the standard deviation of the CSE experts' own annotations, gray bands) of the
% fiducials that have one.
%
% What to look for: the QRS onset and the P and T peaks are within a few milliseconds of the experts;
% the P and QRS offsets are early by about 8 ms on average, and the T onset scatters by about 12 ms;
% the T offset is early by 25 ms on average with the widest spread (printed above: 63 % of the beats
% within its 30.6 ms tolerance, which is wide because the T wave ends slowly and experts disagree on
% it too).
figure('Position', [50 50 1200 500]);
hold on;
for k = 1 : numel(fns)
    if isfield(cse_tol, fns{k})
        tol = cse_tol.(fns{k});
        hp = patch(k + [-0.4 0.4 0.4 -0.4], [-tol -tol tol tol], [0.85 0.85 0.85], 'EdgeColor', 'none');
    end
end
E = nan(30, numel(fns));
for k = 1 : numel(fns)
    E(:, k) = signed_err.(fns{k});
    e = E(~isnan(E(:, k)), k);
    plot(k + 0.12*(mod(0:numel(e)-1, 3) - 1), e, '.', 'Color', [0 0.45 0.74], 'MarkerSize', 8);
end
box_whisker(num2cell(E, 1), fns, 0.5); % base MATLAB (local function below)
yline(0, 'k');
grid on; ylabel('LSIM minus expert (ms)');
legend(hp, 'CSE tolerance (\pm 2 s_{CSE})', 'Location', 'northwest');
title('Signed errors of the LSIM fiducials over the 30 annotated beats');

%% The worst T-wave offset
% The annotated beat with the largest T-offset error, from 0.3 s before its R peak to 0.6 s after.
%
% What to look for: the (negative) T wave returns to the baseline slowly; LSIM places its offset on
% the rising slope, the expert about 50 ms later, where the slope reaches the baseline. The error is
% a disagreement on where a gradual slope ends, not a missed wave.
[~, k_worst] = max(abs(signed_err.Toff));
fprintf('largest T-offset error: beat %d of 30, %+.1f ms\n', k_worst, signed_err.Toff(k_worst));
bw = t_second >= (r_ann(k_worst) - 1 - 0.3*fs)/fs & t_second <= (r_ann(k_worst) - 1 + 0.6*fs)/fs;
toff_lsim = lsim_positions.Toff(~isnan(lsim_positions.Toff));
[~, j] = min(abs(toff_lsim - true_position.Toff(k_worst)));
figure('Position', [50 50 1000 450]);
plot(t_second(bw), ecg_denoised(bw), 'k', 'LineWidth', 1.2); hold on;
xline((toff_lsim(j) - 1)/fs, 'm-', 'LineWidth', 1.5);
xline((true_position.Toff(k_worst) - 1)/fs, 'm--', 'LineWidth', 1.5);
grid on; xlabel('time (s)'); ylabel('amplitude (mV)');
legend('ECG (preprocessed)', 'T offset, LSIM', 'T offset, expert', 'Location', 'northeast');
title(sprintf('The worst T-offset error (%+.0f ms): where does the T wave end?', signed_err.Toff(k_worst)));


function box_whisker(groups, labels, width)
% Box-and-whisker plot in base MATLAB (boxplot needs the Statistics and Machine Learning Toolbox), as
% matplotlib's boxplot of the Python twin: one box per cell of groups at x = 1, 2, ..., from the first to the
% third quartile (numpy's linear percentiles, np_percentile) with the median (red), whiskers to the most
% extreme values within 1.5 interquartile ranges of the box, and the values beyond them (+). NaN are ignored.
hold on
for k = 1 : numel(groups)
    v = groups{k}(:);
    v = v(isfinite(v));
    if isempty(v), continue; end
    q = np_percentile(v, [25 50 75]);
    lo = min(v(v >= q(1) - 1.5*(q(3) - q(1))));
    hi = max(v(v <= q(3) + 1.5*(q(3) - q(1))));
    style = {'HandleVisibility', 'off'};
    plot(k + width/2*[-1 1 1 -1 -1], q([1 1 3 3 1]), 'b', style{:});
    plot(k + width/2*[-1 1], q([2 2]), 'r', 'LineWidth', 1.5, style{:});
    plot([k k], [q(3) hi], 'k--', [k k], [lo q(1)], 'k--', style{:});
    plot(k + width/4*[-1 1], [hi hi], 'k', k + width/4*[-1 1], [lo lo], 'k', style{:});
    out = v(v < lo | v > hi);
    plot(k*ones(size(out)), out, 'r+', style{:});
end
xlim([0.5, numel(groups) + 0.5]);
xticks(1 : numel(groups)); xticklabels(labels);
end
