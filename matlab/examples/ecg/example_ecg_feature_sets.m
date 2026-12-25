% example_ecg_feature_sets - ECG feature sets of one lead: intervals,
%   amplitudes and areas, HRV, SNR, SVD, Hjorth and mean beats.
%
% Revision History:
%   2026: First release. Python twin:
%       python/examples/ecg/example_ecg_feature_sets.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% ECG feature sets of one lead
% OSET computes ECG features in groups, each returning a feature vector and a description (names and units):
%
% * from the fiducial points of every beat (P, QRS and T onsets, peaks and offsets): the time intervals (PR,
%   QRS, QT, ... in ms), the amplitude-to-interval ratios, the wave areas and amplitudes, and the mean and
%   median amplitude at each fiducial point;
% * from the R peaks only: the heart rate variability (HRV) and heart rate fragmentation, the beat-to-beat
%   signal-to-noise ratio (SNR) against the mean beat, and the singular values of the matrix of beats (SVD,
%   how much the beats differ from one shape);
% * from the signal only: the Hjorth parameters (activity, mobility, complexity);
% * the mean beat of each lead, in time (a window around the R peak) and in cardiac phase (each RR interval
%   warped to the same number of bins).
%
% The record is ecg_0005, a QT Database Holter ECG (2 leads, 250 Hz, mV) with 30 beats annotated by hand
% (1-based sample indexes): the segment that holds them is used, with its manual fiducial points. The leads
% are preprocessed first (mains notch, band-pass, median and moving-average baseline removal).
%
% What to look for: a PR interval near 150 ms and a QT interval near 435 ms, with narrow beat-to-beat
% distributions; an SNR that compares the beats with their mean; a first singular value that dominates the others
% (the beats share one shape); and, at this almost constant heart rate, time-domain and phase-domain mean beats
% that coincide. Try the second lead, or the robust mean beat instead of the mean.
%
% References: P. Laguna, R. G. Mark, A. Goldberger and G. B. Moody, "A database for evaluation of algorithms for
% measurement of QT and other waveform intervals in the ECG," Computers in Cardiology 1997, 673-676,
% doi:10.1109/CIC.1997.648140 (the record). Task Force of the ESC and NASPE, "Heart rate variability: standards of
% measurement, physiological interpretation and clinical use," Circulation, 93(5):1043-1065, 1996,
% doi:10.1161/01.CIR.93.5.1043. M. D. Costa, R. B. Davis and A. L. Goldberger, "Heart rate fragmentation: a new
% approach to the analysis of cardiac interbeat interval dynamics," Front. Physiol., 8:255, 2017,
% doi:10.3389/fphys.2017.00255. B. Hjorth, "EEG analysis based on time domain properties," Electroencephalogr.
% Clin. Neurophysiol., 29(3):306-310, 1970, doi:10.1016/0013-4694(70)90143-4. R. Sameni, C. Jutten and M. B.
% Shamsollahi, "Multichannel electrocardiogram decomposition using periodic component analysis," IEEE Trans.
% Biomed. Eng., 55(8):1935-1940, 2008, doi:10.1109/TBME.2008.919714 (the cardiac phase domain).

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% Data, fiducial points and preprocessing
% The segment from 1 s before the first annotated P onset to 1 s after the last T offset. The fiducial points
% are moved into the segment (0-based in Python, 1-based in MATLAB). The preprocessing removes the 50 Hz
% mains (notch, quality factor 30), keeps 0.5 to 40 Hz (the ECG band) and removes the baseline by median and
% moving-average windows of 0.2 and 0.3 s (shorter than a beat, longer than a QRS). The record is in mV; the
% amplitude features expect uV, so lead 1 is multiplied by 1000 for them.
%
% What to look for in the figure: the manual points that the fiducial-point features read (the P, R and T
% peaks, and the QRS onsets and T offsets that bound the QT interval) on the first 5 s of the preprocessed
% lead 1. The manual R marks are not on the largest sample: they sit about 12 ms (3 samples, printed) later,
% on the falling edge of the R wave. The features use the points as given.
rec = load('ecg_0005.mat');
fs = rec.fs; % Hz
keys = {'Pon', 'ann_p_on'; 'P', 'ann_p'; 'Poff', 'ann_p_off'; 'QRSon', 'ann_qrs_on'; 'R', 'ann_r'; ...
    'QRSoff', 'ann_qrs_off'; 'Ton', 'ann_t_on'; 'T', 'ann_t'; 'Toff', 'ann_t_off'};
margin = floor(fs); % samples: 1 s before the first and after the last annotated beat
n0 = min(rec.ann_p_on) - margin;
n1 = max(rec.ann_t_off) + margin;
data = rec.data(:, n0 + 1:n1); % mV
position = struct();
for k = 1:size(keys, 1)
    position.(keys{k, 1}) = rec.(keys{k, 2})(:)' - n0; % 1-based, in the segment
end
f_notch = 50; q_notch = 30; f_low = 0.5; f_high = 40; med_s = 0.2; mean_s = 0.3; % Hz, -, Hz, Hz, s, s
xx = preprocess_ecg_leads_for_leadwise_features(data, fs, f_notch, q_notch, f_low, f_high, med_s, mean_s); % mV
x_uv = 1000 * xx(1, :); % lead 1, uV
fprintf('segment of %.1f s, %d annotated beats\n', size(data, 2) / fs, numel(position.R));
w_r = round(0.05 * fs); % samples: +-50 ms search for the largest sample around each manual R mark
r_man = position.R;
lag = zeros(size(r_man));
for k = 1:numel(r_man)
    [~, im] = max(xx(1, r_man(k) - w_r:r_man(k) + w_r));
    lag(k) = (w_r + 1 - im) * 1000 / fs; % ms
end
fprintf('manual R mark after the largest sample: median %.0f ms (range %.0f to %.0f ms)\n', median(lag), ...
    min(lag), max(lag));
t_view = 5; % s shown: about seven beats
t = (0:size(xx, 2) - 1) / fs; % s
figure('Position', [100 100 1400 400]);
colororder(gcf, line_colors);
plot(t, xx(1, :), 'k', 'LineWidth', 0.8);
hold on
pts = {'P', 'g^', 'P peak'; 'R', 'rv', 'R peak (manual)'; 'T', 'b^', 'T peak'; 'QRSon', 'm|', 'QRS onset'; ...
    'Toff', 'c|', 'T offset'};
for k = 1:size(pts, 1)
    i = position.(pts{k, 1});
    plot(t(i), xx(1, i), pts{k, 2}, 'MarkerSize', 8, 'LineWidth', 2);
end
xlim([0 t_view]);
xlabel('time (s)');
ylabel('amplitude (mV)');
title(['The manual fiducial points, input of the interval, amplitude and area features ' ...
    '(R marks on the falling edge)']);
grid on
legend([{'lead 1 (preprocessed)'}, pts(:, 3)'], 'Location', 'eastoutside', 'FontSize', 8);

% Caption: the P, R and T marks and the QRS onset and T offset of each annotated beat; the first beat of the
% segment is before the first annotated P onset and has no marks.
%
%% Features of the fiducial points
% Intervals (ms), amplitude-to-interval ratios, areas and amplitudes, and the mean and median amplitude (uV)
% at each fiducial point.
[v, info] = ecg_time_intervals_features(position, fs); show('ecg_time_intervals_features', v, info);
[v, info] = ecg_amp_to_int_ratio_features(x_uv, position, fs); show('ecg_amp_to_int_ratio_features', v, info);
[v, info] = ecg_area_amp_features(x_uv, position, fs); show('ecg_area_amp_features', v, info);
[mean_amp, median_amp] = ecg_fiducials_avg_amp(x_uv, position, numel(x_uv));
fprintf('mean amplitude at the points (uV): P %.1f R %.1f T %.1f\n', mean_amp.P, mean_amp.R, mean_amp.T);
fprintf('median amplitude at the points (uV): P %.1f R %.1f T %.1f\n', median_amp.P, median_amp.R, median_amp.T);

%%
% The amplitude features read the signal at the manual points: the R amplitude (343 uV on average) is
% below the largest sample of the R wave, since the marks sit on its falling edge.
%
% The interval features are statistics (mean, standard deviation, median) of one value per beat. What to look
% for in the figure: the PR interval (QRS onset minus P onset) and the QT interval (T offset minus QRS onset)
% of each of the 30 annotated beats, with the mean that ecg_time_intervals_features returns. At 250 Hz one
% sample is 4 ms, so the values fall on a 4 ms grid.
pr = (position.QRSon - position.Pon) * 1000 / fs; % ms, one per beat
qt = (position.Toff - position.QRSon) * 1000 / fs; % ms, one per beat
figure('Position', [100 100 1400 400]);
vals = {pr, qt}; names = {'PR interval', 'QT interval'};
titles = {'PR interval of the 30 annotated beats: about 150 ms', 'QT interval of the 30 annotated beats: about 435 ms'};
for k = 1:2
    subplot(1, 2, k);
    v = vals{k};
    edges = min(v) - 6:8:max(v) + 10; % ms: bins of two samples
    histogram(v, edges, 'FaceColor', [0.6 0.6 0.6], 'EdgeColor', 'k', 'FaceAlpha', 1); hold on
    hm = xline(mean(v), 'r', 'LineWidth', 2);
    xlabel(sprintf('%s (ms)', names{k})); ylabel('number of beats'); title(titles{k}); grid on
    legend(hm, sprintf('mean %.1f ms (SD %.1f ms)', mean(v), std(v)), 'Location', 'northwest', 'FontSize', 8);
end
sgtitle('Beat-to-beat spread of the manual PR and QT intervals: a few samples around the mean');

% Caption: the means equal mean_pr_interval and mean_qt_interval above (the standard deviations, std_pr_interval
% and std_qt_interval, are a few samples): the manual points are consistent from beat to beat.
%
%% Features of the R peaks and of the signal
% The R peaks are detected (peak_det_likelihood) on the preprocessed lead. The SNR features use beats from
% 0.4 s before to 0.6 s after the R peak (a full beat at this heart rate) with a beat-length factor of 1; the
% SVD features keep the first 5 singular values, normalized to their sum and given in percent.
[~, r_idx] = peak_det_likelihood(xx(1, :), fs);
[v, info] = ecg_hrv_features(x_uv, r_idx, fs); show('ecg_hrv_features', v, info);
beat_factor = 1; pre_s = 0.4; post_s = 0.6; % -, s, s
[v, info] = ecg_snr_features(x_uv, r_idx, beat_factor, pre_s, post_s); show('ecg_snr_features', v, info);
n_svd = 5; % singular values kept
[sv, sv_info] = ecg_svd_features(x_uv, r_idx, n_svd); show('ecg_svd_features', sv, sv_info);
[v, info] = ecg_hjorth_features(x_uv, fs); show('ecg_hjorth_features', v, info);

%%
% What to look for in the figure: the five normalized singular values of the matrix of beats (one beat per
% row). If all beats had exactly one shape, the matrix would have rank one and the first value would be 100%;
% the next values measure how the beats differ (noise, small changes of shape or position).
figure('Position', [100 100 700 400]);
bar(1:n_svd, sv(:), 'FaceColor', line_colors(1, :), 'EdgeColor', 'k'); hold on
for k = 1:n_svd
    text(k, sv(k) + 1, sprintf('%.1f%%', sv(k)), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontSize', 9);
end
xticks(1:n_svd); xticklabels(sv_info.names);
xlabel('singular value of the matrix of beats'); ylabel('share of the sum of the singular values (%)');
ylim([0 100]); grid on
title('ecg_svd_features: the first singular value dominates (one beat shape)', 'Interpreter', 'none');

% Caption: the first singular value holds about two thirds of the sum and each of the next ones a few percent:
% the beats of this record share one shape.
%
%% Mean beats in time and in phase
% The R peaks as a 0/1 train; the time-domain mean beats (one column per lead, centered on the R peak) and
% the phase-domain robust mean beats (each RR interval warped to 150 bins, enough for the P, QRS and T
% waves). The phase-domain beat spans exactly one cardiac cycle whatever the RR interval, so beats of
% different lengths are averaged wave by wave; the time-domain beat is a fixed window, as long as the
% longest RR interval. Both functions also return the stacked beats.
%
% What to look for in the figure: the individual beats of lead 1 (gray) and their average (red), in time
% (left) and in phase (right). The RR intervals of this segment vary by about 10 ms (printed), so the
% warping hardly changes the beats and the two averages coincide; they would differ on a record whose heart
% rate varies (the time average blurs the T and P waves, the phase average keeps them).
peaks = zeros(1, size(xx, 2));
peaks(r_idx) = 1;
[beats_t, ~, ~, ~, ~, stack_t] = ecg_features_time_domain(xx, peaks, struct('BEAT_AVG_METHOD', 'MEAN'));
n_bins = 150; % phase bins per beat
[~, ~, ~, beats_ph, ~, stack_ph] = ecg_features_phase_domain(xx, peaks, ...
    struct('bins', n_bins, 'BEAT_AVG_METHOD', 'ROBUST_MEAN'));
rr = diff(r_idx) * 1000 / fs; % ms
fprintf('RR intervals: mean %.0f ms, SD %.1f ms, range %.0f to %.0f ms\n', mean(rr), std(rr), min(rr), max(rr));
fprintf('time-domain mean beats (%d, %d) ; phase-domain robust mean beats (%d, %d)\n', size(beats_t), size(beats_ph));
fprintf('lead 1 at the R peak (mV): %.3f (time), %.3f (phase)\n', beats_t(floor(size(beats_t, 1) / 2) + 1, 1), ...
    beats_ph(floor(size(beats_ph, 1) / 2) + 1, 1));
t_ms = 1000 * ((0:size(beats_t, 1) - 1) - floor(size(beats_t, 1) / 2)) / fs;
phase = 2 * pi * ((0:size(beats_ph, 1) - 1) - floor(size(beats_ph, 1) / 2)) / size(beats_ph, 1);
figure('Position', [100 100 1400 450]);
subplot(1, 2, 1);
h = plot(t_ms, stack_t(:, :, 1)', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.6); hold on
ha = plot(t_ms, beats_t(:, 1), 'r', 'LineWidth', 2);
xlabel('time from the R peak (ms)');
title(sprintf('time domain: %d beats and their mean (lead 1)', size(stack_t, 1)));
ylabel('amplitude (mV)'); grid on
legend([h(1) ha], 'individual beats', 'average beat', 'Location', 'northwest', 'FontSize', 8);
subplot(1, 2, 2);
h = plot(phase, stack_ph(:, :, 1)', 'Color', [0.75 0.75 0.75], 'LineWidth', 0.6); hold on
ha = plot(phase, beats_ph(:, 1), 'r', 'LineWidth', 2);
xlabel('cardiac phase (rad)');
title(sprintf('phase domain: %d beats and their robust mean (lead 1)', size(stack_ph, 1)));
ylabel('amplitude (mV)'); grid on
legend([h(1) ha], 'individual beats', 'average beat', 'Location', 'northwest', 'FontSize', 8);
sgtitle(sprintf('At an almost constant RR (%.0f ms, SD %.0f ms), the time and phase averages coincide', ...
    mean(rr), std(rr)));

%%
% Caption: the beats overlap closely around the average in both domains (the gray band is the beat-to-beat
% spread, mostly noise). The average reaches 0.49 mV at the R peak, more than the mean R amplitude of the
% fiducial-point features (343 uV): those read the manual R marks, 12 ms down the falling edge.

function show(name, vec, info)
% The number of features and the first 6 with their names and units.
n = 6;
vec = vec(:);
fprintf('--- %s: %d features\n', name, numel(vec));
for k = 1:min(n, numel(vec))
    u = '';
    if isfield(info, 'units') && k <= numel(info.units)
        u = info.units{k};
    end
    fprintf('    %-30s %12.4g %s\n', info.names{k}, vec(k), u);
end
end
