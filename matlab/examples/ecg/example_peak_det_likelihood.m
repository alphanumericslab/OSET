% example_peak_det_likelihood - R-peak detection with peak_det_likelihood:
%   single-lead, multilead and long records, against expert annotations
%   and under noise.
%
%   peak_det_likelihood is the main R-peak detector of OSET. It does not
%   threshold the ECG itself: it builds evidence for the R peaks and lets
%   several criteria vote on them (QRS enhancement by a wavelet filter, a
%   power envelope, candidate peaks, a weighted vote of about ten criteria,
%   an R-peak likelihood and the relocation of the peaks on the ECG).
%   Records: ecg_0006 (PTB-XL, 12 leads, 500 Hz), ecg_0005 (QT database,
%   2 leads, 15 min at 250 Hz, 30 beats annotated by an expert), with the
%   real noises of the MIT-BIH noise stress test database, and ecg_0004,
%   ecg_0002 and fetal_ecg_0001 (strengths and limits).
%
% Revision History:
%   2023: First release (test_peak_det_likelihood and
%       test_peak_det_likelihood_ptbxl)
%   2026: The two scripts merged into one tutorial on the sample records:
%       the likelihood and the vote, single-lead and multilead detection,
%       long records, Se and PPV against expert annotations (AAMI EC57,
%       150 ms), real noise at several SNRs and the main parameters. Python
%       twin: python/examples/ecg/example_peak_det_likelihood.py
%   2026: Renamed from test_peak_det_likelihood (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2023-2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% R-peak detection with peak_det_likelihood: single-lead, multilead and long records, against expert annotations and under noise
% `peak_det_likelihood` is the main R-peak detector of OSET. It does not threshold the ECG itself: it
% builds evidence for the R peaks and lets several criteria vote on them.
%
% 1. **QRS enhancement.** A wavelet filter (maximal-overlap discrete wavelet transform, MODWT) keeps
%    the detail levels of about 8 to 60 Hz, the band of the QRS complex, and rejects the baseline
%    wander and most of the P and T waves. What it removes (the residual) is kept as a reference of
%    the noise level.
% 2. **Power envelope.** The root mean square of the filtered leads, smoothed over 25 ms and 75 ms,
%    gives one bump per beat.
% 3. **Candidates.** The envelope samples above a level set from its percentiles (and from those of
%    the residual) that are also its maximum within +/- 0.2 s (`min_peak_distance`) are the R-peak
%    *candidates*. A matched filter with the robust average beat of each lead then sharpens the
%    envelope.
% 4. **Vote.** About ten criteria (low amplitude, low power, low correlation with the other beats,
%    beat SNR, RR-interval regularity, beats that the QRS filter changed most, ...) each keep or
%    reject every candidate. The unrefined candidates vote with weight 2, most criteria with
%    weight 1. A candidate is kept when at least half of the total weight agrees
%    (`CONSENSUS_WEIGHTS_THRESHOLD = 0.5`): these are the *consensus* R peaks, the recommended output.
% 5. **Likelihood.** The votes, smoothed by a 10 ms Gaussian, form `qrs_likelihood`, a signal between
%    0 and 1: the fraction of the vote weight that agrees on a peak.
% 6. **Relocation.** The envelope peaks are moved to the closest ECG peak (one lead) or to the maximum
%    of the multilead energy (several leads).
%
% The thresholds are relative (percentiles and standard deviations), so the ECG may be in any
% amplitude unit. `peak_det_likelihood_long_recs` runs the detector on 10 s segments padded with
% 1 s of the neighbouring samples, so that the thresholds follow the changes of a long record.
% The algorithm is documented in the help of the function (it has no dedicated publication); its
% evaluation on the MIT-BIH arrhythmia database, LUDB and the noise stress test database is in
% `benchmarks/ecg-r-peak-detection/`.
%
% Records (datasets/sample-data):
%
% * `ecg_0006`: a 12-lead PTB-XL ECG (Wagner et al., 2020), 10 s at 500 Hz, in mV: the single-lead
%   and multilead detections, the likelihood and the vote, the beats aligned on the R peaks; its lead
%   aVF (QRS below 0.2 mV) shows a limit of single-lead detection.
% * `ecg_0005`: a 2-lead Holter ECG of the QT database (Laguna et al., 1997), 15 min at 250 Hz, in
%   mV, with the R peaks of 30 beats marked by an expert (`ann_r`): the long-record detection and the
%   sensitivity (Se) and positive predictive value (PPV) within the 150 ms tolerance of the ANSI/AAMI
%   EC57 standard, then the robustness to the real noises of the MIT-BIH noise stress test database
%   (Moody et al., 1984) added at several signal-to-noise ratios (SNR), and the sensitivity to the
%   main parameters.
% * `ecg_0004` (128 Hz, T waves larger than the QRS), `ecg_0002` (noisy, low-amplitude, negative
%   QRS) and `fetal_ecg_0001` (DaISy abdominal mixture of maternal and fetal ECGs, 250 Hz):
%   strengths and limits.
%
% What to look for: the rejected candidates and their likelihood below 0.5; the tight overlay of the
% beats aligned on the detected peaks; the failure of the low-amplitude lead aVF alone, corrected by
% the multilead detection; Se = PPV = 100 % on the annotated beats, with errors of a few ms; muscle
% artifact as the hardest noise; the trade-off between Se and PPV set by the consensus threshold and
% `min_peak_distance`.
%
% This example merges the two legacy test scripts example_peak_det_likelihood (QT database, long
% records) and test_peak_det_likelihood_ptbxl (custom parameters on PTB leads).

clear
close all
clc

%% A 12-lead ECG, one lead at a time
% Record ecg_0006 is stored as 16-bit ADC samples; the physical value in mV is
% (data - adc_zero) / adc_gain. The detector runs with its default parameters on lead II, the lead
% of the rhythm strip. `peak_indexes` are the candidates (before the vote) and
% `peak_indexes_consensus` the R peaks kept by the vote.
rec = load('ecg_0006.mat');
fs = rec.fs; % 500 Hz
ecg = (double(rec.data) - rec.adc_zero(:)) ./ rec.adc_gain(:); % mV
lead_names = strsplit(rec.channel_names, ',');
t = (0 : size(ecg, 2) - 1) / fs; % s
lead = 2; % lead II

[~, cand, r_lead2, qrs_likelihood] = peak_det_likelihood(ecg(lead, :), fs);
rejected = setdiff(cand, r_lead2);
rr = diff(r_lead2) / fs * 1000.0; % RR intervals (ms)
t_r_lead2 = t(r_lead2);
half = round(0.05 * fs); % +/- 50 ms around a candidate
lik_at_cand = arrayfun(@(c) max(qrs_likelihood(max(c - half, 1) : min(c + half, numel(t)))), cand);
fprintf('lead II: %d candidates, %d R peaks kept, rejected at %s s\n', numel(cand), numel(r_lead2), ...
    strjoin(compose('%.3f', t(rejected)), ', '));
fprintf('RR intervals: median %.0f ms, range %.0f to %.0f ms; heart rate %.1f bpm\n', ...
    median(rr), min(rr), max(rr), 60000.0 / median(rr));
fprintf('likelihood at the candidates: %s\n', strjoin(compose('%.2f', lik_at_cand), ' '));

% **Figure 1. The detector at work on one lead.** Top: lead II with all the candidates (black
% crosses) and the R peaks kept by the vote (red circles). Middle: `qrs_likelihood`, the fraction
% of the vote weight that supports a peak, with the consensus threshold 0.5. Bottom: the RR
% intervals of the kept peaks. What to look for: the two rejected candidates reach a likelihood of
% only 0.47, every true beat is above 0.7; the RR series is regular (a missed or an extra beat would
% leave a jump in it).
figure('Position', [50 50 1400 1000]);
tiledlayout(7, 1, 'TileSpacing', 'compact');
ax1 = nexttile([3 1]);
plot(t, ecg(lead, :), 'Color', [0.25 0.25 0.25], 'LineWidth', 0.8); hold on
plot(t(cand), ecg(lead, cand), 'kx', 'MarkerSize', 10, 'LineWidth', 1.8);
plot(t(r_lead2), ecg(lead, r_lead2), 'ro', 'MarkerSize', 11, 'LineWidth', 2);
ylabel('amplitude (mV)');
title('ecg\_0006 (PTB-XL), lead II: candidates and R peaks of peak\_det\_likelihood');
legend({'lead II', 'candidates (before the vote)', 'R peaks kept by the vote'}, 'Location', 'northeast', 'Orientation', 'horizontal');
grid on
ax2 = nexttile([2 1]);
plot(t, qrs_likelihood, 'Color', [0.12 0.47 0.71], 'LineWidth', 1.2); hold on
yline(0.5, 'r--', 'LineWidth', 1.2);
plot(t(cand), lik_at_cand, 'kx', 'MarkerSize', 9, 'LineWidth', 1.8);
ylim([-0.05 1.1]);
ylabel('likelihood (0 to 1)');
legend({'qrs\_likelihood', 'consensus threshold (0.5)', 'likelihood at the candidates'}, 'Location', 'southeast', 'Orientation', 'horizontal');
grid on
ax3 = nexttile([2 1]);
plot(t(r_lead2(2 : end)), rr, 'ro-', 'MarkerFaceColor', 'r');
ylabel('RR interval (ms)');
xlabel('time (s)');
grid on
linkaxes([ax1 ax2 ax3], 'x');
xlim([0 t(end)]);

% **Figure 2. The two rejected candidates, zoomed (2 s windows).** Top: lead II; bottom: the
% likelihood and the consensus threshold. What to look for: the first rejected candidate is the T
% wave of the beat at 3.0 s, made sharp by noise; the second is a step at the very end of the
% record, where the beat window is cut. Their envelope bumps passed the candidate level, but they
% do not look like the other beats, so the morphology, power and rhythm criteria voted against
% them.
figure('Position', [50 50 1400 600]);
tiledlayout(3, 2, 'TileSpacing', 'compact');
for col = 1 : numel(rejected)
    c = rejected(col);
    w = t >= t(c) - 1.0 & t <= t(c) + 1.0;
    r_w = r_lead2(abs(t(r_lead2) - t(c)) <= 1.0);
    nexttile(col, [2 1]);
    plot(t(w), ecg(lead, w), 'Color', [0.25 0.25 0.25], 'LineWidth', 1); hold on
    plot(t(r_w), ecg(lead, r_w), 'ro', 'MarkerSize', 11, 'LineWidth', 2);
    plot(t(c), ecg(lead, c), 'kx', 'MarkerSize', 12, 'LineWidth', 2.2);
    ylabel('lead II (mV)');
    title(sprintf('Rejected candidate at %.2f s (likelihood %.2f)', t(c), lik_at_cand(cand == c)));
    legend({'lead II', 'R peaks kept', 'rejected candidate'}, 'Location', 'northwest');
    grid on
    xlim([t(find(w, 1)) t(find(w, 1, 'last'))]);
    nexttile(4 + col);
    plot(t(w), qrs_likelihood(w), 'Color', [0.12 0.47 0.71], 'LineWidth', 1.2); hold on
    yline(0.5, 'r--', 'LineWidth', 1.2);
    plot(t(c), lik_at_cand(cand == c), 'kx', 'MarkerSize', 10, 'LineWidth', 2);
    ylim([-0.05 1.1]);
    ylabel('likelihood');
    xlabel('time (s)');
    legend({'qrs\_likelihood', 'threshold 0.5'}, 'Location', 'northwest', 'Orientation', 'horizontal');
    grid on
    xlim([t(find(w, 1)) t(find(w, 1, 'last'))]);
end

%% Beats aligned on the detected R peaks
% A good R-peak detector puts every beat at the same fiducial point: the beats cut around the peaks
% (from 250 ms before to 450 ms after) must then overlay.
%
% **Figure 3. The beats of leads II and V2 aligned on the R peaks of lead II.** Thin lines: the
% beats; thick line: their median. What to look for: the QRS complexes overlay within a few
% milliseconds (no jitter of the fiducial point), so the peaks can serve directly for beat averaging
% and heart-rate variability. A beat too close to the ends of the record for a full window is left
% out.
pre = round(0.25 * fs); post = round(0.45 * fs); % samples before and after the R peak
tb = (-pre : post) / fs * 1000.0; % ms
inside = r_lead2(r_lead2 - pre >= 1 & r_lead2 + post <= size(ecg, 2));
figure('Position', [50 50 1400 450]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
for k = [2 8] % leads II and V2
    beats = zeros(numel(inside), numel(tb));
    for b = 1 : numel(inside)
        beats(b, :) = ecg(k, inside(b) - pre : inside(b) + post);
    end
    nexttile;
    plot(tb, beats', 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8); hold on
    h1 = plot(tb, median(beats, 1), 'r', 'LineWidth', 2.2);
    h2 = xline(0, 'k:', 'LineWidth', 1);
    xlabel('time from the R peak (ms)');
    ylabel(sprintf('lead %s (mV)', lead_names{k}));
    title(sprintf('ecg\\_0006, lead %s: beats aligned on the R peaks of lead II', lead_names{k}));
    legend([h1 h2], {sprintf('median of %d beats', numel(inside)), 'detected R peak'}, 'Location', 'northeast');
    grid on
end

%% Every lead alone, and all leads together
% Each lead sees the heart from another angle: on some leads the QRS is large, on others it is
% small, biphasic or smaller than the T wave. With a 12 x N input, the detector uses the energy of
% all the leads (`MULTILEAD_MODE = 'ENV'`, the default), and the R time of a beat is the maximum of
% the multilead energy, one fiducial point for all the leads.
n_cand = zeros(1, size(ecg, 1)); n_kept = zeros(1, size(ecg, 1));
for k = 1 : size(ecg, 1)
    [~, c_k, r_k] = peak_det_likelihood(ecg(k, :), fs);
    n_cand(k) = numel(c_k);
    n_kept(k) = numel(r_k);
    fprintf('lead %3s: %2d candidates, %2d R peaks, peak-to-peak amplitude %.2f mV\n', ...
        lead_names{k}, numel(c_k), numel(r_k), max(ecg(k, :)) - min(ecg(k, :)));
end
[~, cand_multi, r_multi] = peak_det_likelihood(ecg, fs);
t_r_multi = t(r_multi);
fprintf('12 leads together: %d candidates, %d R peaks\n', numel(cand_multi), numel(r_multi));
[~, ~, r_avf] = peak_det_likelihood(ecg(6, :), fs); % lead aVF alone

% **Figure 4. Single-lead and multilead detection.** Left: the number of peaks found on each lead
% alone, against the 12-lead detection. Right: lead aVF, whose QRS (about 0.15 mV) is no larger
% than its T wave and its noise: detected alone it gives false peaks (red crosses), while the 12-lead
% detection (green circles) finds one peak per beat. What to look for: on a multilead record, detect
% on all the leads together; a single low-amplitude lead is the main failure mode of a single-lead
% detector.
figure('Position', [50 50 1400 480]);
tiledlayout(1, 3, 'TileSpacing', 'compact');
nexttile;
hb = bar(1 : numel(lead_names), [n_cand; n_kept]', 'grouped'); hold on
hb(1).FaceColor = [0.6 0.6 0.6]; hb(2).FaceColor = [0.84 0.15 0.16];
yline(numel(r_multi), '--', 'Color', [0.17 0.63 0.17], 'LineWidth', 1.5);
set(gca, 'XTick', 1 : numel(lead_names), 'XTickLabel', lead_names);
ylim([0 24]);
xlabel('lead');
ylabel('number of peaks');
title('ecg\_0006: each lead detected alone');
legend({'candidates', 'R peaks kept', sprintf('12-lead detection (%d)', numel(r_multi))}, 'Location', 'northwest');
grid on
nexttile([1 2]);
plot(t, ecg(6, :), 'Color', [0.25 0.25 0.25], 'LineWidth', 0.8); hold on
plot(t(r_avf), ecg(6, r_avf), 'rx', 'MarkerSize', 10, 'LineWidth', 2);
plot(t(r_multi), ecg(6, r_multi), 'o', 'Color', [0.17 0.63 0.17], 'MarkerSize', 11, 'LineWidth', 2);
xlabel('time (s)');
ylabel('lead aVF (mV)');
xlim([0 t(end)]);
ylim([min(ecg(6, :)) - 0.02, max(ecg(6, :)) + 0.08]); % room for the legend
title('Low-amplitude lead aVF: alone and with the 11 other leads');
legend({'lead aVF', sprintf('aVF alone (%d peaks)', numel(r_avf)), sprintf('12 leads together (%d peaks)', numel(r_multi))}, ...
    'Location', 'northeast', 'Orientation', 'horizontal');
grid on

% **Figure 5. The multilead R peaks on four leads (first 5 s).** The dotted lines are the R times
% of the 12-lead detection. What to look for: one R time per beat, common to all the leads,
% whatever the polarity of the QRS. Since it is the maximum of the multilead energy, it can differ by
% a few milliseconds from the peak of a single lead; for the R peaks of one lead, pass that lead
% alone.
show = [1 6 7 8]; % leads I, aVF, V1, V2
w5 = t <= 5.0;
r_m5 = r_multi(t_r_multi <= 5.0);
figure('Position', [50 50 1400 950]);
tiledlayout(numel(show), 1, 'TileSpacing', 'compact');
for k = show
    nexttile;
    plot(t(w5), ecg(k, w5), 'Color', [0.25 0.25 0.25], 'LineWidth', 0.9); hold on
    xline(t(r_m5), ':', 'Color', [0.17 0.63 0.17], 'LineWidth', 1.2);
    plot(t(r_m5), ecg(k, r_m5), 'o', 'Color', [0.17 0.63 0.17], 'MarkerSize', 9, 'LineWidth', 1.8);
    ylabel(sprintf('%s (mV)', lead_names{k}));
    xlim([0 5]);
    grid on
    if k == show(1)
        title('ecg\_0006: R peaks of the 12-lead detection (dotted lines) on leads I, aVF, V1 and V2');
    end
end
xlabel('time (s)');

%% A 15-min Holter record, against the expert annotations
% Record ecg_0005 is 15 min long, so `peak_det_likelihood_long_recs` processes it in 10 s segments,
% each padded with 1 s of the neighbouring samples (no edge effects at the segment boundaries).
% An expert marked the R peaks of 30 consecutive beats (601.4 to 622.5 s). A detection matches an
% annotated beat when it is within 150 ms of it (ANSI/AAMI EC57); the detections between the first
% and the last annotated beat (plus the tolerance) that match no beat are false detections.
rec5 = load('ecg_0005.mat');
fs5 = rec5.fs; % 250 Hz
ecg5 = rec5.data; % mV
t5 = (0 : size(ecg5, 2) - 1) / fs5;
ref = rec5.ann_r(:)'; % expert R peaks
tol = round(0.150 * fs5); % 150 ms (AAMI EC57), in samples
seg_len = 10.0; pad_len = 1.0; % s
r5 = cell(1, 2);
scores_ref = zeros(2, 4); % per lead: Se (%), PPV (%), mean and SD of the error (ms)
for ch = 1 : 2
    [~, ~, r_ch] = peak_det_likelihood_long_recs(ecg5(ch, :), fs5, seg_len, pad_len);
    r5{ch} = r_ch;
    [matched, false_det, missed, err] = score_beats(r_ch, ref, tol);
    [se, ppv] = se_ppv(r_ch, ref, tol);
    err_ms = err / fs5 * 1000.0;
    scores_ref(ch, :) = [se, ppv, mean(err_ms), std(err_ms, 1)];
    fprintf(['ecg_0005 lead %d: %d beats in 15 min, median HR %.1f bpm; annotated beats: %d matched, ' ...
        '%d missed, %d false: Se %.1f %%, PPV %.1f %%, error %+.1f +/- %.1f ms\n'], ch, numel(r_ch), ...
        60.0 * fs5 / median(diff(r_ch)), numel(matched), numel(missed), numel(false_det), se, ppv, ...
        mean(err_ms), std(err_ms, 1));
end
[~, ~, r5_both] = peak_det_likelihood_long_recs(ecg5, fs5, seg_len, pad_len); % both leads together
fprintf('ecg_0005 both leads together: %d beats in 15 min\n', numel(r5_both));

% **Figure 6. The heart rate over the 15 min, from each lead.** The shaded band is the span of the
% expert annotations. What to look for: the two leads, detected independently, give the same
% heart-rate series almost everywhere; a few isolated spikes (a short RR interval followed by a long
% one) mark an extra detection or an irregular beat, at about 0.5, 3 and 7.9 min. Figure 7 zooms on
% them.
figure('Position', [50 50 1400 400]);
xregion = [t5(ref(1)) t5(ref(end))] / 60;
patch([xregion fliplr(xregion)], [40 40 170 170], [0.17 0.63 0.17], 'FaceAlpha', 0.25, 'EdgeColor', 'none'); hold on
cols = {[0.12 0.47 0.71], [0.84 0.15 0.16]};
for ch = 1 : 2
    plot(t5(r5{ch}(2 : end)) / 60, 60.0 * fs5 ./ diff(r5{ch}), '.-', 'Color', cols{ch}, 'MarkerSize', 6, 'LineWidth', 0.6);
end
xlabel('time (min)');
ylabel('heart rate (bpm)');
xlim([0 t5(end) / 60]);
ylim([50 165]);
title('ecg\_0005 (QT database, 15 min): heart rate from the R peaks of peak\_det\_likelihood\_long\_recs');
legend({'annotated beats', 'lead 1', 'lead 2'}, 'Location', 'northeast', 'Orientation', 'horizontal');
grid on

% **Figure 7. Where the leads disagree: the three spikes of Figure 6 (4 s windows).** Each panel
% shows both leads (lead 2 shifted down by 1 mV), the detections of each lead alone (circles) and of
% the two leads together (dotted lines). What to look for: at 29 s a wide deflection appears in both
% leads (an ectopic beat or an artifact; no annotation says which): lead 1 and the two-lead
% detection place a beat on it, lead 2 places one 0.25 s later; at 182 s a short spike of lead 2 is
% taken for a beat by lead 2 alone and rejected by the two-lead detection; at 473 s a large
% baseline excursion of lead 2 (electrode motion) gives an extra beat, which the two-lead detection
% keeps, since the artifact dominates the energy of both leads. These are the limits to keep in mind
% on Holter records: inspect the RR series and the signal around its outliers.
events = [29.5, 182.3, 473.3]; % s, centres of the three spikes of Figure 6
figure('Position', [50 50 1500 500]);
tiledlayout(1, numel(events), 'TileSpacing', 'compact');
offs = [0.0, -1.0];
for e = 1 : numel(events)
    tc = events(e);
    w = t5 >= tc - 2.0 & t5 <= tc + 2.0;
    nexttile; hold on
    h = gobjects(1, 5);
    for ch = 1 : 2
        h(2 * ch - 1) = plot(t5(w), ecg5(ch, w) + offs(ch), 'Color', cols{ch}, 'LineWidth', 0.9);
        d = r5{ch}(w(r5{ch}));
        h(2 * ch) = plot(t5(d), ecg5(ch, d) + offs(ch), 'o', 'Color', cols{ch}, 'MarkerSize', 10, 'LineWidth', 2);
    end
    xl = xline(t5(r5_both(w(r5_both))), 'k:', 'LineWidth', 1.2);
    h(5) = xl(1);
    xlim([tc - 2.0, tc + 2.0]);
    ylim([-2.8 0.9]);
    xlabel('time (s)');
    title(sprintf('around %.1f s', tc));
    grid on; box on
    if e == 1
        ylabel('amplitude (mV; lead 2 shifted by -1 mV)');
        legend(h, {'lead 1', 'lead 1 alone', 'lead 2', 'lead 2 alone', 'both leads together'}, 'Location', 'southwest', 'FontSize', 8);
    end
end

% **Figure 8. The detections against the expert annotations.** Top two panels: 8 s of each lead,
% with the expert R peaks (green bars) and the detections (red circles). Bottom: the timing error of
% every annotated beat (detection minus annotation). What to look for: all 30 beats are found with no
% false detection, and the errors stay within 20 ms, far inside the 150 ms tolerance; the expert
% gave one R time per beat for both leads, so the small constant offset of lead 1 is the delay
% between the peaks of the two leads.
w = t5 >= 605.0 & t5 <= 613.0;
figure('Position', [50 50 1400 900]);
tiledlayout(3, 1, 'TileSpacing', 'compact');
for ch = 1 : 2
    nexttile;
    plot(t5(w), ecg5(ch, w), 'Color', [0.25 0.25 0.25], 'LineWidth', 0.9); hold on
    rw = ref(w(ref));
    hv = plot([t5(rw); t5(rw)], repmat([min(ecg5(ch, w)); max(ecg5(ch, w))], 1, numel(rw)), ...
        'Color', [0.17 0.63 0.17 0.4], 'LineWidth', 3);
    dw = r5{ch}(w(r5{ch}));
    hd = plot(t5(dw), ecg5(ch, dw), 'ro', 'MarkerSize', 10, 'LineWidth', 2);
    ylabel(sprintf('lead %d (mV)', ch));
    xlim([605 613]);
    legend([hv(1) hd], {'expert R peaks', 'detected'}, 'Location', 'northeast', 'Orientation', 'horizontal');
    grid on
    if ch == 1
        title('ecg\_0005: detected R peaks and expert annotations (8 s of the 21 s annotated span)');
    else
        xlabel('time (s)');
    end
end
nexttile; hold on
mk = {'o-', 's-'};
for ch = 1 : 2
    [~, ~, ~, err] = score_beats(r5{ch}, ref, tol);
    plot(1 : numel(err), err / fs5 * 1000.0, mk{ch}, 'Color', cols{ch}, 'MarkerFaceColor', cols{ch});
end
yline(0, 'k');
xlabel('annotated beat');
ylabel('error (ms)');
ylim([-30 30]);
title('Timing error of each annotated beat (detection minus annotation; the tolerance is 150 ms)');
legend({'lead 1', 'lead 2'}, 'Location', 'northeast', 'Orientation', 'horizontal');
grid on; box on

%% Robustness to noise
% Real noise recordings of the MIT-BIH noise stress test database are added to a 30 s window of lead
% 1 that contains the 30 annotated beats: baseline wander (BW), muscle artifact (MA) and electrode
% motion (EM), cut from the start of the noise records and scaled by `biosignal_noise_gen` (they are
% deterministic, so both languages add the same noise), and a 50 Hz mains sinusoid (60 Hz mains is
% also inside the 8-60 Hz QRS band of the detector). The SNR is the ratio of the power of the ECG
% window (its mean removed) to the noise power, from 12 dB (mild noise) to -6 dB (the noise power four
% times that of the ECG). The detections are scored as above.
n0 = round(597.0 * fs5); n_len = round(30.0 * fs5); % 597 to 627 s
x5 = ecg5(1, n0 + 1 : n0 + n_len);
ref_w = ref - n0; % annotations, in samples of the window
tw = t5(n0 + 1 : n0 + n_len);
sig_power = mean((x5 - mean(x5)).^2); % mV^2
snrs = [12.0, 6.0, 0.0, -6.0]; % dB
noise_names = {'baseline wander', 'muscle artifact', 'electrode motion', 'mains (50 Hz)'};
f_mains = 50.0; % Hz
make_noise = @(kind, snr) noise_of_kind(kind, snr, sig_power, n_len, fs5, f_mains);

scores_noise = zeros(numel(noise_names), numel(snrs), 2); % Se and PPV (%)
r_noisy = cell(numel(noise_names), numel(snrs));
for kind = 1 : numel(noise_names)
    txt = sprintf('%16s: ', noise_names{kind});
    for j = 1 : numel(snrs)
        [~, ~, r_n] = peak_det_likelihood(x5 + make_noise(kind, snrs(j)), fs5);
        r_noisy{kind, j} = r_n;
        [se, ppv] = se_ppv(r_n, ref_w, tol);
        scores_noise(kind, j, :) = [se, ppv];
        if j > 1, txt = [txt ' | ']; end %#ok<AGROW>
        txt = [txt sprintf('%+3.0f dB Se %5.1f PPV %5.1f', snrs(j), se, ppv)]; %#ok<AGROW>
    end
    disp(txt)
end

% **Figure 9. Detections at 0 dB SNR (noise as strong as the ECG), 10 s of each noisy signal.**
% Green circles: detections matched to an expert beat; red crosses: false detections; orange
% triangles: missed beats. What to look for: the wavelet filter removes the baseline wander almost
% entirely; the electrode motion and the mains leave the beats clearly detected; the muscle
% artifact, broadband and inside the QRS band, is the noise that causes false detections.
j0 = find(snrs == 0.0, 1);
w10 = tw >= 605.0 & tw <= 615.0;
figure('Position', [50 50 1400 1100]);
tiledlayout(4, 1, 'TileSpacing', 'compact');
for kind = 1 : 4
    xn = x5 + make_noise(kind, 0.0);
    nexttile;
    plot_scored_peaks(tw, xn, r_noisy{kind, j0}, ref_w, tol);
    ylabel('lead 1 (mV)');
    title(sprintf('%s, 0 dB: Se %.1f %%, PPV %.1f %% (30 annotated beats)', noise_names{kind}, ...
        scores_noise(kind, j0, 1), scores_noise(kind, j0, 2)));
    lo = min(xn(w10)); hi = max(xn(w10));
    ylim([lo - 0.05 * (hi - lo), hi + 0.3 * (hi - lo)]);
    xlim([605 615]);
    grid on
    if kind == 1
        legend({'ECG', 'detected, matched', 'detected, false', 'reference beat missed'}, 'Location', 'northeast', 'Orientation', 'horizontal');
    end
end
xlabel('time (s)');

% **Figure 10. Se and PPV against the SNR, for each noise.** What to look for: down to 0 dB, Se stays
% at 100 % for every noise and only the muscle artifact lowers the PPV; at -6 dB the muscle artifact
% hides about half of the beats. These are 30 beats of one record: they show the trend, not a
% performance figure (for that, see the noise stress test benchmark,
% benchmarks/ecg-r-peak-detection/nstdb).
figure('Position', [50 50 1400 450]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
markers = {'o-', 's-', '^-', 'd-'};
labs = {'sensitivity Se (%)', 'positive predictive value PPV (%)'};
ttls = {'Sensitivity against noise (lead 1 of ecg\_0005)', 'Positive predictive value against noise'};
for m = 1 : 2
    nexttile; hold on
    for kind = 1 : 4
        plot(snrs, scores_noise(kind, :, m), markers{kind}, 'MarkerSize', 8, 'LineWidth', 1.6);
    end
    set(gca, 'XDir', 'reverse', 'XTick', sort(snrs)); % from mild to strong noise
    xlim([-7 13]);
    ylim([0 105]);
    xlabel('SNR (dB)');
    ylabel(labs{m});
    title(ttls{m});
    grid on; box on
end
legend(noise_names, 'Location', 'southwest');

%% Sensitivity to the main parameters
% The parameters are passed in a structure (a dict in Python); missing fields keep their defaults,
% as in the legacy test_peak_det_likelihood_ptbxl, which tuned `min_peak_distance` and the
% percentiles `p_residual_th` and `p_signal_th` for a database. The settings below are run on the
% hardest case above, lead 1 with muscle artifact at 0 dB, where the defaults give a few false
% detections:
%
% * `REFINE_PEAKS = false`: the candidates without the vote, to see what the vote adds;
% * `CONSENSUS_WEIGHTS_THRESHOLD` 0.3 or 0.7 (default 0.5): the weight fraction needed to keep a
%   candidate; a higher value removes doubtful peaks, at the risk of removing true ones;
% * `min_peak_distance` 0.1 or 0.4 s (default 0.2 s): a candidate must be the envelope maximum
%   within +/- this time; too short accepts noise peaks between the beats, too long drops beats
%   (here the RR interval is about 0.72 s);
% * `filter_type` 'BANDPASS_FILTER' (8-40 Hz) or 'MDMN' (median and moving-average baseline) instead
%   of the wavelet filter;
% * `p_residual_th = 95`, `p_signal_th = 90` with `min_peak_distance = 0.3` s: the custom setting
%   of the legacy PTB script.
xn_ma = x5 + make_noise(2, 0.0);
settings = {'defaults', struct(); ...
    'REFINE_PEAKS = false', struct('REFINE_PEAKS', false); ...
    'CONSENSUS_WEIGHTS_THRESHOLD = 0.3', struct('CONSENSUS_WEIGHTS_THRESHOLD', 0.3); ...
    'CONSENSUS_WEIGHTS_THRESHOLD = 0.7', struct('CONSENSUS_WEIGHTS_THRESHOLD', 0.7); ...
    'min_peak_distance = 0.1 s', struct('min_peak_distance', 0.1); ...
    'min_peak_distance = 0.4 s', struct('min_peak_distance', 0.4); ...
    'filter_type = BANDPASS_FILTER', struct('filter_type', 'BANDPASS_FILTER'); ...
    'filter_type = MDMN', struct('filter_type', 'MDMN'); ...
    'legacy PTB setting', struct('min_peak_distance', 0.3, 'p_residual_th', 95.0, 'p_signal_th', 90.0)};
scores_params = zeros(size(settings, 1), 3); % Se (%), PPV (%), number of peaks in the window
for k = 1 : size(settings, 1)
    [~, ~, r_p] = peak_det_likelihood(xn_ma, fs5, settings{k, 2});
    [se, ppv] = se_ppv(r_p, ref_w, tol);
    scores_params(k, :) = [se, ppv, numel(r_p)];
    fprintf('%33s: %2d peaks, Se %5.1f %%, PPV %5.1f %%\n', settings{k, 1}, numel(r_p), se, ppv);
end

% **Figure 11. Se and PPV of each setting (muscle artifact, 0 dB).** What to look for: the vote
% raises the PPV of the raw candidates without losing a beat; the consensus threshold trades PPV
% against Se; a `min_peak_distance` that is too short lets the noise in, one that is too long loses
% beats. One noisy record cannot rank the settings; the defaults are those evaluated in the
% benchmarks.
figure('Position', [50 50 1400 550]);
hb = barh(1 : size(settings, 1), scores_params(:, 1 : 2), 'grouped'); hold on
hb(1).FaceColor = [0.12 0.47 0.71]; hb(2).FaceColor = [1 0.5 0.05];
for k = 1 : size(settings, 1)
    text(scores_params(k, 1) + 0.5, k - 0.15, sprintf('%.1f', scores_params(k, 1)), 'FontSize', 9);
    text(scores_params(k, 2) + 0.5, k + 0.15, sprintf('%.1f', scores_params(k, 2)), 'FontSize', 9);
end
set(gca, 'YTick', 1 : size(settings, 1), 'YTickLabel', settings(:, 1), 'YDir', 'reverse', 'TickLabelInterpreter', 'none');
xlim([50 108]);
xlabel('Se and PPV (%)');
title('Parameter sensitivity of peak\_det\_likelihood: lead 1 of ecg\_0005 with muscle artifact at 0 dB');
legend({'Se (%)', 'PPV (%)'}, 'Location', 'southeast');
grid on

%% Strengths and limits on other records
% Three more records, with the default parameters, shown on 5 s windows: ecg_0004 at 128 Hz (a low
% sampling rate) with T waves larger than the QRS; ecg_0002, a noisy ECG with small negative QRS
% complexes; and fetal_ecg_0001 (DaISy, 250 Hz), an abdominal recording of a pregnant woman, where
% the fetal beats (small and fast) ride on the maternal ECG. The amplitude units of these three
% records are not documented.
others = {'ecg_0004', 2, 0.0, 'ecg_0004, lead 2 (128 Hz): T waves larger than the QRS'; ...
    'ecg_0002', 1, 5.0, 'ecg_0002: noisy ECG, low-amplitude negative QRS'; ...
    'fetal_ecg_0001', 1, 0.0, 'fetal_ecg_0001, channel 1: abdominal maternal-fetal mixture (DaISy)'};
det_others = cell(size(others, 1), 4);
for k = 1 : size(others, 1)
    r_o = load([others{k, 1} '.mat']);
    x_o = r_o.data(others{k, 2}, :);
    [~, c_o, k_o] = peak_det_likelihood(x_o, r_o.fs);
    det_others(k, :) = {x_o, r_o.fs, c_o, k_o};
    fprintf('%s channel %d: %d candidates, %d R peaks, median HR %.1f bpm\n', others{k, 1}, ...
        others{k, 2}, numel(c_o), numel(k_o), 60.0 * r_o.fs / median(diff(k_o)));
end

% **Figure 12. Strengths and limits.** Top: the T waves, larger than the QRS complexes, are not
% taken for beats (the QRS band of the filter rejects them), even at 128 Hz. Middle: the small
% negative QRS complexes are found in the noise, and the candidates on noise are rejected by the
% vote. Bottom: on the abdominal mixture the detector finds the maternal beats, the dominant QRS;
% the candidates on fetal beats (crosses without circles) are voted out. It follows one rhythm, so
% the fetal R peaks require the maternal ECG to be removed first (see the fetal-ecg examples).
figure('Position', [50 50 1400 950]);
tiledlayout(size(others, 1), 1, 'TileSpacing', 'compact');
for k = 1 : size(others, 1)
    [x_o, fs_o, c_o, k_o] = det_others{k, :};
    t0 = others{k, 3};
    t_o = (0 : numel(x_o) - 1) / fs_o;
    w_o = t_o >= t0 & t_o <= t0 + 5.0;
    c_w = c_o(w_o(c_o)); k_w = k_o(w_o(k_o));
    nexttile;
    plot(t_o(w_o), x_o(w_o), 'Color', [0.25 0.25 0.25], 'LineWidth', 0.9); hold on
    plot(t_o(c_w), x_o(c_w), 'kx', 'MarkerSize', 10, 'LineWidth', 1.8);
    plot(t_o(k_w), x_o(k_w), 'ro', 'MarkerSize', 11, 'LineWidth', 2);
    xlim([t0, t0 + 5.0]);
    lo = min(x_o(w_o)); hi = max(x_o(w_o));
    ylim([lo - 0.1 * (hi - lo), hi + 0.3 * (hi - lo)]); % room for the legend
    ylabel('amplitude (a.u.)');
    title(others{k, 4}, 'Interpreter', 'none');
    legend({'ECG', 'candidates', 'R peaks kept'}, 'Location', 'northeast', 'Orientation', 'horizontal');
    grid on
end
xlabel('time (s)');

%% Things to try
%
% * Run the noise section on lead 2 of ecg_0005, or on both leads together (a 2 x N input).
% * Set `MULTILEAD_MODE` to 'EIG' (the first principal component of the leads) on ecg_0006.
% * Set `PLOT_DIAGNOSTIC` to true on a few seconds of signal to see every refinement step.
% * Detect on the whole 15 min of ecg_0005 with one call of `peak_det_likelihood` and compare with
%   the segment-wise detection.

function noise = noise_of_kind(kind, snr, sig_power, n_len, fs, f_mains)
% Noise of one of the four kinds (1: BW, 2: MA, 3: EM, 4: mains) at the given SNR (dB), in mV
if kind == 4
    noise = sqrt(2.0 * sig_power / 10^(snr / 10)) * sin(2 * pi * f_mains * (0 : n_len - 1) / fs);
else
    modes = [4, 2, 3]; % biosignal_noise_gen modes: 4 BW, 2 MA, 3 EM
    noise = biosignal_noise_gen(modes(kind), sig_power, snr, n_len, fs);
    noise = noise(:)';
end
end

function [matched, false_det, missed, err] = score_beats(det, ref, tol)
% Detections det scored against the reference beats ref (sample indexes; tol in samples): each
% reference beat is paired with the closest detection not yet paired, if it is within tol (one to
% one). Only the detections between ref(1) - tol and ref(end) + tol are scored, since the beats
% outside the annotated span have no reference. matched: the paired detections; false_det: the
% detections of the span left unpaired; missed: the reference beats left unpaired; err: matched
% detection minus reference beat (samples), one per matched beat.
det = det(det >= ref(1) - tol & det <= ref(end) + tol);
used = false(size(det));
missed = []; err = [];
for r = ref
    d = abs(det - r);
    d(used) = inf;
    [dmin, j] = min(d);
    if ~isempty(d) && dmin <= tol
        used(j) = true;
        err(end + 1) = det(j) - r; %#ok<AGROW>
    else
        missed(end + 1) = r; %#ok<AGROW>
    end
end
matched = det(used);
false_det = det(~used);
end

function [se, ppv] = se_ppv(det, ref, tol)
% Sensitivity and positive predictive value (%) of det against ref (score_beats)
[matched, false_det, missed] = score_beats(det, ref, tol);
tp = numel(matched);
se = 100.0 * tp / (tp + numel(missed));
ppv = 100.0 * tp / max(tp + numel(false_det), 1);
end

function plot_scored_peaks(t, x, det, ref, tol)
% Plot x against t with the detections det scored against ref: matched (o), false (x), missed (v)
[matched, false_det, missed] = score_beats(det, ref, tol);
plot(t, x, 'Color', [0.25 0.25 0.25], 'LineWidth', 0.8); hold on
plot([NaN t(matched)], [NaN x(matched)], 'o', 'Color', [0.17 0.63 0.17], 'MarkerSize', 9, 'LineWidth', 1.8);
plot([NaN t(false_det)], [NaN x(false_det)], 'rx', 'MarkerSize', 10, 'LineWidth', 2.2); % NaN: a legend entry even when empty
plot([NaN t(missed)], [NaN x(missed)], 'v', 'Color', [1 0.5 0.05], 'MarkerFaceColor', [1 0.5 0.05], 'MarkerSize', 9);
end
