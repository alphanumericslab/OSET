function tests = test_peak_detectors
% Shared behaviour of the R-peak detectors on a synthetic ECG (1-based indexes)
tests = functiontests(localfunctions);
end

function setupOnce(tc)
tc.TestData.fs = 250;
[tc.TestData.x, tc.TestData.r] = ecg_like(250, 12, 1.2);
end

function check(tc, peaks, idx, r, tol)
tc.verifyEqual(find(peaks(:))', idx(:)');
for k = r(2 : end-1)
    tc.verifyLessThanOrEqual(min(abs(idx - k)), tol);
end
end

function test_peak_det_simple(tc)
[p, i] = peak_det_simple(tc.TestData.x, 1.2/tc.TestData.fs, 1);
check(tc, p, i, tc.TestData.r, 2);
end

function test_peak_det_local_search_defaults(tc)
x = tc.TestData.x; fs = tc.TestData.fs;
[p, i] = peak_det_local_search(x, 1.2/fs); check(tc, p, i, tc.TestData.r, 2);
[p, i] = peak_det_local_search(x, 1.2/fs, [], 3); check(tc, p, i, tc.TestData.r, 2);
tc.verifyError(@() peak_det_local_search(x, 1.2/fs, 1, 4), ?MException);
end

function test_peak_det_amp_threshold(tc)
x = tc.TestData.x; fs = tc.TestData.fs;
[p, i] = peak_det_amp_threshold(x, 1.2/fs, 0.5); check(tc, p, i, tc.TestData.r, 2);
tc.verifyError(@() peak_det_amp_threshold(x, 1.2/fs, 0.5, 1, 'BOGUS'), ?MException);
end

function test_peak_det_modified_pan_tompkins(tc)
[p, i, w] = peak_det_modified_pan_tompkins(tc.TestData.x, tc.TestData.fs);
check(tc, p, i, tc.TestData.r, 2);
tc.verifySize(w, size(i));
end

function [x, r] = tall_t_ecg(fs)
% R (SD 8 ms) and a tall, slow T wave (0.8 of R, SD 50 ms) 300 ms after it: the T bump of the
% energy envelope crosses the threshold; R sample indexes returned with the signal
n = 12; rr = 0.9;
t = (0 : round((n + 1) * rr * fs) - 1) / fs;
x = zeros(size(t)); r = zeros(1, n);
for k = 1 : n
    c = k * rr;
    r(k) = round(c * fs) + 1; % 1-based sample of the R peak
    x = x + exp(-0.5 * ((t - c) / 0.008) .^ 2) + 0.8 * exp(-0.5 * ((t - c - 0.30) / 0.05) .^ 2);
end
end

function test_pan_tompkins_refractory_rejects_t_waves(tc)
for fs = [500, 257.3, 1000]
    [x, r] = tall_t_ecg(fs);
    [p, i, w] = peak_det_modified_pan_tompkins(x, fs); % default: the rules are on
    check(tc, p, i, r, 3); % T-wave check: only the R peaks
    tc.verifyNumElements(i, numel(r)); tc.verifySize(w, size(i));
    on = {true, [0.200 0.360]};
    for k = 1 : numel(on)
        [~, i_on] = peak_det_modified_pan_tompkins(x, fs, [], [], [], [], [], [], on{k});
        tc.verifyEqual(i_on, i);
    end
    [~, i_off] = peak_det_modified_pan_tompkins(x, fs, [], [], [], [], [], [], false);
    tc.verifyNumElements(i_off, 2 * numel(r)); % off: every T wave is a beat
    % lockout alone (no T window): 250 ms keeps the T waves 300 ms after R, 350 ms drops them
    [~, i_250] = peak_det_modified_pan_tompkins(x, fs, [], [], [], [], [], [], [0.25, 0]);
    tc.verifyNumElements(i_250, 2 * numel(r));
    [~, i_350] = peak_det_modified_pan_tompkins(x, fs, [], [], [], [], [], [], [0.35, 0]);
    tc.verifyEqual(i_350, i);
    [~, i_legacy] = PeakDetection2(x, fs); % the deprecated name keeps the legacy results
    tc.verifyEqual(i_legacy, i_off);
end
end

function test_pan_tompkins_refractory_errors(tc)
bad = {0.2, 0.2, [0.2 0.3 0.4], [-0.1 0.3], [0.2 NaN], 'on'};
for k = 1 : numel(bad)
    tc.verifyError(@() peak_det_modified_pan_tompkins(tc.TestData.x, tc.TestData.fs, [], [], [], [], [], [], bad{k}), ...
        'peak_det_modified_pan_tompkins:refractory');
end
end

function test_matched_filters(tc)
x = tc.TestData.x; fs = tc.TestData.fs; r = tc.TestData.r;
h = x(r(3) - 10 : r(3) + 9);
[p, mn, out] = peak_det_matched_filter(x, fs, h, 0.3, 2.0);
tc.verifySize(mn, size(h)); tc.verifySize(out, size(x));
tc.verifyGreaterThanOrEqual(sum(p), length(r) - 2);
[p, out] = peak_det_matched_filter_robust(x, fs, h, 1.2);
tc.verifySize(out, size(x)); tc.verifyGreaterThanOrEqual(sum(p), length(r) - 2);
end

function test_matched_filter_robust_odd_template_alignment(tc)
% matlab_issues item 169: symmetric Gaussian beats centred at samples 110,
% 410, 710; with an odd template (L = 21, centre sample 11) the robust
% detector finds the true centres (they were one sample late, floor(L/2)), as
% peak_det_matched_filter; for even L both detectors agree as before
fs = 250; n = 1 : 1000; c = [110 410 710]; sd = 3;
x = sum(exp(-(n - c').^2 / (2 * sd^2)), 1);
for L = [21 20]
    h = exp(-((0 : L - 1) - (L - 1)/2).^2 / (2 * sd^2));
    p = peak_det_matched_filter_robust(x, fs, h, 1);
    q = peak_det_matched_filter(x, fs, h, 0.5, 1);
    tc.verifyEqual(find(p), find(q));
    if mod(L, 2) == 1
        tc.verifyEqual(find(p), c);
    end
end
pc = peak_det_matched_filter_robust(x', fs, h, 1); % column input
tc.verifyEqual(pc, p);
end

function b = mf_beat()
% synthetic beat of odd length 41 (centred on sample 21, where the matched filter peaks)
t = (0 : 40) - 20;
b = exp(-t.^2 / (2 * 3^2)) - 0.3 * exp(-(t - 6).^2 / (2 * 4^2));
end

function test_matched_filter_mn_weights_favour_low_noise_beats(tc)
% item 62: 12 beats alternating (amplitude 1, noise 0.02) and (amplitude 0.8, noise 0.3); mn
% averages the detected beats with inverse residual variances, so it follows the clean beats.
% The old code (zero rows of the non-peak samples, weights about 1/(beat power)) fails the bound.
b = mf_beat();
rng(0);
x = zeros(1, 250 * 13);
amp = [1 0.8]; sd = [0.02 0.3];
for i = 1 : 12
    c = 250 * i + 1;
    x(c - 20 : c + 20) = x(c - 20 : c + 20) + amp(mod(i - 1, 2) + 1) * b + sd(mod(i - 1, 2) + 1) * randn(1, 41);
end
[peaks, mn] = peak_det_matched_filter(x, 250, b, 0.3, 2.0);
idx = find(peaks);
tc.verifyNumElements(idx, 12);
seg = zeros(numel(idx), 41);
for k = 1 : numel(idx), seg(k, :) = x(idx(k) - 20 : idx(k) + 20); end
plain = mean(seg, 1) * norm(b) / norm(mean(seg, 1));
err = norm(mn - b) / norm(b);
tc.verifyLessThan(err, 0.08);
tc.verifyLessThan(err, 0.5 * norm(plain - b) / norm(b));
end

function test_matched_filter_mn_guards(tc)
b = mf_beat();
tol = 1e-12 * norm(b);
% one beat: that beat, rescaled to the template energy
x = zeros(1, 300); x(131 : 171) = 2 * b;
[peaks, mn] = peak_det_matched_filter(x, 250, b, 0.3, 2.0);
tc.verifyEqual(find(peaks), 151);
tc.verifyEqual(mn, b, 'AbsTol', tol);
% a beat cut by the record start is left out when a complete beat exists
x = zeros(1, 400); x(1 : 31) = 3 * b(11 : end); x(231 : 271) = b;
[peaks, mn] = peak_det_matched_filter(x, 250, b, 0.3, 2.0);
tc.verifyEqual(find(peaks), [11 251]);
tc.verifyEqual(mn, b, 'AbsTol', tol);
% identical beats (zero residual variances): their plain mean
x = zeros(1, 1000);
for c = [201 451 701], x(c - 20 : c + 20) = b; end
[peaks, mn] = peak_det_matched_filter(x, 250, b, 0.3, 2.0);
tc.verifyEqual(sum(peaks), 3); tc.verifyTrue(all(isfinite(mn)));
tc.verifyEqual(mn, b, 'AbsTol', tol);
% no beat: NaN with a warning
f = @() peak_det_matched_filter(zeros(1, 300), 250, b, 0.3, 2.0);
tc.verifyWarning(@() call2(f), 'peak_det_matched_filter:noBeats');
warning('off', 'peak_det_matched_filter:noBeats');
[peaks, mn] = peak_det_matched_filter(zeros(1, 300), 250, b, 0.3, 2.0);
warning('on', 'peak_det_matched_filter:noBeats');
tc.verifyEqual(sum(peaks), 0); tc.verifySize(mn, [1 41]); tc.verifyTrue(all(isnan(mn)));
end

function call2(f)
[~, ~] = f();
end

function test_short_signals_use_clamped_edge_windows(tc)
% signals shorter than the edge search window (2*rng): the window is the whole signal
x = [0 1 3 2 0 -1 -4 -2 0 1];
[~, i] = peak_det_simple(x, 1/12, 1); tc.verifyEqual(i, 3);
[~, i] = peak_det_simple(x, 1/12, 0); tc.verifyEqual(i, 7);
% second round of peak_det_adaptive_hr: 2*rng2 = 320 samples > 300
t = 1 : 300;
y = exp(-0.5 * ((t - 60) / 3.0).^2) + exp(-0.5 * ((t - 260) / 3.0).^2);
[~, i] = peak_det_adaptive_hr(y, 1.25, 250, 1); tc.verifyEqual(i, [60 260]);
% peak_det_intermed, method 0: a first interval (39 samples) shorter than wlen
x = tc.TestData.x; r = tc.TestData.r;
landmarks = zeros(size(x)); landmarks(r) = 1; landmarks(1 : 400) = 0; landmarks(40) = 1;
inter = peak_det_intermed(x, landmarks, 150, 2, 1, 0);
tc.verifySize(inter, size(x));
tc.verifyGreaterThan(sum(inter(1 : 39)), 0); tc.verifyLessThanOrEqual(sum(inter(1 : 39)), 2);
end

function test_matched_filter_rr_smoothing_window_exceeding_the_rr_count(tc)
% 3 beats (2 RR intervals) with PP_diff_wlen = 8: the window is limited to the RR count
x = tc.TestData.x; fs = tc.TestData.fs; r = tc.TestData.r;
xs = x(1 : 700);
[rr_corrected, rr, idx] = peak_det_matched_filter_segment(xs, r(2) - 10, r(2) + 10, 'median', 8, 5, 50, 1.2, fs, 0);
tc.verifyLength(idx, 3); tc.verifyLength(rr, 2); tc.verifyEqual(rr_corrected, rr);
[idx, rr_corrected] = peak_det_two_stage_matched_filter(xs, xs(r(2) - 15 : r(2) + 15), xs(r(2) - 5 : r(2) + 5), 'median', 8, 4, 5, 50, 1.2, fs, 0);
tc.verifyEqual(idx(:)', r(1 : 3)); tc.verifyLength(rr_corrected, 2);
end

function test_matched_filter_segment_lag_compensated(tc)
% item 63: the causal envelope smoothing is lag-compensated as in peak_det_matched_filter_pwr_env:
% on a Gaussian-mixture ECG with known R-peak times (non-integer and integer fs, odd and even
% windows) the peaks are within a few samples of the R peaks (they were about wlen/2 late) and
% aligned as those of peak_det_two_stage_matched_filter
for c = [512.3, 51; 250, 25; 250, 38]'
    fs = c(1); wlen = c(2);
    [x, true_pos] = gmm_ecg(fs); % true_pos: 0-based fractional sample positions
    r3 = round(true_pos(4)) + 1; half = round(0.05 * fs);
    [~, ~, idx] = peak_det_matched_filter_segment(x, r3 - half, r3 + half, 'median', wlen, 5, 50, 1.1, fs, 0);
    d = zeros(1, numel(true_pos));
    for j = 1 : numel(true_pos), [~, q] = min(abs(idx - 1 - true_pos(j))); d(j) = idx(q) - 1 - true_pos(j); end
    d = d(3 : end - 2);
    tc.verifyLessThan(abs(mean(d)), 3.5);
    tc.verifyLessThan(max(abs(d)), 4.5); % was: mean 11.6 to 24.3 samples late
end
end

function [x, true_pos] = gmm_ecg(fs)
% Gaussian-mixture ECG (ecg_gen_from_phase) with R peaks (phase 0) at the given times
gmm = struct('alpha', [0.12, -0.25, 1.2, -0.3, 0.35], 'b', [0.1, 0.05, 0.04, 0.05, 0.3], ...
    'theta', [-1.2, -0.12, 0.0, 0.12, 1.6]);
RR = repmat([0.82, 0.9, 0.86, 0.95, 0.88, 0.8, 0.92, 0.85, 0.9, 0.87, 0.83, 0.93, 0.89, 0.86, 0.91], 1, 2);
r_times = 0.5 + [0, cumsum(RR)];
t = (0 : floor((r_times(end) + 0.5) * fs) - 1) / fs;
k = min(max(sum(r_times(:) <= t, 1), 1), numel(r_times) - 1);
ph = 2*pi*(t - r_times(k)) ./ (r_times(k + 1) - r_times(k));
x = ecg_gen_from_phase(gmm, mod(ph + pi, 2*pi) - pi);
true_pos = r_times * fs;
end

function test_adaptive_hr_shapes_short_record_and_rate(tc)
% item 138: row or column input gives 1 x N peaks and row indexes; fewer than two first-pass
% peaks use the given rate; the half windows do not depend on how fs enters (1000 vs 1000.3 Hz)
fs = 250; s = sin(2*pi*1.2*(0 : 4*fs - 1)/fs).^15;
[p1, i1] = peak_det_adaptive_hr(s, 1.2, fs); [p2, i2] = peak_det_adaptive_hr(s', 1.2, fs);
tc.verifySize(p1, [1 1000]); tc.verifySize(p2, [1 1000]); tc.verifyEqual(i2, i1); tc.verifyEqual(size(i1, 1), 1);
[~, i3] = peak_det_adaptive_hr(s(1 : 150), 1.2, fs);
tc.verifyEqual(i3, 53);
end
