function tests = test_ecg_detect_denoise
% Likelihood-based R-peak detection, Gaussian process denoisers and MODWT
tests = functiontests(localfunctions);
end

function setupOnce(tc)
[x, r] = ecg_like(250, 12, 1.2);
tc.TestData = struct('fs', 250, 'x', x, 'r', r);
end

function test_peak_det_likelihood_finds_all_beats(tc)
d = tc.TestData;
[~, idx, cons, lik] = peak_det_likelihood(d.x, d.fs);
tc.verifySize(lik, size(d.x)); tc.verifyLessThanOrEqual(max(lik), 1);
for k = d.r(2 : end-1)
    tc.verifyLessThanOrEqual(min(abs(idx - k)), 2);
    tc.verifyLessThanOrEqual(min(abs(cons - k)), 2);
end
tc.verifyError(@() peak_det_likelihood(d.x, d.fs, struct('filter_type', 'BOGUS')), ?MException);
end

function test_peak_det_likelihood_multichannel_same_as_single_lead(tc)
% The same lead stacked 2 or 3 times: its multilead power envelope is n x.^2,
% whose peaks are those of |x|, so the result equals the single lead's with
% PEAK_SIGN 'ABS' (the peak search runs along the sample axis, not over the
% interleaved channels).
d = tc.TestData;
p.PEAK_SIGN = 'ABS';
[~, idx1, cons1] = peak_det_likelihood(d.x, d.fs, p);
for n = 2 : 3
    [~, idx, cons] = peak_det_likelihood(repmat(d.x, n, 1), d.fs, p);
    tc.verifyEqual(idx, idx1); tc.verifyEqual(cons, cons1);
    [~, idx_default] = peak_det_likelihood(repmat(d.x, n, 1), d.fs); % PEAK_SIGN does not apply
    tc.verifyEqual(idx_default, idx);
end
end

function test_peak_det_likelihood_two_leads_at_r_peaks(tc)
% Synthetic 2-lead ECG: the second lead is inverted and smaller, with a little
% noise; the detected peaks are at the known R samples.
d = tc.TestData;
rng(2);
lead2 = -0.6 * d.x + 0.01 * randn(size(d.x));
[~, idx, cons] = peak_det_likelihood([d.x; lead2], d.fs);
for k = d.r(2 : end-1)
    tc.verifyLessThanOrEqual(min(abs(idx - k)), 2);
    tc.verifyLessThanOrEqual(min(abs(cons - k)), 2);
end
end

function leads = three_leads(x)
% rank-1 mixture plus a little independent noise: the first principal axis is close to w
rng(3);
w = [0.8; -0.5; 0.3];
leads = w * x + 0.005 * randn(3, numel(x));
end

function test_peak_det_likelihood_multilead_modes(tc)
d = tc.TestData;
leads = three_leads(d.x);
out_default = cell(1, 4); out_env = cell(1, 4);
[out_default{:}] = peak_det_likelihood(leads, d.fs);
[out_env{:}] = peak_det_likelihood(leads, d.fs, struct('MULTILEAD_MODE', 'ENV'));
tc.verifyEqual(out_env, out_default); % 'ENV' is the default
eig1 = cell(1, 4); eig_abs = cell(1, 4); eig_env1 = cell(1, 4); eig_env3 = cell(1, 4);
[eig1{:}] = peak_det_likelihood(leads, d.fs, struct('MULTILEAD_MODE', 'EIG'));
[eig_abs{:}] = peak_det_likelihood(leads, d.fs, struct('MULTILEAD_MODE', 'EIG', 'PEAK_SIGN', 'ABS'));
[eig_env1{:}] = peak_det_likelihood(leads, d.fs, struct('MULTILEAD_MODE', 'EIG-ENV', 'PEAK_SIGN', 'NEG'));
tc.verifyEqual(eig_env1, eig_abs); % one component: its envelope is its square
[eig_env3{:}] = peak_det_likelihood(leads, d.fs, struct('MULTILEAD_MODE', 'EIG-ENV', 'NUM_EIG_COMPONENTS', 3));
res = {eig1, eig_env1, eig_env3};
for m = 1 : numel(res)
    for k = d.r(2 : end-1)
        tc.verifyLessThanOrEqual(min(abs(res{m}{2} - k)), 2);
        tc.verifyLessThanOrEqual(min(abs(res{m}{3} - k)), 2);
    end
end
% lead order and global sign do not matter (axes signed by their largest weight; AUTO polarity)
others = {leads([3 1 2], :), -leads};
for m = 1 : numel(others)
    [~, ~, cons] = peak_det_likelihood(others{m}, d.fs, struct('MULTILEAD_MODE', 'EIG'));
    tc.verifyEqual(cons, eig1{3});
end
end

function test_peak_det_likelihood_multilead_mode_single_lead_and_errors(tc)
d = tc.TestData;
[~, ~, cons_single] = peak_det_likelihood(d.x, d.fs);
modes = {'EIG', 'EIG-ENV'}; % ignored for one channel (PEAK_SIGN keeps its meaning)
for m = 1 : numel(modes)
    [~, ~, cons] = peak_det_likelihood(d.x, d.fs, struct('MULTILEAD_MODE', modes{m}));
    tc.verifyEqual(cons, cons_single);
end
leads = three_leads(d.x);
tc.verifyError(@() peak_det_likelihood(leads, d.fs, struct('MULTILEAD_MODE', 'PCA')), ...
    'peak_det_likelihood:MULTILEAD_MODE');
bad = {0, 4, 1.5};
for m = 1 : numel(bad)
    tc.verifyError(@() peak_det_likelihood(leads, d.fs, struct('MULTILEAD_MODE', 'EIG-ENV', ...
        'NUM_EIG_COMPONENTS', bad{m})), 'peak_det_likelihood:NUM_EIG_COMPONENTS');
end
tc.verifyError(@() peak_det_likelihood(leads, d.fs, struct('MULTILEAD_MODE', 'EIG', ...
    'NUM_EIG_COMPONENTS', 2)), 'peak_det_likelihood:NUM_EIG_COMPONENTS');
end

function test_long_records_agree(tc)
d = tc.TestData;
[p, idx, ~, lik] = peak_det_likelihood_long_recs(d.x, d.fs, 4.0, 1.0);
tc.verifySize(p, size(d.x)); tc.verifySize(lik, size(d.x));
for k = d.r(2 : end-1), tc.verifyLessThanOrEqual(min(abs(idx - k)), 2); end
end

function test_gp_denoisers_reduce_noise(tc)
d = tc.TestData;
rng(1);
noisy = d.x + 0.1 * randn(size(d.x));
peaks = zeros(size(d.x)); peaks(d.r) = 1;
[post, ~, nvar] = ecg_den_phase_domain_gp(noisy, peaks, struct('BEAT_AVG_METHOD', 'MEAN'));
tc.verifyGreaterThan(nvar, 0); tc.verifyLessThan(std(post - d.x), std(noisy - d.x));
[post, ~, nvar] = ecg_den_time_domain_gp(noisy, peaks, struct('BEAT_AVG_METHOD', 'MEAN'));
tc.verifyGreaterThan(nvar, 0); tc.verifyLessThan(std(post - d.x), std(noisy - d.x));
tc.verifyError(@() ecg_den_time_domain_gp(noisy, peaks, struct('BEAT_AVG_METHOD', 'MEAN', 'NOISE_VAR_EST_METHOD', 'BOGUS')), ?MException);
end

function test_peak_det_likelihood_non_default_options(tc)
% options that errored before 2026 (undefined fields or variables)
d = tc.TestData;
[~, idx0, cons0, lik0] = peak_det_likelihood(d.x, d.fs);
same_as_default = {struct('OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC', true), struct('OMIT_LOW_POWER_BEATS', true), ...
    struct('OMIT_LOW_CORRCOEF_BEATS', true), struct('OMIT_LOW_CORR_BEATS', true), ...
    struct('OMIT_LOW_AMP_PEAKS_PRCTL_ABS', true), struct('OMIT_HIGH_STD_AMP', true), ...
    struct('peak_amps_hist_prctile', 25.0), struct('power_env_wlen2', 0.075), ...
    struct('left_pad_len', d.fs, 'right_pad_len', d.fs), struct('saturate', true, 'sat_k_sigma', [])};
for k = 1 : numel(same_as_default)
    [~, idx, cons, lik] = peak_det_likelihood(d.x, d.fs, same_as_default{k});
    tc.verifyEqual(idx, idx0); tc.verifyEqual(cons, cons0); tc.verifyEqual(lik, lik0, 'AbsTol', 1e-12);
end
others = {struct('saturate', false), struct('saturate', false, 'filter_type', 'BYPASS'), ...
    struct('peak_amps_hist_prctile', 40.0), struct('NUM_VOTES_TO_KEEP_PEAK', 5), ...
    struct('left_pad_len', 100, 'right_pad_len', 50), ...
    struct('OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC', false, 'OMIT_LOW_AMP_PEAKS_PRCTL_FRAC', false, 'OMIT_LOW_CORR_BEATS', false)};
for k = 1 : numel(others)
    [~, idx, cons, lik] = peak_det_likelihood(d.x, d.fs, others{k});
    tc.verifySize(lik, size(d.x));
    for j = d.r(2 : end-1)
        tc.verifyLessThanOrEqual(min(abs(idx - j)), 2);
        tc.verifyLessThanOrEqual(min(abs(cons - j)), 2);
    end
end
tc.verifyError(@() peak_det_likelihood(d.x, d.fs, struct('NUM_VOTES_TO_KEEP_PEAK', 100)), ?MException); % more votes than voting algorithms
end

function test_peak_det_likelihood_omits_beats_most_impacted_by_pre_proc(tc)
% item 61: OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC omits the beats whose pre/post filter power
% ratio exceeds the threshold (it kept them, and omitted the unaffected beats). Only this
% criterion votes (the others off) and a peak needs every vote (threshold 1).
fs = 500;
t = (0 : 10*fs - 1) / fs;
r = 0.5 : 0.8 : 10; % R peaks every 0.8 s
x = sum(exp(-(t - r').^2 / (2 * 0.01^2)), 1);
k = 7; % a large 4.5 Hz burst on beat k, mostly removed by the QRS filter
x = x + 2.0 * sin(2*pi*4.5*(t - r(k))) .* exp(-(t - r(k)).^2 / (2 * 0.12^2));
off = {'ENHANCE_MATCHED_FILTER', 'OMIT_BEAT_HRV_INCR_BEATS', 'OMIT_BEAT_SNR_REDUC_BEATS', ...
    'OMIT_HIGH_STD_AMP', 'OMIT_LOW_AMP_PEAKS_PRCTL_ABS', 'OMIT_LOW_AMP_PEAKS_PRCTL_FRAC', ...
    'OMIT_LOW_CORRCOEF_BEATS', 'OMIT_LOW_CORR_BEATS', 'OMIT_LOW_POWER_BEATS', ...
    'OMIT_NEG_CORRCOEF_BEATS', 'RETURN_SIGNAL_PEAKS'};
params = struct('OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC', true, 'CONSENSUS_WEIGHTS_THRESHOLD', 1.0);
for j = 1 : numel(off)
    params.(off{j}) = false;
end
[~, idx, cons] = peak_det_likelihood(x, fs, params);
r_idx = round(r * fs) + 1;
tc.verifyEqual(numel(idx), numel(r)); % every beat detected before the refinement
tc.verifyGreaterThan(min(abs(cons - r_idx(k))), 0.1 * fs); % the impacted beat is omitted
for j = r_idx([1 : k-1, k+1 : end]) % the others are kept
    tc.verifyLessThanOrEqual(min(abs(cons - j)), 2);
end
% a user threshold above the burst beat's ratio keeps it (item 61: the threshold is a param)
params.pre_to_post_filter_power_ratio_th = 1e6;
[~, ~, cons_high] = peak_det_likelihood(x, fs, params);
for j = r_idx
    tc.verifyLessThanOrEqual(min(abs(cons_high - j)), 2);
end
end

function test_peak_det_likelihood_impacted_beats_params(tc)
% item 61: the OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC settings are params; the explicit
% defaults give bitwise the default result, a non-default threshold changes the vote
d = tc.TestData;
default = cell(1, 4);
explicit = cell(1, 4);
[default{:}] = peak_det_likelihood(d.x, d.fs);
[explicit{:}] = peak_det_likelihood(d.x, d.fs, struct('impacted_beats_low_cutoff', 3.0, ...
    'impacted_beats_high_cutoff', 50.0, 'pre_to_post_filter_power_ratio_th', 3.0, ...
    'impacted_beats_power_prctile', 90.0, 'impacted_beats_power_prctile_frac', 0.25));
tc.verifyEqual(explicit, default);
% threshold 0: the criterion votes against every beat, so the likelihood drops at the peaks
[~, ~, ~, lik0] = peak_det_likelihood(d.x, d.fs, struct('pre_to_post_filter_power_ratio_th', 0));
tc.verifyGreaterThan(max(abs(lik0 - default{4})), 0.05);
tc.verifyTrue(all(lik0 <= default{4} + 1e-12));
end

function test_optimal_smoothness_factor_modes_4_to_7(tc)
% Modes 4 and 5 assign the costs at the returned factor (they were unassigned);
% modes 6 and 7 need an L-curve sweep (clear error for LCurveSweepLength < 1)
rng(0); xx = randn(50, 1); bb = 0.1 * randn(50, 1); ss = abs(randn(50, 1));
for len = [0 3]
    [pf4, cc4, ee4, lc4, le4] = optimal_smoothness_factor(xx, bb, ss, 4, 0.5, 0.2, 1.3, 1e-8, 250, 0.8, len, 25);
    [~, c0, e0] = optimal_smoothness_factor(xx, bb, ss, 0, pf4, 0, 1, 1e-8, 250, 1, 0, 25); % costs of lambda = pf4
    tc.verifyEqual([cc4, ee4], [c0, e0], 'RelTol', 1e-12); % smoothness, fidelity
    tc.verifyEqual(lc4, zeros(1, len)); tc.verifyEqual(le4, zeros(1, len));
    [pf5, cc5, ee5, lc5, le5] = optimal_smoothness_factor(xx, bb, ss, 5, 0.5, 0.2, 1.3, 1e-8, 250, 0.8, len, 25);
    [~, c0, e0] = optimal_smoothness_factor(xx, bb, ss, 0, pf5, 0, 1, 1e-8, 250, 1, 0, 25);
    tc.verifyEqual([cc5, ee5], [e0 / 50, c0], 'RelTol', 1e-12); % fidelity per sample, smoothness
    tc.verifyEqual(lc5, zeros(1, len)); tc.verifyEqual(le5, zeros(1, len));
end
x = sin(2*pi*(0:399)/100) + 0.1 * randn(1, 400);
for m = [4 5]
    [~, s2, ~, ~, cc1, ee1, cc2, ee2] = ecg_den_seg_wise_smoother_adaptive(x, 1.0, m);
    tc.verifySize(s2, size(x)); tc.verifyTrue(all(isfinite([cc1, ee1, cc2, ee2])));
end
for m = [6 7]
    tc.verifyError(@() optimal_smoothness_factor(xx, bb, ss, m, 0.5, 0, 1, 1e-8, 250, 1, 0, 25), 'optimal_smoothness_factor:LCurveSweepLength');
    tc.verifyError(@() ecg_den_seg_wise_smoother_adaptive(x, 1.0, m), 'optimal_smoothness_factor:LCurveSweepLength');
    tc.verifyError(@() ecg_den_seg_wise_smoother_filtfilt(x, 1.0, m), 'optimal_smoothness_factor:LCurveSweepLength');
    [~, s2] = ecg_den_seg_wise_smoother_adaptive(x, 1.0, m, [], [], [], [], [], 20);
    tc.verifyTrue(all(isfinite(s2)));
end
end

function test_optimal_smoothness_factor_mode5_returns_lambda(tc)
% matlab_issues item 71: mode 5 (gamma = SmoothnessFactor * rms/signorm) returns
% lambda = 1/gamma, as modes 1, 3 and 7; it returned gamma, so a louder segment
% was smoothed more. Mode 5 with gamma0 = 0.5 equals mode 4 with lambda0 = 2;
% legacy = true keeps the former value
n = (1:50)'; xx = sin(0.3 * n); bb = 0.1 * cos(0.7 * n); ss = 1 + (n - 1) / 49;
c = [0.5 1 2]; pf5 = zeros(1, 3);
for k = 1 : 3
    pf5(k) = optimal_smoothness_factor(c(k) * xx, bb, ss, 5, 0.5, 0.2, 1.3, 1e-8, 250, 1, 0, 25);
    pf5_ff = optimal_smoothness_factor(c(k) * xx, bb, ss, 5, 0.5, 0.2, 1.3, 1e-8, 250, 0.8, 0, 25);
    pf4 = optimal_smoothness_factor(c(k) * xx, bb, ss, 4, 2.0, 0.2, 1.3, 1e-8, 250, 0.8, 0, 25);
    tc.verifyEqual(pf5_ff, pf4, 'RelTol', 1e-12);
end
tc.verifyEqual(pf5([1 3]), [2 * pf5(2), pf5(2) / 2], 'RelTol', 1e-12);
old = optimal_smoothness_factor(xx, bb, ss, 5, 0.5, 0.2, 1.3, 1e-8, 250, 1, 0, 25, true);
tc.verifyEqual(old, 1 / 1.3 * sqrt(1 / 50) * norm(xx) * 0.5);
new = optimal_smoothness_factor(xx, bb, ss, 5, 0.5, 0.2, 1.3, 1e-8, 250, 1, 0, 25);
tc.verifyEqual(new, 1 / old, 'RelTol', 1e-14);
for m = [0 1 2 3 4 6 7] % legacy changes mode 5 only
    a = cell(1, 5); b = cell(1, 5);
    [a{:}] = optimal_smoothness_factor(xx, bb, ss, m, 0.5, 0.2, 1.3, 1e-8, 250, 0.8, 3, 25);
    [b{:}] = optimal_smoothness_factor(xx, bb, ss, m, 0.5, 0.2, 1.3, 1e-8, 250, 0.8, 3, 25, true);
    tc.verifyEqual(b, a);
end
t = 0:399;
x = sin(2*pi*t/100) + 0.1 * sin(2*pi*0.37*t);
[~, y5] = ecg_den_seg_wise_smoother_adaptive(x, 0.5, 5);
[~, y4] = ecg_den_seg_wise_smoother_adaptive(x, 2.0, 4);
tc.verifyEqual(y5, y4, 'AbsTol', 1e-10);
[~, y5old] = ecg_den_seg_wise_smoother_adaptive(x, 0.5, 5, [], [], [], [], [], [], [], true);
tc.verifyGreaterThan(max(abs(y5old - y5)), 1e-3);
ws = warning('off', 'all'); cw = onCleanup(@() warning(ws)); % deprecated wrappers: legacy = true
[~, y5dep] = ECGSmoothnessPriorsDenoiserBW(x, 0.5, 5);
tc.verifyEqual(y5dep, y5old);
tc.verifyEqual(OptimalSmoothnessFactor(xx, bb, ss, 5, 0.5, 0.2, 1.3, 1e-8, 250, 1, 0, 25), old);
[~, f5] = ecg_den_seg_wise_smoother_filtfilt(x, 0.5, 5);
[~, f4] = ecg_den_seg_wise_smoother_filtfilt(x, 2.0, 4);
tc.verifyEqual(f5, f4, 'AbsTol', 1e-10);
end

function test_seg_wise_smoothers_all_zero_segment_modes_4_5(tc)
% An all-zero segment gives an infinite factor in modes 4 and 5; the
% forgetting step of the next segment gave NaN (1*pf + 0*Inf) and every later
% factor was NaN. Now applied only for a finite previous factor (as modes 2, 3,
% 6, 7); legacy = true keeps the NaN
t = 0:999;
x = sin(2*pi*t/100) + 0.1 * sin(2*pi*0.37*t);
x(301:500) = 0;
for mf = [4 2.0; 5 0.5]'
    [a1, a2, ~, l2] = ecg_den_seg_wise_smoother_adaptive(x, mf(2), mf(1), 2, 100);
    tc.verifyTrue(any(isinf(l2)) && all(isfinite(a1)) && all(isfinite(a2)));
    f = cell(1, 3);
    [f{:}] = ecg_den_seg_wise_smoother_filtfilt(x, mf(2), mf(1), 2, 100);
    tc.verifyTrue(all(cellfun(@(v) all(isfinite(v)), f)));
end
[~, o2] = ecg_den_seg_wise_smoother_adaptive(x, 2.0, 4, 2, 100, [], [], [], [], [], true);
tc.verifyTrue(any(isnan(o2)));
end

function test_seg_wise_smoother_filtfilt_infinite_factor(tc)
% matlab_issues item 72: an infinite factor (mode 3, segment energy below the
% noise level) gives the limits of the adaptive smoother (null-space
% projection, then -D\b; item 148), and x_smoothed3 the recursive filter
% output; legacy = true keeps the unfiltered segment
t = 0:399;
x = sin(2*pi*t/100) + 0.1 * sin(2*pi*0.37*t);
x(201:end) = 0.05 * x(201:end); % quiet second half: infinite factor there only
for sigma2 = [100 1e-3] % all segments infinite; a mix of infinite and finite factors
    [s1, s2, s3, ~, g2] = ecg_den_seg_wise_smoother_filtfilt(x, sigma2, 3);
    [a1, a2] = ecg_den_seg_wise_smoother_adaptive(x, sigma2, 3);
    inf2 = isinf(g2);
    tc.verifyTrue(any(inf2)); tc.verifyEqual(all(inf2), sigma2 == 100);
    tc.verifyEqual(s1, a1, 'AbsTol', 1e-12);
    tc.verifyEqual(s2, a2, 'AbsTol', 1e-12);
    tc.verifyTrue(all(isfinite(s3)) && all(s3(inf2) ~= x(inf2)));
    [o1, o2, o3, h1, h2] = ecg_den_seg_wise_smoother_filtfilt(x, sigma2, 3, [], [], [], [], [], true);
    tc.verifyTrue(any(isinf(h2)));
    tc.verifyEqual(o1(isinf(h1)), x(isinf(h1)));
    tc.verifyEqual(o2(isinf(h2)), x(isinf(h2)));
    tc.verifyEqual(o3(isinf(h2)), x(isinf(h2)));
end
new = cell(1, 3); old = cell(1, 3); % finite factors: legacy has no effect
[new{:}] = ecg_den_seg_wise_smoother_filtfilt(x, 100, 0);
[old{:}] = ecg_den_seg_wise_smoother_filtfilt(x, 100, 0, [], [], [], [], [], true);
tc.verifyEqual(old, new);
ws = warning('off', 'all'); cw = onCleanup(@() warning(ws)); % deprecated wrapper: legacy = true
dep = cell(1, 3); leg = cell(1, 3);
[dep{:}] = ECGSmoothnessPriorsDenoiserBWFiltFilt(x, 1e-3, 3);
[leg{:}] = ecg_den_seg_wise_smoother_filtfilt(x, 1e-3, 3, [], [], [], [], [], true);
tc.verifyEqual(dep, leg);
end

function test_seg_wise_smoother_infinite_factor_is_the_limit(tc)
% matlab_issues item 148: lambda = Inf gives the limit of the finite-lambda
% solution: lambda = 1e8 agrees to round-off level (20-sample segments) and
% closer than lambda = 1e6, for difference orders 1, 2 and 3; the first round
% is the least-squares polynomial of degree order - 1 of each segment (the
% segment mean, used before, only for order 1, kept with legacy = true)
t = 0:199;
x = sin(2*pi*t/80) + 0.3*cos(2*pi*t/23) + 0.01*t;
seg = 20;
rel = @(a, b) max(abs(a - b))/max(abs(b));
for order = 1 : 3
    [i1, i2, l1] = ecg_den_seg_wise_smoother_adaptive(x, Inf, 0, order, seg);
    tc.verifyTrue(all(isinf(l1)));
    [f1, f2] = ecg_den_seg_wise_smoother_adaptive(x, 1e8, 0, order, seg);
    [g1, g2] = ecg_den_seg_wise_smoother_adaptive(x, 1e6, 0, order, seg);
    tc.verifyLessThan([rel(i1, f1), rel(i2, f2)], 1e-5);
    tc.verifyLessThan([rel(i1, f1), rel(i2, f2)], [rel(i1, g1), rel(i2, g2)]/10);
    [~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, knots0] = ecg_den_seg_wise_smoother_adaptive(x, Inf, 0, order, seg);
    for k = 1 : length(knots0) - 1
        n = knots0(k) : knots0(k + 1) - 1;
        tc.verifyEqual(i1(n), polyval(polyfit(n, x(n), order - 1), n), 'AbsTol', 1e-9);
    end
    [o1, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, knots0] = ecg_den_seg_wise_smoother_adaptive(x, Inf, 0, order, seg, [], [], [], [], [], true);
    for k = 1 : length(knots0) - 1
        n = knots0(k) : knots0(k + 1) - 1;
        tc.verifyEqual(o1(n), repmat(mean(x(n)), size(n)), 'AbsTol', 1e-12);
    end
end
% filtfilt variant (all factors infinite in mode 3): the same first round,
% the least-squares line of each segment (default order 2)
t = 0:399; x = sin(2*pi*t/100) + 0.1*sin(2*pi*0.37*t);
[s1, ~, ~, h1] = ecg_den_seg_wise_smoother_filtfilt(x, 100, 3);
[a1, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, ~, knots0] = ecg_den_seg_wise_smoother_adaptive(x, 100, 3);
tc.verifyTrue(all(isinf(h1))); tc.verifyEqual(s1, a1, 'AbsTol', 1e-12);
for k = 1 : length(knots0) - 1
    n = knots0(k) : knots0(k + 1) - 1;
    tc.verifyEqual(s1(n), polyval(polyfit(n, x(n), 1), n), 'AbsTol', 1e-9);
end
end

function test_seg_wise_smoother_first_order_difference(tc)
% DiffOrder = 1 (spdiags error before); one segment: y = (I + lambda^2 D'D) \ x
rng(1); x = sin(2*pi*(0:99)/50) + 0.1 * randn(1, 100); lambda = 2;
[y, y1] = ecg_den_seg_wise_smoother(x, 1, 100, lambda);
D = diff(eye(100));
tc.verifyEqual(y1, ((eye(100) + lambda^2 * (D' * D)) \ x')', 'AbsTol', 1e-10);
tc.verifySize(y, size(x)); tc.verifyLessThan(std(diff(y)), std(diff(x)));
lastwarn(''); ws = warning('on', 'all'); c = onCleanup(@() warning(ws));
ecg_den_seg_wise_smoother(x, 2, 50); % default lambda: the warning shows its value
tc.verifyEqual(lastwarn, 'Unspecified lambda set to: 1');
end

function test_time_domain_gp_plot_option(tc)
% The plot branch used params.bins (not a parameter of this filter)
d = tc.TestData; rng(1);
peaks = zeros(size(d.x)); peaks(d.r) = 1;
fv = get(0, 'DefaultFigureVisible'); set(0, 'DefaultFigureVisible', 'off');
c = onCleanup(@() set(0, 'DefaultFigureVisible', fv));
before = findall(0, 'Type', 'figure');
post = ecg_den_time_domain_gp(d.x + 0.05 * randn(size(d.x)), peaks, struct('BEAT_AVG_METHOD', 'MEAN', 'plotresults', true));
close(setdiff(findall(0, 'Type', 'figure'), before));
tc.verifySize(post, size(d.x));
end

function test_peak_det_likelihood_item25_filters_on_sample_ecg(tc)
% item 25: the matched filters (output cropped to the unpadded length) and BYPASS with the
% default saturation (NaN from a zero residual) crashed; on a sample 12-lead ECG they find every
% R peak of the default detector within 50 ms
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))); % the repository root
f = fullfile(root, 'datasets', 'sample-data', 'ecg_0006.mat');
tc.assumeTrue(exist(f, 'file') == 2, 'datasets/ not available');
d = load(f, 'data');
x = double(d.data); fs = 500;
[~, ~, ref] = peak_det_likelihood(x, fs);
tc.verifyGreaterThanOrEqual(numel(ref), 10);
filters = {'GAUSSIAN_MATCHED_FILTER', 'MULT_MATCHED_FILTER_ENV', 'BYPASS'};
for m = 1 : numel(filters)
    [peaks, ~, cons, lik] = peak_det_likelihood(x, fs, struct('filter_type', filters{m}));
    tc.verifySize(peaks, [1 size(x, 2)]); tc.verifySize(lik, [1 size(x, 2)]);
    tc.verifyTrue(all(isfinite(lik)), filters{m});
    for k = ref
        tc.verifyLessThanOrEqual(min(abs(cons - k)), 0.05 * fs, filters{m});
    end
end
end

function test_peak_det_likelihood_matched_filters_align_padded_segments(tc)
% item 25: peak_det_likelihood_long_recs passes the neighbouring samples as left_pad/right_pad;
% the matched filter output of a padded segment equals the filter of the whole record over the
% segment (and pads, away from the FIR half-span at the ends), so the segments join seamlessly.
% The filter is the local function preprocess_filter of peak_det_likelihood, copied from its
% source into a temporary function file.
src = fileread(which('peak_det_likelihood'));
i0 = strfind(src, 'function [data_filtered_padded, params] = preprocess_filter(');
tc.assertNumElements(i0, 1);
i1 = regexp(src(i0 + 1 : end), '\nfunction ', 'once');
code = strrep(src(i0 : i0 + i1 - 1), '= preprocess_filter(', '= pdl_preprocess_filter_copy(');
folder = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
fid = fopen(fullfile(folder, 'pdl_preprocess_filter_copy.m'), 'w');
fwrite(fid, code); fclose(fid);
tc.applyFixture(matlab.unittest.fixtures.PathFixture(folder));
d = tc.TestData;
x = d.x; fs = d.fs;
first = 4 * fs + 1; last = 8 * fs; pad = fs;
half = round(0.05 * fs); % FIR half-span of the default gaus_match_filt_span (0.1 s)
filters = {'GAUSSIAN_MATCHED_FILTER', 'MULT_MATCHED_FILTER_ENV'};
for m = 1 : numel(filters)
    p = struct('filter_type', filters{m}, 'verbose', false, 'PLOT_DIAGNOSTIC', false);
    whole = pdl_preprocess_filter_copy(x, fs, numel(x), p);
    seg = pdl_preprocess_filter_copy(x(first - pad : last + pad), fs, last - first + 1, p);
    tc.verifySize(seg, [1 last - first + 1 + 2 * pad], filters{m});
    tc.verifyEqual(seg(half + 2 : end - half - 1), whole(first - pad + half + 1 : last + pad - half - 1), ...
        'AbsTol', 1e-12 * max(abs(whole)), filters{m});
end
end

function test_peak_det_likelihood_beat_std_and_corrcoef_flags(tc)
% item 25: the 'BEAT-STD' vote ran under OMIT_LOW_CORRCOEF_BEATS; it has its own flag
% OMIT_BEAT_STD_OUTLIER_BEATS, and the 'CORRCOEF' vote keeps OMIT_LOW_CORRCOEF_BEATS. Beat k is
% inverted (its power envelope is normal: only CORRCOEF omits it), beat j is wider (its envelope
% differs: only BEAT-STD omits it). Only these votes run and a peak needs every vote.
fs = 250;
t = (0 : 24*fs - 1) / fs;
r = 0.5 : 0.8 : 24;
k = 15; j = 21; % beats 14 and 20 of the 0-based Python test
amp = ones(size(r)); width = 0.01 * ones(size(r));
amp(k) = -1; width(j) = 0.02;
x = sum(amp' .* exp(-(t - r').^2 ./ (2 * width'.^2)), 1);
off = {'ENHANCE_MATCHED_FILTER', 'OMIT_BEAT_HRV_INCR_BEATS', 'OMIT_BEAT_SNR_REDUC_BEATS', ...
    'OMIT_HIGH_STD_AMP', 'OMIT_LOW_AMP_PEAKS_PRCTL_ABS', 'OMIT_LOW_AMP_PEAKS_PRCTL_FRAC', ...
    'OMIT_LOW_CORR_BEATS', 'OMIT_LOW_POWER_BEATS', 'OMIT_NEG_CORRCOEF_BEATS', ...
    'OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC', 'RETURN_SIGNAL_PEAKS'};
params = struct('CONSENSUS_WEIGHTS_THRESHOLD', 1.0);
for m = 1 : numel(off), params.(off{m}) = false; end
r_idx = round(r * fs) + 1;
kept = @(beat_std, corrcoef) kept_beats(x, fs, params, beat_std, corrcoef, r_idx([k j]));
tc.verifyEqual(kept(false, false), [true true]);
tc.verifyEqual(kept(true, false), [true false]); % BEAT-STD alone omits the wide beat
tc.verifyEqual(kept(false, true), [false true]); % CORRCOEF alone omits the inverted beat
tc.verifyEqual(kept(true, true), [false false]);
% backward compatibility: OMIT_LOW_CORRCOEF_BEATS = false alone switches off both votes (as
% before 2026), and weight_OMIT_LOW_CORRCOEF_BEATS alone weights both
given = {struct('OMIT_LOW_CORRCOEF_BEATS', false), struct('weight_OMIT_LOW_CORRCOEF_BEATS', 3.0), struct()};
explicit = {struct('OMIT_LOW_CORRCOEF_BEATS', false, 'OMIT_BEAT_STD_OUTLIER_BEATS', false), ...
    struct('weight_OMIT_LOW_CORRCOEF_BEATS', 3.0, 'weight_OMIT_BEAT_STD_OUTLIER_BEATS', 3.0), ...
    struct('OMIT_LOW_CORRCOEF_BEATS', true, 'OMIT_BEAT_STD_OUTLIER_BEATS', true, ...
    'weight_OMIT_LOW_CORRCOEF_BEATS', 1.0, 'weight_OMIT_BEAT_STD_OUTLIER_BEATS', 1.0)};
for m = 1 : numel(given)
    a = cell(1, 4); b = cell(1, 4);
    [a{:}] = peak_det_likelihood(x, fs, given{m});
    [b{:}] = peak_det_likelihood(x, fs, explicit{m});
    tc.verifyEqual(a, b);
end
end

function out = kept_beats(x, fs, params, beat_std, corrcoef, beats)
params.OMIT_BEAT_STD_OUTLIER_BEATS = beat_std;
params.OMIT_LOW_CORRCOEF_BEATS = corrcoef;
[~, ~, cons] = peak_det_likelihood(x, fs, params);
out = arrayfun(@(b) min(abs(cons - b)) <= 2, beats);
end

function test_peak_det_likelihood_hrv_incr_candidate(tc)
% item 166: the OMIT_BEAT_HRV_INCR_BEATS vote tested only the beat whose removal maximized the
% envelope beat SNR; HRV_INCR_CANDIDATE 'RR' tests the beat whose removal minimizes the RR STD.
% An extra beat of normal morphology 150 samples after a regular beat disturbs the rhythm only:
% the 'RR' vote omits the extra beat, the 'SNR' vote omits the regular beat before it instead
% (a vote moves the likelihood by its share of the weight, 3/15). 1-based samples here.
fs = 500; n = 5000;
regular = (250 : 400 : n - 101) + 1;
extra = 2400 + 1;
t = 0 : n - 1;
pk = sort([regular, extra]);
x = sum(exp(-0.5 * ((t + 1 - pk') / 4).^2), 1);
x = x + 0.01 * sin(2*pi*37*t/fs) + 0.005 * cos(2*pi*53*t/fs);
default = cell(1, 4); snr = cell(1, 4); rr = cell(1, 4);
[default{:}] = peak_det_likelihood(x, fs);
[snr{:}] = peak_det_likelihood(x, fs, struct('HRV_INCR_CANDIDATE', 'SNR'));
[rr{:}] = peak_det_likelihood(x, fs, struct('HRV_INCR_CANDIDATE', 'RR'));
tc.verifyEqual(default, snr);
empty = cell(1, 4);
[empty{:}] = peak_det_likelihood(x, fs, struct('HRV_INCR_CANDIDATE', '')); % empty: the default
tc.verifyEqual(empty, default);
before = 2250 + 1;
others = regular(regular ~= before);
tc.verifyEqual(snr{4}(extra) - rr{4}(extra), 3/15, 'AbsTol', 1e-12);
tc.verifyEqual(rr{4}(before) - snr{4}(before), 3/15, 'AbsTol', 1e-12);
tc.verifyEqual(snr{4}(others), rr{4}(others), 'AbsTol', 1e-12);
tc.verifyError(@() peak_det_likelihood(x, fs, struct('HRV_INCR_CANDIDATE', 'AMP')), 'peak_det_likelihood:HRV_INCR_CANDIDATE');
end
