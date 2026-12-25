function tests = test_ecg_core
% ECG phase, averaging, heart-rate and denoising tools
tests = functiontests(localfunctions);
end

function setupOnce(tc)
fs = 250;
[x, r] = ecg_like(fs, 12, 1.2);
peaks = zeros(1, length(x)); peaks(r) = 1;
tc.TestData = struct('fs', fs, 'x', x, 'r', r, 'peaks', peaks);
end

function test_phase(tc)
d = tc.TestData;
[phase, pp] = phase_calculator(d.peaks);
tc.verifyEqual(phase(d.r), zeros(size(d.r)), 'AbsTol', 1e-12);
tc.verifyTrue(all(phase >= -pi & phase <= pi) && all(pp >= 0 & pp < 2*pi));
tc.verifyEqual(exp(1i*phase_shifter(phase, 2*pi)), exp(1i*phase), 'AbsTol', 1e-12);
K = phase2kernel(phase, 10, 0);
tc.verifySize(K, [10 length(phase)]); tc.verifyTrue(all(sum(K, 1) == 1));
tc.verifyError(@() phase2kernel(phase, 0, 0.1), ?MException);
end

function test_average_beats(tc)
d = tc.TestData;
[mn, ~] = avg_beat_calculator(d.x, d.peaks, 20);
[~, imax] = max(mn);
tc.verifySize(mn, [1 40]); tc.verifyEqual(imax, 20);
tc.verifyError(@() avg_beat_calculator(d.x, d.peaks, 20, 'bogus'), ?MException);
phase = phase_calculator(d.peaks);
[m, ~, ~, ~, n] = avg_beat_calculator_phase_domain(d.x, phase, 100, 0);
[~, imax] = max(m);
tc.verifySize(m, [1 100]); tc.verifyEqual(sum(n), length(d.x)); tc.verifyTrue(any(imax == [50 51]));
end

function test_avg_beat_phase_domain_empty_bins(tc)
% matlab_issues item 67: empty phase bins are filled by circular linear interpolation over the
% non-empty bins, with a warning; three samples per non-empty bin k at its centre phase, values
% k + [-0.1 0 0.1] (mean and median k, SD 0.1)
bins = 20;
centres = 2*pi*(0 : bins - 1)/bins - pi;
make = @(full) deal(repelem(full, 3) + repmat([-0.1 0 0.1], 1, numel(full)), repelem(centres(full), 3));
% full coverage: no warning
[x, ph] = make(1 : bins);
tc.verifyWarningFree(@() avg_beat_calculator_phase_domain(x, ph, bins, 0));
% adjacent empty interior bins 10-12
full = setdiff(1 : bins, 10 : 12);
[x, ph] = make(full);
tc.verifyWarning(@() avg_beat_calculator_phase_domain(x, ph, bins, 0), 'avg_beat_calculator_phase_domain:emptyBins');
w = warning('off', 'avg_beat_calculator_phase_domain:emptyBins');
c = onCleanup(@() warning(w));
[m, sd, mp, md, n] = avg_beat_calculator_phase_domain(x, ph, bins, 0);
tc.verifyEqual(m, 1 : bins, 'AbsTol', 1e-12);
tc.verifyEqual(md, 1 : bins, 'AbsTol', 1e-12);
tc.verifyEqual(sd, 0.1*ones(1, bins), 'AbsTol', 1e-12);
tc.verifyEqual(mp, centres, 'AbsTol', 1e-12);
tc.verifyEqual(n(10 : 12), [6 6 6]);
% empty last bins 19-20: interpolated across +-pi between bins 18 and 1
[x, ph] = make(1 : 18);
[m, sd, mp, ~, n] = avg_beat_calculator_phase_domain(x, ph, bins, 0);
tc.verifyEqual(m(19 : 20), [(2*18 + 1)/3, (18 + 2*1)/3], 'AbsTol', 1e-12);
tc.verifyEqual(mp(19 : 20), centres(19 : 20), 'AbsTol', 1e-12);
tc.verifyTrue(all(sd >= 0) && all(diff(mp) > 0));
tc.verifyEqual(n(19 : 20), [6 6]);
% empty bin 1: phase -pi, interpolated between bins 20 and 2
[x, ph] = make(2 : bins);
[m, ~, mp] = avg_beat_calculator_phase_domain(x, ph, bins, 0);
tc.verifyEqual([m(1), mp(1)], [(20 + 2)/2, -pi], 'AbsTol', 1e-12);
end

function test_heart_rate_and_intermediate_peaks(tc)
d = tc.TestData;
tc.verifyEqual(hr_calculation(d.x, 1.2, d.fs, [], 'median'), 72, 'AbsTol', 2);
tc.verifyEqual(hr_calculation(d.x, 1.2, d.fs, 'POWER-ENVELOPE', 'median', struct('wlen', 10)), 72, 'AbsTol', 2);
tc.verifyError(@() hr_calculation(d.x, 1.2, d.fs, 'BOGUS'), ?MException);
tc.verifyEqual(hr_calculation(d.x, 1.2, d.fs, 'LOCAL-PEAKS-REFINED', 'mean', struct('wlen', 10)), 72, 'AbsTol', 2);
[~, idx] = peak_det_adaptive_hr(d.x, 1.2, d.fs);
for k = d.r(2 : end-1), tc.verifyLessThanOrEqual(min(abs(idx - k)), 2); end
[~, idx2] = peak_det_adaptive_hr(d.x, 1.2, d.fs, 1, [0.4 0.7]); % custom thresholds (open issue 6)
for k = d.r(2 : end-1), tc.verifyLessThanOrEqual(min(abs(idx2 - k)), 2); end
[~, i1] = peak_det_adaptive_hr(d.x, 1.2, d.fs, 1, [0.5 0.8]); [~, i2] = peak_det_adaptive_hr(d.x, 1.2, d.fs, 1);
tc.verifyEqual(i1, i2);
[ip, lag] = peak_det_intermed(-d.x, d.peaks, 40, 1, 1, 2);
tc.verifySize(ip, size(d.x)); tc.verifyGreaterThanOrEqual(length(lag), length(d.r));
end

function test_smoothers_preserve_smooth_signals(tc)
t = linspace(0, 1, 600);
x = sin(2*pi*2*t);
w = warning('off', 'all');
y = ecg_den_lti_smoother(x);
warning(w);
tc.verifyLessThan(max(abs(y(51 : end-50) - x(51 : end-50))), 0.05);
y = ecg_den_seg_wise_smoother([x; x], 2, 100, 1, 3, 3, false, false);
tc.verifySize(y, [2 600]); tc.verifyLessThan(max(max(abs(y(:, 11 : end-10) - [x(11 : end-10); x(11 : end-10)]))), 0.05);
rng(0);
ym = ecg_den_wavelet(x + 0.05 * randn(1, 600));
tc.verifySize(ym, size(x)); tc.verifyLessThan(std(ym - x), 0.05);
end

function test_optimal_smoothness_factor_modes(tc)
rng(0);
x = randn(1, 100); b = 0.1 * randn(1, 100); s = 1 + rand(1, 100);
[pf, ~, ~, lc] = optimal_smoothness_factor(x, b, s, 0, 2, inf, 1, 1e-6, 50, 1, 10, 5);
tc.verifyEqual(pf, 2); tc.verifySize(lc, [1 10]);
tc.verifyError(@() optimal_smoothness_factor(x, b, s, 9, 2, inf, 1, 1e-6, 50, 1, 10, 5), ?MException);
end

function test_findknots_and_polarity(tc)
x = [linspace(0, 1, 50), linspace(1, 0, 50)];
tc.verifyEqual(findknots(x, 3)', [1 50 100]);
tc.verifyError(@() findknots(x, 2), ?MException);
pos = zeros(1, 1000); pos(1 : 100 : end) = 1;
tc.verifyEqual(ecg_polarity([pos; -pos], 250)', [true false]);
end

function test_vcg_construction(tc)
e = randn(3, 50);
tc.verifyEqual(vcg_construction(e, {'Vx', 'Vy', 'Vz'}), e, 'AbsTol', 1e-12);
v2 = vcg_construction(e, {'Vx', 'Vy', 'Vz'}, struct('Vx', [1 1 0]));
tc.verifyGreaterThan(max(abs(v2(:) - e(:))), 1e-6);
tc.verifyError(@() vcg_construction(e, {'Vx', 'Vy', 'Q'}), ?MException);
end

function test_optimal_smoothness_factor_mode1_costs_at_returned_factor(tc)
% matlab_issues item 70: mode 1 (gamma = 4) returns lambda = 1/4; its costs equal those of
% mode 0 at lambda = 1/4 (cc and ee swap roles; cc is per sample)
rng(0); x = randn(1, 50); b = 0.1 * randn(1, 50); s = 1 + rand(1, 50);
[pf1, cc1, ee1] = optimal_smoothness_factor(x, b, s, 1, 4, inf, 1, 1e-6, 50, 1, 10, 5);
[pf0, cc0, ee0] = optimal_smoothness_factor(x, b, s, 0, 0.25, inf, 1, 1e-6, 50, 1, 10, 5);
tc.verifyEqual([pf1 pf0], [0.25 0.25]);
tc.verifyEqual([ee1, cc1 * 50], [cc0, ee0], 'RelTol', 1e-12);
end

function test_optimal_smoothness_factor_zero_singular_value(tc)
% A zero singular value (DC term of a DCT basis, in the null space of D) made the fidelity cost
% 0/0 = NaN at gamma = 0, so the bisection of modes 3 and 7 returned gamma = 1 (lambda = 1) for
% any noise level; it now converges to the discrepancy factor (Python twin in test_ecg_core.py)
n = (1 : 50)'; xx = 1 ./ n; bb = zeros(50, 1); ss = 2 - 2 * cos(pi * (n - 1) / 50);
tc.verifyEqual(ss(1), 0);
for sigma2 = [1e-4 1e-3] % lambda about 0.1 and 5 (1e-3 returned lambda = 1 before the fix)
    [pf, cc] = optimal_smoothness_factor(xx, bb, ss, 3, sigma2, inf, 1, 1e-10, 200, 1, 10, 5);
    tc.verifyTrue(isfinite(pf) && abs(pf - 1) > 0.05);
    tc.verifyEqual(cc, sigma2, 'RelTol', 1e-6); % fidelity cost per sample = noise variance
    [~, ~, ee0] = optimal_smoothness_factor(xx, bb, ss, 0, pf, inf, 1, 1e-10, 200, 1, 10, 5);
    tc.verifyEqual(ee0 / 50, sigma2, 'RelTol', 1e-6);
    [pf7, cc7] = optimal_smoothness_factor(xx, bb, ss, 7, sigma2, inf, 1, 1e-10, 200, 1, 10, 5);
    tc.verifyTrue(isfinite(pf7) && isfinite(cc7));
end
end
