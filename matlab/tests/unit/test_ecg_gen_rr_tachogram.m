function tests = test_ecg_gen_rr_tachogram
% ecg_gen_rr_tachogram: exact moments, Hermitian design, LF/HF spectrum, reproducibility and input checks
tests = functiontests(localfunctions);
end

function setupOnce(tc)
% Typical values of McSharry et al. (2003): 60 bpm +- 1 bpm, LF 0.1 Hz, HF 0.25 Hz, widths 0.01 Hz, LF/HF 0.5
tc.TestData.p = struct('hr_mean', 60, 'hr_std', 1, 'f_lf', 0.1, 'f_hf', 0.25, 'c_lf', 0.01, ...
    'c_hf', 0.01, 'lf_hf_ratio', 0.5);
end

function varargout = gen(N, fs, p)
[varargout{1 : nargout}] = ecg_gen_rr_tachogram(N, fs, p.hr_mean, p.hr_std, p.f_lf, p.f_hf, ...
    p.c_lf, p.c_hf, p.lf_hf_ratio);
end

function p = with(p, varargin)
for k = 1 : 2 : numel(varargin)
    p.(varargin{k}) = varargin{k + 1};
end
end

function test_exact_mean_and_std(tc)
for N = [2 3 4 5 127 128 1001 1024]
    rng(3);
    [rr, S, f] = gen(N, 1, tc.TestData.p);
    tc.verifySize(rr, [1 N]);
    tc.verifySize(S, [1 floor(N/2) + 1]);
    tc.verifySize(f, [1 floor(N/2) + 1]);
    tc.verifyEqual(f, (0 : floor(N/2)) / N, 'AbsTol', 1e-15);
    tc.verifyEqual(mean(rr), 1, 'RelTol', 1e-13);
    tc.verifyEqual(std(rr), 60 * 1 / 60^2, 'RelTol', 1e-12);
end
end

function test_matches_explicit_cosine_sum(tc)
% The series is the cosine sum of the design: amplitudes sqrt(S), phases 2 pi u, real Nyquist bin
fs = 2.5;
p = with(tc.TestData.p, 'c_lf', 0.2, 'c_hf', 0.3); % wide lobes so that every bin carries power
for N = [6 7]
    rng(11);
    u = rand(floor(N/2), 1);
    rng(11);
    [rr, S] = gen(N, fs, p);
    n = 0 : N - 1;
    x = zeros(1, N);
    for k = 1 : ceil(N/2) - 1
        x = x + 2 * sqrt(S(k + 1)) * cos(2 * pi * k * n / N + 2 * pi * u(k));
    end
    if mod(N, 2) == 0
        x = x + sqrt(S(N/2 + 1)) * (1 - 2 * (u(end) >= 0.5)) * (-1).^n;
    end
    x = x - mean(x);
    rr_mean = 60 / p.hr_mean; rr_std = 60 * p.hr_std / p.hr_mean^2;
    tc.verifyEqual(rr, rr_mean + rr_std * x / std(x), 'RelTol', 1e-12);
end
end

function test_amplitude_spectrum_is_the_design(tc)
% |DFT| of the centered series is proportional to sqrt(S): only the phases are random
for N = [500 501]
    rng(5);
    [rr, S] = gen(N, 2, with(tc.TestData.p, 'c_lf', 0.05, 'c_hf', 0.08));
    A = abs(fft(rr - mean(rr)));
    A = A(1 : floor(N/2) + 1);
    k = find(S > 1e-6 * max(S));
    k = k(k > 1); % the DC bin is zero by design
    ratio = A(k) ./ sqrt(S(k));
    tc.verifyEqual(ratio, ratio(1) * ones(size(ratio)), 'RelTol', 1e-8);
    tc.verifyLessThan(A(1), 1e-12);
end
end

function test_lf_hf_peaks_and_power_ratio(tc)
rng(1);
fs = 4;
p = with(tc.TestData.p, 'hr_mean', 70, 'hr_std', 3, 'c_hf', 0.02);
[rr, S, f] = gen(2^16, fs, p);
[fw, P] = welch_hann(rr - mean(rr), fs, 4096);
lo = fw > 0.04 & fw < 0.17; hi = fw > 0.17 & fw < 0.4;
flo = fw(lo); fhi = fw(hi);
[~, klo] = max(P(lo)); [~, khi] = max(P(hi));
tc.verifyEqual(flo(klo), p.f_lf, 'AbsTol', 0.005);
tc.verifyEqual(fhi(khi), p.f_hf, 'AbsTol', 0.005);
tc.verifyEqual(sum(P(lo)) / sum(P(hi)), p.lf_hf_ratio, 'RelTol', 0.1);
% The design PSD (s^2/Hz) integrates to rr_std^2, with the LF/HF split of the ratio
rr_std = 60 * p.hr_std / p.hr_mean^2;
tc.verifyEqual(trapz(f, S), rr_std^2, 'RelTol', 1e-6);
l = f < 0.17; h = f > 0.17;
tc.verifyEqual(trapz(f(l), S(l)) / trapz(f(h), S(h)), p.lf_hf_ratio, 'RelTol', 1e-3);
end

function test_pure_hf_and_constant_series(tc)
rng(2);
[~, S, f] = gen(4096, 1, with(tc.TestData.p, 'lf_hf_ratio', 0));
tc.verifyLessThan(max(S(abs(f - 0.1) < 0.03)), 1e-20 * max(S));
[rr, S] = gen(100, 1, with(tc.TestData.p, 'hr_mean', 75, 'hr_std', 0));
tc.verifyEqual(rr, 0.8 * ones(1, 100));
tc.verifyFalse(any(S));
end

function test_reproducible_with_seed(tc)
p = tc.TestData.p;
rng(7); a = gen(300, 1.5, p);
rng(7); b = gen(300, 1.5, p);
c = gen(300, 1.5, p);
tc.verifyEqual(a, b);
tc.verifyGreaterThan(max(abs(b - c)), 1e-6);
end

function test_draws_floor_half_n_uniforms(tc)
p = with(tc.TestData.p, 'c_lf', 0.1, 'c_hf', 0.1);
for N = [10 11]
    rng(4);
    gen(N, 1, p);
    s1 = rng;
    rng(4);
    rand(floor(N/2), 1);
    tc.verifyEqual(rng, s1);
end
end

function test_input_validation(tc)
p = tc.TestData.p;
bad = {{1, 1, struct()}, {10.5, 1, struct()}, {NaN, 1, struct()}, {[10 20], 1, struct()}, ...
    {100, 0, struct()}, {100, -1, struct()}, {100, Inf, struct()}, ...
    {100, 1, struct('hr_mean', 0)}, {100, 1, struct('hr_std', -1)}, ...
    {100, 1, struct('c_lf', 0)}, {100, 1, struct('c_hf', -0.01)}, ...
    {100, 1, struct('f_hf', 0.5)}, {100, 1, struct('f_lf', -0.1)}, ...
    {100, 1, struct('lf_hf_ratio', -0.5)}, {100, 1, struct('hr_std', NaN)}};
for k = 1 : numel(bad)
    b = bad{k};
    q = p;
    fn = fieldnames(b{3});
    for j = 1 : numel(fn)
        q.(fn{j}) = b{3}.(fn{j});
    end
    tc.verifyError(@() gen(b{1}, b{2}, q), 'OSET:ecg_gen_rr_tachogram:invalidInput');
end
end

function test_zero_design_spectrum_raises(tc)
% Lobes far narrower than the bin spacing and between bins: no power on the DFT grid
p = with(tc.TestData.p, 'f_lf', 0.15, 'f_hf', 0.25, 'c_lf', 1e-4, 'c_hf', 1e-4);
tc.verifyError(@() gen(10, 1, p), 'OSET:ecg_gen_rr_tachogram:zeroSpectrum');
end

function [fw, P] = welch_hann(x, fs, nseg)
% Welch PSD: periodic Hann window, 50% overlap, one-sided (s^2/Hz)
w = 0.5 - 0.5 * cos(2 * pi * (0 : nseg - 1) / nseg);
step = nseg / 2;
starts = 1 : step : numel(x) - nseg + 1;
P = zeros(1, nseg);
for s = starts
    seg = x(s : s + nseg - 1);
    seg = seg - mean(seg);
    P = P + abs(fft(seg .* w)).^2;
end
P = P / (numel(starts) * fs * sum(w.^2));
P = P(1 : nseg/2 + 1);
P(2 : end - 1) = 2 * P(2 : end - 1);
fw = (0 : nseg/2) * fs / nseg;
end
