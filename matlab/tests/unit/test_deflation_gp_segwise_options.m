function tests = test_deflation_gp_segwise_options
% Maintainer's decisions of 2026-12-22 (items 142, 147 and 149):
%   142: deflation_pica_den_kf: the smoother windows innov_wlen_s and r_adapt_wlen_s are optional
%        (default 0.5 s) and the observation covariance adaptation rate gamma (default 1) and the
%        forgetting time tau (s, default []) are optional inputs, so the adaptation window matters.
%   147: ecg_den_phase_domain_gp and ecg_den_time_domain_gp: the default percentile p of
%        NOISE_VAR_EST_METHOD 'PERCENTILE' is 50 percent (the median; it was 0.5 percent).
%   149: ecg_den_seg_wise_smoother_adaptive and _filtfilt: the channels are independent (one
%        carried smoothness factor and one reference RMS per channel); legacy keeps the coupling.
% Mirrored in python/tests/unit/test_deflation_gp_segwise_options.py.
tests = functiontests(localfunctions);
end

% ---- 142: deflation_pica_den_kf

function [xm, peaks, fs] = deflation_problem()
% two channels of a synthetic three-kernel ECG (fs = 500 Hz, 4 s, about 10 beats)
fs = 500; n = 2000; t = (0 : n - 1)/fs; w = 2*pi*1.2;
ph = angle(exp(1j*(w*t - pi)));
prm = [1 -0.2 0.3 0.1 0.1 0.3 0 -0.3 1.5];
ecg = zeros(1, n);
for k = 1 : 3
    ecg = ecg + prm(k)*exp(-angle(exp(1j*(ph - prm(6 + k)))).^2/(2*prm(3 + k)^2));
end
% deterministic "noise" (identical in MATLAB and Python)
xm = [ecg + 0.05*sin(2*pi*37*t); 0.5*ecg + 0.1*sin(2*pi*23*t + 0.4) + 0.05*cos(2*pi*3.1*t)];
peaks = double([false, diff(ph) < -pi]);
end

function test_deflation_kf_windows_are_optional(tc)
% the windows default to 0.5 s (formerly required: an error)
[xm, peaks, fs] = deflation_problem();
ws = warning('off', 'ecg_beat_fitter_gmm_auto_segments:singular'); c = onCleanup(@() warning(ws));
ref = deflation_pica_den_kf(xm, 1, peaks, 100, 0.7, fs, 'auto', 0.5, 0.5);
tc.verifyEqual(deflation_pica_den_kf(xm, 1, peaks, 100, 0.7, fs, 'auto'), ref);
tc.verifyEqual(deflation_pica_den_kf(xm, 1, peaks, 100, 0.7, fs, 'auto', [], []), ref);
% the explicit defaults gamma = 1, tau = [] give the default output
tc.verifyEqual(deflation_pica_den_kf(xm, 1, peaks, 100, 0.7, fs, 'auto', 0.5, 0.5, [], [], 1, []), ref);
end

function test_deflation_kf_gamma_makes_the_adaptation_window_matter(tc)
[xm, peaks, fs] = deflation_problem();
ws = warning('off', 'ecg_beat_fitter_gmm_auto_segments:singular'); c = onCleanup(@() warning(ws));
run = @(wlen, gamma, tau) deflation_pica_den_kf(xm, 1, peaks, 100, 0.7, fs, 'auto', 0.5, wlen, [], [], gamma, tau);
% without adaptation (gamma = 1) the window has no effect
tc.verifyEqual(run(0.1, 1, []), run(2, 1, []));
% with adaptation (gamma < 1) it changes the output, and so does a forgetting time
a = run(0.1, 0.9, []); b = run(2, 0.9, []);
tc.verifyGreaterThan(max(abs(a(:) - b(:))), 1e-9);
d = run(0.5, 1, 0.2); e = run(0.5, 1, []);
tc.verifyGreaterThan(max(abs(d(:) - e(:))), 1e-9);
tc.verifyError(@() run(0.5, 0, []), 'deflation_pica_den_kf:gamma');
tc.verifyError(@() run(0.5, 1.5, []), 'deflation_pica_den_kf:gamma');
tc.verifyError(@() run(0.5, 1, -1), 'deflation_pica_den_kf:tau');
end

% ---- 147: default percentile of the GP denoisers

function [x, peaks] = gp_problem()
% a synthetic ECG (fs = 500 Hz, 6 s) with beat-varying deterministic noise
fs = 500; n = 3000; t = (0 : n - 1)/fs; w = 2*pi*1.1;
ph = angle(exp(1j*(w*t - pi)));
x = exp(-ph.^2/(2*0.1^2)) + 0.2*exp(-(ph - 1.4).^2/(2*0.3^2)) + 0.05*sin(2*pi*31*t).*(1 + sin(2*pi*0.37*t));
peaks = double([false, ph(1 : end - 1) < 0 & ph(2 : end) >= 0]); % R-peaks at phase 0
end

function test_gp_percentile_default_is_the_median(tc)
[x, peaks] = gp_problem();
ws = warning('off', 'all'); c = onCleanup(@() warning(ws));
for f = {@ecg_den_phase_domain_gp, @ecg_den_time_domain_gp}
    fun = f{1};
    base = struct('BEAT_AVG_METHOD', 'MEAN', 'NOISE_VAR_EST_METHOD', 'PERCENTILE');
    [~, ~, v_def] = fun(x, peaks, base);
    p50 = base; p50.p = 50;
    [~, ~, v50] = fun(x, peaks, p50);
    p05 = base; p05.p = 0.5;
    [~, ~, v05] = fun(x, peaks, p05);
    tc.verifyEqual(v_def, v50);
    tc.verifyGreaterThan(v_def, v05); % the 0.5th percentile was almost the minimum STD
end
end

function test_gp_deprecated_wrappers_keep_the_former_percentile(tc)
[x, peaks] = gp_problem();
ws = warning('off', 'all'); c = onCleanup(@() warning(ws));
base = struct('BEAT_AVG_METHOD', 'MEAN', 'NOISE_VAR_EST_METHOD', 'PERCENTILE');
p05 = base; p05.p = 0.5;
[~, ~, a] = ECGPhaseDomainMAPFilter(x, peaks, base);
[~, ~, b] = ecg_den_phase_domain_gp(x, peaks, p05);
tc.verifyEqual(a, b);
[~, ~, a] = ECGTimeDomainMAPFilter(x, peaks, base);
[~, ~, b] = ecg_den_time_domain_gp(x, peaks, p05);
tc.verifyEqual(a, b);
end

% ---- 149: independent channels of the segment-wise smoothers

function x = segwise_problem()
% two channels of very different amplitudes (fs = 500 Hz, 4 s)
t = (0 : 1999)/500;
x = [sin(2*pi*1.3*t) + 0.2*sin(2*pi*40*t); 10*cos(2*pi*0.7*t) + 0.5*sin(2*pi*55*t + 0.3)];
end

function test_segwise_adaptive_channels_are_independent(tc)
x = segwise_problem();
% (mode, SmoothnessFactor, FORGETTING_FACTOR): naive adaptation (reference RMS), the forgetting
% factor, and the bisection bracket of mode 2 (whose effect is at the bisection accuracy)
cases = {4, 10, 1; 3, 0.01, 0.5; 2, 0.5, 1; 2, 0.5, 0.5; 5, 0.1, 0.7};
for k = 1 : size(cases, 1)
    [m, sf, ff] = cases{k, :};
    [~, y, l1, l2] = ecg_den_seg_wise_smoother_adaptive(x, sf, m, 2, 400, [], [], ff);
    for ch = 1 : 2
        [~, ys, l1s, l2s] = ecg_den_seg_wise_smoother_adaptive(x(ch, :), sf, m, 2, 400, [], [], ff);
        tc.verifyEqual(y(ch, :), ys, 'AbsTol', 1e-12*max(abs(ys)), sprintf('mode %d channel %d', m, ch));
        tc.verifyEqual(l1(ch, :), l1s, 'RelTol', 1e-12);
        tc.verifyEqual(l2(ch, :), l2s, 'RelTol', 1e-12);
    end
end
end

function test_segwise_filtfilt_channels_are_independent(tc)
x = segwise_problem();
cases = {4, 10, 1; 3, 0.01, 0.5; 2, 0.5, 1; 2, 0.5, 0.5};
for k = 1 : size(cases, 1)
    [m, sf, ff] = cases{k, :};
    [~, y2, y3, g1, g2] = ecg_den_seg_wise_smoother_filtfilt(x, sf, m, 2, 400, [], [], ff);
    for ch = 1 : 2
        [~, y2s, y3s, g1s, g2s] = ecg_den_seg_wise_smoother_filtfilt(x(ch, :), sf, m, 2, 400, [], [], ff);
        tc.verifyEqual(y2(ch, :), y2s, 'AbsTol', 1e-12*max(abs(y2s)), sprintf('mode %d channel %d', m, ch));
        tc.verifyEqual(y3(ch, :), y3s, 'AbsTol', 1e-12*max(abs(y3s)));
        tc.verifyEqual(g1(ch, :), g1s, 'RelTol', 1e-12);
        tc.verifyEqual(g2(ch, :), g2s, 'RelTol', 1e-12);
    end
end
end

function test_segwise_legacy_keeps_the_channel_coupling(tc)
% legacy = true (the deprecated wrappers): the second channel depends on the first in mode 4
x = segwise_problem();
[~, y] = ecg_den_seg_wise_smoother_adaptive(x, 10, 4, 2, 400, [], [], [], [], [], true);
[~, ys] = ecg_den_seg_wise_smoother_adaptive(x(2, :), 10, 4, 2, 400, [], [], [], [], [], true);
tc.verifyGreaterThan(max(abs(y(2, :) - ys)), 1e-6);
[~, y] = ecg_den_seg_wise_smoother_filtfilt(x, 10, 4, 2, 400, [], [], [], true);
[~, ys] = ecg_den_seg_wise_smoother_filtfilt(x(2, :), 10, 4, 2, 400, [], [], [], true);
tc.verifyGreaterThan(max(abs(y(2, :) - ys)), 1e-6);
end
