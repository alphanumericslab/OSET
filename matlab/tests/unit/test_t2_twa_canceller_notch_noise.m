function tests = test_t2_twa_canceller_notch_noise
% Tier-2 review items 180, 186, 190 and 194 (2026-12-22), mirrored in
% python/tests/unit/test_t2_twa_canceller_notch_noise.py.
%   180 ecg_gen_twa: the Markov state is drawn on every beat also with twa_off, so twa_off gives
%       the same beats as with alternans for the same seed, without the T-wave scaling.
%   186 event_canceller: cumulative subtraction; overlapping events are all cancelled.
%   190 notch_filter_kalman_adaptive: optional observation variance R; R = var(x) makes the
%       filter scale-invariant (the default since item 175 (4), with Qbar = 1e-6*var(x);
%       defaults = 'legacy' keeps the former R = 1).
%   194 colored_noise_gen: the complex DFT is divided by f^(beta/2): a stationary 1/f^beta process.
%
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET
tests = functiontests(localfunctions);
end

%% 180 ecg_gen_twa
function test_twa_off_gives_the_same_beats_as_twa_on(tc)
fs = 500; N = 5000; seed = 1;
p = struct('f', 1.2, 'f_deviations', 0.1, 'alpha', [1.2 -5 30 -7.5 0.75], 'delta_alpha', 0.1, ...
    'b', [0.25 0.1 0.1 0.1 0.4], 'delta_b', 0.1, 'theta', [-pi/3 -pi/12 0 pi/12 pi/2], 'delta_theta', 0.1, ...
    'STM', [0 1; 1 0], 'state0', 1, 'T_onset', 0.12, 'T_offset', 0.35, 'TWA_fluct_factor', 0.2);
[ecg_on, phi_on] = ecg_gen_twa(N, fs, p, 200, 2, seed, false);
[ecg_off, phi_off] = ecg_gen_twa(N, fs, p, 200, 2, seed, true);
% same beat lengths and random start: the warped phase is identical
tc.verifyEqual(phi_off, phi_on);
% without fluctuation the alternans gain is exactly 1: twa_off equals twa_on bitwise
p0 = p; p0.TWA_fluct_factor = 0;
tc.verifyEqual(ecg_off, ecg_gen_twa(N, fs, p0, 200, 2, seed, false));
% the difference is confined to the T-wave: zero before the R-peak of every beat ...
d = ecg_on - ecg_off;
tc.verifyLessThanOrEqual(max(abs(d(phi_on < -0.2))), 1e-12 * max(abs(ecg_off)));
% ... and of the order of the alternans scaling (0.2) of the T-wave (kernel at phase pi/2) after it
t_amp = max(abs(ecg_off(phi_on > 1.0)));
tc.verifyGreaterThan(max(abs(d)), 0.5 * 0.2 * t_amp);
tc.verifyLessThanOrEqual(max(abs(d)), 1.05 * 0.2 * max(abs(ecg_off(phi_on > 0.3))));
end

%% 186 event_canceller
function x = sum_of_templates(n, template, idx)
% signal made of the template repeated at the (1-based) event indexes, cropped at the ends
h = floor(length(template) / 2);
x = zeros(1, n);
for k = idx
    for j = -h : h
        if k + j >= 1 && k + j <= n
            x(k + j) = x(k + j) + template(j + h + 1);
        end
    end
end
end

function test_event_canceller_overlapping_events_cancelled_exactly(tc)
template = sin(linspace(0, 3*pi, 101)) .* (0.5 - 0.5*cos(2*pi*(0 : 100)/100)) + 0.3; % 101 samples
idx = [21 81 141 201 231 291 391]; % spacings 60, 30, 100 < 101: overlaps; ends cropped
x = sum_of_templates(400, template, idx);
tc.verifyLessThanOrEqual(max(abs(event_canceller(x, template, idx))), 1e-12 * max(abs(x)));
% any orientation: column signal and template, column indexes
y = event_canceller(x', template', idx');
tc.verifySize(y, [400 1]);
tc.verifyLessThanOrEqual(max(abs(y)), 1e-12 * max(abs(x)));
end

function test_event_canceller_non_overlapping_unchanged(tc)
% the former (non-cumulative) result, bitwise, when the events do not overlap
rng(2); x = randn(1, 1000); template = randn(1, 51);
idx = [11 101 201 352 501 991]; % spacings >= 51; both ends cropped
legacy = x;
for k = idx
    start = max(k - 25, 1); stop = min(k + 25, 1000);
    legacy(start : stop) = x(start : stop) - template(26 - (k - start) : 26 + (stop - k));
end
tc.verifyEqual(event_canceller(x, template, idx), legacy);
end

%% 190 notch_filter_kalman_adaptive
function [x, fs] = mains(scale)
fs = 500;
t = (0 : 2999) / fs;
ecg = exp(-(mod(t, 0.8) - 0.4).^2 / (2 * 0.01^2));
x = scale * (ecg + 0.3 * sin(2*pi*50*t + 0.4) .* (1 + 0.5 * (t > 3)));
end

function test_notch_adaptive_default_r_is_var_x_legacy_one(tc)
% default R = var(x) and Qbar = 1e-6*var(x) (item 175, 4); defaults = 'legacy': R = 1 and
% Qbar = 1e-4*max(abs(x))^2, the former defaults
[x, fs] = mains(1);
v = var(x);
a = cell(1, 6); b = cell(1, 6);
[a{:}] = notch_filter_kalman_adaptive(x, 50, fs, 0.2);
[b{:}] = notch_filter_kalman_adaptive(x, 50, fs, 0.2, 1e-6 * v, [], [], v);
tc.verifyEqual(a, b);
[a{:}] = notch_filter_kalman_adaptive(x, 50, fs, 0.2, [], [], [], [], 'legacy');
[b{:}] = notch_filter_kalman_adaptive(x, 50, fs, 0.2, 1e-4 * max(abs(x))^2, [], [], 1);
tc.verifyEqual(a, b);
% a given Qbar or R wins with either defaults
for d = {'scale-invariant', 'legacy'}
    [a{:}] = notch_filter_kalman_adaptive(x, 50, fs, 0.2, 1e-3, [], [], 0.5, d{1});
    [b{:}] = notch_filter_kalman_adaptive(x, 50, fs, 0.2, 1e-3, [], [], 0.5);
    tc.verifyEqual(a, b);
end
tc.verifyError(@() notch_filter_kalman_adaptive(x, 50, fs, 0.2, [], [], [], [], 'unit'), ...
    'notch_filter_kalman_adaptive:defaults');
end

function test_notch_adaptive_r_var_x_is_scale_invariant(tc)
[x, fs] = mains(1); % mV
c = 1000; % mV -> uV
[~, y_mv] = notch_filter_kalman_adaptive(x, 50, fs, 0.2, [], [], [], var(x));
[~, y_uv] = notch_filter_kalman_adaptive(c * x, 50, fs, 0.2, [], [], [], var(c * x));
tc.verifyLessThanOrEqual(max(abs(y_uv - c * y_mv)), 1e-9 * c * max(abs(y_mv)));
% the default pair is scale-invariant (outputs scale with x)
[d1_mv, d_mv] = notch_filter_kalman_adaptive(x, 50, fs, 0.2);
[d1_uv, d_uv] = notch_filter_kalman_adaptive(c * x, 50, fs, 0.2);
tc.verifyEqual(d1_uv, c * d1_mv, 'RelTol', 1e-9, 'AbsTol', 1e-9 * c * max(abs(d1_mv)));
tc.verifyEqual(d_uv, c * d_mv, 'RelTol', 1e-9, 'AbsTol', 1e-9 * c * max(abs(d_mv)));
% with the legacy defaults (R = 1) the filter depends on the units (documented)
[~, d_mv] = notch_filter_kalman_adaptive(x, 50, fs, 0.2, [], [], [], [], 'legacy');
[~, d_uv] = notch_filter_kalman_adaptive(c * x, 50, fs, 0.2, [], [], [], [], 'legacy');
tc.verifyGreaterThan(max(abs(d_uv - c * d_mv)), 1e-3 * c * max(abs(d_mv)));
end

function test_notch_adaptive_zero_r_warns(tc)
[x, fs] = mains(1);
w = warning('off', 'MATLAB:singularMatrix'); restore = onCleanup(@() warning(w));
w2 = warning('off', 'MATLAB:nearlySingularMatrix'); restore2 = onCleanup(@() warning(w2));
tc.verifyWarning(@() notch_filter_kalman_adaptive(x, 50, fs, 0.2, [], [], [], 0), 'notch_filter_kalman_adaptive:zeroR');
tc.verifyWarningFree(@() notch_filter_kalman_adaptive(x, 50, fs, 0.2)); % the default R does not warn
end

%% 194 colored_noise_gen
function test_colored_noise_stationary_with_power_law_spectrum(tc)
M = 1000; L = 1000;
for beta = [0 1 2]
    rng(5);
    X = zeros(M, L);
    for m = 1 : M
        X(m, :) = colored_noise_gen(1, L, 1, beta)';
    end
    mu = mean(X, 1); v = var(X, 1, 1);
    % ensemble mean ~0 at both ends and at the centre (was about 0.4 (beta 1) and 1 (beta 2) at the ends)
    for seg = {1 : 20, L/2 - 9 : L/2 + 10, L - 19 : L}
        tc.verifyLessThan(mean(abs(mu(seg{1}))), 0.1, sprintf('beta = %g', beta));
    end
    % variance without dips (was about 0.56 or less at one sample)
    tc.verifyGreaterThan(min(v), 0.75, sprintf('beta = %g', beta));
    % mean periodogram (Hann window, as numpy.hanning) falls as 1/f^beta
    w = 0.5 - 0.5 * cos(2*pi*(0 : L-1) / (L - 1));
    P = mean(abs(fft(X .* w, [], 2)).^2, 1);
    k = 5 : 199;
    c = polyfit(log(k), log(P(k + 1)), 1);
    tc.verifyEqual(c(1), -beta, 'AbsTol', 0.1, sprintf('beta = %g', beta));
end
end
