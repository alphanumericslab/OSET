function tests = test_kalman_notch_and_smoothers
% Kalman notch filters, transfer-function and smoothness-prior Kalman smoothers, EKF/EKS ECG smoother
tests = functiontests(localfunctions);
end

function test_notch_removes_the_mains(tc)
fs = 500; t = (0 : 4*fs - 1)/fs;
s = sin(2*pi*1.3*t); x = s + 0.5*sin(2*pi*50*t);
f = {@notch_filter_kalman, @notch_filter_kalman_ar, @notch_filter_kalman_adaptive};
wlen_s = {3, 3, 0.5}; % R adaptation windows (3 s) and the innovation window of the Q adaptation (0.5 s)
for k = 1 : 3
    [~, y2, Pbar, ~, ~, K] = f{k}(x, 50, fs, wlen_s{k});
    tc.verifyLessThan(std(y2(fs:end) - s(fs:end)), 0.1);
    tc.verifySize(Pbar, [2 2 numel(x)]); tc.verifySize(K, [2 numel(x)]);
end
end

function test_notch_removes_the_60hz_line_of_the_synthetic_samples(tc)
% channel 1 of the synthetic notch-filter test records (2500 Hz, arbitrary units) is dominated by a 60 Hz line;
% default Q and R; gamma 1 (default): R is not adapted, so the window (1 s) has no effect
line_hz = 60; % Hz
max_line_power = 0.01; % power of the line after the notch, relative to before (-20 dB, as the test above)
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))); % the repository root
for name = {'noise_0004', 'noise_0005'}
    f = fullfile(root, 'datasets', 'sample-data', [name{1} '.mat']);
    tc.assumeTrue(exist(f, 'file') == 2, 'datasets/ not available');
    d = load(f, 'data', 'fs');
    x = double(d.data(1, :)); fs = double(d.fs);
    [y1, y2] = notch_filter_kalman(x, line_hz, fs, 1);
    for y = {y1, y2}
        tc.verifyLessThan(line_power(y{1}, fs, line_hz), max_line_power * line_power(x, fs, line_hz), name{1});
    end
end
end

function test_notch_dc_offset_with_the_default_and_the_mean_removed(tc)
% channel 2 of the synthetic notch-filter test records is a level of about 1 (arbitrary units) with
% fluctuations of std about 0.01: the state models have no DC mode and the default Q (from max(abs(x))^2,
% offset included) over R = var(x) (offset excluded) gives a wide notch that removes most of the level
% (a documented property, as the original KFNotch); with the mean removed first and added back the level
% is kept. Thresholds: 0.1 for the default level (most of the level removed; measured 0.006-0.050, the DC gain
% of the steady-state notch), 1e-3 for the kept level
line_hz = 60; % Hz
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath'))))); % the repository root
f = {@notch_filter_kalman, @notch_filter_kalman_ar};
for name = {'noise_0004', 'noise_0005'}
    file = fullfile(root, 'datasets', 'sample-data', [name{1} '.mat']);
    tc.assumeTrue(exist(file, 'file') == 2, 'datasets/ not available');
    d = load(file, 'data', 'fs');
    x = double(d.data(2, :)); fs = double(d.fs);
    mu = mean(x);
    tc.verifyLessThan(abs(mu - 1), 0.01, name{1});
    for k = 1 : numel(f)
        [y1, y2] = f{k}(x, line_hz, fs, 1);
        tc.verifyLessThan(abs([mean(y1), mean(y2)]), 0.1, name{1});
        [y1, y2] = f{k}(x - mu, line_hz, fs, 1);
        tc.verifyLessThan(abs([mean(y1 + mu), mean(y2 + mu)] - mu), 1e-3, name{1});
    end
end
end

function p = line_power(x, fs, f0)
% power (units of x squared) of the sinusoid at f0 (Hz) of the least-squares fit of a sinusoid and an offset
n = (0 : numel(x) - 1)';
c = [cos(2*pi*f0*n/fs), sin(2*pi*f0*n/fs), ones(numel(x), 1)] \ x(:);
p = (c(1)^2 + c(2)^2) / 2;
end

function test_transfer_function_smoother_reduces_noise(tc)
rng(0); s = filter(1, [1 -1.6 0.8], randn(1, 4000)); x = s + randn(1, 4000);
[y1, y2] = tf_filter_kalman(x, 1, [1 -1.6 0.8], 1, 1, [], 400); % no sampling rate: 1/10 of the signal
tc.verifyLessThan(mean((y2 - s).^2), mean((y1 - s).^2));
tc.verifyLessThan(mean((y1 - s).^2), mean((x - s).^2));
tc.verifyError(@() tf_filter_kalman(x, [1 2 3], [1 -1.6 0.8], [], [], [], 400), ?MException);
% numerators longer than a scalar (they gave a size error): both forms run, and a
% zero-padded scalar numerator is the scalar case
modes = {'obsvr', 'contr'};
for m = 1 : 2
    [~, y2b, ~, ~, ~, K] = tf_filter_kalman(x, [1 0.5], [1 -1.6 0.8], 1, 1, [], 400, modes{m});
    tc.verifySize(y2b, [1 4000]); tc.verifySize(K, [2 4000]); tc.verifyTrue(all(isfinite(y2b)));
    [~, y2p] = tf_filter_kalman(x, [0 1], [1 -1.6 0.8], 1, 1, [], 400, modes{m});
    [~, y2s] = tf_filter_kalman(x, 1, [1 -1.6 0.8], 1, 1, [], 400, modes{m});
    tc.verifyEqual(y2p, y2s);
end
[~, y2b] = tf_filter_kalman(x, [1 0.5], [1 -1.6 0.8], 1, 1, [], 400);
tc.verifyLessThan(mean((y2b - s).^2), mean((x - s).^2));
end

function test_kalman_outputs_are_the_modeled_signal_in_every_mode(tc)
% the outputs were the first state, which is the modeled signal s(n)
% only in the observer form (one sample ahead in the controller form, one sample late in
% 'corrected'). Every signal output must now be closest to s(n) at lag 0.
rng(92); w = randn(1, 4000); v = 2*randn(1, 4000);
a1 = [1 -1.8 0.9]; a2 = [1 -1.6 0.8]; b2 = [1 0.5];
s1 = filter(1, a1, w);       % AR(2), the issue's case
s2 = filter([0 b2], a2, w);  % 2-tap numerator (realized as z^-1 b(z)/a(z))
cases = {{s1, 1, a1, {'observer', 'controller', 'corrected'}}, {s2, b2, a2, {'observer', 'controller'}}};
for c = 1 : 2
    [s, b, a, modes] = deal(cases{c}{:});
    x = s + v;
    smoothed = []; predicted = [];
    for m = {'obsvr', 'contr'}
        [y1, y2] = tf_filter_kalman(x, b, a, 1, 4, 1, 100, m{1});
        for y = {y1, y2}
            e = lag_mse(y{1}, s);
            tc.verifyLessThan(e(2), min(e([1 3])), m{1});
        end
        e = lag_mse(y2, s); smoothed(end + 1) = e(2); %#ok<AGROW>
    end
    for m = modes
        out = cell(1, 9); [out{:}] = arma_filter_kalman(x, b, a, 1, 4, 1, 100, m{1});
        for y = out([2 3]) % filter and smoother
            e = lag_mse(y{1}, s);
            tc.verifyLessThan(e(2), min(e([1 3])), m{1});
        end
        if ~strcmp(m{1}, 'corrected')
            e = lag_mse(out{3}, s); smoothed(end + 1) = e(2); %#ok<AGROW>
            e = lag_mse(out{1}, s); predicted(end + 1) = e(2); %#ok<AGROW>
            tc.verifyEqual(out{9}, out{1}); % predict_forward = 1
        end
    end
    % the two realizations of the same model give the same errors
    tc.verifyLessThan(max(smoothed), 1.01*min(smoothed));
    tc.verifyLessThan(max(predicted), 1.01*min(predicted));
    tc.verifyLessThan(min(smoothed), 0.4*mean(v.^2));
end
end

function e = lag_mse(y, s)
% MSE of y(n) against s(n - l), l = -1, 0, +1 (edges excluded)
n = 2 : length(s) - 1;
e = arrayfun(@(l) mean((y(n) - s(n - l)).^2), [-1 0 1]);
end

function test_transfer_function_smoother_adapts_r(tc)
rng(0); s = filter(1, [1 -1.6 0.8], randn(1, 4000));
x = s + [ones(1, 2000), 3*ones(1, 2000)].*randn(1, 4000); % noise variance x9
fixed = cell(1, 8); [fixed{:}] = tf_filter_kalman(x, 1, [1 -1.6 0.8], 1, 1, 1, 200);
adapt = cell(1, 8); [adapt{:}] = tf_filter_kalman(x, 1, [1 -1.6 0.8], 1, 1, 0.99, 200);
% the whiteness monitor flags the mismatch with a fixed R and returns near 1 with adaptation
tc.verifyGreaterThan(fixed{8}(end), 3);
tc.verifyGreaterThan(adapt{8}(end), 0.5); tc.verifyLessThan(adapt{8}(end), 1.5);
tc.verifyLessThan(mean((adapt{2}(2001 : end) - s(2001 : end)).^2), mean((fixed{2}(2001 : end) - s(2001 : end)).^2));
tc.verifyError(@() tf_filter_kalman(x, 1, [1 -1.6 0.8], 1, ones(1, 4000), 0.99, 200), ?MException);
end

function test_smoothness_priors_filter_and_ecg_wrapper(tc)
fs = 1000; t = (0 : 2999)/fs; s = sin(2*pi*2*t); rng(1); x = s + 0.1*randn(size(t));
wlen = round(0.5*fs); % adaptation window (samples)
out = cell(1, 11); [out{:}] = smoothness_prior_filter_kalman(x, 0.01, [], [], [], [], wlen);
tc.verifyLessThan(std(out{2} - s), std(x - s));
ecg = cell(1, 7); [ecg{:}] = ecg_den_smoothness_priors_kf(x, 2, 0.01, 1e-6, 0.9, 1, wlen);
tc.verifyEqual(ecg{2}, out{2}, 'AbsTol', 1e-12);
% orders 1, 3 and 4 are smoothed with the default (full-rank) P0
for order = [1 3 4]
    [~, y2o] = smoothness_prior_filter_kalman(x, 0.01, order, [], [], [], wlen);
    tc.verifyTrue(all(isfinite(y2o)));
end
end

function [s, x] = make_sine_signal(offset, n)
% Sine of period 250 samples plus white noise (std 0.3), as in items 90 and 91
if nargin < 2, n = 2000; end
k = (1 : n)';
s = sin(2*pi*k/250) + offset;
rng(0); x = s + 0.3*randn(n, 1);
end

function [X0, P0] = legacy_start(x, order, Q)
% The initial values before items 90/91: X0 = [x(1); 0; ...], P0 = 100*B*Q*B'
B = [zeros(order - 1, 1); 1];
X0 = [x(1); zeros(order - 1, 1)];
P0 = 100*(B*Q*B');
end

function test_smoothness_prior_kalman_default_start_is_accurate(tc)
% items 90/91: the default X0 (a constant signal) and the large full-rank P0;
% the legacy ramp start gave RMS errors of 0.2-7000 and diverged with an offset
for offset = [0 5]
    for Q = [1e-6 2e-5]
        [s, x] = make_sine_signal(offset);
        [y1, y2, ~, ~, ~, ~, ~, y3] = smoothness_prior_filter_kalman(x, 0.09, 2, Q, [], [], 100);
        for y = {y1, y2, y3}
            e = y{1}(:) - s;
            tc.verifyLessThan(sqrt(mean(e(1 : 100).^2)), 0.3);
            tc.verifyLessThan(sqrt(mean(e(1001 : end).^2)), 0.25);
        end
    end
end
end

function test_smoothness_prior_kalman_leading_zeros(tc)
% Q adapts to 0 while the window is all zeros; the full-rank P0
% keeps the a priori covariance invertible (was NaN with warnings)
[~, x] = make_sine_signal(0);
x = [0; 0; 0; x];
[y1, y2, ~, ~, ~, ~, ~, y3] = tc.verifyWarningFree(@() smoothness_prior_filter_kalman(x, 0.09, 2, [], [], [], 100));
tc.verifyTrue(all(isfinite([y1 y2 y3])));
[~, e2] = ecg_den_smoothness_priors_kf(x, 2, 0.09, 1e-6, 0.9, true, 100);
tc.verifyTrue(all(isfinite(e2)));
end

function test_smoothness_prior_kalman_explicit_legacy_start(tc)
% the legacy initial values, passed explicitly, give the legacy behavior:
% the smoother pinned to the first sample, the divergence with an offset,
% the order-3 smoother skipped
[s, x] = make_sine_signal(5);
[X0, P0] = legacy_start(x, 2, 1e-6);
[y1, y2] = smoothness_prior_filter_kalman(x, 0.09, 2, 1e-6, [], [], 100, X0, P0);
tc.verifyEqual(y2(1), x(1));
tc.verifyGreaterThan(sqrt(mean((y1(1001 : end)' - s(1001 : end)).^2)), 100);
[X0, P0] = legacy_start(x, 3, 1e-6);
o3 = cell(1, 5);
[o3{:}] = tc.verifyWarning(@() smoothness_prior_filter_kalman(x, 0.09, 3, 1e-6, [], [], 100, X0, P0), 'smoothness_prior_filter_kalman:order');
tc.verifyTrue(all(isfinite(o3{1})) && all(isnan(o3{2})) && all(isnan(o3{5}(:))));
% a second page sets the H-infinity start only
[X0, P0] = legacy_start(x, 2, 1e-6);
a = cell(1, 8); b = cell(1, 8);
[a{:}] = smoothness_prior_filter_kalman(x, 0.09, 2, 1e-6, 1, false, 100, X0, P0);
[b{:}] = smoothness_prior_filter_kalman(x, 0.09, 2, 1e-6, 1, false, 100, X0, cat(3, P0, 2*P0));
tc.verifyEqual(b{1}, a{1});
tc.verifyNotEqual(b{8}, a{8});
% the deprecated wrapper passes the legacy initial values
warning('off', 'all'); c = onCleanup(@() warning('on', 'all'));
k = cell(1, 8);
[k{:}] = KalmanSmoothingPriorsFilter(x, 0.09, 2, 1e-6, 1, false, 100);
tc.verifyEqual(k{1}, a{1});
% and the legacy H-infinity output (item 191: the one-step prediction)
p = cell(1, 8);
% (and the legacy absolute H-infinity bound theta = 1, audit 07-01)
[p{:}] = smoothness_prior_filter_kalman(x, 0.09, 2, 1e-6, 1, false, 100, X0, P0, 'one-step-prediction', 'legacy');
tc.verifyEqual(k{8}, p{8});
tc.verifyNotEqual(k{8}, a{8});
end

function test_smoothness_prior_hinf_y3_is_the_a_posteriori_estimate(tc)
% y3 is the a posteriori H-infinity estimate H*x(k|k), aligned with x (was the
% one-step prediction H*x(k+1|k) = H*A*x(k|k), one sample ahead); 'one-step-prediction' keeps it
fs = 200; t = (0 : 3999)/fs;
s = sin(2*pi*3*t) + 0.5*sin(2*pi*7*t);
rng(0); x = s + 0.3*randn(size(t));
out = cell(1, 8); pred = cell(1, 8);
[out{:}] = smoothness_prior_filter_kalman(x, 0.09, 2, 0.1, 1, false, 100);
[pred{:}] = smoothness_prior_filter_kalman(x, 0.09, 2, 0.1, 1, false, 100, [], [], 'one-step-prediction');
tc.verifyEqual(pred{1}, out{1});
% order 1 (A = 1): the prediction equals the a posteriori estimate
o1 = cell(1, 8); p1 = cell(1, 8);
[o1{:}] = smoothness_prior_filter_kalman(x, 0.09, 1, 0.1, 1, false, 100);
[p1{:}] = smoothness_prior_filter_kalman(x, 0.09, 1, 0.1, 1, false, 100, [], [], 'one-step-prediction');
tc.verifyEqual(p1{8}, o1{8}, 'RelTol', 1e-12, 'AbsTol', 1e-12);
sl = 201 : numel(t) - 10;
% phase delay (samples) of y relative to s at f0 Hz; positive: y lags s
delay = @(y, f0) -atan2(y(sl)*cos(2*pi*f0*t(sl))', y(sl)*sin(2*pi*f0*t(sl))')/(2*pi*f0)*fs;
for f0 = [3 7]
    tc.verifyLessThan(abs(delay(out{8}, f0) - delay(out{1}, f0)), 0.1); % aligned with y1
    tc.verifyLessThan(abs(delay(pred{8}, f0) - delay(out{8}, f0) + 1), 0.15); % about one sample ahead
end
rms = @(y, d) sqrt(mean((y(sl) - s(sl + d)).^2));
tc.verifyLessThan(rms(out{8}, 0), rms(out{8}, 1));
tc.verifyLessThan(rms(pred{8}, 1), rms(pred{8}, 0));
tc.verifyError(@() smoothness_prior_filter_kalman(x, 0.09, 2, 0.1, 1, false, 100, [], [], 'smoothed'), 'smoothness_prior_filter_kalman:y3_mode');
end

function test_lp_filter_kalman_effective_response_and_q_mode(tc)
% in steady state the smoother response is G = rho*Hzp/(1 + rho*Hzp), rho = Q/R,
% Hzp the zero-phase prototype (-3 dB at fc); 'stationary-variance' multiplies Q, hence rho,
% by (1 + alpha)/(1 - alpha); the default P0 = 1000*Q uses the chosen Q
n = 2^16; fc = 0.05;
rng(3); x = randn(1, n);
k = sqrt(2)/2; c = cos(2*pi*fc); s = sin(2*pi*fc);
alpha = (1 - k*c - sqrt(2*k*(1 - c) - k^2*s^2))/(1 - k);
xm = x - mean(x);
bw = filtfilt(1 - alpha, [1, -alpha], xm);
rho0 = var(bw)/var(xm - bw);
X = fft(xm); X = X(1 : n/2 + 1);
f = (0 : n/2)/n;
fg = 0 : 0.005 : 0.295;
hzp = (1 - alpha)^2./(1 - 2*alpha*cos(2*pi*fg) + alpha^2);
modes = {'lowpass-variance', 'stationary-variance'};
rhos = [rho0, rho0*(1 + alpha)/(1 - alpha)];
cut = zeros(1, 2);
for m = 1 : 2
    y = lp_filter_kalman(x, fc, 100, 100, [], [], [], modes{m});
    Y = fft(y - mean(x)); Y = Y(1 : n/2 + 1);
    G = zeros(size(fg));
    for j = 1 : numel(fg)
        b = abs(f - fg(j)) <= 0.0025;
        G(j) = real(sum(Y(b).*conj(X(b))))/sum(abs(X(b)).^2);
    end
    rho = rhos(m);
    tc.verifyEqual(G, rho*hzp./(1 + rho*hzp), 'AbsTol', 2e-3);
    g = G/G(1);
    i = find(g < k, 1);
    cut(m) = fg(i - 1) + (fg(i) - fg(i - 1))*(g(i - 1) - k)/(g(i - 1) - g(i));
    theory = acos((1 + alpha^2 - (1 - alpha)^2*(1 + rho*(1 - k))/k)/(2*alpha))/(2*pi);
    tc.verifyLessThan(abs(cut(m) - theory), 0.002);
end
tc.verifyGreaterThan(cut(1), fc);
tc.verifyGreaterThan(cut(2), cut(1));
% the default is the 2006 heuristic, and P0 = 1000*Q with the chosen Q
xs = x(1 : 2000);
tc.verifyEqual(lp_filter_kalman(xs, fc, 100, 100), lp_filter_kalman(xs, fc, 100, 100, [], [], [], 'lowpass-variance'));
Qc = var(filtfilt(1 - alpha, [1, -alpha], xs - mean(xs)))*(1 + alpha)/(1 - alpha);
tc.verifyEqual(lp_filter_kalman(xs, fc, 100, 100, [], [], [], 'stationary-variance'), ...
    lp_filter_kalman(xs, fc, 100, 100, [], [], 1000*Qc, 'stationary-variance'), 'RelTol', 1e-12, 'AbsTol', 1e-14);
tc.verifyError(@() lp_filter_kalman(xs, fc, 100, 100, [], [], [], 'consistent'), 'lp_filter_kalman:q_mode');
end

function test_smoothness_prior_kalman_initial_value_sizes(tc)
[~, x] = make_sine_signal(0, 300);
[~, a] = smoothness_prior_filter_kalman(x, 0.09, 2, [], [], [], 100, [], 10);
[~, b] = smoothness_prior_filter_kalman(x, 0.09, 2, [], [], [], 100, [], 10*eye(2));
tc.verifyEqual(a, b);
[~, c] = smoothness_prior_filter_kalman(x, 0.09, 2, [], [], [], 100, [x(1) -x(1)]);
[~, d] = smoothness_prior_filter_kalman(x, 0.09, 2, [], [], [], 100);
tc.verifyEqual(c, d);
tc.verifyError(@() smoothness_prior_filter_kalman(x, 0.09, 2, [], [], [], 100, [1 2 3]), 'smoothness_prior_filter_kalman:X0');
tc.verifyError(@() smoothness_prior_filter_kalman(x, 0.09, 2, [], [], [], 100, [], eye(3)), 'smoothness_prior_filter_kalman:P0');
tc.verifyError(@() smoothness_prior_filter_kalman(x, 0.09, 2, [], [], [], 100, [], ones(2, 2, 3)), 'smoothness_prior_filter_kalman:P0');
tc.verifyError(@() smoothness_prior_filter_kalman(x, 0.09, 2, [], [], [], 100, [], ones(1, 2)), 'smoothness_prior_filter_kalman:P0');
tc.verifyError(@() ecg_den_smoothness_priors_kf(x, 2, 0.09, 1e-6, 0.9, true, 100, 1), 'smoothness_prior_filter_kalman:X0');
end

function test_ekf_smoother_tracks_a_synthetic_ecg(tc)
fs = 500; w = 2*pi*1.2; n = 5*fs;
phase = mod(w*(0 : n - 1)/fs + pi, 2*pi) - pi;
prm = [0.1 -0.15 1.0 -0.2 0.3, 0.2 0.05 0.04 0.05 0.4, -1.2 -0.15 0 0.15 1.5];
s = ecg_gen_from_phase(prm, phase); rng(2); x = s + 0.05*randn(1, n);
Q = diag([(0.1*prm(1 : 5)).^2, 0.05^2*ones(1, 10), 0.1^2, 1e-4]);
R = diag([(w/fs)^2/12, 0.05^2]);
[~, ~, Xeks, Peks] = ecg_den_ekf_smoother([phase; x], [-pi 0]', diag([4*pi^2 1]), Q, R, [prm w 0]', [0 0]', [prm w fs], 0.5, [], 1, 3); % windows (s): innovation monitoring, R adaptation
tc.verifyLessThan(std(Xeks(2, fs:end) - s(fs:end)), 0.5*std(x(fs:end) - s(fs:end)));
tc.verifySize(Peks, [2 2 n]);
end

function test_notch_column_input_gives_rows(tc)
% a column input gives the same row outputs as the row input
fs = 500; t = (0 : 2*fs - 1)/fs; x = sin(2*pi*1.3*t) + 0.5*sin(2*pi*50*t);
for f = {@notch_filter_kalman, @notch_filter_kalman_ar, @notch_filter_kalman_adaptive}
    [y1, y2] = f{1}(x, 50, fs, 0.5);
    [c1, c2] = f{1}(x', 50, fs, 0.5);
    tc.verifyEqual(c1, y1); tc.verifyEqual(c2, y2); tc.verifySize(c1, [1 numel(x)]);
end
end

function test_ekf_smoother_r_adaptation_uses_the_ecg_window(tc)
% the ECG noise variance is adapted from the ECG innovations of the last
% r_adapt_wlen_s seconds (formerly one sample of both rows: the window had no effect and 1 sample
% errored)
fs = 250; w = 2*pi*1.2; n = 4*fs;
phase = mod(w*(0 : n - 1)/fs + pi, 2*pi) - pi;
prm = [0.1 -0.15 1.0 -0.2 0.3, 0.2 0.05 0.04 0.05 0.4, -1.2 -0.15 0 0.15 1.5];
s = ecg_gen_from_phase(prm, phase); rng(2); x = s + 0.1*randn(1, n);
Q = diag([(0.1*prm(1 : 5)).^2, 0.05^2*ones(1, 10), 0.1^2, 1e-4]);
R = diag([(w/fs)^2/12, 0.1^2]);
run = @(L) ecg_den_ekf_smoother([phase; x], [-pi 0]', diag([4*pi^2 1]), Q, R, [prm w 0]', [0 0]', [prm w fs], 0.5, [], 0.9, L);
y50 = run(0.2); y7 = run(0.028); y1 = run(0.004); % 50, 7 and 1 samples
tc.verifyGreaterThan(max(abs(y50(2, :) - y7(2, :))), 0);
tc.verifyTrue(all(isfinite(y1(:))));
end

function test_kalman_windows_are_required(tc)
% the innovation and adaptation windows have no default; a missing or
% empty window raises an error that names it
fs = 500; t = (0 : fs - 1)/fs; x = sin(2*pi*1.3*t) + 0.5*sin(2*pi*50*t);
tc.verifyError(@() notch_filter_kalman(x, 50, fs), 'notch_filter_kalman:r_adapt_wlen_s');
tc.verifyError(@() notch_filter_kalman_ar(x, 50, fs, []), 'notch_filter_kalman_ar:r_adapt_wlen_s');
tc.verifyError(@() notch_filter_kalman_adaptive(x, 50, fs), 'notch_filter_kalman_adaptive:q_adapt_wlen_s');
tc.verifyError(@() lp_filter_kalman(x, 0.01), 'lp_filter_kalman:r_adapt_wlen');
tc.verifyError(@() lp_filter_kalman(x, 0.01, 50), 'lp_filter_kalman:innov_wlen');
tc.verifyError(@() tf_filter_kalman(x, 1, [1 -0.9], 1, 1, []), 'tf_filter_kalman:innov_wlen');
tc.verifyError(@() smoothness_prior_filter_kalman(x, 0.01, [], [], [], []), 'smoothness_prior_filter_kalman:q_adapt_wlen');
tc.verifyError(@() ecg_den_smoothness_priors_kf(x, 2, 0.01, 1e-6, 0.9, 1, []), 'ecg_den_smoothness_priors_kf:q_adapt_wlen');
tc.verifyError(@() arma_filter_kalman(x, 1, [1 -0.9], [], [], []), 'arma_filter_kalman:innov_wlen');
tc.verifyError(@() tvar_identify_kalman_adaptive(x, 2, [], [], []), 'tvar_identify_kalman_adaptive:innov_wlen');
prm = [1 0.1 0]; Q = diag([1e-4 1e-4 1e-4 0.01 1e-4]); R = diag([1e-4 0.01]);
Y = [mod(2*pi*1.2*t + pi, 2*pi) - pi; x];
tc.verifyError(@() ecg_den_ekf_smoother(Y, [-pi 0]', eye(2), Q, R, [prm 2*pi*1.2 0]', [0 0]', [prm 2*pi*1.2 fs], [], [], 1, 3), 'ecg_den_ekf_smoother:innov_wlen_s');
tc.verifyError(@() ecg_den_ekf_smoother(Y, [-pi 0]', eye(2), Q, R, [prm 2*pi*1.2 0]', [0 0]', [prm 2*pi*1.2 fs], 0.5, [], 1), 'ecg_den_ekf_smoother:r_adapt_wlen_s');
% (deflation_pica_den_kf: optional windows, default 0.5 s, by decision of 2026-12-22; see
% test_deflation_gp_segwise_options)
end

function test_kalman_windows_in_seconds_match_samples(tc)
% the windows in seconds are ceil(seconds*fs) samples; a non-integer fs is allowed
fs = 257.3; t = (0 : 3*fs - 1)/fs; x = sin(2*pi*1.3*t) + 0.5*sin(2*pi*50*t);
[~, a] = notch_filter_kalman(x, 50, fs, 0.1, [], [], 0.9);
[~, b] = notch_filter_kalman(x, 50, fs, ceil(0.1*fs)/fs - 1e-9, [], [], 0.9); % same number of samples
tc.verifyEqual(a, b);
[~, c] = notch_filter_kalman(x, 50, fs, 0.5, [], [], 0.9);
tc.verifyGreaterThan(max(abs(a - c)), 0);
end

function [x, clean] = pulses_and_line(scale)
% Deterministic ECG-like pulse train (1.25 Hz, mV) with a 0.05 mV 50 Hz line and two small
% high-frequency tones (stand-in for noise), times scale; fs = 500 Hz, 6 s. Also the clean pulses.
fs = 500; t = (0 : 6*fs - 1)/fs;
s = exp(-(mod(t, 0.8) - 0.4).^2/(2*0.012^2)) + 0.2*exp(-(mod(t, 0.8) - 0.62).^2/(2*0.04^2));
tones = 0.03*sin(2*pi*97*t) + 0.02*sin(2*pi*173*t + 0.3);
x = scale*(s + 0.05*sin(2*pi*50*t + 0.4) + tones);
clean = scale*(s + tones);
end

function test_notch_adaptive_defaults_are_scale_invariant(tc)
% item 175 (4): default R = var(x), Qbar = 1e-6*var(x); x in uV (1000 x) gives outputs 1000 times
% larger; defaults = 'legacy' (R = 1, Qbar = 1e-4*max(abs(x))^2) depends on the units
fs = 500; c = 1000;
[x, clean] = pulses_and_line(1);
y = cell(1, 6); z = cell(1, 6); ref = cell(1, 6); leg = cell(1, 6);
[y{:}] = notch_filter_kalman_adaptive(x, 50, fs, 0.1);
[z{:}] = notch_filter_kalman_adaptive(c*x, 50, fs, 0.1);
for i = 1 : 2
    tc.verifyEqual(z{i}, c*y{i}, 'RelTol', 1e-9, 'AbsTol', 1e-9*c*max(abs(y{i})));
end
tc.verifyEqual(z{3}, c^2*y{3}, 'RelTol', 1e-8, 'AbsTol', 1e-12*c^2*max(abs(y{3}(:))));
v = var(x);
[ref{:}] = notch_filter_kalman_adaptive(x, 50, fs, 0.1, 1e-6*v, [], [], v);
tc.verifyEqual(y, ref);
% the 50 Hz line is removed after the start-up (error against the clean signal below 1 %)
n0 = fs + 1;
tc.verifyLessThan(norm(y{2}(n0 : end) - clean(n0 : end)), 0.01*norm(clean(n0 : end)));
% legacy: exactly the former defaults, and unit dependent
[leg{:}] = notch_filter_kalman_adaptive(x, 50, fs, 0.1, [], [], [], [], 'legacy');
[ref{:}] = notch_filter_kalman_adaptive(x, 50, fs, 0.1, 1e-4*max(abs(x))^2, [], [], 1);
tc.verifyEqual(leg, ref);
[~, leg_uv] = notch_filter_kalman_adaptive(c*x, 50, fs, 0.1, [], [], [], [], 'legacy');
tc.verifyGreaterThan(max(abs(leg_uv - c*leg{2})), 1e-3*c*max(abs(leg{2})));
[~, e] = notch_filter_kalman_adaptive(x, 50, fs, 0.1, [], [], [], [], '');
tc.verifyEqual(e, y{2});
tc.verifyError(@() notch_filter_kalman_adaptive(x, 50, fs, 0.1, [], [], [], [], 'unit'), ...
    'notch_filter_kalman_adaptive:defaults');
tc.verifyError(@() notch_filter_kalman_adaptive(x, 50, fs, 0.1, [], [], [], [], 1), ...
    'notch_filter_kalman_adaptive:defaults');
end

function test_smoothness_prior_default_q_is_relative_to_r(tc)
% item 175 (5): default Q = 1e-4*R (computed R/1e4); equal to the former 1e-6 for R = 0.01;
% scale-invariant when R scales with x^2 (y1, y2, alpha; and y3 since v5.1.0, see
% test_smoothness_prior_hinf_bound_is_relative_to_r); defaults = 'legacy' gives Q = 1e-6 (and the
% absolute H-infinity bound theta = 1, so only the Kalman outputs 1 to 7 are compared with it)
x = pulses_and_line(1);
n = 11;
a = cell(1, n); b = cell(1, n); leg = cell(1, n); ref = cell(1, n); z = cell(1, n);
[a{:}] = smoothness_prior_filter_kalman(x, 0.01, 2, [], [], [], 100);
[b{:}] = smoothness_prior_filter_kalman(x, 0.01, 2, 1e-6, [], [], 100);
[leg{:}] = smoothness_prior_filter_kalman(x, 0.01, 2, [], [], [], 100, [], [], [], 'legacy');
tc.verifyEqual(a, b);
tc.verifyEqual(leg(1 : 7), b(1 : 7));
[a{:}] = smoothness_prior_filter_kalman(x, 0.04, 2, [], [], [], 100);
[b{:}] = smoothness_prior_filter_kalman(x, 0.04, 2, 0.04/1e4, [], [], 100);
[leg{:}] = smoothness_prior_filter_kalman(x, 0.04, 2, [], [], [], 100, [], [], [], 'legacy');
[ref{:}] = smoothness_prior_filter_kalman(x, 0.04, 2, 1e-6, [], [], 100);
tc.verifyEqual(a, b);
tc.verifyEqual(leg(1 : 7), ref(1 : 7));
tc.verifyGreaterThan(max(abs(a{2} - leg{2})), 1e-3);
c = 1000;
[z{:}] = smoothness_prior_filter_kalman(c*x, 0.04*c^2, 2, [], [], [], 100);
for i = 1 : 2
    tc.verifyEqual(z{i}, c*a{i}, 'RelTol', 1e-7, 'AbsTol', 1e-9*c);
end
tc.verifyEqual(z{7}, a{7}, 'RelTol', 1e-7, 'AbsTol', 1e-9);
[~, zl] = smoothness_prior_filter_kalman(c*x, 0.04*c^2, 2, [], [], [], 100, [], [], [], 'legacy');
tc.verifyGreaterThan(max(abs(zl - c*leg{2})), 1e-3*c);
% ecg_den_smoothness_priors_kf passes an empty Q through (same default)
[~, e] = ecg_den_smoothness_priors_kf(x, 2, 0.04, [], 0.9, true, 100);
tc.verifyEqual(e, a{2});
tc.verifyError(@() smoothness_prior_filter_kalman(x, 0.04, 2, [], [], [], 100, [], [], [], 'unit'), ...
    'smoothness_prior_filter_kalman:defaults');
tc.verifyError(@() smoothness_prior_filter_kalman(x, 0.04, 2, [], [], [], 100, [], [], [], 2), ...
    'smoothness_prior_filter_kalman:defaults');
end

function [x, s] = sine_in_noise()
% 3 Hz unit sine in white noise of standard deviation 0.1, 500 Hz, 5 s (audit 07-01)
t = (0 : 2499)/500;
s = sin(2*pi*3*t);
rs = RandStream('mt19937ar', 'Seed', 0);
x = s + 0.1*randn(rs, 1, numel(t));
end

function test_smoothness_prior_hinf_bound_is_relative_to_r(tc)
% audit 07-01 (v5.1.0): theta = theta_rel/R, so y3 scales with x as y1 and y2 do (the absolute
% theta = 1 made y3 diverge to 1e9 - 1e36 for c = 10 and 100)
[x, s] = sine_in_noise();
base = cell(1, 11); out = cell(1, 11);
[base{:}] = smoothness_prior_filter_kalman(x, 0.01, [], [], [], [], 250);
tc.verifyLessThan(sqrt(mean((base{8} - s).^2)), 0.3);
for c = [1e-3 10 100 1e3]
    [out{:}] = tc.verifyWarningFree(@() smoothness_prior_filter_kalman(c*x, 0.01*c^2, [], [], [], [], 250));
    tc.verifyTrue(all(cellfun(@(o) all(isfinite(o(:))), out)));
    tc.verifyEqual(out{8}/c, base{8}, 'RelTol', 1e-9, 'AbsTol', 1e-9);
    tc.verifyEqual(out{10}, base{10}, 'RelTol', 1e-9, 'AbsTol', 1e-9); % the gain is dimensionless
end
% the default is theta = 1 at R = 0.01: with a fixed R (gamma = 1) it is the legacy filter
new = cell(1, 8); leg = cell(1, 8); th = cell(1, 8);
[new{:}] = smoothness_prior_filter_kalman(x, 0.01, [], [], 1, [], 250);
[leg{:}] = smoothness_prior_filter_kalman(x, 0.01, [], [], 1, [], 250, [], [], [], 'legacy');
[th{:}] = smoothness_prior_filter_kalman(x, 0.01, [], [], 1, [], 250, [], [], [], [], 0.01);
tc.verifyEqual(new{8}, leg{8});
tc.verifyEqual(new{8}, th{8});
% the legacy bound is absolute: it depends on the units (and diverges here)
[leg{:}] = smoothness_prior_filter_kalman(10*x, 1, [], [], [], [], 250, [], [], [], 'legacy');
tc.verifyFalse(max(abs(leg{8}/10 - base{8})) < 1);
% theta_rel = 0 is the Kalman gain recursion: with fixed Q and R, y3 = y1
[th{:}] = smoothness_prior_filter_kalman(x, 0.01, 2, 1e-6, 1, false, 250, [], [], [], [], 0);
tc.verifyEqual(th{8}, th{1}, 'RelTol', 1e-6, 'AbsTol', 1e-8);
for bad = {-0.1, [0.1 0.2], 'a'}
    tc.verifyError(@() smoothness_prior_filter_kalman(x, 0.01, [], [], [], [], 250, [], [], [], [], bad{1}), ...
        'smoothness_prior_filter_kalman:theta_rel');
end
end

function test_smoothness_prior_hinf_falls_back_to_kalman_update(tc)
% audit 07-01: where the H-infinity filter does not exist (theta_rel >= 1 can violate
% 1 + (1/R - theta)*H*P*H' > 0) the Kalman update is used for that sample, with one warning
x = sine_in_noise();
out = cell(1, 11);
[out{:}] = tc.verifyWarning(@() smoothness_prior_filter_kalman(x, 0.01, [], [], [], [], 250, [], [], [], [], 5), ...
    'smoothness_prior_filter_kalman:hinfExistence');
lastwarn('');
[out{:}] = smoothness_prior_filter_kalman(x, 0.01, [], [], [], [], 250, [], [], [], [], 5);
tc.verifySubstring(lastwarn, 'first at sample 1;');
% no divergence (where the filter exists with such a bound its gain is large, hence the margin)
tc.verifyTrue(all(cellfun(@(o) all(isfinite(o(:))), out)) && max(abs(out{8})) < 1e3);
% no warning with the legacy bound (unchecked)
[out{:}] = tc.verifyWarningFree(@() smoothness_prior_filter_kalman(x, 0.01, [], [], [], [], 250, [], [], [], 'legacy'));
end

function test_smoothness_prior_all_zero_record_gives_zeros(tc)
% audit 07-02: the Q adaptation divided by the zero global norm (y1 and y2 were NaN)
out = cell(1, 11);
[out{:}] = smoothness_prior_filter_kalman(zeros(1, 100), 0.01, [], [], [], [], 10);
for i = [1 2 8]
    tc.verifyEqual(out{i}, zeros(1, 100));
end
tc.verifyTrue(all(cellfun(@(o) all(isfinite(o(:))), out)));
end

function test_deprecated_wrapper_keeps_the_legacy_hinf_bound(tc)
% audit 07-01: KalmanSmoothingPriorsFilter keeps the absolute bound theta = 1 of the original
x = sine_in_noise();
x = x(1 : 600);
warning('off', 'all'); c = onCleanup(@() warning('on', 'all'));
k = cell(1, 8); n = cell(1, 8);
[k{:}] = KalmanSmoothingPriorsFilter(x, 0.09, 2, 1e-6, 0.9, true, 100);
[n{:}] = KalmanSmoothingPriorsFilter(x, 0.09, 2, 1e-6, 0.9, true, 100, [], [], [], [], 1/0.09);
tc.verifyNotEqual(k{8}, n{8});
[n{:}] = KalmanSmoothingPriorsFilter(x, 0.09, 2, 1e-6, 0.9, true, 100, [], [], [], 'legacy');
tc.verifyEqual(k, n);
end
