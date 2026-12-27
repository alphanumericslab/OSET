function tests = test_kalman_zero_noise_and_initial_values
% Kalman filters: warnings for a user-given zero Q or R, and the initial values X0 and P0.
%
% Maintainer's decisions (2026-12-21): with a zero Q the measurements only correct the initial
% uncertainty P0 and with a zero R they are taken as exact, so a user-given all-zero Q or R warns (no error; a partly zero Q, the
% defaults and the internal adaptation do not); X0 and P0 are inputs of every Kalman filter, a
% large P0 being only the default. Defaults of 2026-12-21 ("fix them all as suggested"): the default
% P0 of the notch, tf and ARMA filters is 1e4 times the signal power per state, independent of Q;
% the default Q of the notch filters is 1e-4*max(abs(x))^2 (a variance); the default X0 of the
% controller and corrected forms reproduces the first sample (tf) or the median (ARMA).
tests = functiontests(localfunctions);
end

function setupOnce(tc)
fs = 500; t = (0 : 999)/fs;
tc.TestData.fs = fs;
tc.TestData.x = sin(2*pi*1.3*t) + 0.5*sin(2*pi*50*t) + 0.3;
tc.TestData.ar2 = filter(1, [1 -1.5 0.7], randn(RandStream('mt19937ar', 'Seed', 0), 1, 600));
[tc.TestData.Y, tc.TestData.QE, tc.TestData.RE, tc.TestData.rest] = ekf_problem(1000, fs);
% the singular smoothers of the degenerate models (zero Q or R) warn in MATLAB
tc.TestData.ws = warning('off', 'MATLAB:singularMatrix');
tc.TestData.wn = warning('off', 'MATLAB:nearlySingularMatrix');
end

function teardownOnce(tc)
warning(tc.TestData.ws); warning(tc.TestData.wn);
end

function [Y, Q, R, rest] = ekf_problem(n, fs)
% a synthetic phase and three-kernel ECG, with the inputs of ecg_den_ekf_smoother
t = (0 : n - 1)/fs; w = 2*pi*1.2;
ph = angle(exp(1j*(w*t - pi)));
prm = [1 -0.2 0.3 0.1 0.1 0.3 0 -0.3 1.5];
ecg = zeros(1, n);
for k = 1 : 3
    ecg = ecg + prm(k)*exp(-angle(exp(1j*(ph - prm(6 + k)))).^2/(2*prm(3 + k)^2));
end
Y = [ph; ecg + 0.05*randn(RandStream('mt19937ar', 'Seed', 1), 1, n)];
Q = diag([(0.1*prm(1 : 3)).^2, 0.05^2*ones(1, 6), 0.01, 0.01^2]);
R = diag([1e-3, 0.05^2]);
rest = {[prm w 0]', [0 0]', [prm w fs], 0.5, [], 1, 1};
end

function cases = zero_noise_cases(tc)
% {name, call(Q, R), has R, a partly zero Q or [] for a scalar Q}; P0 = 1 where the default P0
% was proportional to Q before 2026-12-21 (zero with Q = 0)
x = tc.TestData.x; fs = tc.TestData.fs; ar2 = tc.TestData.ar2;
Y = tc.TestData.Y; QE = tc.TestData.QE; RE = tc.TestData.RE; rest = tc.TestData.rest;
qd = @(Q, d) iff(isempty(Q), d, Q);
cases = {
    'notch_filter_kalman', @(Q, R) notch_filter_kalman(x, 50, fs, 0.2, Q, R, [], [], 1), true, []
    'notch_filter_kalman_ar', @(Q, R) notch_filter_kalman_ar(x, 50, fs, 0.2, Q, R, [], [], 1), true, []
    'notch_filter_kalman_adaptive', @(Q, R) notch_filter_kalman_adaptive(x, 50, fs, 0.2, Q, [], 1), false, []
    'tf_filter_kalman', @(Q, R) tf_filter_kalman(x, 1, [1 -1.6 0.8], Q, R, [], 50, [], [], 1), true, []
    'arma_filter_kalman', @(Q, R) arma_filter_kalman(x, 1, [1 -1.6 0.8], Q, R, [], 50, [], [], [], 1), true, []
    'tvar_identify_kalman', @(Q, R) tvar_identify_kalman(ar2, 2, [0 0], qd(Q, 1e-5), qd(R, 1), 1, 1), true, []
    'tvar_identify_kalman_adaptive', @(Q, R) tvar_identify_kalman_adaptive(ar2, 2, qd(Q, 1e-5), R, [], 50), true, diag([1e-5 0])
    'smoothness_prior_filter_kalman', @(Q, R) smoothness_prior_filter_kalman(x, qd(R, 0.01), 2, Q, 0.9, true, 50), true, []
    'ecg_den_smoothness_priors_kf', @(Q, R) ecg_den_smoothness_priors_kf(x, 2, qd(R, 0.01), Q, 0.9, true, 50), true, []
    'ecg_den_ekf_smoother', @(Q, R) ecg_den_ekf_smoother(Y, [-pi 0]', diag([4*pi^2 1]), qd(Q, QE), qd(R, RE), rest{:}), true, diag([diag(QE(1 : end - 1, 1 : end - 1))', 0])
    };
end

function v = iff(c, a, b)
if c, v = a; else, v = b; end
end

function test_zero_noise_warning(tc)
cases = zero_noise_cases(tc);
for k = 1 : size(cases, 1)
    [name, call, has_r, q_partly] = cases{k, :};
    if isempty(q_partly), q_zero = 0; else, q_zero = zeros(size(q_partly)); end
    tc.verifyWarning(@() call(q_zero, []), [name ':zeroQ'], name);
    if has_r
        if strcmp(name, 'ecg_den_ekf_smoother'), r_zero = zeros(2); else, r_zero = 0; end
        tc.verifyWarning(@() call([], r_zero), [name ':zeroR'], name);
    end
    verify_no_zero_noise_warning(tc, @() call([], []), name); % defaults: no warning
    if ~isempty(q_partly) % a partly zero Q: no warning
        verify_no_zero_noise_warning(tc, @() call(q_partly, []), name);
    end
end
end

function verify_no_zero_noise_warning(tc, call, name)
tc.verifyWarningFree(call, name);
end

function test_zero_noise_warning_once_through_the_ecg_wrapper(tc)
% ecg_den_smoothness_priors_kf warns under its own name only (not twice)
x = tc.TestData.x;
tc.verifyWarning(@() ecg_den_smoothness_priors_kf(x, 2, 0.01, 0, 0.9, true, 50), 'ecg_den_smoothness_priors_kf:zeroQ');
ws = warning('off', 'ecg_den_smoothness_priors_kf:zeroQ'); % then no other warning
tc.verifyWarningFree(@() ecg_den_smoothness_priors_kf(x, 2, 0.01, 0, 0.9, true, 50));
warning(ws);
end

function test_partly_zero_r_vector_does_not_warn(tc)
x = tc.TestData.x;
r = 0.1*ones(size(x)); r(1 : 10) = 0;
verify_no_zero_noise_warning(tc, @() tf_filter_kalman(x, 1, [1 -1.6 0.8], 1, r, [], 50), 'tf_filter_kalman');
verify_no_zero_noise_warning(tc, @() arma_filter_kalman(x, 1, [1 -1.6 0.8], 1, r, [], 50), 'arma_filter_kalman');
end

function check_initial_values(tc, run, explicit_default, other, first, tol)
% the explicit defaults reproduce the default output; other initial values change the start
nout = 4;
default = cell(1, nout); same = cell(1, nout); changed = cell(1, nout);
[default{:}] = run({});
[same{:}] = run(explicit_default);
[changed{:}] = run(other);
for k = 1 : nout
    tc.verifyEqual(same{k}, default{k}, 'RelTol', tol);
end
tc.verifyGreaterThan(max(abs(first(changed) - first(default)), [], 'all'), 1e-6);
end

function test_initial_values_lp_filter_kalman(tc)
y = [tc.TestData.x; 2*tc.TestData.x + 1]; fc = 0.02;
k = sqrt(2)/2;
alpha = (1 - k*cos(2*pi*fc) - sqrt(2*k*(1 - cos(2*pi*fc)) - k^2*sin(2*pi*fc)^2))/(1 - k);
X0 = zeros(2, 1); P0 = zeros(2, 1);
for i = 1 : 2
    bw = filtfilt(1 - alpha, [1, -alpha], y(i, :) - mean(y(i, :)));
    X0(i) = bw(1) + mean(y(i, :)); P0(i) = 1000*var(bw);
end
run = @(c) lp_filter_kalman(y, fc, 100, 50, [], c{:});
check_initial_values(tc, run, {X0, P0}, {5, 1e-6}, @(o) o{4}(:, 1), 1e-12);
tc.verifyError(@() lp_filter_kalman(y, fc, 100, 50, [], [1 2 3]), 'lp_filter_kalman:X0');
tc.verifyError(@() lp_filter_kalman(y, fc, 100, 50, [], [], [1 2 3]), 'lp_filter_kalman:P0');
end

function test_initial_values_notch_filters(tc)
x = tc.TestData.x; fs = tc.TestData.fs; Q = 1e-4;
f = {@notch_filter_kalman, @notch_filter_kalman_ar, @notch_filter_kalman_adaptive};
for k = 1 : 3
    if k < 3
        run = @(c) f{k}(x, 50, fs, 0.2, Q, [], [], c{:});
        bad = @(c) f{k}(x, 50, fs, 0.2, Q, [], [], c{:});
    else
        run = @(c) f{k}(x, 50, fs, 0.2, Q, c{:});
        bad = run;
    end
    check_initial_values(tc, run, {[x(2) x(1)], 1e4*mean(x.^2)*eye(2)}, {[1 -1], eye(2)}, @(o) o{1}(1 : 5), 0);
    tc.verifyError(@() bad({[1 2 3]}), [func2str(f{k}) ':X0']);
    tc.verifyError(@() bad({[], eye(3)}), [func2str(f{k}) ':P0']);
end
end

function test_initial_values_tf_filter_kalman(tc)
x = tc.TestData.x;
modes = {'obsvr', 'contr'};
X0 = {[x(1) 0], [0 x(1)]}; % pinv(H)*x(1): H = [1 0] (observer), b' = [0 1] (controller)
for m = 1 : 2
    run = @(c) tf_filter_kalman(x, 1, [1 -1.6 0.8], 1, 0.5, [], 50, modes{m}, c{:});
    check_initial_values(tc, run, {X0{m}, 1e4*mean(x.^2)*eye(2)}, {[3 3], 1e-6}, @(o) o{1}(1 : 5), 0);
    tc.verifyError(@() run({[1 2 3]}), 'tf_filter_kalman:X0');
    tc.verifyError(@() run({[], eye(3)}), 'tf_filter_kalman:P0');
end
end

function test_initial_values_arma_filter_kalman(tc)
x = tc.TestData.x; q = 0.5;
modes = {'observer', 'controller', 'corrected'};
h = [1.6 -0.8]; % H of the corrected form, -a(2:end)
X0 = {[median(x) 0], [0 median(x)], h*(median(x)/(h*h'))}; % pinv(H)*median(x)
for m = 1 : 3
    run = @(c) arma_filter_kalman(x, 1, [1 -1.6 0.8], q, 0.25, [], 50, modes{m}, [], c{:});
    check_initial_values(tc, run, {X0{m}, 1e4*mean(x.^2)*eye(2)}, {[3 3], 1e-6}, @(o) o{2}(1 : 5), 0);
    tc.verifyError(@() run({[1 2 3]}), 'arma_filter_kalman:X0');
    tc.verifyError(@() run({[], eye(3)}), 'arma_filter_kalman:P0');
end
end

function test_initial_values_tvar_identify_kalman(tc)
% x0 and p0 are required; p0 may be a matrix (equal to the scalar times the identity)
ar2 = tc.TestData.ar2;
[a1, a2] = tvar_identify_kalman(ar2, 2, [0 0], 1e-5, 1, 10, 1);
[b1, b2] = tvar_identify_kalman(ar2, 2, [0 0], 1e-5, 1, 10*eye(2), 1);
c1 = tvar_identify_kalman(ar2, 2, [-1 0.5], 1e-5, 1, 1e-4, 1);
tc.verifyEqual(b1, a1); tc.verifyEqual(b2, a2);
tc.verifyGreaterThan(max(abs(c1(:, 1 : 5) - a1(:, 1 : 5)), [], 'all'), 1e-6);
tc.verifyError(@() tvar_identify_kalman(ar2, 2, [0 0 0], 1e-5, 1, 1, 1), 'tvar_identify_kalman:x0');
tc.verifyError(@() tvar_identify_kalman(ar2, 2, [0 0], 1e-5, 1, eye(3), 1), 'tvar_identify_kalman:p0');
end

function test_initial_values_tvar_identify_kalman_adaptive(tc)
ar2 = tc.TestData.ar2;
run = @(c) tvar_identify_kalman_adaptive(ar2, 2, 1e-5, 1, [], 50, [], [], c{:});
check_initial_values(tc, run, {[0 0], 1e4*2^2}, {[-1 0.5], 1e-4}, @(o) o{2}(:, 1 : 5), 0);
end

function test_initial_values_smoothness_priors(tc)
x = tc.TestData.x;
runs = {@(c) smoothness_prior_filter_kalman(x, 0.01, 2, 1e-5, 0.9, true, 50, c{:}), ...
    @(c) ecg_den_smoothness_priors_kf(x, 2, 0.01, 1e-5, 0.9, true, 50, c{:})};
for k = 1 : 2
    check_initial_values(tc, runs{k}, {[x(1) -x(1)], 1e4*mean(x.^2)*eye(2)}, {[3 3], 1e-6}, @(o) o{1}(1 : 5), 0);
end
end

function test_initial_values_ecg_den_ekf_smoother(tc)
% X0 and P0 are required inputs; a different start changes the first estimates
Y = tc.TestData.Y; QE = tc.TestData.QE; RE = tc.TestData.RE; rest = tc.TestData.rest;
a = ecg_den_ekf_smoother(Y, [-pi 0]', diag([4*pi^2 1]), QE, RE, rest{:});
b = ecg_den_ekf_smoother(Y, [-pi 2]', diag([1e-6 1e-6]), QE, RE, rest{:});
tc.verifyGreaterThan(max(abs(b(2, 1 : 5) - a(2, 1 : 5))), 1e-6);
end

function test_initial_values_periodic_deflation_kf(tc)
% X0 and P0 of the extended Kalman smoother. The default P0 depends on the component of each
% iteration, so only the explicit default X0 is compared with the default output.
fs = tc.TestData.fs;
Y = ekf_problem(4000, fs); % 4 s: about 10 beats
xm = [Y(2, :); 0.5*Y(2, :) + 0.1*randn(RandStream('mt19937ar', 'Seed', 2), 1, size(Y, 2))];
peaks = double([false, diff(Y(1, :)) < -pi]);
ws = warning('off', 'ecg_beat_fitter_gmm_auto_segments:singular'); % the synthetic beat has 3 kernels
c = onCleanup(@() warning(ws));
run = @(varargin) deflation_pica_den_kf(xm, 1, peaks, 100, 0.7, fs, 'auto', 0.5, 0.5, varargin{:});
d = run();
tc.verifyEqual(run([-pi 0]), d);
e = run([0 5], diag([1e-6 1e-6]));
tc.verifyGreaterThan(max(abs(e(:, 1 : 5) - d(:, 1 : 5)), [], 'all'), 1e-6);
tc.verifyError(@() run([1 2 3]), 'deflation_pica_den_kf:X0');
tc.verifyError(@() run([], eye(3)), 'deflation_pica_den_kf:P0');
end

% ---- Defaults of 2026-12-21 (P0 independent of Q, notch Q in amplitude^2, X0 of the first sample)

function [x, s, v] = sine_problem()
% a 50 Hz interference in white noise (fs = 500 Hz, 2 s)
fs = 500; t = (0 : 999)/fs;
s = 0.5*sin(2*pi*50*t + 0.3);
v = 0.05*randn(RandStream('mt19937ar', 'Seed', 3), 1, 1000);
x = s + v;
end

function verify_positive_definite(tc, P, name)
e = zeros(1, size(P, 3));
for k = 1 : size(P, 3)
    e(k) = min(eig((P(:, :, k) + P(:, :, k)')/2));
end
tc.verifyGreaterThan(min(e), 0, name);
end

function test_default_p0_q_zero_notch_filters_move(tc)
% Q = 0 with the default P0: the filter fits the interference (a deterministic sinusoid) and the
% smoother is regular (before 2026-12-21: P0 = 1000*Q or 2*Qbar = 0, a frozen filter and a
% singular smoother)
[x, ~, v] = sine_problem(); fs = 500;
ws = warning('off', 'notch_filter_kalman:zeroQ'); c1 = onCleanup(@() warning(ws));
ws2 = warning('off', 'notch_filter_kalman_ar:zeroQ'); c2 = onCleanup(@() warning(ws2));
ws3 = warning('off', 'notch_filter_kalman_adaptive:zeroQ'); c3 = onCleanup(@() warning(ws3));
runs = {@() notch_filter_kalman(x, 50, fs, 0.2, 0), @() notch_filter_kalman_ar(x, 50, fs, 0.2, 0), ...
    @() notch_filter_kalman_adaptive(x, 50, fs, 0.2, 0)};
names = {'notch_filter_kalman', 'notch_filter_kalman_ar', 'notch_filter_kalman_adaptive'};
for k = 1 : 3
    out = cell(1, 4);
    tc.verifyWarningFree(@() run_into(runs{k}), names{k}); % no singular-matrix warning
    [out{:}] = runs{k}();
    tc.verifyTrue(all(isfinite(out{2})), names{k});
    tc.verifyLessThan(sqrt(mean((out{2} - v).^2)), 0.02, names{k}); % the 0.5 amplitude sinusoid is removed
    verify_positive_definite(tc, out{3}(:, :, 2 : end), names{k});
end
end

function run_into(f)
[~, ~] = f();
end

function test_default_p0_q_zero_tf_and_arma_move(tc)
% Q = 0 with the default P0: the first gain is not zero and the smoother is regular
x = tc.TestData.ar2(1 : 200);
ws = warning('off', 'tf_filter_kalman:zeroQ'); c1 = onCleanup(@() warning(ws));
ws2 = warning('off', 'arma_filter_kalman:zeroQ'); c2 = onCleanup(@() warning(ws2));
for mode = {'obsvr', 'contr'}
    out = cell(1, 6);
    tc.verifyWarningFree(@() tf_filter_kalman(x, [1 0.5], [1 -1.5 0.7], 0, 1, [], 50, mode{1}), mode{1});
    [out{:}] = tf_filter_kalman(x, [1 0.5], [1 -1.5 0.7], 0, 1, [], 50, mode{1});
    tc.verifyGreaterThan(norm(out{6}(:, 1)), 0.5, mode{1}); % gain near 1 at the first sample
    tc.verifyTrue(all(isfinite(out{2})), mode{1});
    verify_positive_definite(tc, out{3}, mode{1});
end
for mode = {'observer', 'controller', 'corrected'}
    out = cell(1, 7);
    tc.verifyWarningFree(@() arma_filter_kalman(x, [1 0.5], [1 -1.5 0.7], 0, 1, [], 50, mode{1}), mode{1});
    [out{:}] = arma_filter_kalman(x, [1 0.5], [1 -1.5 0.7], 0, 1, [], 50, mode{1});
    tc.verifyGreaterThan(norm(out{7}(:, 1)), 0.5, mode{1});
    tc.verifyTrue(all(isfinite(out{3})), mode{1});
    verify_positive_definite(tc, out{4}, mode{1});
end
end

function test_default_p0_does_not_depend_on_q(tc)
% the first a priori covariance is the default P0: 1e4 times the signal power per state (the
% power over b'*b in the controller form), the same for two values of Q
x = tc.TestData.x; fs = tc.TestData.fs; pw = mean(x.^2);
for q = [1e-4 1e-2]
    [~, ~, P] = notch_filter_kalman(x, 50, fs, 0.2, q);
    tc.verifyEqual(P(:, :, 1), 1e4*pw*eye(2), 'RelTol', 1e-12);
    [~, ~, P] = notch_filter_kalman_ar(x, 50, fs, 0.2, q);
    tc.verifyEqual(P(:, :, 1), 1e4*pw*eye(2), 'RelTol', 1e-12);
    [~, ~, P] = notch_filter_kalman_adaptive(x, 50, fs, 0.2, q);
    tc.verifyEqual(P(:, :, 1), 1e4*pw*eye(2), 'RelTol', 1e-12);
    b = [1 0.5]; bb = b*b';
    [~, ~, P] = tf_filter_kalman(x, b, [1 -1.6 0.8], q, 0.5, [], 50, 'obsvr');
    tc.verifyEqual(P(:, :, 1), 1e4*pw*eye(2), 'RelTol', 1e-12);
    [~, ~, P] = tf_filter_kalman(x, b, [1 -1.6 0.8], q, 0.5, [], 50, 'contr');
    tc.verifyEqual(P(:, :, 1), 1e4*pw/bb*eye(2), 'RelTol', 1e-12);
    [~, ~, ~, P] = arma_filter_kalman(x, b, [1 -1.6 0.8], q, 0.5, [], 50, 'observer');
    tc.verifyEqual(P(:, :, 1), 1e4*pw*eye(2), 'RelTol', 1e-12);
    [~, ~, ~, P] = arma_filter_kalman(x, b, [1 -1.6 0.8], q, 0.5, [], 50, 'controller');
    tc.verifyEqual(P(:, :, 1), 1e4*pw/bb*eye(2), 'RelTol', 1e-12);
    [~, ~, ~, P] = arma_filter_kalman(x, b, [1 -1.6 0.8], q, 0.5, [], 50, 'corrected');
    tc.verifyEqual(P(:, :, 1), 1e4*pw*eye(2), 'RelTol', 1e-12);
end
end

function test_notch_default_q_scales_with_amplitude_squared(tc)
% default Q = 1e-4*max(abs(x))^2, R = var(x) and P0 all scale with the squared amplitude, so the
% outputs scale linearly with the input (before 2026-12-21, Q scaled with the amplitude)
x = tc.TestData.x; fs = tc.TestData.fs;
for f = {@notch_filter_kalman, @notch_filter_kalman_ar}
    [y1, y2] = f{1}(x, 50, fs, 0.2);
    for c = [1e-3 1e3]
        [z1, z2] = f{1}(c*x, 50, fs, 0.2);
        tc.verifyEqual(z1, c*y1, 'RelTol', 1e-9, 'AbsTol', 1e-9*c, func2str(f{1}));
        tc.verifyEqual(z2, c*y2, 'RelTol', 1e-9, 'AbsTol', 1e-9*c, func2str(f{1}));
    end
end
% notch_filter_kalman_adaptive: default Qbar = 1e-6*var(x); with defaults = 'legacy' (fixed unit
% observation variance, not scale-invariant) 1e-4*max(abs(x))^2, checked directly
[y1, y2] = notch_filter_kalman_adaptive(x, 50, fs, 0.2);
[z1, z2] = notch_filter_kalman_adaptive(x, 50, fs, 0.2, 1e-6*var(x));
tc.verifyEqual({z1, z2}, {y1, y2});
[y1, y2] = notch_filter_kalman_adaptive(x, 50, fs, 0.2, [], [], [], [], 'legacy');
[z1, z2] = notch_filter_kalman_adaptive(x, 50, fs, 0.2, 1e-4*max(abs(x))^2, [], [], [], 'legacy');
tc.verifyEqual({z1, z2}, {y1, y2});
end

function test_default_x0_reproduces_the_first_sample(tc)
% tf_filter_kalman: H*X0 = x(1), so the first innovation is zero in both forms; arma_filter_kalman:
% H*X0 = median(y), the first one-step prediction, in every form
x = tc.TestData.ar2 + 3;
for b = {1, [1 0.5]}
    for mode = {'obsvr', 'contr'}
        [~, ~, ~, ~, ~, ~, innovations] = tf_filter_kalman(x, b{1}, [1 -1.5 0.7], 1, 0.5, [], 50, mode{1});
        tc.verifyLessThan(abs(innovations(1)), 1e-12*abs(x(1)), mode{1});
    end
    for mode = {'observer', 'controller', 'corrected'}
        y_prior = arma_filter_kalman(x, b{1}, [1 -1.5 0.7], 1, 0.5, [], 50, mode{1});
        tc.verifyEqual(y_prior(1), median(x), 'RelTol', 1e-12, mode{1});
    end
end
end

function test_deprecated_wrappers_keep_the_legacy_defaults(tc)
% the wrappers pass the legacy Q, X0, P0 (and R) explicitly (outputs bitwise unchanged), and their own
% legacy default Q does not give the zero-Q warning (an all-zero input)
import matlab.unittest.constraints.IssuesWarnings
x = tc.TestData.x; fs = tc.TestData.fs; ar2 = tc.TestData.ar2;
ws = warning('off', 'all'); c = onCleanup(@() warning(ws));
q = 1e-4*max(abs(x)); w = (ceil(fs/10) - 0.5)/fs;
o1 = cell(1, 6); o2 = cell(1, 6);
[o1{:}] = KFNotch(x, 50, fs);
[o2{:}] = notch_filter_kalman(x, 50, fs, w, q, [], [], [], 1000*q);
tc.verifyEqual(o1, o2);
[o1{:}] = KFNotch2(x, 50, fs);
[o2{:}] = notch_filter_kalman_adaptive(x, 50, fs, (ceil(0.1*fs) - 0.5)/fs, q, [], 2*q, 1); % legacy R = 1
tc.verifyEqual(o1, o2);
a = [1 -1.5 0.7]; Q = var(ar2);
for mode = {'obsvr', 'contr'}
    o1 = cell(1, 8); o2 = cell(1, 8);
    [o1{:}] = KalmanSmoother(ar2, 1, a, [], [], [], [], mode{1});
    [o2{:}] = tf_filter_kalman(ar2, 1, a, [], [], [], round(length(ar2)/10), mode{1}, [ar2(1) 0], 2*Q*diag([1 0.01]));
    tc.verifyEqual(o1, o2);
end
for mode = {'observer', 'controller', 'corrected'}
    o1 = cell(1, 11); o2 = cell(1, 11);
    [o1{:}] = arma_kalman_filter(ar2, 1, a, [], [], [], [], mode{1});
    [o2{:}] = arma_filter_kalman(ar2, 1, a, [], [], [], ceil(0.01*length(ar2)), mode{1}, [], [median(ar2) 0], diag([1e2*Q Q]));
    tc.verifyEqual(o1, o2);
    o1 = cell(1, 6);
    [o1{:}] = KalmanARFilter(ar2, 1, a, [], [], [], [], mode{1});
    tc.verifyEqual(o1, o2([1 2 4 5 6 7]));
end
warning(ws);
ws2 = warning('off', 'MATLAB:singularMatrix'); c2 = onCleanup(@() warning(ws2)); % legacy P0 = 0
ws3 = warning('off', 'MATLAB:nearlySingularMatrix'); c3 = onCleanup(@() warning(ws3));
z = zeros(1, 300);
tc.verifyThat(@() KFNotch(z, 50, fs), IssuesWarnings({''}, 'Exactly', true)); % the deprecation warning only
tc.verifyThat(@() KFNotch2(z, 50, fs), IssuesWarnings({''}, 'Exactly', true));
end
