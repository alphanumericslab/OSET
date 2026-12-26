function tests = test_v510_ecg_denoising_modeling
% Regression tests of the v5.1.0 fixes in tools/ecg/denoising and tools/ecg/modeling: the boundary
% residual, the defaults, the infinite-factor limit and the bracket expansion of
% optimal_smoothness_factor; zero-energy channels and segments in the segment-wise smoothers; the
% state equation of ecg_den_ekf_smoother (consistent with its Jacobians); the unit-independent bounds of ecg_beat_fitter_gmm_optimize
% and the bound orientation of ecg_beat_fitter_gmm; zero variances, the optional params and the
% results plot of the Gaussian process denoisers; the parameter orientation of gaus_val; the first
% sample and the kernel orientation of the state-space generators. Mirrors
% python/tests/unit/test_v510_ecg_denoising_modeling.py.
tests = functiontests(localfunctions);
end

function x = noisy_signal(n)
% Deterministic "noisy" signal (the same in the Python twin)
k = 0 : n - 1;
x = sin(k / 7) + 0.3 * cos(1.3 * k) + 0.2 * sin(2.9 * k + 1);
end

function [smooth, fid] = second_round_costs(x, s1, s2, knots, order)
% Direct ||D y + b||^2 and ||x - y||^2 of each second-round segment (b from the first-round guards)
h = diff([zeros(1, order) 1 zeros(1, order)], order);
g = length(h) - 1; n = length(x);
smooth = zeros(1, length(knots) - 1); fid = smooth;
for k = 1 : length(knots) - 1
    idx = knots(k) : knots(k + 1) - 1;
    cols = length(idx) + 2 * g;
    Dd = zeros(cols - g, cols);
    for i = 1 : cols - g
        Dd(i, i : i + g) = h;
    end
    il = max(idx(1) - g : idx(1) - 1, 1);
    ir = min(idx(end) + 1 : idx(end) + g, n);
    b = Dd(:, 1 : g) * s1(il)' + Dd(:, cols - g + 1 : cols) * s1(ir)';
    smooth(k) = sum((Dd(:, g + 1 : cols - g) * s2(idx)' + b).^2);
    fid(k) = sum((x(idx) - s2(idx)).^2);
end
end

% ---- optimal_smoothness_factor (05-03, X-04, X-05, 05-07, 05-08)

function test_smoothness_cost_includes_boundary_residual(tc)
% 05-03: the returned second-round costs equal the costs computed from the returned signal
x = noisy_signal(200);
out = cell(1, 14);
[out{:}] = ecg_den_seg_wise_smoother_adaptive(x, 5.0, 0, 2, 50);
[smooth, fid] = second_round_costs(x, out{1}, out{2}, out{14}, 2);
tc.verifyEqual(out{7}, smooth, 'AbsTol', 1e-10);
tc.verifyEqual(out{8}, fid, 'AbsTol', 1e-10);
% mode 2: the achieved smoothness cost is the target (it exceeded it by up to 2 %)
target = 0.05;
[out{:}] = ecg_den_seg_wise_smoother_adaptive(x, target, 2, 2, 50);
smooth = second_round_costs(x, out{1}, out{2}, out{14}, 2);
tc.verifyEqual(smooth, target * ones(size(smooth)), 'AbsTol', 1e-6);
tc.verifyEqual(out{7}, target * ones(size(smooth)), 'AbsTol', 1e-6);
end

function test_boundary_residual_changes_the_selected_factor(tc)
% D = [1; 0], b = [0; 2], x = 1: the smoothness cost at lambda = 1 is 0.25 + 4
[lam, cc, ee, lc] = optimal_smoothness_factor(1, [0 2], 1, 2, 4.25, Inf, 1, 1e-8, 250, 1, 3, 5);
tc.verifyEqual(lam, 1, 'AbsTol', 1e-6); % was 0
tc.verifyEqual(cc, 4.25, 'AbsTol', 1e-6); tc.verifyEqual(ee, 0.25, 'AbsTol', 1e-6);
tc.verifyTrue(all(lc >= 4));
% a target below the irreducible cost (4) cannot be reached: it applies to the reducible part,
% (1/(1 + lambda))^2 = 0.25 at lambda = 1, and the returned cost is the complete one
[lam, cc] = optimal_smoothness_factor(1, [0 2], 1, 2, 0.25);
tc.verifyEqual(lam, 1, 'AbsTol', 1e-6); tc.verifyEqual(cc, 4.25, 'AbsTol', 1e-6);
tc.verifyEqual(optimal_smoothness_factor(1, [0 2], 1, 2, 3.0), 0); % reducible part already below
[lam, cc, ee] = optimal_smoothness_factor(1, [0 2], 1, 2, 0.0); % a zero target: maximal smoothing
tc.verifyTrue(isinf(lam)); tc.verifyEqual(cc, 4, 'AbsTol', 1e-12); tc.verifyEqual(ee, 1, 'AbsTol', 1e-12);
end

function test_costs_equal_direct_least_squares(tc)
% A tall D (guard rows) with a nonzero boundary term: the costs of mode 0 are those of the solved system
D = [1 0 0; -2 1 0; 1 -2 1; 0 1 -2; 0 0 1];
b = [0.3; -0.2; 0.0; 0.5; -0.4];
x = [1.0; -0.5; 2.0];
[U, S, V] = svd(D);
s = diag(S);
for lam = [0, 0.7, 30]
    y = (eye(3) + lam * (D' * D)) \ (x - lam * D' * b);
    [pf, cc, ee] = optimal_smoothness_factor(V' * x, U' * b, s, 0, lam);
    tc.verifyEqual(pf, lam);
    tc.verifyEqual(cc, sum((D * y + b).^2), 'AbsTol', 1e-12);
    tc.verifyEqual(ee, sum((x - y).^2), 'AbsTol', 1e-12);
end
% lambda = Inf: the least-squares solution of D y = -b
y = -D \ b;
[~, cc, ee] = optimal_smoothness_factor(V' * x, U' * b, s, 0, Inf);
tc.verifyEqual(cc, sum((D * y + b).^2), 'AbsTol', 1e-12);
tc.verifyEqual(ee, sum((x - y).^2), 'AbsTol', 1e-12);
end

function test_shortest_call_of_every_mode(tc)
% X-04 / 05-08: the trailing arguments have defaults (all were required in MATLAB)
xx = [1 2 3]; bb = [0 0]; ss = [1 0.5];
for mode = 0 : 7
    switch mode
        case {4, 5}
            [pf, cc, ee, lc, le] = optimal_smoothness_factor(xx, bb, ss, mode, 0.5, [], 1.0);
        case {6, 7}
            [pf, cc, ee, lc, le] = optimal_smoothness_factor(xx, bb, ss, mode, 0.5, [], [], [], [], [], 3);
        otherwise
            [pf, cc, ee, lc, le] = optimal_smoothness_factor(xx, bb, ss, mode, 0.5);
    end
    tc.verifyTrue(all(isfinite([pf, cc, ee])), sprintf('mode %d', mode));
    tc.verifySize(lc, [1, 3 * any(mode == [6 7])]); tc.verifySize(le, size(lc));
end
tc.verifyEqual(optimal_smoothness_factor(ones(5, 1), zeros(3, 1), ones(3, 1), 0, 1.0), 1.0);
% the defaults are those of the segment-wise smoothers
[p1, c1, e1] = optimal_smoothness_factor(xx, bb, ss, 2, 0.5, Inf, [], 1e-8, 250, 1, 0, 25);
[p2, c2, e2] = optimal_smoothness_factor(xx, bb, ss, 2, 0.5);
tc.verifyEqual([p2, c2, e2], [p1, c1, e1]);
for mode = [4 5]
    tc.verifyError(@() optimal_smoothness_factor(xx, bb, ss, mode, 0.5), 'optimal_smoothness_factor:signorm');
end
for mode = [6 7]
    tc.verifyError(@() optimal_smoothness_factor(xx, bb, ss, mode, 0.5), 'optimal_smoothness_factor:LCurveSweepLength');
end
end

function test_infinite_factor_costs_are_the_limits(tc)
% X-05: a zero singular value at lambda = Inf gave a NaN smoothness cost
[lam, cc, ee, lc, le] = optimal_smoothness_factor([1 1], [0 0], [0 1], 3, 10, Inf, 1, 1e-8, 250, 1, 3, 5);
tc.verifyTrue(isinf(lam)); tc.verifyEqual(cc, 0.5); tc.verifyEqual(ee, 0);
tc.verifyEqual(lc, [0.5 0.5 0.5]); tc.verifyEqual(le, [0 0 0]);
% 05-07
[lam, cc, ee] = optimal_smoothness_factor(ones(3, 1), ones(3, 1), [1 .5 0], 0, Inf, [], 1, 1e-8, 250, 1, 0, 25);
tc.verifyTrue(isinf(lam)); tc.verifyEqual(cc, 1); tc.verifyEqual(ee, 13);
% an L-curve sweep around an infinite factor is finite-valued
[lam, ~, ~, lc, le] = optimal_smoothness_factor(1, [0 2], 1, 6, 0.0, [], [], [], [], [], 3);
tc.verifyTrue(isinf(lam)); tc.verifyEqual(lc, [4 4 4]); tc.verifyEqual(le, [1 1 1]);
% a zero noise target in mode 3: no smoothing, without an endless bracket expansion
[lam, cc] = optimal_smoothness_factor([1 2], [0 0], [1 0.5], 3, 0.0);
tc.verifyEqual(lam, 0); tc.verifyEqual(cc, 0);
end

% ---- zero energy in the segment-wise smoothers (05-05)

function test_seg_wise_smoother_adapt_zero_segment_and_channel(tc)
x = noisy_signal(200);
x(61 : 120) = 0;
[y, y1] = ecg_den_seg_wise_smoother(x, 2, 20, 5.0, [], [], true);
tc.verifySize(y, size(x));
tc.verifyTrue(all(isfinite(y)) && all(isfinite(y1))); % 40 NaN before
% the zero segments join their neighbors: bounded by the first-round values around them
tc.verifyLessThanOrEqual(max(abs(y(61 : 120))), max(abs(y1(51 : 130))));
% a second-round segment whose samples and guards are all zero stays zero
tc.verifyEqual(y(71 : 89), zeros(1, 19), 'AbsTol', 1e-12);
% an all-zero channel beside it is returned as zeros
y2 = ecg_den_seg_wise_smoother([x; zeros(size(x))], 2, 20, 5.0, [], [], true);
tc.verifyEqual(y2(1, :), y);
tc.verifyEqual(y2(2, :), zeros(size(x)));
end

function test_adaptive_smoothers_zero_energy(tc)
ramp = [zeros(1, 50), 0 : 49];
x = [ramp; zeros(1, 100)];
out = cell(1, 12);
for mode = 0 : 7
    for ff = [0, 0.8, 1]
        [out{:}] = ecg_den_seg_wise_smoother_adaptive(x, 2, mode, 2, 20, [], [], ff, 3);
        for v = [1 2 5 : 12]
            tc.verifyTrue(all(isfinite(out{v}(:))), sprintf('mode %d, ff %g, output %d', mode, ff, v));
        end
        for v = [1 2 5 6 7 8] % zero channel: zero waveform and costs
            tc.verifyEqual(out{v}(2, :), zeros(1, size(out{v}, 2)));
        end
        [a1, a2] = ecg_den_seg_wise_smoother_adaptive(zeros(1, 100), 2, mode, 2, 20, [], [], ff, 3);
        tc.verifyEqual(a1, zeros(1, 100)); tc.verifyEqual(a2, zeros(1, 100));
    end
end
o3 = cell(1, 3);
for mode = 0 : 5
    [o3{:}] = ecg_den_seg_wise_smoother_filtfilt(x, 2, mode, 2, 20);
    for v = 1 : 3
        tc.verifyTrue(all(isfinite(o3{v}(:))), sprintf('mode %d', mode));
        tc.verifyEqual(o3{v}(2, :), zeros(1, 100));
    end
end
end

% ---- ecg_den_ekf_smoother (05-01, 05-10)

function [inits, w, fs] = ekf_model()
fs = 500;
w = 2 * pi * 1.2;
inits = [-0.1 1.0 -0.15, 0.05 0.05 0.05, -0.1 0.0 0.1, w, fs];
end

function [x2, P2] = ekf_two_steps(theta, inits, P0, Q)
% Two samples with observations that do not correct the state (R huge): the second filtered state is
% the state equation applied to X0, and its covariance is A P0 A' + F Q F'
z0 = 0.2;
w = inits(end - 1); fs = inits(end);
Y = [theta, theta + w / fs; z0, z0];
[Xekf, Pekf] = ecg_den_ekf_smoother(Y, [theta; z0], P0, Q, 1e12 * eye(2), zeros(length(inits), 1), zeros(2, 1), inits, 0.01, [], 1, 0.01);
x2 = Xekf(:, 2);
P2 = Pekf(:, :, 2);
end

function test_ekf_state_jacobians_match_finite_differences(tc)
[inits, ~, fs] = ekf_model();
nk = 3;
h = 1e-5;
tiny_q = 1e-30 * eye(3 * nk + 2);
for theta = [-0.06, -0.03, 0.0, 0.03, 0.06]
    % A(2,1) = dz(k+1)/dtheta(k): from the propagated covariance, P(2,1) = A(2,1) P0(1,1)
    P0 = 1e-4 * eye(2);
    [~, P] = ekf_two_steps(theta, inits, P0, tiny_q);
    a21 = P(2, 1) / P0(1, 1);
    xp = ekf_two_steps(theta + h, inits, P0, tiny_q);
    xm = ekf_two_steps(theta - h, inits, P0, tiny_q);
    tc.verifyEqual(a21, (xp(2) - xm(2)) / (2 * h), 'AbsTol', 1e-5, sprintf('theta %g', theta)); % the state equation used theta(k+1) before
    % F(2,j) = dz(k+1)/d(parameter j): a unit process noise variance on parameter j adds
    % F(:,j) F(:,j)' to the propagated covariance
    P0 = 1e-6 * eye(2);
    [~, P_ref] = ekf_two_steps(theta, inits, P0, tiny_q);
    for j = 1 : 3 * nk + 1
        Q = zeros(3 * nk + 2);
        Q(j, j) = 1;
        [~, P] = ekf_two_steps(theta, inits, P0, Q);
        dP = P - P_ref;
        hj = 1e-6 * max(1, abs(inits(j)));
        ip = inits; im = inits;
        ip(j) = ip(j) + hj; im(j) = im(j) - hj;
        xp = ekf_two_steps(theta, ip, P0, tiny_q);
        xm = ekf_two_steps(theta, im, P0, tiny_q);
        fd = (xp(2) - xm(2)) / (2 * hj);
        tc.verifyEqual(sqrt(max(dP(2, 2), 0)), abs(fd), 'AbsTol', 2e-5, sprintf('theta %g, parameter %d', theta, j));
        if j == 3 * nk + 1 % angular velocity: F(1,j) = dt gives the sign, dP(1,2) = dt F(2,j)
            tc.verifyEqual(dP(1, 2) * fs, fd, 'AbsTol', 2e-5, sprintf('theta %g', theta));
        end
    end
end
end

function test_ekf_row_and_column_inputs(tc)
% 05-10: a row X0 gave a size error; length(Y) was 2 for a one-sample record
[inits, w, fs] = ekf_model();
n = 40;
th = -0.3 + w / fs * (0 : n - 1);
Y = [th; 0.1 * cos(th)];
Q = 1e-4 * eye(11);
col = cell(1, 5); row = cell(1, 5); one = cell(1, 5);
[col{:}] = ecg_den_ekf_smoother(Y, [th(1); 0.1], 1e-2 * eye(2), Q, 1e-2 * eye(2), zeros(11, 1), zeros(2, 1), inits, 0.02, [], 1, 0.02);
[row{:}] = ecg_den_ekf_smoother(Y, [th(1), 0.1], 1e-2 * eye(2), Q, 1e-2 * eye(2), zeros(1, 11), zeros(1, 2), inits, 0.02, [], 1, 0.02);
tc.verifyEqual(row, col);
[one{:}] = ecg_den_ekf_smoother(Y(:, 1), [th(1); 0.1], 1e-2 * eye(2), Q, 1e-2 * eye(2), zeros(11, 1), zeros(2, 1), inits, 0.02, [], 1, 0.02);
tc.verifySize(one{1}, [2 1]); tc.verifySize(one{3}, [2 1]);
end

% ---- beat fitters (05-02, 05-09) and gaus_val (05-06)

function test_gmm_optimize_does_not_depend_on_the_amplitude_unit(tc)
phase = linspace(-pi, pi, 500);
beat = ecg_gen_from_phase([0.1 1 0.3, 0.2 0.1 0.4, -1.2 0 1.6], phase);
idx = [find(phase >= -1.0, 1), find(phase >= 0.05, 1), find(phase >= 1.3, 1)]; % ordinary (off-centre) starting points
[p1, ~, e1] = ecg_beat_fitter_gmm_optimize(beat, idx, phase);
tc.verifyLessThan(e1, 1e-6);
for scale = [1000, 0.001]
    [p, ~, e] = ecg_beat_fitter_gmm_optimize(scale * beat, idx, phase);
    tc.verifyEqual(e, e1, 'AbsTol', 1e-6); % 2.454 % in uV before
    tc.verifyEqual(p(1 : 3) / scale, [0.1 1 0.3], 'AbsTol', 1e-4);
    tc.verifyEqual(p(4 : end), p1(4 : end), 'AbsTol', 1e-4);
end
% the optional bounds and initial width: the defaults are 2, 2, 2 and 0.01
pd = ecg_beat_fitter_gmm_optimize(beat, idx, phase, 2, 2, 2, 0.01);
tc.verifyEqual(pd, p1);
% a narrow amplitude bound is active: the amplitudes stay within amp_bound*max|x| of the starting samples
pb = ecg_beat_fitter_gmm_optimize(1000 * beat, idx, phase, 0.01);
tc.verifyTrue(all(abs(pb(1 : 3) - 1000 * beat(idx)) <= 0.01 * max(abs(1000 * beat)) + 1e-9));
pw = ecg_beat_fitter_gmm_optimize(beat, idx, phase, [], 0.05, 0.02, 0.1);
tc.verifyTrue(all(abs(pw(4 : 6) - 0.1) <= 0.05 + 1e-12) && all(abs(pw(7 : 9) - phase(idx)) <= 0.02 + 1e-12));
end

function test_gmm_bounds_any_orientation(tc)
phase = linspace(-pi, pi, 500);
x = ecg_gen_from_phase([0.1 1 0.3, 0.2 0.1 0.4, -1.2 0 1.6], phase);
p0 = [0.12 0.9 0.25, 0.25 0.12 0.35, -1.1 0.05 1.5];
[pr, ~, er] = ecg_beat_fitter_gmm(x, phase, p0, struct('lb', p0 - 2, 'ub', p0 + 2));
[pc, ~, ec] = ecg_beat_fitter_gmm(x, phase, p0, struct('lb', (p0 - 2)', 'ub', (p0 + 2)'));
tc.verifyEqual(pc, pr); tc.verifyEqual(ec, er);
tc.verifyError(@() ecg_beat_fitter_gmm(x, phase, p0, struct('lb', zeros(1, 4))), 'ecg_beat_fitter_gmm:bounds');
end

function test_gaus_val_parameter_vector_orientation(tc)
t = linspace(0, 1, 5);
p = [1 .1 .3 .5 .2 .7];
ref = gaus_val(t, p);
tc.verifyEqual(ref(:)', [0.0122 0.9223 0.4386 0.4847 0.1623], 'AbsTol', 5e-5);
tc.verifyEqual(gaus_val(t, p'), ref, 'AbsTol', 1e-12);
tc.verifyEqual(gaus_val(t, reshape(p, 3, 2)), ref, 'AbsTol', 1e-12);
tc.verifyEqual(gaus_val(t, p(1 : 3)'), gaus_val(t, p(1 : 3)), 'AbsTol', 1e-12);
end

% ---- Gaussian process denoisers (05-04, 05-11, 05-12)

function test_gp_denoisers_zero_variances(tc)
n = 2500;
t = 0 : n - 1;
pk = 100 : 200 : n - 1; % 0-based peak samples, as in the Python twin
peaks = zeros(1, n);
peaks(pk + 1) = 1;
x = zeros(1, n);
for p = pk
    x = x + exp(-(t - p).^2 / (2 * 5^2)) + 0.2 * exp(-(t - p - 60).^2 / (2 * 15^2));
end
par = struct('BEAT_AVG_METHOD', 'MEAN');
fns = {@ecg_den_phase_domain_gp, @ecg_den_time_domain_gp};
tols = [5e-3, 1e-12]; % the phase-domain filter to the resolution of its phase bins
ws = warning('off', 'all');
restore = onCleanup(@() warning(ws));
for k = 1 : 2
    f = fns{k};
    % a flat second channel beside an active one (2500 NaN before)
    [post, prior] = f([x + 0.05 * sin(0.37 * t); zeros(1, n)], peaks, par);
    tc.verifyTrue(all(isfinite(post(:))) && all(isfinite(prior(:))));
    tc.verifyEqual(post(2, :), zeros(1, n));
    % a noise-free periodic record is returned unchanged between the first and last beats
    [post, ~, n_var] = f(x, peaks, par);
    tc.verifyTrue(all(isfinite(post))); % 444 and 1341 NaN before
    tc.verifyEqual(n_var, 0, 'AbsTol', 1e-20);
    seg = pk(1) + 1 : pk(end);
    tc.verifyEqual(post(seg), x(seg), 'AbsTol', tols(k));
    % 05-12: params may be omitted or empty
    tc.verifyEqual(f(x, peaks), f(x, peaks, struct));
    tc.verifyEqual(f(x, peaks, []), f(x, peaks, struct));
end
end

function test_gp_denoisers_results_plot_legend(tc)
% 05-11: the noisy ECG was drawn twice, so the three legend entries named the wrong curves
n = 1200;
t = 0 : n - 1;
pk = 100 : 200 : n - 1;
peaks = zeros(1, n); peaks(pk + 1) = 1;
x = 0.02 * sin(0.37 * t);
for p = pk
    x = x + exp(-(t - p).^2 / (2 * 5^2));
end
old = get(0, 'DefaultFigureVisible');
set(0, 'DefaultFigureVisible', 'off');
before = findall(0, 'Type', 'figure');
restore = onCleanup(@() cleanup_figures(before, old));
fns = {@ecg_den_phase_domain_gp, @ecg_den_time_domain_gp};
for k = 1 : 2
    fns{k}(x, peaks, struct('BEAT_AVG_METHOD', 'MEAN', 'plotresults', true));
    ax = gca; % the last figure: the filtering results
    tc.verifyEqual(numel(findobj(ax, 'Type', 'line')), 3);
    lg = findobj(gcf, 'Type', 'legend');
    tc.verifyEqual(numel(lg.String), 3);
end
end

function cleanup_figures(before, old)
close(setdiff(findall(0, 'Type', 'figure'), before));
set(0, 'DefaultFigureVisible', old);
end

% ---- state-space generators (05-13)

function test_state_space_generators_first_sample(tc)
al = struct('x', [1 0.5], 'y', 0.3, 'z', [0.2 0.1]);
b = struct('x', [0.1 0.2], 'y', 0.3, 'z', [0.2 0.4]);
th = struct('x', [0 1], 'y', 0.5, 'z', [-1 1]);
ref = vcg_gen_direct_sum(1, 250, 1, al, b, th, 0);
one = vcg_gen_state_space(1, 250, 1, al, b, th, 0);
more = vcg_gen_state_space(5, 250, 1, al, b, th, 0);
for c = 'xyz'
    tc.verifySize(one.(c), [1 1]);
    tc.verifyEqual(one.(c), ref.(c), 'AbsTol', 1e-12); % 0 before
    tc.verifyEqual(more.(c)(1), one.(c));
end
v = vcg_gen_stochastic(1, 250, 1, 0, al, 0, b, 0, th, 0, 0);
tc.verifyEqual(v.x, ref.x, 'AbsTol', 1e-12);
v = vcg_gen_abnormal(1, 250, 1, al, b, th, 0, 1, 1);
tc.verifyEqual(v.x, ref.x, 'AbsTol', 1e-12);
e = ecg_gen_stochastic(1, 250, 1, 0, al.x, 0, b.x, 0, th.x, 0, 0);
tc.verifyEqual(e, ref.x, 'AbsTol', 1e-12);
% kernel vectors of mixed orientation (a size error before)
mixed = struct('x', [1; 0.5], 'y', 0.3, 'z', [0.2 0.1]);
out = vcg_gen_state_space(50, 250, 1, mixed, b, th, 0);
ref50 = vcg_gen_state_space(50, 250, 1, al, b, th, 0);
tc.verifyEqual(out, ref50);
out = vcg_gen_abnormal(50, 250, 1, mixed, b, th, 0, 1, 1);
ref50 = vcg_gen_abnormal(50, 250, 1, al, b, th, 0, 1, 1);
tc.verifyEqual(out, ref50);
end
