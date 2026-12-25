function tests = test_modeling
% Synthetic ECG/VCG/noise generators: shapes, statistics and reproducibility
tests = functiontests(localfunctions);
end

function setupOnce(tc)
alpha = [1.2 -5 30 -7.5 0.75]; b = [0.25 0.1 0.1 0.1 0.4]; theta = [-pi/3 -pi/12 0 pi/12 pi/2];
beat = struct('f', 1.2, 'f_deviations', 0.05, 'alpha', alpha, 'delta_alpha', 0.1, 'b', b, ...
    'delta_b', 0.1, 'theta', theta, 'delta_theta', 0.05, 'T_onset', 0.12, 'T_offset', 0.35);
tc.TestData = struct('alpha', alpha, 'b', b, 'theta', theta, 'beat', beat, ...
    'vx', struct('x', alpha, 'y', 0.5 * alpha, 'z', -0.3 * alpha), ...
    'vb', struct('x', b, 'y', b, 'z', b), 'vt', struct('x', theta, 'y', theta, 'z', theta));
end

function test_gmm_peaks_at_r_wave(tc)
d = tc.TestData;
t = linspace(-pi, pi, 1001);
x = gaussian_mixture_model(struct('alpha', d.alpha, 'b', d.b, 'theta', d.theta), t);
[~, k] = max(x);
tc.verifyLessThan(abs(t(k)), 0.01);
% ecg_gen_from_phase and ecg_gen_gmm wrap the kernels around +-pi (the plain sum does not)
tc.verifyEqual(ecg_gen_from_phase([d.alpha d.b d.theta], t), ecg_gen_gmm(t, 0, d.alpha, d.b, d.theta), 'AbsTol', 1e-12);
tc.verifyEqual(ecg_gen_from_phase([d.alpha d.b d.theta], t), x, 'AbsTol', 1e-3);
end

function test_ecg_gen_from_phase_continuous_at_phase_wrap(tc)
% A wide kernel centred near +pi continues across the beat boundary (mod phase distance):
% the model is 2*pi-periodic, so the values just before +pi and just after -pi are close
params = struct('alpha', [1 0.03], 'b', [0.1 0.5], 'theta', [0 2.9]);
e = 1e-3;
x = ecg_gen_from_phase(params, [pi - e, -pi + e]);
tc.verifyEqual(x(2), x(1), 'AbsTol', 1e-4);
tc.verifyGreaterThan(x(2), 0.025);  % the legacy rem cut the kernel to about 0 here
tc.verifyEqual(ecg_gen_from_phase(params, [-pi 0.3]), ecg_gen_from_phase(params, [pi 0.3 + 2*pi]), 'AbsTol', 1e-12);
end

function test_noise_power_and_spectrum(tc)
rng(1);
for snr = [0 10]
    n = biosignal_noise_gen(0, 2, snr, 20000);
    tc.verifyEqual(mean(n.^2), 2 / 10^(snr/10), 'RelTol', 0.05);
end
modes = {{2}, {3}, {4}, {5, [1 1 1]}};
for k = 1 : numel(modes)
    m = modes{k};
    n = biosignal_noise_gen(m{1}, 1, 0, 5000, 360, m{2:end});
    tc.verifySize(n, [5000 1]); tc.verifyEqual(mean(n.^2), 1, 'RelTol', 1e-10);
end
pink = colored_noise_gen(1, 2^14, 1, 1);
P = abs(fft(pink)).^2;
tc.verifyGreaterThan(mean(P(11:100)), 10 * mean(P(end/2-2000 : end/2)));
end

function test_seed_reproducibility(tc)
tc.verifyEqual(biosignal_noise_gen(0, 1, 0, 100, 7), biosignal_noise_gen(0, 1, 0, 100, 7));
% 2026: the last argument of modes 2 to 5 is the start sample n0 (not a seed)
a = biosignal_noise_gen(2, 1, 0, 100, 360, 5); b = biosignal_noise_gen(2, 1, 0, 104, 360); b = b(5 : end);
tc.verifyEqual(a, (b - mean(b)) / std(b, 1), 'AbsTol', 1e-9);
try
    biosignal_noise_gen(7, 1, 0, 100); msg = '';
catch err
    msg = err.message;
end
tc.verifyEqual(msg, 'Undefined noise type');
end

function test_ecg_generators_beat_rate(tc)
d = tc.TestData;
twa = d.beat; twa.STM = [0.1 0.9; 0.9 0.1]; twa.TWA_fluct_factor = 0.3;
st = d.beat; st.theta0 = 0;
gens = {@() ecg_gen_warping(3000, 500, d.beat, 300, 2), ...
    @() ecg_gen_inv_t_wave(3000, 500, d.beat, 300, 2, 3), ...
    @() ecg_gen_twa(3000, 500, twa, 300, 2, 3), ...
    @() ecg_gen_stochastic(3000, 500, st)};
for k = 1 : numel(gens)
    rng(2);
    [ecg, phi] = gens{k}();
    tc.verifySize(ecg, [1 3000]); tc.verifySize(phi, [1 3000]);
    tc.verifyLessThanOrEqual(abs(sum(diff(phi) < -pi) - 6 * 1.2), 2);
end
end

function test_vcg_generators(tc)
d = tc.TestData;
[v1, ~] = vcg_gen_state_space(2000, 500, 1, d.vx, d.vb, d.vt, 0);
[v2, ~] = vcg_gen_direct_sum(2000, 500, 1, d.vx, d.vb, d.vt, 0);
tc.verifyEqual(max(v1.x), 30, 'RelTol', 0.1); tc.verifyEqual(max(v2.x), 30, 'RelTol', 0.1);
rng(3);
v = vcg_gen_stochastic(2000, 500, 1, 0.1, d.vx, 0.1, d.vb, 0.1, d.vt, 0.05, 0);
tc.verifyNumElements(v.z, 2000);
v = vcg_gen_abnormal(2000, 500, 1, [d.vx d.vx], [d.vb d.vb], [d.vt d.vt], 0, [0.5 0.5; 0.5 0.5], 1);
tc.verifyNumElements(v.y, 2000);
for m = {'MATRIX', 'LOOP'}
    [v, phi] = vcg_gen_var_hr([60 60 60], 500, d.vx, d.vb, d.vt, -pi, m{1});
    tc.verifyNumElements(v.x, numel(phi)); tc.verifyLessThanOrEqual(abs(numel(phi) - 1500), 2);
end
end

function test_synthesis_any_vector_orientation(tc)
% column or row parameter vectors give the same result; the outputs are rows (item 86)
d = tc.TestData;
t = linspace(-pi, pi, 501);
[e1, p1] = ecg_gen_gmm(t, 0.3, d.alpha, d.b, d.theta);
[e2, p2] = ecg_gen_gmm(t', 0.3, d.alpha', d.b', d.theta');
tc.verifyEqual(e2, e1); tc.verifyEqual(p2, p1); tc.verifySize(e1, [1 501]); tc.verifySize(p1, [1 501]);
col = @(s) struct('x', s.x', 'y', s.y', 'z', s.z');
[v1, q1] = vcg_gen_direct_sum(800, 500, 1, d.vx, d.vb, d.vt, 0);
[v2, q2] = vcg_gen_direct_sum(800, 500, 1, col(d.vx), col(d.vb), col(d.vt), 0);
tc.verifyEqual(v2, v1); tc.verifyEqual(q2, q1); tc.verifySize(v1.x, [1 800]);
for m = {'MATRIX', 'LOOP'}
    [v1, q1] = vcg_gen_var_hr([60 70 65], 500, d.vx, d.vb, d.vt, -pi, m{1});
    [v2, q2] = vcg_gen_var_hr([60; 70; 65], 500, col(d.vx), col(d.vb), col(d.vt), -pi, m{1});
    tc.verifyEqual(v2, v1); tc.verifyEqual(q2, q1); tc.verifyEqual(size(v1.y, 1), 1);
end
end

function test_noise_non_integer_fs(tc)
% fs need not be an integer (item 114): the rate ratio is approximated by rat
for m = 2 : 4
    n = biosignal_noise_gen(m, 1, 0, 3000, 250.5);
    tc.verifySize(n, [3000 1]); tc.verifyEqual(mean(n.^2), 1, 'RelTol', 1e-10);
end
n = biosignal_noise_gen(5, 1, 0, 3000, 333.3, [1 1 1]);
tc.verifySize(n, [3000 1]); tc.verifyEqual(mean(n.^2), 1, 'RelTol', 1e-10);
tc.verifyEqual(biosignal_noise_gen(2, 1, 0, 500, 250), biosignal_noise_gen(2, 1, 0, 500, 250.0000001), 'AbsTol', 1e-12);
end

function test_noise_channel_settings(tc)
% item 114: mode 2 uses row 1 (MA_ROW) of the muscle artifact record; the mixture uses the other
% MA channel (MIX_MA_ROW = 2) for diversity
rec = load('noise_0003.mat'); ma = rec.data(1, 1:500)';
tc.verifyEqual(biosignal_noise_gen(2, 1, 0, 500, 360), (ma - mean(ma)) / std(ma, 1), 'AbsTol', 1e-12);
mix_ma = biosignal_noise_gen(5, 1, 0, 500, 360, [0 0 1]);
tc.verifyGreaterThan(max(abs(mix_ma - biosignal_noise_gen(2, 1, 0, 500, 360))), 1e-3);
end

function test_gaus_fit_argument_check(tc)
% A prior without the noise variance is rejected with an explicit message
t = linspace(-1, 1, 200); p0 = [1; 0.2; 0];
x = gaus_val(t, p0);
tc.verifyError(@() gaus_fit(t, x, [0.8; 0.3; 0.1], [-5; 0.01; -1], [5; 1; 1], p0, eye(3)), ?MException);
try
    gaus_fit(t, x, [0.8; 0.3; 0.1], [-5; 0.01; -1], [5; 1; 1], p0, eye(3));
catch err
    tc.verifySubstring(err.message, 'PstVar');
end
tc.verifySize(gaus_grad(t, p0), [3 200]);
end
