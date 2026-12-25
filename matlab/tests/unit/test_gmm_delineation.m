function tests = test_gmm_delineation
% Sum-of-Gaussians (GMM) delineation: segments of interest, Gaussian Q/T fits and QT intervals
% on a synthetic ECG with known waves (Q: -0.03 s, width 8 ms; T: 0.25 s, width 40 ms)
tests = functiontests(localfunctions);
end

function setupOnce(tc)
fs = 500; nb = 25;
R = round((0.5 + 0.8 * (0 : nb - 1)) * fs + 1);
t = 1 : R(end) + fs;
rng(2); x = 0.005 * randn(size(t));
for k = R
    tau = (t - k) / fs;
    x = x + 1.2 * exp(-tau.^2 / (2*0.01^2)) - 0.25 * exp(-(tau + 0.03).^2 / (2*0.008^2)) ...
        + 0.3 * exp(-(tau - 0.25).^2 / (2*0.04^2));
end
tc.TestData = struct('x', x, 'R', R, 'fs', fs, 'nb', nb, 'qt', 0.37 - (-0.03 - 3 * 0.008), ...
    'soi', struct('q', [-0.08 -0.02], 't', [0.1 0.5]));
tc.TestData.w = warning('off', 'all');
end

function teardownOnce(tc)
warning(tc.TestData.w);
end

function test_waves_soi_find_the_q_and_t_peaks(tc)
d = tc.TestData;
funcs = {@ecg_waves_soi_rr, @ecg_waves_soi_crr, @ecg_waves_soi_k, @(x, r, ref) ecg_waves_soi_rrt(x, r, d.fs, ref)};
binary = zeros(size(d.x)); binary(d.R) = 1;
for f = funcs
    [P, Q, Rw, S, T] = f{1}(d.x, d.R, true);
    tc.verifySize(Q, [d.nb 3]); tc.verifySize(T, [d.nb 3]);
    tc.verifyEqual(Rw(:, 2), zeros(d.nb, 1));
    tc.verifyEqual(median(Q(:, 2), 'omitnan') / d.fs, -0.03, 'AbsTol', 0.004); % 2 samples
    tc.verifyEqual(median(T(:, 2), 'omitnan') / d.fs, 0.25, 'AbsTol', 0.004);
    tc.verifyTrue(all(Q(:, 1) <= Q(:, 2) & Q(:, 2) <= Q(:, 3)));
    [Pa, Qa, Ra, Sa, Ta] = f{1}(d.x, d.R, false);
    tc.verifyEqual({Pa, Qa, Ra, Sa, Ta}, {P + d.R', Q + d.R', Rw + d.R', S + d.R', T + d.R'});
    [Pb, Qb, Rb, Sb, Tb] = f{1}(d.x, binary, false);
    tc.verifyEqual({Pb, Qb, Rb, Sb, Tb}, {Pa, Qa, Ra, Sa, Ta});
end
end

function test_waves_soi_beyond_the_record_are_nan(tc)
d = tc.TestData;
[~, Q, ~, ~, T] = ecg_waves_soi_rr(d.x(1 : d.R(end) + 100), d.R, false); % last T wave cut
tc.verifyTrue(isnan(T(end, 3)));
tc.verifyFalse(any(isnan(Q(:))));
end

function test_qt_params_gaus_fit_cl_recovers_the_waves(tc)
d = tc.TestData;
[g, rp, s, wave, qt] = qt_params_gaus_fit_cl(d.x, d.fs, d.R, [], d.soi);
tc.verifyEqual(rp, d.R);
tc.verifySize(g.t, [3 d.nb]); tc.verifySize(qt, [1 d.nb]); tc.verifySize(s.q, [d.nb 2]);
tc.verifyEqual(median(g.t, 2), [0.3; 0.04; 0.25], 'AbsTol', 0.002);
tc.verifyEqual(median(qt), d.qt, 'AbsTol', 0.005);
tc.verifyEqual(qt, wave.t(2, :) - wave.q(1, :), 'AbsTol', 1e-12);
end

function test_qt_params_multichannel_and_polarity(tc)
d = tc.TestData;
g = qt_params_gaus_fit_cl([d.x; -d.x], d.fs, d.R, [], d.soi);
tc.verifySize(g.t, [3 d.nb 2]);
tc.verifyEqual(g.t(1, :, 2), -g.t(1, :, 1), 'AbsTol', 1e-6); % inverted T wave
tc.verifyEqual(g.t(2:3, :, 2), g.t(2:3, :, 1), 'AbsTol', 1e-6);
end

function test_qt_params_gaus_fit_without_level_correction(tc)
d = tc.TestData;
[g, ~, ~, ~, qt] = qt_params_gaus_fit(d.x, d.fs, d.R, [], d.soi);
tc.verifyEqual(median(g.t, 2), [0.3; 0.04; 0.25], 'AbsTol', 0.002);
tc.verifyEqual(median(qt), d.qt, 'AbsTol', 0.005);
end

function test_qt_params_bounds_and_initial_values(tc)
d = tc.TestData;
p0 = struct('q', [-0.2 0.01 -0.03], 't', [0.2 0.05 0.27]);
lb = struct('q', [-1 0.001 -0.08], 't', [-1 0.01 0.1]);
ub = struct('q', [0 0.02 -0.02], 't', [1 0.035 0.5]); % T width bounded below its true 40 ms
g = qt_params_gaus_fit_cl(d.x, d.fs, d.R, p0, d.soi, lb, ub);
tc.verifyTrue(all(g.t(2, :) <= 0.035 + 1e-12));
tc.verifyTrue(all(g.q(1, :) <= 0));
end

function test_bayesian_fit_with_a_tight_prior_stays_at_the_prior(tc)
d = tc.TestData;
mu = struct('q', [-0.25; 0.008; -0.03], 't', [0.3; 0.04; 0.26]);
cv = struct('q', 1e-12 * eye(3), 't', 1e-12 * eye(3));
g = qt_params_gaus_fit_cl(d.x, d.fs, d.R, [], d.soi, [], [], 3, mu, cv, 1);
tc.verifyEqual(median(g.t, 2), mu.t, 'AbsTol', 1e-4);
end

function test_qt_int_gaus_fit(tc)
d = tc.TestData;
for m = {'fixed', 'rr', 'knots'}
    qt = qt_int_gaus_fit(d.x, d.fs, m{1}, d.R);
    tc.verifySize(qt, [1 d.nb]);
    tc.verifyEqual(median(qt, 'omitnan'), d.qt, 'AbsTol', 0.005);
    tc.verifyEqual(qt_int_gaus_fit(d.x, d.fs, m{1}), qt, 'AbsTol', 1e-9); % internal R-peak detection: same beats
    tc.verifyLessThan(median(qt_int_gaus_fit(d.x, d.fs, m{1}, d.R, 2, 2), 'omitnan'), median(qt, 'omitnan'));
end
end

function test_qt_int_gaus_fit_rejects_an_unknown_soi_method(tc)
d = tc.TestData;
for m = {'Fixed', 'v1', '', [], 1}
    tc.verifyError(@() qt_int_gaus_fit(d.x, d.fs, m{1}, d.R), 'qt_int_gaus_fit:soi_method');
end
tc.verifyError(@() qt_int_gaus_fit(d.x, d.fs), 'qt_int_gaus_fit:soi_method');
end

function test_qt_analysis_gaussian_fit(tc)
d = tc.TestData;
[qt_ml, qt_bys] = qt_analysis_gaussian_fit([d.x; d.x], d.fs);
tc.verifySize(qt_ml, [1 2]); tc.verifySize(qt_bys, [1 2]);
tc.verifyEqual(median(qt_ml{1}, 'omitnan'), d.qt, 'AbsTol', 0.005);
tc.verifyEqual(qt_bys{1}, qt_ml{1}, 'AbsTol', 1e-3); % the prior is the ML estimate
tc.verifyEqual(qt_ml{1}, qt_ml{2});
end

function test_deprecated_wrappers_take_samples_by_channels(tc)
d = tc.TestData;
X = [d.x; -d.x];
[g1, r1, s1, w1, q1] = qtParamsGausFit_cl(X', d.fs, d.R, [], d.soi);
[g2, r2, s2, w2, q2] = qt_params_gaus_fit_cl(X, d.fs, d.R, [], d.soi);
tc.verifyEqual({g1, r1, s1, w1, q1}, {g2, r2, s2, w2, q2});
[g1, ~, ~, ~, q1] = qtParamsGausFit(X', d.fs, d.R, [], d.soi);
[g2, ~, ~, ~, q2] = qt_params_gaus_fit(X, d.fs, d.R, [], d.soi);
tc.verifyEqual({g1, q1}, {g2, q2});
[a1, b1] = QT_analysis_GaussianFit(X', d.fs);
[a2, b2] = qt_analysis_gaussian_fit(X, d.fs);
tc.verifyEqual({a1, b1}, {a2, b2});
[~, Q1] = ecgWavesSoI_k(d.x', d.R, 1);
[~, Q2] = ecg_waves_soi_k(d.x, d.R, true);
tc.verifyEqual(Q1, Q2);
tc.verifyEqual(qtIntGausFit_v1(d.x', d.fs, d.R), qt_int_gaus_fit(d.x, d.fs, 'fixed', d.R));
tc.verifyEqual(qtIntGausFit_v2(d.x', d.fs, d.R), qt_int_gaus_fit(d.x, d.fs, 'rr', d.R));
tc.verifyEqual(qtIntGausFit_v3(d.x', d.fs, d.R, 2, 2), qt_int_gaus_fit(d.x, d.fs, 'knots', d.R, 2, 2));
end

function test_ecg_waves_soi_k_uses_the_next_rr_for_s_and_t(tc)
% matlab_issues item 80: S offset and T onset/offset scale with the RR interval after the beat
rp = [201 601 1101 1451 1951 2301]'; t = 1 : 2600; ecg = zeros(1, 2600);
for r = rp'
    ecg = ecg + exp(-(t - r).^2/32) - 0.2*exp(-(t - r - 12).^2/32) ...
        + 0.3*exp(-(t - r - 120).^2/1250) + 0.1*exp(-(t - r + 80).^2/288);
end
[~, ~, ~, S, T] = ecg_waves_soi_k(ecg, rp, false);
rr_next = [diff(rp); median(diff(rp))];
tc.verifyEqual(S(:, 3) - S(:, 2), ceil(0.05 * rr_next));
tc.verifyEqual(T(:, 3) - T(:, 2), floor(0.25 * rr_next));
tc.verifyEqual(T(:, 2) - T(:, 1), floor(0.20 * rr_next));
end
