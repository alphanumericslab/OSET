function tests = test_qt_estimator
% Sum-of-Gaussians QT estimator on a synthetic ECG with a known QT interval
tests = functiontests(localfunctions);
end

function test_qt_matches_the_synthesis(tc)
fs = 500; nb = 25; rr = 0.8;
R = (0.5 + rr * (0 : nb - 1)) * fs + 1;
t = 1 : R(end) + fs;
rng(2); x = 0.005 * randn(size(t));
for k = R
    tau = (t - k) / fs;
    x = x + 1.2 * exp(-tau.^2 / (2*0.01^2)) - 0.25 * exp(-(tau + 0.03).^2 / (2*0.008^2)) ...
        + 0.3 * exp(-(tau - 0.25).^2 / (2*0.04^2));
end
f = qt_estimator_sum_of_gaussians(x, fs, struct('BayesianEstimation', false));
tc.verifyNumElements(f.R_peaks{1}, nb); tc.verifyFalse(isfield(f, 'QT_BYS'));
tc.verifyEqual(median(f.QT_ML{1}, 'omitnan'), 0.424, 'AbsTol', 0.005);
tc.verifyEqual(median(f.T_offsets_ML{1}, 'omitnan'), 0.37, 'AbsTol', 0.005);
end

function test_qt_params_gaus_fit_cl_t_wave(tc)
% One Gaussian per wave: the T wave (center 0.25 s, width 0.04 s) is bounded by
% center -/+ beta * width (beta = 3) and the QT interval is T offset - Q onset
fs = 500; nb = 25; rr = 0.8;
R = round((0.5 + rr * (0 : nb - 1)) * fs + 1);
t = 1 : R(end) + fs;
rng(2); x = 0.005 * randn(size(t));
for k = R
    tau = (t - k) / fs;
    x = x + 1.2 * exp(-tau.^2 / (2*0.01^2)) - 0.25 * exp(-(tau + 0.03).^2 / (2*0.008^2)) ...
        + 0.3 * exp(-(tau - 0.25).^2 / (2*0.04^2));
end
rp = zeros(size(x)); rp(R) = 1;
soi = struct('q', [-0.08 0], 't', [0.05 0.5]);
[G, ~, ~, wave, qt] = qt_params_gaus_fit_cl(x', fs, rp', [], soi);
tc.verifySize(G.t, [3 nb]); tc.verifySize(qt, [1 nb]);
tc.verifyEqual(median(wave.t(1, :)), 0.25 - 3 * 0.04, 'AbsTol', 0.005);
tc.verifyEqual(median(wave.t(2, :)), 0.25 + 3 * 0.04, 'AbsTol', 0.005);
tc.verifyEqual(qt, wave.t(2, :) - wave.q(1, :), 'AbsTol', 1e-12);
end

function test_widest_qt_cleans_both_estimates_and_plot(tc)
% widest_qt applies to QT_ML and QT_BYS (QT_BYS was not cleaned); the plot
% option tested a graphics handle (error)
fs = 500; nb = 12; rr = 0.8;
R = (0.5 + rr * (0 : nb - 1)) * fs + 1;
t = 1 : R(end) + fs;
rng(2); x = 0.005 * randn(size(t));
for k = R
    tau = (t - k) / fs;
    x = x + 1.2 * exp(-tau.^2 / (2*0.01^2)) - 0.25 * exp(-(tau + 0.03).^2 / (2*0.008^2)) ...
        + 0.3 * exp(-(tau - 0.25).^2 / (2*0.04^2));
end
f0 = qt_estimator_sum_of_gaussians(x, fs);
tc.verifyGreaterThan(sum(f0.QT_BYS{1} > 0.2), 0); % QT is about 0.42 s
f = qt_estimator_sum_of_gaussians(x, fs, struct('widest_qt', 0.2));
tc.verifyFalse(any(f.QT_ML{1} > 0.2)); tc.verifyFalse(any(f.QT_BYS{1} > 0.2));
tc.verifyEqual(isnan(f.QT_BYS{1}), isnan(f0.QT_BYS{1}) | f0.QT_BYS{1} > 0.2);
fv = get(0, 'DefaultFigureVisible'); set(0, 'DefaultFigureVisible', 'off');
c = onCleanup(@() set(0, 'DefaultFigureVisible', fv));
before = findall(0, 'Type', 'figure');
fp = qt_estimator_sum_of_gaussians(x, fs, struct('plot_results', true));
close(setdiff(findall(0, 'Type', 'figure'), before));
tc.verifyEqual(fp.QT_ML{1}, f0.QT_ML{1});
end

function test_shortest_qt_and_legacy(tc)
% Item 81: QT estimates below shortest_qt (default 0.2 s), including negative
% ones, are NaN in both estimates; legacy = true has no lower limit
fs = 500; nb = 12; rr = 0.8;
R = round((0.5 + rr * (0 : nb - 1)) * fs + 1);
t = 1 : R(end) + fs;
rng(2); x = 0.005 * randn(size(t));
for k = R
    tau = (t - k) / fs;
    x = x + 1.2 * exp(-tau.^2 / (2*0.01^2)) - 0.25 * exp(-(tau + 0.03).^2 / (2*0.008^2)) ...
        + 0.3 * exp(-(tau - 0.25).^2 / (2*0.04^2));
end
f0 = qt_estimator_sum_of_gaussians(x, fs);
f = qt_estimator_sum_of_gaussians(x, fs, struct('shortest_qt', 0.5));
for k = {'QT_ML', 'QT_BYS'}
    tc.verifyFalse(any(f.(k{1}){1} < 0.5));
    tc.verifyEqual(isnan(f.(k{1}){1}), isnan(f0.(k{1}){1}) | f0.(k{1}){1} < 0.5);
end
fl = qt_estimator_sum_of_gaussians(x, fs, struct('shortest_qt', 0.5, 'legacy', true));
tc.verifyGreaterThan(sum(fl.QT_ML{1} < 0.5), 0); % QT is about 0.42 s
f_inf = qt_estimator_sum_of_gaussians(x, fs, struct('shortest_qt', -inf));
tc.verifyEqual(fl.QT_BYS{1}, f_inf.QT_BYS{1});
end
