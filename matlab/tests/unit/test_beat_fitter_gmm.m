function tests = test_beat_fitter_gmm
% Gaussian-kernel ECG beat fitters: the fit core, the automatic fitters and the GUI
tests = functiontests(localfunctions);
end

function setupOnce(tc)
tc.TestData.p = [0.1 -0.15 1.0 -0.2 0.3, 0.2 0.05 0.04 0.05 0.4, -1.2 -0.15 0 0.15 1.5];
tc.TestData.ph = linspace(-pi, pi, 301); tc.TestData.ph(end) = [];
tc.TestData.x = ecg_gen_from_phase(tc.TestData.p, tc.TestData.ph);
tc.TestData.w = warning('off', 'all');
end

function teardownOnce(tc)
warning(tc.TestData.w);
close all force
end

function test_fit_recovers_the_synthesis(tc)
d = tc.TestData;
p0 = d.p + [0.05*ones(1, 5), 0.01*ones(1, 5), 0.05*ones(1, 5)];
[p, model, err, info] = ecg_beat_fitter_gmm(d.x, d.ph, p0);
tc.verifyEqual(p, d.p, 'AbsTol', 1e-6);
tc.verifyLessThan(err, 1e-8);
tc.verifyLessThan(info.iterations, 200);
tc.verifyEqual(model, d.x, 'AbsTol', 1e-8);
end

function test_fit_reports_the_jacobian_conditioning(tc)
d = tc.TestData;
[~, ~, ~, info] = ecg_beat_fitter_gmm(d.x, d.ph, d.p);
tc.verifyGreaterThan(info.jacobian_sv_ratio, 1e-6); tc.verifyLessThanOrEqual(info.jacobian_sv_ratio, 1);
% Two identical kernels: the Jacobian is rank-deficient
[~, ~, ~, info] = ecg_beat_fitter_gmm(d.x, d.ph, [0.5 0.5 0.05 0.05 0 0], struct('max_iter', 0));
tc.verifyLessThan(info.jacobian_sv_ratio, 1e-12);
end

function test_fit_respects_the_bounds(tc)
d = tc.TestData;
p = ecg_beat_fitter_gmm(d.x, d.ph, d.p, struct('lb', [-inf(1, 5), 0.06*ones(1, 5), -pi*ones(1, 5)]));
tc.verifyGreaterThanOrEqual(p(6 : 10), 0.06 - 1e-12);
end

function test_automatic_fitters(tc)
d = tc.TestData;
[~, idx] = arrayfun(@(c) min(abs(d.ph - c)), d.p(11 : 15));
[p, ~, err] = ecg_beat_fitter_gmm_optimize(d.x, idx, d.ph);
tc.verifyNumElements(p, 15); tc.verifyLessThan(err, 1);
[p, ~, err, approach] = ecg_beat_fitter_gmm_auto_segments(d.x, d.ph);
tc.verifyLessThan(err, 2); tc.verifyTrue(approach >= 1 && approach <= 6); tc.verifyEqual(mod(numel(p), 3), 0);
rng(1);
[~, ~, err, idx, method] = ecg_beat_fitter_gmm_auto(d.x, d.ph, 'min error', 5, 10, 2);
tc.verifyLessThan(err, 5); tc.verifyLessThan(method, 14); tc.verifyTrue(all(idx >= 1 & idx <= numel(d.x)));
rng(1); % unreachable target: the 'fixed number' search follows and the best fit is returned
[~, ~, err, ~, method] = ecg_beat_fitter_gmm_auto(d.x, d.ph, 'min error', 1e-12, 10, 1);
tc.verifyEqual(method, 14); tc.verifyTrue(isfinite(err));
end

function test_auto_significant_points_rule(tc)
% 2026 update: each significant point is kept once
% and the energy of a segment is counted from the last kept point; legacy =
% true (and the deprecated ECGBeatFitterAuto) keeps the rule of
% ECGBeatFitterAuto. stopth = Inf stops at the first candidate set: the
% returned indexes are the significant peaks (method 0). Same values in Python.
% The beat is the plain (unwrapped) sum of the kernels of d.p: the wrapped
% T-wave tail at the start of the beat (2.2e-4 of the T amplitude) would add
% a significant point at sample 37 and hide the legacy duplicate.
d = tc.TestData;
d.x = gaussian_mixture_model(struct('alpha', d.p(1:5), 'b', d.p(6:10), 'theta', d.p(11:15)), d.ph);
[~, ~, ~, idx_new, method] = ecg_beat_fitter_gmm_auto(d.x, d.ph, 'min error', inf, 10, 1);
tc.verifyEqual(method, 0);
tc.verifyEqual(idx_new, [94 143 151 158 223]); % no duplicate kernel
[~, ~, ~, idx_legacy] = ecg_beat_fitter_gmm_auto(d.x, d.ph, 'min error', inf, 10, 1, [], [], false, true);
tc.verifyEqual(idx_legacy, [94 94 143 151 158 223]); % legacy: the single sample 94 passed, stored twice
[~, ~, ~, idx_dep] = ECGBeatFitterAuto(d.x, d.ph, 'min error', inf, 10, 1);
tc.verifyEqual(idx_dep, idx_legacy);
% Constructed beat: peaks at 90 (wave), 130 and 170 (ripples), 297 (end of a
% slow ramp from sample 180, sharp fall) and 340 (ripple). With energyth =
% 0.09, 170 is skipped (segment 130:170 is weak) and 297 is kept (130:297
% holds the ramp). The segment of 340 is 297:340 (sharp fall and ripple,
% about 7% of the energy): not kept. The legacy segment starts at the skipped
% candidate 170 and counts the ramp again (170:340, about 79%): kept.
[x, ph] = ramp_beat();
[~, ~, ~, idx_new] = ecg_beat_fitter_gmm_auto(x, ph, 'min error', inf, 10, 1, 0.09);
tc.verifyEqual(idx_new, [90 130 297]);
[~, ~, ~, idx_legacy] = ecg_beat_fitter_gmm_auto(x, ph, 'min error', inf, 10, 1, 0.09, [], false, true);
tc.verifyEqual(idx_legacy, [90 130 297 340]);
end

function [x, ph] = ramp_beat()
n = 1 : 400;
ph = -pi + 2*pi*(n - 1)/400;
g = @(c, a, s) a*exp(-(n - c).^2/(2*s^2));
ramp = ((n >= 180) & (n <= 300)).*(n - 180)/120 + (n > 300).*exp(-(n - 300));
x = g(90, 1, 6) + g(130, 0.02, 5) + g(170, -0.02, 5) + ramp + g(340, 0.03, 5);
end

function test_auto_short_beat_skips_the_lowpass(tc)
% 45/N >= 0.5: the lowpass is skipped (N <= 45 raised an error, 45 < N <= 90 an aliased cut-off warning)
for n = [40 60]
    ph = -pi + 2*pi*(0 : n-1)/n;
    x = 1.2*exp(-(ph/0.1).^2/2) + 0.3*exp(-((ph - 1.5)/0.3).^2/2);
    rng(1);
    [~, model, err] = tc.verifyWarningFree(@() ecg_beat_fitter_gmm_auto(x, ph, 'min error', 5, 10, 1));
    tc.verifySize(model, [1 n]); tc.verifyTrue(isfinite(err));
end
end

function test_auto_segments_energy_threshold(tc)
% Two waves (QRS-like, T-like) plus deterministic ripple: noise segments between zero crossings
ph = -pi + 2*pi*(0 : 249)/250;
x = ecg_gen_from_phase([1.0 0.3 0.1 0.35 0.0 1.5], ph) + 0.02*sin(13*ph) + 0.01*cos(19*ph + 1);
[p, ~, err, approach] = ecg_beat_fitter_gmm_auto_segments(x, ph);
tc.verifyNumElements(p, 12); tc.verifyEqual(approach, 6);
% MATLAB-Python parity (the same values are checked in python/tests/unit/test_beat_fitter_gmm.py)
p_py = [0.9450244694720049, 0.020679689602636844, 0.28337824690276137, 0.04304972937730329, ...
    0.10427010159628765, -0.05849270854197594, 0.3624449175019894, 0.06579130323120143, ...
    0.0009408010012579703, 0.16082978468002937, 1.4942237119920034, 1.5799772795882898];
tc.verifyEqual(p, p_py, 'AbsTol', 1e-8);
tc.verifyEqual(err, 0.46402131883992564, 'AbsTol', 1e-8);
% The default is 0.002 (also when [] is passed)
tc.verifyEqual(ecg_beat_fitter_gmm_auto_segments(x, ph, 0.002), p);
tc.verifyEqual(ecg_beat_fitter_gmm_auto_segments(x, ph, []), p);
% The legacy threshold (0.0002) gives kernels to the noise segments; the smallest-error rules (15
% and 18 kernels) are singular and are skipped: the best non-singular rule is kept
[p11, ~, err11, approach] = ecg_beat_fitter_gmm_auto_segments(x, ph, 0.0002);
tc.verifyNumElements(p11, 33); tc.verifyEqual(approach, 4);
tc.verifyEqual(err11, 0.328174144245469, 'AbsTol', 1e-8);
% Without the rank check (rank_tol = 0): the legacy selection of the deprecated ECGBeatFitterAuto0
[p_legacy, ~, ~, approach] = ecg_beat_fitter_gmm_auto_segments(x, ph, 0.0002, 0);
% Which of the singular fits has the smallest error is decided by rounding (MATLAB: rule 6, 18
% kernels; Python: rule 5, 15 kernels)
tc.verifyTrue(ismember(numel(p_legacy), [45 54])); tc.verifyTrue(ismember(approach, [5 6]));
tc.verifyEqual(ECGBeatFitterAuto0(x, ph), p_legacy);
% rank_tol = 1 makes every fit singular: the smallest error is kept, with a warning
w = warning('on', 'ecg_beat_fitter_gmm_auto_segments:singular');
p_all = tc.verifyWarning(@() ecg_beat_fitter_gmm_auto_segments(x, ph, 0.002, 1), 'ecg_beat_fitter_gmm_auto_segments:singular');
warning(w);
tc.verifyEqual(p_all, ecg_beat_fitter_gmm_auto_segments(x, ph, 0.002, 0));
% A higher threshold keeps only the waves
tc.verifyLessThanOrEqual(numel(ecg_beat_fitter_gmm_auto_segments(x, ph, 0.05)), 12);
end

function test_auto_segments_rule6_two_kernels_on_a_skewed_segment(tc)
% Item 159: on an off-center segment, rule 6 places the quarter and half points only (as in the
% original ECGBeatFitterAuto0, whose three-quarter line wrote to the row of rule 5), so it differs
% from rule 5 (three kernels). Positive two-wave beat: one segment (samples 1 to 250), peak at
% sample 92, i.e. skewed. Rule 5 (three kernels) is singular; rule 6 (two kernels) fits the two
% waves; with the three-quarter kernel added to rule 6 (the earlier 2026 revision), rule 1 was kept.
ph = -pi + 2*pi*(0 : 249)/250;
x = ecg_gen_from_phase([0.59 0.92 0.13 0.38 -1.62 -0.86], ph);
sm = baseline_sliding_window(x, 5, 'mn');
w = 250;
[~, imax] = max(abs(sm));
tc.verifyTrue(all(sm > 0)); tc.verifyGreaterThan(abs(imax - w/2), floor(w/10));
[p, model, err, approach] = ecg_beat_fitter_gmm_auto_segments(x, ph);
tc.verifyEqual(approach, 6); tc.verifyNumElements(p, 6); tc.verifyLessThan(err, 1e-4);
% Faithful transcription of the original rule 6 on this segment: kernels at ceil(w/4), ceil(w/2)
idx = [ceil(w/4), ceil(w/2)];
[p6, model6, err6] = ecg_beat_fitter_gmm(sm, ph, [sm(idx), 0.01, 0.01, ph(idx)]);
tc.verifyEqual(p, p6); tc.verifyEqual(model, model6); tc.verifyEqual(err, err6);
% MATLAB-Python parity (the same values are checked in python/tests/unit/test_beat_fitter_gmm.py)
tc.verifyEqual(p, [0.5688092244468096, 0.9159979726563604, 0.13490354883176156, ...
    0.3816296024531419, -1.6199837287891588, -0.8599637727833451], 'AbsTol', 1e-8);
end

function test_gui_non_interactive_and_deprecated_name(tc)
d = tc.TestData;
[p, ~, err] = ecg_beat_fitter_gmm_gui(d.x, [], d.ph, '', 'test', struct('init_phases', d.p(11 : 15), 'interactive', false));
tc.verifyLessThan(err, 0.5); tc.verifyNumElements(p, 15);
[p2, ~, err2] = ecg_beat_fitter_gmm_gui(d.x, [], d.ph, '', 'test', struct('init_params', d.p, 'interactive', false, 'optimize', false));
tc.verifyEqual(p2, d.p); tc.verifyLessThan(err2, 1e-20);
p3 = ECGBeatFitter(d.x, [], d.ph, '', 'test', struct('init_params', d.p, 'interactive', false));
tc.verifyEqual(p3, d.p, 'AbsTol', 1e-6);
ecg_beat_fitter_gmm_gui(d.x, 0.01*ones(size(d.x)), d.ph, '', 'shown', struct('init_params', d.p, 'interactive', false, 'show', true));
tc.verifyNotEmpty(findall(0, 'Type', 'figure', 'Name', 'ECG beat fitter (sum of Gaussians)'));
close all force
end

function test_gui_extrema_initialization(tc)
d = tc.TestData;
[p, ~, err] = ecg_beat_fitter_gmm_gui(d.x, [], d.ph, '', 'test', struct('init_phases', 'extrema', 'interactive', false));
L = numel(p)/3;
tc.verifyGreaterThanOrEqual(L, 3); tc.verifyLessThanOrEqual(L, 8); tc.verifyLessThan(err, 5); % no kernel at the small P wave
tc.verifyLessThan(min(abs(p(2*L+1 : end) - d.p(13))), 0.05); % a kernel at the R wave
tc.verifyError(@() ecg_beat_fitter_gmm_gui(d.x, [], d.ph, '', 'test', struct('init_phases', 'bogus', 'interactive', false)), ?MException);
end

function test_gui_interactive_buttons(tc)
% A timer presses Optimize then Export while the GUI waits for the user
d = tc.TestData;
t = timer('StartDelay', 1, 'TimerFcn', @(~, ~) press({'Optimize', 'Export'}));
start(t);
[p, ~, err] = ecg_beat_fitter_gmm_gui(d.x, [], d.ph, 'OptimumParamsTest', 'test', struct('init_phases', d.p(11 : 15)));
delete(t);
tc.verifyNumElements(p, 15); tc.verifyLessThan(err, 0.5);
tc.verifyEqual(evalin('base', 'OptimumParamsTest'), p);
evalin('base', 'clear OptimumParamsTest ModelErrorPercentage');
t = timer('StartDelay', 1, 'TimerFcn', @(~, ~) press({'Cancel'}));
start(t);
p = ecg_beat_fitter_gmm_gui(d.x, [], d.ph, '', 'test', struct('init_phases', d.p(11 : 15)));
delete(t);
tc.verifyEmpty(p);
end

function press(labels)
fig = findall(0, 'Type', 'figure', 'Name', 'ECG beat fitter (sum of Gaussians)');
for i = 1 : numel(labels)
    b = findobj(fig(1), 'Style', 'pushbutton', 'String', labels{i});
    cb = get(b, 'Callback');
    cb(b, []);
end
end
