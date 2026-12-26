function tests = test_uterine_activity_rms_unit
% Smoke tests of uterine_activity_rms (under development): run from this folder, after setup_oset('nosave'),
% with results = runtests('test_uterine_activity_rms_unit')
tests = functiontests(localfunctions);
end

function [x, t, contraction] = recording(fs, dur_s)
% Four channels of noise whose power follows two contractions, with strong 50 Hz interference
t = 0 : 1/fs : dur_s - 1/fs;
contraction = exp(-(t - 200).^2/(2*25^2)) + exp(-(t - 450).^2/(2*25^2));
rng(1);
x = (0.3 + contraction).*(sqrt(12)*(rand(4, numel(t)) - 0.5)) + 5*sin(2*pi*50*t);
end

function test_follows_the_power_of_the_channels(tc)
[x, t, contraction] = recording(250, 600);
[ua, rms, explained, time] = uterine_activity_rms(x, 250, 50);
tc.verifySize(ua, [1 3000]);
tc.verifySize(rms, [4 3000]);
tc.verifyEqual(time, (0 : 2999)/5, 'AbsTol', 1e-12);
tc.verifyLessThan(abs(mean(ua)), 1e-9);
r = corrcoef(ua, interp1(t, contraction, time));
tc.verifyGreaterThan(r(1, 2), 0.95);
tc.verifyGreaterThan(explained, 0.8);
end

function test_any_ratio_of_the_sampling_frequencies_and_no_notch(tc)
[x, t] = recording(256, 300);
[ua, rms, ~, time] = uterine_activity_rms(x - 5*sin(2*pi*50*t), 256, [], [], [], [], 3);
tc.verifyEqual(time(2), 85/256, 'AbsTol', 1e-12);  % nearest input sample to 1/3 s
tc.verifyEqual(numel(ua), numel(time));
tc.verifyEqual(size(rms, 2), numel(time));
end

function test_bad_inputs(tc)
x = recording(250, 60);
tc.verifyError(@() uterine_activity_rms(x(1, :), 250, 50), 'uterine_activity_rms:input');
tc.verifyError(@() uterine_activity_rms(x, 100, 50), 'uterine_activity_rms:band');
x(2, 5) = NaN;
tc.verifyError(@() uterine_activity_rms(x, 250, 50), 'uterine_activity_rms:nan');
end
