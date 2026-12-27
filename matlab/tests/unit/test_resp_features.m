function tests = test_resp_features
% Unit tests of resp_features (mirroring python/tests/unit/test_resp_features.py): the respiratory rate and the
% breaths of a signal with a known rate, a drift and a spike, a changing rate, a pause, vectors of any
% orientation, the default smoothing at low sampling rates (the 10 Hz of resp_est_ecg), and input validation.
tests = functiontests(localfunctions);
end

function [t, fs] = time_base()
fs = 100;  % Hz
t = 0 : 1/fs : 120 - 1/fs;  % s
end

function test_known_rate_with_drift_and_spike(tc)
% 18 breaths/min on a drift of 0.02 units/s, with one spike of 10 units
[t, fs] = time_base();
x = sin(2*pi*0.3*t) + 0.02*t;
x(3001) = x(3001) + 10;
f = resp_features(x, fs, 1);
tc.verifyEqual(f.rate(2 : end - 1), 18*ones(1, numel(f.rate) - 2), 'AbsTol', 0.3);
tc.verifyLessThanOrEqual(abs(numel(f.breath_indexes) - 36), 1);
tc.verifyEqual(numel(f.period), numel(f.breath_indexes));
tc.verifyEqual(numel(f.rate), numel(f.breath_indexes));
tc.verifyEqual(f.period(1), f.period(2));
tc.verifyEqual(f.period.*f.rate, 60*ones(size(f.rate)), 'AbsTol', 1e-9);
% the breaths are at the maxima of the sinusoid: t = (0.25 + k)/0.3 s
tb = (f.breath_indexes - 1)/fs;
k = round(tb*0.3 - 0.25);
tc.verifyLessThan(max(abs(tb(2 : end - 1) - (0.25 + k(2 : end - 1))/0.3)), 0.1);
% the spike is replaced by its neighbors, the other samples are unchanged
tc.verifyLessThan(abs(f.refined(3001) - x(3000)), 0.1);
tc.verifyEqual(f.refined([1 : 3000, 3002 : end]), x([1 : 3000, 3002 : end]));
names = {'refined', 'smoothed', 'detrended', 'normalized'};
for m = 1 : 4
    tc.verifySize(f.(names{m}), size(t));
end
tc.verifyLessThan(abs(mean(f.normalized)), 1e-12);
tc.verifyEqual(std(f.normalized, 1), 1, 'AbsTol', 1e-12);
p = polyfit(t, f.detrended, 1);
tc.verifyLessThan(abs(p(1)), 1e-3);  % the drift is removed
end

function test_changing_rate_is_followed(tc)
% 12 breaths/min in the first minute and 24 in the second
[t, fs] = time_base();
phase = 2*pi*(0.2*t.*(t < 60) + (12 + 0.4*(t - 60)).*(t >= 60));
f = resp_features(sin(phase), fs, 1, 0.3);
tb = (f.breath_indexes - 1)/fs;
tc.verifyEqual(median(f.rate(tb > 10 & tb < 55)), 12, 'AbsTol', 0.3);
tc.verifyEqual(median(f.rate(tb > 70 & tb < 115)), 24, 'AbsTol', 0.5);
end

function test_pause_has_no_breath(tc)
% no respiration between 50 and 80 s: only a ripple of 2 % of the breath amplitude
[t, fs] = time_base();
x = sin(2*pi*0.3*t);
pause = t >= 50 & t < 80;
x(pause) = 0.02*x(pause);
f = resp_features(x, fs, 1, [], [], [], [], [], [], 0.3);
tb = (f.breath_indexes - 1)/fs;
tc.verifyFalse(any(tb > 52 & tb < 78));
tc.verifyGreaterThan(max(f.period), 25);  % the pause is one long interval
% with the default (maxima above the mean), the ripple of the pause gives breaths
f = resp_features(x, fs, 1);
tb = (f.breath_indexes - 1)/fs;
tc.verifyTrue(any(tb > 52 & tb < 78));
end

function test_orientation_and_rounds(tc)
[t, fs] = time_base();
x = sin(2*pi*0.3*t);
f = resp_features(x, fs, 1);
g = resp_features(x', fs, 1);
tc.verifySize(g.normalized, size(t));
tc.verifyEqual(g.breath_indexes, f.breath_indexes);
for rounds = [1 3]
    g = resp_features(x, fs, 1, [], [], [], [], [], rounds);
    tc.verifyEqual(median(g.rate), 18, 'AbsTol', 0.3);
end
end

function test_default_smoothing_follows_the_sampling_rate(tc)
% the smaller of 5 and 0.4 fs: the default output of resp_est_ecg (10 Hz) needs no other setting
peaks = 51 : 100 : 12000;
ecg = zeros(1, 12000);
ecg(peaks) = 1 + 0.2*sin(2*pi*0.25*(peaks - 1)/100);
resp = resp_est_ecg(ecg, 100, peaks);
f = resp_features(resp, 10, 3);
tc.verifyEqual(median(f.rate), 15, 'AbsTol', 0.3);
g = resp_features(resp, 10, 3, [], [], 4);
tc.verifyEqual(f.smoothed, g.smoothed);
t = time_base();
x = sin(2*pi*0.3*t);
for fs = [12.5 100]
    f = resp_features(x, fs, 1);
    g = resp_features(x, fs, 1, [], [], 5);
    tc.verifyEqual(f.smoothed, g.smoothed);
end
tc.verifyError(@() resp_features(resp, 10, 3, [], [], 5), 'resp_features:frequencies');
end

function test_bad_inputs(tc)
[t, fs] = time_base();
x = sin(2*pi*0.3*t);
tc.verifyError(@() resp_features(ones(2, 100), fs, 1), 'resp_features:input');
y = x; y(101) = NaN;
tc.verifyError(@() resp_features(y, fs, 1), 'resp_features:nan');
tc.verifyError(@() resp_features(x, Inf, 1), 'resp_features:fs');
tc.verifyError(@() resp_features(x, fs, 1, 0.25, 0.3), 'resp_features:frequencies');
tc.verifyError(@() resp_features(x, fs, 1, [], [], [], [], [], 0), 'resp_features:num_rounds');
tc.verifyError(@() resp_features(ones(1, 1000), fs, 1), 'resp_features:constant');
end
