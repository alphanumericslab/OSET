function tests = test_bp_features
% Unit tests of bp_features (mirroring python/tests/unit/test_bp_features.py): the systolic, diastolic, mean and
% pulse pressures of a pressure waveform with known envelopes, a slow trend, the valid range, the beat values and
% indexes, vectors of any orientation, and input validation.
tests = functiontests(localfunctions);
end

function [t, fs] = time_base()
fs = 100;  % Hz
t = 0 : 1/fs : 120 - 1/fs;  % s
end

function test_constant_envelopes(tc)
% 100 +- 20 mmHg at 72 beats/min: SBP 120, DBP 80, MAP = 120/3 + 2*80/3, PP 40
[t, fs] = time_base();
f = bp_features(100 + 20*sin(2*pi*1.2*t), fs, 1.2);
mid = 2001 : 10000;  % away from the edges of the 0.05 Hz filter
names = {'sbp', 'dbp', 'map', 'pp', 'avg'};
for k = 1 : numel(names)
    tc.verifySize(f.(names{k}), size(t));
    tc.verifyTrue(all(isfinite(f.(names{k}))));
end
tc.verifyEqual(f.sbp(mid), 120*ones(1, 8000), 'AbsTol', 0.2);
tc.verifyEqual(f.dbp(mid), 80*ones(1, 8000), 'AbsTol', 0.2);
tc.verifyEqual(f.map(mid), 280/3*ones(1, 8000), 'AbsTol', 0.2);
tc.verifyEqual(f.pp(mid), 40*ones(1, 8000), 'AbsTol', 0.3);
tc.verifyEqual(f.avg(mid), 100*ones(1, 8000), 'AbsTol', 0.2);
% one peak and one trough per beat, at the extrema of the sinusoid
tc.verifyLessThan(max(abs(diff(f.sbp_indexes)/fs - 1/1.2)), 0.011);
tc.verifyLessThan(max(abs(f.sbp_beats - 120)), 0.05);
tc.verifyLessThan(max(abs(f.dbp_beats - 80)), 0.05);
tc.verifyLessThanOrEqual(abs(numel(f.sbp_indexes) - 144), 1);
tc.verifyLessThanOrEqual(abs(numel(f.dbp_indexes) - 144), 1);
tc.verifyTrue(min(f.sbp_indexes) > 1 && max(f.sbp_indexes) < numel(t));
tc.verifySize(f.sbp_indexes, [1 numel(f.sbp_indexes)]);
end

function test_follows_a_slow_trend_and_a_changing_pulse_pressure(tc)
% mean pressure 100 + 10 sin(2 pi 0.01 t), pulse amplitude 20 + 5 sin(2 pi 0.008 t) mmHg
[t, fs] = time_base();
m = 100 + 10*sin(2*pi*0.01*t);
amp = 20 + 5*sin(2*pi*0.008*t);
f = bp_features(m + amp.*sin(2*pi*1.2*t), fs, 1.2);
mid = 2501 : 9500;
tc.verifyLessThan(max(abs(f.sbp(mid) - m(mid) - amp(mid))), 1.0);
tc.verifyLessThan(max(abs(f.dbp(mid) - m(mid) + amp(mid))), 1.0);
tc.verifyLessThan(max(abs(f.pp(mid) - 2*amp(mid))), 1.0);
end

function test_valid_range_masks_the_series_only(tc)
[t, fs] = time_base();
bp = 100 + 20*sin(2*pi*1.2*t);
f = bp_features(bp, fs, 1.2);
g = bp_features(bp, fs, 1.2, [], [0 110]);
bad = bp > 110;
names = {'sbp', 'dbp', 'map', 'pp', 'avg'};
for k = 1 : numel(names)
    tc.verifyEqual(isnan(g.(names{k})), bad);
    tc.verifyEqual(g.(names{k})(~bad), f.(names{k})(~bad));
end
tc.verifyEqual(g.sbp_indexes, f.sbp_indexes);
tc.verifyEqual(g.sbp_beats, f.sbp_beats);
end

function test_orientation_and_noninteger_fs(tc)
[t, fs] = time_base();
bp = 100 + 20*sin(2*pi*1.2*t);
f = bp_features(bp, fs, 1.2);
g = bp_features(bp', fs, 1.2);
tc.verifySize(g.sbp, size(t));
tc.verifyEqual(g.sbp, f.sbp);
fs = 99.7;  % Hz
t = (0 : 11999)/fs;
g = bp_features(100 + 20*sin(2*pi*1.2*t), fs, 1.2);
tc.verifyEqual(g.sbp(2001 : 10000), 120*ones(1, 8000), 'AbsTol', 0.2);
end

function test_bad_inputs(tc)
[t, fs] = time_base();
bp = 100 + 20*sin(2*pi*1.2*t);
tc.verifyError(@() bp_features(ones(2, 100), fs, 1.2), 'bp_features:input');
x = bp; x(101) = NaN;
tc.verifyError(@() bp_features(x, fs, 1.2), 'bp_features:nan');
tc.verifyError(@() bp_features(bp, 0, 1.2), 'bp_features:fs');
tc.verifyError(@() bp_features(bp, fs, 50), 'bp_features:f_pulse');
tc.verifyError(@() bp_features(bp, fs, 1.2, 2.0), 'bp_features:f_trend');
tc.verifyError(@() bp_features(bp, fs, 1.2, 0.05, [110 90]), 'bp_features:valid_range');
tc.verifyError(@() bp_features(90*ones(1, 1000), fs, 1.2), 'bp_features:pulses');
end
