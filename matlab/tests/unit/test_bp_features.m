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

function test_samples_outside_the_valid_range_are_not_used(tc)
% a flush (300 mmHg) or a disconnection (0 mmHg), one sample to 20 s long, at several phases of the beat
[t, fs] = time_base();
names = {'sbp', 'dbp', 'map', 'pp', 'avg'};
for phase = [0 0.8 1.6 4.5]
    bp = 100 + 20*sin(2*pi*t + phase);
    clean = bp_features(bp, fs, 1);
    for artifact = [1 500 2000; 300 300 0]  % samples; mmHg
        n = artifact(1);
        bad = false(size(t));
        bad(6001 - floor(n/2) + (0 : n - 1)) = true;
        x = bp; x(bad) = artifact(2);
        f = bp_features(x, fs, 1, [], [30 200]);
        for k = 1 : numel(names)
            tc.verifyEqual(isnan(f.(names{k})), bad);
        end
        tc.verifyLessThan(max(abs(f.sbp(~bad) - clean.sbp(~bad))), 0.2);
        tc.verifyLessThan(max(abs(f.dbp(~bad) - clean.dbp(~bad))), 0.2);
        % the beats are those of the clean waveform (the sampled extrema are nearly flat: within one sample),
        % without those cut by the gap
        for name = {'sbp', 'dbp'}
            idx = f.([name{1} '_indexes']);
            idx0 = clean.([name{1} '_indexes']);
            tc.verifyLessThanOrEqual(max(min(abs(idx' - idx0), [], 2)), 1);  % sample
            tc.verifyLessThanOrEqual(numel(idx0) - numel(idx), n/fs + 1);
            tc.verifyEqual(f.([name{1} '_beats']), bp(idx));
        end
    end
end
end

function test_valid_range_at_the_ends_and_without_effect(tc)
[t, fs] = time_base();
bp = 100 + 20*sin(2*pi*1.2*t);
% a range that contains every sample changes nothing
tc.verifyEqual(bp_features(bp, fs, 1.2, [], [0 200]), bp_features(bp, fs, 1.2));
% gaps at the two ends of the record
x = bp; x(1 : 500) = 300; x(end - 299 : end) = 0;
f = bp_features(x, fs, 1.2, [], [30 200]);
tc.verifyTrue(min(f.sbp_indexes) > 501 && max(f.sbp_indexes) < numel(t) - 300);
tc.verifyLessThan(max(abs(f.sbp_beats - 120)), 0.05);
tc.verifyLessThan(max(abs(f.dbp_beats - 80)), 0.05);
tc.verifyEqual(f.sbp(2501 : 9500), 120*ones(1, 7000), 'AbsTol', 0.2);
% no beat within the range: all the systolic peaks, or all the samples, are outside
tc.verifyError(@() bp_features(bp, fs, 1.2, [], [0 110]), 'bp_features:pulses');
tc.verifyError(@() bp_features(bp, fs, 1.2, [], [200 300]), 'bp_features:pulses');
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
