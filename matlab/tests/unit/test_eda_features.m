function tests = test_eda_features
% Unit tests of eda_features (mirroring python/tests/unit/test_eda_features.py): the rise and recovery segments of
% responses of known amplitude and duration, the feature time series, an unfinished segment, a record without
% response, vectors of any orientation, and input validation.
tests = functiontests(localfunctions);
end

function [t, fs] = time_base()
fs = 50;  % Hz
t = 0 : 1/fs : 100 - 1/fs;  % s
end

function eda = responses(t)
% Tonic level of 5 uS with a response every 10 s: 2 s rise and 8 s recovery
eda = 5 + interp1([0 2 10], [0 1 0], mod(t, 10));
end

function test_known_segments(tc)
[t, fs] = time_base();
f = eda_features(responses(t), fs, 5);
rise = f.rise_segments; fall = f.fall_segments;
% ten peaks; the troughs at the first sample and after the last peak are not turning points inside the record
tc.verifyEqual([numel(f.peak_indexes), numel(f.nadir_indexes)], [10 9]);
tc.verifyEqual([numel(rise.onset), numel(fall.onset)], [9 9]);
tc.verifyEqual(rise.width, 2*ones(1, 9), 'AbsTol', 0.1);
tc.verifyEqual(fall.width, 8*ones(1, 9), 'AbsTol', 0.1);
tc.verifyEqual(rise.amp, ones(1, 9), 'AbsTol', 0.03);
tc.verifyEqual(fall.amp, ones(1, 9), 'AbsTol', 0.03);
% a linear segment: mean = median = the level at its middle
tc.verifyEqual(rise.avg, 5.5*ones(1, 9), 'AbsTol', 0.03);
tc.verifyEqual(fall.median, 5.5*ones(1, 9), 'AbsTol', 0.03);
% the segments run from a trough to the next peak, and from a peak to the next trough
tc.verifyEqual(rise.onset, f.nadir_indexes);
tc.verifyEqual(rise.offset, f.peak_indexes(2 : end));
tc.verifyEqual(fall.onset, f.peak_indexes(1 : end - 1));
tc.verifyEqual(fall.offset, f.nadir_indexes);
tc.verifyEqual((f.peak_indexes - 1)/fs, 2 + 10*(0 : 9), 'AbsTol', 0.1);
end

function test_feature_series(tc)
[t, fs] = time_base();
f = eda_features(responses(t), fs, 5);
kinds = {'rise', 'fall'}; keys = {'amp', 'width', 'avg', 'median'};
for m = 1 : 2
    for k = 1 : 4
        v = f.([kinds{m} '_' keys{k}]);
        tc.verifySize(v, size(t));
        tc.verifyTrue(all(isfinite(v)));
    end
end
% inside a segment, away from its ends, the series is the value of the segment
tc.verifyEqual(f.rise_width(31*fs + 1), 2, 'AbsTol', 0.1);  % rise from 30 to 32 s
tc.verifyEqual(f.fall_width(36*fs + 1), 8, 'AbsTol', 0.1);  % recovery from 32 to 40 s
tc.verifyEqual(f.rise_amp(31*fs + 1), 1, 'AbsTol', 0.05);
% held at the ends of the record
tc.verifyEqual(f.fall_width(1), 8, 'AbsTol', 0.1);
tc.verifyEqual(f.rise_width(end), 2, 'AbsTol', 0.1);
end

function test_amplitudes_and_unfinished_segment(tc)
% responses of increasing amplitude; the record ends in the middle of the last rise, which is not measured
fs = 50;
t = 0 : 1/fs : 51 - 1/fs;
eda = 5 + (1 + floor(t/10)).*interp1([0 2 10], [0 1 0], mod(t, 10));
f = eda_features(eda, fs, 5);
tc.verifyEqual(f.rise_segments.amp, [2 3 4 5], 'AbsTol', 0.15);
tc.verifyLessThan(max(f.rise_segments.offset), 43*fs + 1);
end

function test_no_response(tc)
[t, fs] = time_base();
f = eda_features(5 + 0.01*t, fs, 5);  % a drift without a turning point
tc.verifyEmpty(f.peak_indexes); tc.verifyEmpty(f.nadir_indexes);
tc.verifyEmpty(f.rise_segments.amp); tc.verifyEmpty(f.fall_segments.onset);
kinds = {'rise', 'fall'}; keys = {'amp', 'width', 'avg', 'median'};
for m = 1 : 2
    for k = 1 : 4
        v = f.([kinds{m} '_' keys{k}]);
        tc.verifySize(v, size(t));
        tc.verifyTrue(all(isnan(v)));
    end
end
tc.verifyEqual(f.eda_lp(501 : end - 500), 5 + 0.01*t(501 : end - 500), 'AbsTol', 1e-3);
end

function test_orientation(tc)
[t, fs] = time_base();
f = eda_features(responses(t), fs, 5);
g = eda_features(responses(t)', fs, 5);
tc.verifySize(g.eda_lp, size(t));
tc.verifyEqual(g.rise_amp, f.rise_amp);
end

function test_bad_inputs(tc)
[t, fs] = time_base();
eda = responses(t);
tc.verifyError(@() eda_features(ones(2, 100), fs, 5), 'eda_features:input');
x = eda; x(51) = NaN;
tc.verifyError(@() eda_features(x, fs, 5), 'eda_features:nan');
tc.verifyError(@() eda_features(eda, -1, 5), 'eda_features:fs');
tc.verifyError(@() eda_features(eda, fs, 25), 'eda_features:f_smooth');
tc.verifyError(@() eda_features(eda, fs, 5, 0), 'eda_features:f_peaks');
end
