function tests = test_review_fixes_sqi
% Regression tests of the trivial fixes of the review round in tools/sqi (2026): the flat-time window of
% sqi_ecg_12lead, the peak alignment of sqi_matched_filter_rr_regularity, and vectors of any orientation as one
% channel in sqi_stroke_count, sqi_beat_snr and sqi_flat_segments. Mirrors
% python/tests/unit/test_review_fixes_sqi.py.
tests = functiontests(localfunctions);
end

function test_ecg_12lead_flat_time_uses_flat_segments_window(tc)
% 300 ms at 1015 Hz is 304.5 samples: sqi_flat_segments uses 304 (half to even); the flat time used 305
fs = 1015;
t = (0 : 3039) / fs;
x = 1000 * sin(2*pi*7*t);
x(1 : 1300) = 0;
flat = sqi_flat_segments(detections_12lead_mains_notched(x, fs, [50 60], 30), fs, window_ms=300);
k = sum(flat(:));
tc.verifyEqual(k, 3);
% threshold between k*304/fs (flat time now) and k*305/fs (flat time before the fix)
q = sqi_ecg_12lead(x, fs, failed_delineation(x), {'II'}, partial_min_s=k * 304.5 / fs);
tc.verifyTrue(q.present);
tc.verifyEqual(q.partial, {false});
q = sqi_ecg_12lead(x, fs, failed_delineation(x), {'II'}, partial_min_s=k * 304 / fs);
tc.verifyEqual(q.partial, {true});
end

function test_matched_filter_rr_regularity_peaks_on_qrs(tc)
fs = 500;
n = 0 : 3999;
x = 0.01 * cos(2*pi*n/37);
centres = 200 : 400 : 3999;          % 0-based sample indexes, as in the Python test
for c = centres
    x = x + exp(-((n - c)/fs).^2 / 0.007^2);
end
[~, peaks, ch] = sqi_matched_filter_rr_regularity(x, 1.25, fs);
tc.verifyEqual(ch, 1);
tc.verifyEqual(find(peaks), centres + 1);
end

function test_column_vector_is_one_channel(tc)
fs = 250;
x = 500 * sin(2*pi*30*(0 : 999)/fs);
calls = {@(v) out2(@sqi_stroke_count, v, fs), ...
    @(v) out2(@(a, b) sqi_beat_snr(a, 101 : 200 : 901, b), v, fs), ...
    @(v) out2(@sqi_flat_segments, v, fs)};
for k = 1 : numel(calls)
    ref = calls{k}(x);
    tc.verifyEqual(calls{k}(x(:)), ref);
end
end

function c = out2(fn, v, fs)
% Both outputs of fn(v, fs), in a cell
[a, b] = fn(v, fs);
c = {a, b};
end

function d = failed_delineation(x)
% A one-lead delineation without R peaks (the layout of ecg_delineate_12lead's failure result)
d = struct('leads', {{'II'}}, 'ecg_filtered', x, 'r_peaks', zeros(1, 0), 'named_points', struct(), ...
    'info', struct(), 'dominant', false(1, 0), 'avg_beat', zeros(1, 0), 'beat_labels', zeros(1, 0), ...
    'beat_lags', zeros(1, 0), 'cluster_corr', zeros(1, 0));
end
