function tests = test_events
% Event stacking, SNR and averaging tools (1-based indexes)
tests = functiontests(localfunctions);
end

function test_event_stacker(tc)
x = 0 : 19;
[st, nz] = event_stacker(x, [1 11 20], 5);
tc.verifyEqual(st(2, :), [8 9 10 11 12]);
tc.verifyEqual(st(1, :), [0 0 0 1 2]);
tc.verifyEqual(nz, [3 5 3]);
st = event_stacker(x, 11, [1 3]);
tc.verifyEqual(st, [9 10 11 12 13]);
tc.verifyTrue(issues_warning(@() event_stacker(x, 11, 4)));
tc.verifyError(@() event_stacker(ones(2, 5), 1, 3), ?MException);
end

function test_robust_weighted_average(tc)
rng(0);
beat = sin(linspace(0, pi, 50));
x = beat + 0.05 * randn(30, 50);
x(4, :) = x(4, :) + 2 * randn(1, 50);
[mn, ~, ~, ~, ~, ~, idx] = robust_weighted_average(x);
tc.verifyLessThan(std(mn - beat), 0.03); tc.verifyNotEqual(idx, 4);
[~, vr, ~, ~, ~, ~, idx1] = robust_weighted_average(beat);
tc.verifyEqual(idx1, 1); tc.verifyEqual(vr, zeros(size(beat)));
% item 109: beats with zero residual variance (identical, exactly representable) gave NaN weights
b = [1 2 3 4];
[mn, ~, md] = robust_weighted_average(repmat(b, 3, 1));
tc.verifyEqual(mn, b); tc.verifyEqual(md, b);
[~, ~, md] = robust_weighted_average([b; b; b + [0 1 0 2]]); % two beats equal to the median
tc.verifyEqual(md, b, 'AbsTol', 1e-12);
[mn, ~, md] = robust_weighted_average(zeros(3, 4));
tc.verifyEqual(mn, zeros(1, 4)); tc.verifyEqual(md, zeros(1, 4));
end

function test_robust_weighted_average_omitnan(tc)
% nan_flag = 'omitnan' (from Sajjad Karimi's staging version): NaN samples are missing data
rng(2);
beat = sin(linspace(0, pi, 30));
x = beat + 0.05 * randn(6, 30);
% Without NaN, both settings agree
out1 = cell(1, 7); out2 = cell(1, 7);
[out1{:}] = robust_weighted_average(x);
[out2{:}] = robust_weighted_average(x, 'omitnan');
for k = 1 : 6
    tc.verifyEqual(out2{k}, out1{k}, 'AbsTol', 1e-12);
end
tc.verifyEqual(out2{7}, out1{7});
% Partial NaN rows: the weights are renormalised over the available ensembles
xn = x; xn(2, 1:5) = NaN; xn(4, 20) = NaN; xn(:, 30) = NaN;
[mn, vr_mn, md] = robust_weighted_average(xn, 'omitnan');
tc.verifyTrue(all(isfinite(mn(1:29)))); tc.verifyTrue(all(isfinite(md(1:29))));
tc.verifyTrue(isnan(mn(30)) && isnan(md(30)) && isnan(vr_mn(30)));
tc.verifyLessThan(max(abs(mn(1:29) - beat(1:29))), 0.1);
% The staging version returned zeros when one ensemble was all NaN; it is now excluded
xa = x; xa(3, :) = NaN;
[mn, ~, md, ~, ~, ~, idx] = robust_weighted_average(xa, 'omitnan');
[mn_ref, ~, md_ref, ~, ~, ~, idx_ref] = robust_weighted_average(x([1 2 4 5 6], :));
tc.verifyEqual(mn, mn_ref, 'AbsTol', 1e-12); tc.verifyEqual(md, md_ref, 'AbsTol', 1e-12);
tc.verifyEqual(idx, idx_ref + (idx_ref >= 3));
% Default unchanged: a NaN propagates
tc.verifyTrue(all(isnan(robust_weighted_average(xn))));
tc.verifyError(@() robust_weighted_average(x, 'skipnan'), 'robust_weighted_average:nanFlag');
end

function test_robust_weighted_average_no_ensemble(tc)
% matlab_issues item 187: N = 0 gives empty outputs (best_beat_index was 1), as in Python
out = cell(1, 7);
[out{:}] = robust_weighted_average(zeros(0, 7));
for k = 1 : 6
    tc.verifySize(out{k}, [0 7]);
end
tc.verifyEmpty(out{7});
[snr_md, snr_mn, mean_beat, median_beat, stacked] = event_snr(ones(1, 200), [], 11);
tc.verifyEmpty(snr_md); tc.verifyEmpty(snr_mn);
tc.verifySize(stacked, [0 11]); tc.verifySize(mean_beat, [0 11]); tc.verifySize(median_beat, [0 11]);
end

function test_events_snr(tc)
rng(1);
peaks = 51 : 100 : 950;
x = zeros(1, 1000);
for p = peaks, x(p-10 : p+10) = x(p-10 : p+10) + hanning(21)'; end
x = x + 0.01 * randn(1, 1000);
[snr_md, snr_mn] = event_snr(x, peaks, 41);
tc.verifySize(snr_md, [1 numel(peaks)]); tc.verifyTrue(all(snr_mn > 20));
tc.verifySize(event_snr(x, peaks, 41, 3), [1 numel(peaks)]);
end
