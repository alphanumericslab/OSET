function tests = test_ecg_beats_and_peaks_multilead
% Multilead beat averaging, beat clustering and selection, wave synchrony, and the
% multilead R-peak refinement, gap search and low-energy rejection (ecg-diagnosis ports)
tests = functiontests(localfunctions);
end

function [x, peaks, kinds] = synth(fs, dur, seed, pvc_every)
% 3-lead ECG-like signal: P-QRS-T beats every 0.8 s, every pvc_every-th beat a wide beat
rng(seed);
n = round(dur * fs); t = (0 : n - 1) / fs;
g = @(c, w) exp(-0.5 * ((t - c) / w).^2);
amp = [0.15 -0.1 1.0 -0.25 0.3; 0.1 -0.05 0.7 -0.3 0.2; 0.12 -0.15 1.2 -0.1 0.35];
pg = [-0.4 1.2 -0.6];
x = zeros(3, n); peaks = []; kinds = [];
tt = 0.4; i = 0;
while tt < dur - 0.6
    i = i + 1;
    pvc = pvc_every > 0 && mod(i, pvc_every) == 0;
    for c = 1 : 3
        if pvc
            x(c, :) = x(c, :) + pg(c) * (g(tt, 0.035) - 0.3 * g(tt + 0.25, 0.07));
        else
            x(c, :) = x(c, :) + amp(c, 1) * g(tt - 0.16, 0.02) + amp(c, 2) * g(tt - 0.02, 0.008) + ...
                amp(c, 3) * g(tt, 0.01) + amp(c, 4) * g(tt + 0.025, 0.008) + amp(c, 5) * g(tt + 0.25, 0.04);
        end
    end
    peaks(end + 1) = round(tt * fs) + 1; %#ok<AGROW>
    kinds(end + 1) = pvc; %#ok<AGROW>
    tt = tt + 0.8;
end
x = x + 0.005 * randn(size(x));
end

function test_avg_beat_multilead_shapes_and_methods(tc)
fs = 500; [x, pk] = synth(fs, 10, 1, 0);
[avg, nb] = avg_beat_multilead(x, pk, 100, 150);
tc.verifySize(avg, [3 251]); tc.verifySize(nb, [1 251]);
tc.verifyEqual(nb, numel(pk) * ones(1, 251));
[~, k] = max(abs(avg(1, :))); tc.verifyEqual(k, 101); % alignment sample at pre + 1
for m = {'mean', 'robust_median', 'robust_mean', 'best_beat'}
    a2 = avg_beat_multilead(x, pk, 100, 150, method=m{1});
    tc.verifyLessThan(max(abs(a2(:) - avg(:))), 0.05);
end
% best beat is one recorded beat
bb = avg_beat_multilead(x, pk, 100, 150, method='best_beat');
d = arrayfun(@(p) max(abs(reshape(x(:, p - 100 : p + 150) - bb, 1, []))), pk);
tc.verifyEqual(min(d), 0);
% a beat at the record edge covers only its samples inside; min_beats masks the rest
[a3, nb3] = avg_beat_multilead(x, [3, pk], 100, 150, method='median', min_beats=numel(pk) + 1);
tc.verifyEqual(nb3(1 : 98), numel(pk) * ones(1, 98)); tc.verifyEqual(nb3(99 : end), (numel(pk) + 1) * ones(1, 153));
tc.verifyTrue(all(isnan(a3(:, 1 : 98)), 'all')); tc.verifyFalse(any(isnan(a3(:, 99 : end)), 'all'));
% vector input of either orientation is one channel; no beats gives NaN
tc.verifyEqual(avg_beat_multilead(x(1, :).', pk, 100, 150), avg(1, :));
[a0, n0] = avg_beat_multilead(x, [], 5, 5);
tc.verifyTrue(all(isnan(a0), 'all')); tc.verifySize(a0, [3 11]); tc.verifyEqual(n0, zeros(1, 11));
tc.verifyError(@() avg_beat_multilead(x, pk, 5, 5, method='mode'), 'avg_beat_multilead:method');
end

function test_avg_beat_trimmed_multilead_known_values(tc)
x = [1 0 0 0 2 0 0 0 9 0 0 0 4 0 0 0 100];
pk = [1 5 9 13 17];
% trim 0.25 of 5 beats cuts 1 value from each end: mean of 2, 4, 9
a = avg_beat_trimmed_multilead(x, pk, 0, 0);
tc.verifyEqual(a, 5);
tc.verifyEqual(avg_beat_trimmed_multilead(x, pk, 0, 0, trim=0), mean([1 2 9 4 100]));
tc.verifyEqual(avg_beat_trimmed_multilead(x, pk, 0, 0, trim=0.49), 4); % at least one value kept: the median
[a2, nb] = avg_beat_trimmed_multilead(x, pk, 1, 1, trim=0.25, min_beats=4);
tc.verifyEqual(nb, [4 5 4]); tc.verifySize(a2, [1 3]);
tc.verifyEqual(avg_beat_trimmed_multilead(x, pk, 1, 1, trim=0.25, min_beats=5), [NaN 5 NaN]);
tc.verifyError(@() avg_beat_trimmed_multilead(x, pk, 0, 0, trim=0.5), 'avg_beat_trimmed_multilead:trim');
end

function test_average_beats_nan_aware_per_lead(tc)
% NaN in one lead only: each lead is averaged over its own finite values, min_beats applies per lead, and n_beats
% is the minimum over the leads of the finite-beat count
x = [1 2 3 4 5 6 7 8 9 10 11 12; 10 20 30 40 50 60 70 80 90 100 110 120];
x(2, 5) = NaN; % lead 2, beat 2 at offset 0
pk = [2 5 8 11];
[a, nb] = avg_beat_multilead(x, pk, 1, 1, method='mean');
tc.verifyEqual(nb, [4 3 4]);
tc.verifyEqual(a(1, :), [mean([1 4 7 10]) mean([2 5 8 11]) mean([3 6 9 12])], 'AbsTol', 1e-12);
tc.verifyEqual(a(2, 2), mean([20 80 110]), 'AbsTol', 1e-12); % lead 2 leaves out its NaN, lead 1 does not
[a2, nb2] = avg_beat_multilead(x, pk, 1, 1, min_beats=4);
tc.verifyEqual(nb2, [4 3 4]);
tc.verifyEqual(a2(1, 2), median([2 5 8 11])); % lead 1 still has 4 beats at that sample
tc.verifyTrue(isnan(a2(2, 2))); tc.verifyFalse(any(isnan(a2(:, [1 3])), 'all'));
[t, nt] = avg_beat_trimmed_multilead(x, pk, 1, 1, trim=0.25);
tc.verifyEqual(nt, [4 3 4]);
tc.verifyEqual(t(1, 2), mean([5 8])); % 4 values: one cut from each end
tc.verifyEqual(t(2, 2), mean([20 80 110]), 'AbsTol', 1e-12); % 3 finite values in lead 2: floor(0.75) = 0 cut
t2 = avg_beat_trimmed_multilead(x, pk, 1, 1, min_beats=4);
tc.verifyTrue(isnan(t2(2, 2))); tc.verifyEqual(t2(1, 2), mean([5 8]));
end

function test_beat_clustering_finds_the_dominant_shape(tc)
fs = 500; [x, pk, kinds] = synth(fs, 14, 2, 4);
[labels, lags, corr] = beat_clustering_correlation(x, fs, pk);
tc.verifySize(labels, [1 numel(pk)]); tc.verifySize(lags, [1 numel(pk)]); tc.verifySize(corr, [1 numel(pk)]);
tc.verifyTrue(all(labels(kinds == 0) == 1)); % normal beats: the dominant cluster
tc.verifyTrue(all(labels(kinds == 1) == 2)); % wide beats: a second cluster
tc.verifyLessThanOrEqual(abs(lags), round(10 * fs / 1000));
tc.verifyGreaterThanOrEqual(corr, 0.9);
% a single lead, name-value options
lab1 = beat_clustering_correlation(x(1, :).', fs, pk, 'width_tol_ms', 20, 'tie_beats', 0);
tc.verifyTrue(all(lab1(kinds == 0) == 1)); tc.verifyTrue(all(lab1(kinds == 1) > 1));
[l0, g0, c0] = beat_clustering_correlation(x, fs, []);
tc.verifyEmpty(l0); tc.verifyEmpty(g0); tc.verifyEmpty(c0);
end

function test_beat_clustering_window_outside_record_and_order(tc)
fs = 500; [x, pk] = synth(fs, 6, 2, 0);
% a window wholly outside the record: no shape error; since 5.1.0 the beat is incomplete (no cluster: label 0,
% correlation NaN); with exclude_incomplete=false it is all NaN (a zero vector), a cluster of its own, as in 5.0.0
[labels, lags, corr, inc] = beat_clustering_correlation(x, fs, [pk, size(x, 2) + 200]);
tc.verifySize(labels, [1 numel(pk) + 1]);
tc.verifyTrue(all(labels(1 : end - 1) == 1)); tc.verifyEqual(labels(end), 0);
tc.verifyEqual(lags(end), 0); tc.verifyTrue(isnan(corr(end))); tc.verifyTrue(inc(end));
[labels, lags, corr] = beat_clustering_correlation(x, fs, [pk, size(x, 2) + 200], exclude_incomplete=false);
tc.verifyTrue(all(labels(1 : end - 1) == 1)); tc.verifyEqual(labels(end), 2);
tc.verifyEqual(lags(end), 0); tc.verifyEqual(corr(end), 1);
% peaks that are not increasing
tc.verifyError(@() beat_clustering_correlation(x, fs, fliplr(pk)), 'beat_clustering_correlation:peaks');
tc.verifyError(@() beat_clustering_correlation(x, fs, [pk(1), pk(1), pk(2)]), 'beat_clustering_correlation:peaks');
end

function test_beat_select_similar_rejects_disturbed_beats(tc)
fs = 500; [x, pk] = synth(fs, 12, 3, 0);
bad = [3 7];
for j = bad, x(:, pk(j) : pk(j) + 100) = x(:, pk(j) : pk(j) + 100) + 0.8; end
[keep, corr, rel] = beat_select_similar(x, [5, pk], -50, 200);
tc.verifySize(keep, [1 numel(pk) + 1]); tc.verifyClass(keep, 'logical');
tc.verifyTrue(isnan(corr(1)) && isnan(rel(1)) && ~keep(1)); % segment leaves the record
tc.verifyFalse(any(keep(bad + 1)));
tc.verifyEqual(sum(keep), numel(pk) - numel(bad));
% min_keep: the best-correlated beats are kept when too few pass
k2 = beat_select_similar(x, pk, -50, 200, min_corr=1.1, max_rel_rms=0.5, min_keep=4);
[~, o] = sort(-corr(2 : end)); tc.verifyEqual(find(k2), sort(o(1 : 4)));
% no beat inside: the first beats are kept
[k3, c3] = beat_select_similar(x, [1 2 3], -10, 10, min_keep=2);
tc.verifyEqual(k3, [true true false]); tc.verifyTrue(all(isnan(c3)));
tc.verifyEmpty(beat_select_similar(x, [], -10, 10));
end

function test_beat_select_fallback_is_stable(tc)
% identical beats: equal correlations, the min_keep fallback keeps the earliest ones
x = repmat(sin(linspace(0, 2 * pi, 50)), 2, 6);
[keep, corr] = beat_select_similar(x, [26 76 126 176 226 276], -10, 10, min_corr=1.5, min_keep=3);
tc.verifyEqual(corr, ones(1, 6), 'AbsTol', 1e-12);
tc.verifyEqual(keep, [true true true false false false]);
end

function test_wave_synchrony_index_locked_and_unlocked(tc)
fs = 500; [x, pk] = synth(fs, 12, 4, 0);
pre = 125; post = 225;
avg = avg_beat_multilead(x, pk, pre, post);
c = pre + 1;
[r, er, n] = wave_synchrony_index(x, pk, avg, c, c - 100, c - 50); % P wave: locked
tc.verifyGreaterThan(r, 0.95); tc.verifyGreaterThan(er, 0.9); tc.verifyEqual(n, numel(pk));
% beats realigned at random samples: the segment is not locked to them
rng(5); jitter = pk + randi([-150 150], size(pk));
avg2 = avg_beat_multilead(x, jitter, pre, post);
[r2, er2] = wave_synchrony_index(x, jitter, avg2, c, c - 100, c - 50);
tc.verifyLessThan(er2, er); tc.verifyLessThan(r2, r);
% no beat inside the record
[r3, er3, n3] = wave_synchrony_index(x, [1 2], avg, c, c - 100, c - 50);
tc.verifyTrue(isnan(r3) && isnan(er3)); tc.verifyEqual(n3, 0);
end

function test_peak_det_refine_multilead_moves_and_merges(tc)
fs = 500; [x, pk] = synth(fs, 10, 5, 0);
cand = pk + [20 -15 30 -25 10 0 -5 12 18 -30 7 9];
cand = cand(1 : numel(pk));
[r, e] = peak_det_refine_multilead(x, fs, [cand, pk(2) + 40, pk(4) + 1]);
tc.verifySize(e, [1 size(x, 2)]); tc.verifyEqual(e, sum(x.^2, 1));
tc.verifyEqual(numel(r), numel(pk)); % close candidates merged
tc.verifyLessThanOrEqual(abs(r - pk), 1);
tc.verifyTrue(all(diff(r) > 0));
% vector input; search window clipped at the record edges
r1 = peak_det_refine_multilead(x(3, :).', fs, [1, size(x, 2)], search_ms=20, refractory_ms=200);
tc.verifySize(r1, [1 2]);
tc.verifyEmpty(peak_det_refine_multilead(x, fs, []));
end

function test_peak_det_gap_search_restores_missed_beats(tc)
fs = 500; [x, pk] = synth(fs, 14, 6, 0);
drop = pk(setdiff(1 : numel(pk), [3 7]));
[p2, added] = peak_det_gap_search(x, fs, drop);
tc.verifySize(p2, [1 numel(pk)]); tc.verifySize(added, [1 2]);
tc.verifyLessThanOrEqual(abs(added - pk([3 7])), 3);
tc.verifyTrue(all(diff(p2) > 0));
% nothing to add in a complete series; too few peaks: returned as given (unique, sorted)
[p3, a3] = peak_det_gap_search(x, fs, pk);
tc.verifyEqual(p3, pk); tc.verifyEmpty(a3);
[p4, a4] = peak_det_gap_search(x, fs, [pk(5) pk(1)]);
tc.verifyEqual(p4, sort(pk([1 5]))); tc.verifyEmpty(a4);
% non-integer fs, a single lead and options
p5 = peak_det_gap_search(x(1, :), 500.5, drop, 'low_energy_frac', [], 'refractory_ms', 200);
tc.verifyEqual(numel(p5), numel(pk));
end

function test_peak_det_reject_low_energy_removes_t_waves(tc)
fs = 500; [x, pk] = synth(fs, 12, 7, 0);
twave = pk(1 : 3 : end) + round(0.25 * fs);
[kp, rm] = peak_det_reject_low_energy(x, fs, [pk, twave]);
tc.verifyEqual(kp, pk); tc.verifyEqual(rm, sort(twave));
[kp2, rm2] = peak_det_reject_low_energy(x(2, :).', fs, [twave, pk], 'broad_frac', [], 'half_ms', 30);
tc.verifyEqual(kp2, pk); tc.verifyEqual(rm2, sort(twave));
[kp3, rm3] = peak_det_reject_low_energy(x, fs, pk(1 : 2));
tc.verifyEqual(kp3, pk(1 : 2)); tc.verifyEmpty(rm3);
end
