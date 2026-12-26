function tests = test_v510_ecg_peaks_pacing
% Regression tests of the v5.1.0 fixes in tools/ecg/peak_detection and tools/ecg/pacing: a flat record, segment or
% channel in peak_det_likelihood and peak_det_likelihood_long_recs; parameters given empty in peak_det_likelihood;
% fewer than two beats in the matched-filter detectors (peak_det_matched_filter_pwr_env,
% peak_det_matched_filter_segment, peak_det_two_stage_matched_filter); no candidate peak in
% peak_det_amp_threshold; the half window of peak_det_simple for rates of the form 1/w; the optional QRS offsets
% of pace_spike_classify. Mirrors python/tests/unit/test_v510_ecg_peaks_pacing.py (samples 1-based here).
tests = functiontests(localfunctions);
end

function x = ecg(n, positions)
% Gaussian R waves (1000 uV, sigma 5 samples) at the 0-based positions, plus a small deterministic ripple
k = 0 : n - 1;
x = 5 * sin(k / 7) + 3 * cos(1.3 * k);
for p = positions
    x = x + 1000 * exp(-0.5 * ((k - p) / 5) .^ 2);
end
end

function [x, tm] = one_beat()
% 0.6 s at 500 Hz with one Gaussian beat (sigma 10 ms) at 0.3 s, and the beat template over +/- 25 samples
k = 0 : 299;
x = exp(-0.5 * ((k - 150) / 5) .^ 2);
tm = x(126 : 176);
end

% ---- peak_det_likelihood, peak_det_likelihood_long_recs (04-01)

function test_likelihood_flat_record_has_no_peaks(tc)
for value = [0 5]
    [peaks, idx, cons, lik] = peak_det_likelihood(value * ones(1, 5000), 500);
    tc.verifySize(peaks, [1 5000]); tc.verifyFalse(any(peaks));
    tc.verifySize(idx, [1 0]); tc.verifySize(cons, [1 0]);
    tc.verifySize(lik, [1 5000]); tc.verifyFalse(any(lik));
end
[peaks, idx, cons, lik] = peak_det_likelihood(zeros(2, 3000), 500); % two flat channels
tc.verifySize(peaks, [1 3000]); tc.verifyEmpty(idx); tc.verifyEmpty(cons); tc.verifySize(lik, [1 3000]);
end

function test_likelihood_flat_channel_beside_an_ecg_channel(tc)
pos = 300 : 400 : 4799;
x = ecg(5000, pos);
[~, ~, ref] = peak_det_likelihood(x, 500);
tc.verifyEqual(ref, pos + 1);
[~, ~, cons, lik] = peak_det_likelihood([x; zeros(1, 5000)], 500);
tc.verifyTrue(all(isfinite(lik)));
tc.verifyEqual(cons, pos + 1);
end

function test_likelihood_long_recs_flat_segment(tc)
pos = 300 : 400 : 14799;
x = ecg(15000, pos);
[~, ~, ref] = evalc_long(x, 0);
tc.verifyEqual(ref, pos + 1);
y = x; y(5001 : 10000) = 0; % the second of three 10 s segments
for pad = [0 1]
    [peaks, idx, cons, lik] = evalc_long(y, pad);
    tc.verifySize(peaks, [1 15000]); tc.verifySize(lik, [1 15000]); tc.verifyTrue(all(isfinite(lik)));
    tc.verifyEqual(cons, pos(pos < 5000 | pos >= 10000) + 1);
    tc.verifyFalse(any(idx > 5000 & idx <= 10000));
end
end

function [peaks, idx, cons, lik] = evalc_long(x, pad)
[~, peaks, idx, cons, lik] = evalc('peak_det_likelihood_long_recs(x, 500, 10, pad)'); % no display
end

% ---- peak_det_likelihood (04-05)

function test_likelihood_parameter_given_empty_takes_its_default(tc)
x = ecg(5000, 300 : 400 : 4799);
[p0, i0, c0, l0] = peak_det_likelihood(x, 500);
names = {'PEAK_SIGN', 'envelope_to_peak_search_wlen', 'weight_OMIT_LOW_AMP_PEAKS_PRCTL_FRAC', ...
    'weight_OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC', 'weight_OMIT_LOW_SNR_BEATS'};
for k = 1 : numel(names)
    [p, i, c, l] = peak_det_likelihood(x, 500, struct(names{k}, []));
    tc.verifyEqual(p, p0, names{k}); tc.verifyEqual(i, i0, names{k});
    tc.verifyEqual(c, c0, names{k}); tc.verifyEqual(l, l0, names{k});
end
end

% ---- matched-filter detectors (04-02)

function test_matched_filter_detectors_with_one_beat(tc)
[x, tm] = one_beat();
[rr_c, rr, idx, env] = peak_det_matched_filter_pwr_env(x, tm(end : -1 : 1), 'median', 25, 5, 50, 1.2, 500);
tc.verifyNumElements(idx, 1); tc.verifyLessThanOrEqual(abs(idx - 151), 2);
tc.verifySize(rr_c, [1 0]); tc.verifySize(rr, [1 0]); tc.verifySize(env, [1 300]);
[rr_c, rr, idx] = peak_det_matched_filter_pwr_env(x, tm(end : -1 : 1), 'median', 25, 5, 50, 1.2, 500, 'NON-CAUSAL');
tc.verifyNumElements(idx, 1); tc.verifySize(rr_c, [1 0]); tc.verifySize(rr, [1 0]);
[rr_c, rr, idx] = peak_det_matched_filter_segment(x, 126, 176, 'median', 25, 5, 50, 1.2, 500, 0);
tc.verifyNumElements(idx, 1); tc.verifyLessThanOrEqual(abs(idx - 151), 2);
tc.verifySize(rr_c, [1 0]); tc.verifySize(rr, [1 0]);
[idx, rr_c, idx_c, rr_rule] = peak_det_two_stage_matched_filter(x, tm(end : -1 : 1), tm(41 : -1 : 11), ...
    'median', 25, 9, 5, 50, 1.2, 500, 0);
tc.verifyNumElements(idx, 1); tc.verifyLessThanOrEqual(abs(idx - 151), 2);
tc.verifyEqual(idx_c, idx);
tc.verifySize(rr_c, [1 0]); tc.verifySize(rr_rule, [1 0]);
end

function test_matched_filter_detectors_without_a_beat(tc)
[~, tm] = one_beat();
x = zeros(1, 300);
[rr_c, rr, idx, env] = peak_det_matched_filter_pwr_env(x, tm(end : -1 : 1), 'median', 25, 5, 50, 1.2, 500);
tc.verifyEmpty(idx); tc.verifySize(rr_c, [1 0]); tc.verifySize(rr, [1 0]); tc.verifyFalse(any(env));
[idx, rr_c, idx_c, rr_rule] = peak_det_two_stage_matched_filter(x, tm(end : -1 : 1), tm(41 : -1 : 11), ...
    'median', 25, 9, 5, 50, 1.2, 500, 0);
tc.verifyEmpty(idx); tc.verifyEmpty(idx_c); tc.verifySize(rr_c, [1 0]); tc.verifySize(rr_rule, [1 0]);
end

function test_matched_filter_detectors_with_two_beats_unchanged(tc)
k = 0 : 799;
x = exp(-0.5 * ((k - 200) / 5) .^ 2) + exp(-0.5 * ((k - 600) / 5) .^ 2);
tm = x(176 : 226);
[rr_c, rr, idx] = peak_det_matched_filter_pwr_env(x, tm(end : -1 : 1), 'median', 25, 5, 50, 1.2, 500);
tc.verifyEqual(idx, [201 601]); tc.verifyEqual(rr, 400); tc.verifyEqual(rr_c, 400);
end

% ---- peak_det_amp_threshold (04-03)

function test_amp_threshold_without_candidate(tc)
levels = {'MAX', 'MEDIAN', 'MEAN'};
for k = 1 : numel(levels)
    [peaks, idx] = tc.verifyWarningFree(@() peak_det_amp_threshold(zeros(1, 100), 0.01, 0.3, [], levels{k}));
    tc.verifySize(peaks, [1 100]); tc.verifyFalse(any(peaks));
    tc.verifySize(idx, [1 0]);
end
end

% ---- peak_det_simple and its callers (04-04)

function test_simple_half_window_of_a_rate_one_over_w(tc)
for w = [186 198 210 234 246 372 100 187]
    % two samples exactly floor(w/2) apart: the smaller one lies inside the window of the larger
    h = floor(w / 2);
    x = zeros(1, 4 * w); x(w + 1) = 1; x(w + h + 1) = 2;
    [~, idx] = peak_det_simple(x, 1 / w, 1);
    tc.verifyEqual(idx, w + h + 1, sprintf('w = %d', w));
    [~, idx] = peak_det_local_search(x, 1 / w, 1);
    tc.verifyEqual(idx, w + h + 1, sprintf('w = %d', w));
    [~, idx] = peak_det_amp_threshold(x, 1 / w, 0.1, 1);
    tc.verifyEqual(idx, w + h + 1, sprintf('w = %d', w));
    % one sample farther apart: both are peaks
    x = zeros(1, 4 * w); x(w + 1) = 1; x(w + h + 2) = 2;
    [~, idx] = peak_det_simple(x, 1 / w, 1);
    tc.verifyEqual(idx, [w + 1, w + h + 2], sprintf('w = %d', w));
end
end

function test_intermed_half_window(tc)
x = zeros(1, 400); x(101) = 1; x(194) = 2;
lm = zeros(1, 400); lm(1) = 1;
out = peak_det_intermed(x, lm, 186, 5, 1, 1);
tc.verifyEqual(find(out), 194);
end

% ---- pace_spike_classify (ecg-diagnosis review F3)

function test_pace_spike_late_inside_a_wide_qrs(tc)
fs = 500; r = [1000 1175] + 1; q = [980 1155] + 1; off = [1050 1225] + 1; % QRS of 140 ms, RR 350 ms
% 60 ms after the first R peak (in the S wave). Default (no QRS offsets), unchanged: the next beat, 'atrial'
[chamber, beat_of, paced] = pace_spike_classify(1030 + 1, r, fs, qrs_onsets=q);
tc.verifyEqual(chamber, {'atrial'}); tc.verifyEqual(beat_of, 2); tc.verifyEqual(paced, {'', 'atrial'});
% with the QRS offsets: inside the QRS of beat 1, attached to no beat
[chamber, beat_of, paced] = pace_spike_classify(1030 + 1, r, fs, qrs_onsets=q, qrs_offsets=off);
tc.verifyEqual(chamber, {'unknown'}); tc.verifyTrue(isnan(beat_of)); tc.verifyEqual(paced, {'', ''});
% the offset itself is still inside; one sample later is outside
[~, beat_of] = pace_spike_classify(1050 + 1, r, fs, qrs_onsets=q, qrs_offsets=off);
tc.verifyTrue(isnan(beat_of));
[~, beat_of] = pace_spike_classify(1051 + 1, r, fs, qrs_onsets=q, qrs_offsets=off);
tc.verifyEqual(beat_of, 2);
% R peaks only (no QRS onsets): the offsets alone bound the QRS
[~, beat_of] = pace_spike_classify(1030 + 1, r, fs, qrs_offsets=off);
tc.verifyTrue(isnan(beat_of));
% an unknown offset (NaN) leaves the default behavior for that beat
[~, beat_of] = pace_spike_classify(1030 + 1, r, fs, qrs_onsets=q, qrs_offsets=[NaN off(2)]);
tc.verifyEqual(beat_of, 2);
% spikes outside every QRS are not affected by the offsets
spikes = [900 975 983 995 1150] + 1;
[c1, b1, p1] = pace_spike_classify(spikes, r, fs, qrs_onsets=q);
[c2, b2, p2] = pace_spike_classify(spikes, r, fs, qrs_onsets=q, qrs_offsets=off);
tc.verifyEqual(c2, c1); tc.verifyEqual(b2, b1); tc.verifyEqual(p2, p1);
tc.verifyError(@() pace_spike_classify(1030 + 1, r, fs, qrs_offsets=1051), 'pace_spike_classify:qrs_offsets');
end
