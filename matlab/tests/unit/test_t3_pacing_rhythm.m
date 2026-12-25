function tests = test_t3_pacing_rhythm
% Regression tests of the 2026-12-22 review items 164 (pace_spike_classify: a spike inside the QRS of a beat is
% attached to no beat) and 177 (beat_class_rhythm: a dominant-shape beat after a premature beat is not tested for
% lateness, so ventricular bigeminy without P-wave data keeps its sinus beats 'dominant'). Mirror of
% python/tests/unit/test_t3_pacing_rhythm.py (samples 1-based here).
tests = functiontests(localfunctions);
end

function test_spike_inside_qrs_is_unattached(tc)
fs = 500; r = [1000 1175] + 1; q = [980 1155] + 1;
% Item 164 reproducer: 30 ms after the first QRS onset, 10 ms before its R peak; it was 'atrial' of beat 2.
[chamber, beat_of, beat_paced] = pace_spike_classify(995 + 1, r, fs, qrs_onsets=q);
tc.verifyEqual(chamber, {'unknown'});
tc.verifyTrue(isnan(beat_of));
tc.verifyEqual(beat_paced, {'', ''});
% Up to after_ms after the R peak the spike is still inside the QRS.
[~, beat_of] = pace_spike_classify(1005 + 1, r, fs, qrs_onsets=q);
tc.verifyTrue(isnan(beat_of));
end

function test_spikes_outside_qrs_unchanged(tc)
fs = 500; r = [1000 1175] + 1; q = [980 1155] + 1;
% Within after_ms after the QRS onset (pseudo-fusion): ventricular stimulus of that beat.
[chamber, beat_of] = pace_spike_classify(983 + 1, r, fs, qrs_onsets=q);
tc.verifyEqual(chamber, {'ventricular'}); tc.verifyEqual(beat_of, 1);
% 10 ms before the second QRS onset: ventricular stimulus of beat 2; 200 ms before it: atrial.
[chamber, beat_of, beat_paced] = pace_spike_classify([1050 1150] + 1, r, fs, qrs_onsets=q);
tc.verifyEqual(chamber, {'atrial', 'ventricular'}); tc.verifyEqual(beat_of, [2 2]);
tc.verifyEqual(beat_paced, {'', 'av'});
% Without QRS onsets the rule does not apply: the spike 10 ms before the first R peak belongs to beat 1.
[chamber, beat_of] = pace_spike_classify(995 + 1, r, fs);
tc.verifyEqual(chamber, {'ventricular'}); tc.verifyEqual(beat_of, 1);
% A beat with an unknown onset (NaN) next to one with a known onset.
[~, beat_of] = pace_spike_classify(995 + 1, r, fs, qrs_onsets=[NaN q(2)]);
tc.verifyEqual(beat_of, 1);
end

function [r, dom, qrs] = bigeminy(fs)
% N V N V ... N V N: coupling interval 500 ms, compensatory pause 1100 ms; QRS 90 ms (N) and 150 ms (V).
rr = repmat([500 1100], 1, 8);
r = (500 + [0 cumsum(rr)]) * fs / 1000 + 1;
dom = mod(0 : numel(r) - 1, 2) == 0;
qrs = 150 * ones(1, numel(r)); qrs(dom) = 90;
end

function test_bigeminy_without_p_waves_keeps_sinus_beats_dominant(tc)
% Item 177 reproducer: every post-pause sinus beat was 'junctional_escape' (ratio 1100 / 800 = 1.375 > 1.2).
fs = 1000;
[r, dom, qrs] = bigeminy(fs);
[cls, info] = beat_class_rhythm(r, fs, dom, qrs_ms=qrs);
tc.verifyTrue(all(strcmp(cls(dom), 'dominant')));
tc.verifyTrue(all(strcmp(cls(~dom), 'ventricular_premature')));
tc.verifyTrue(all(info.rr_ratio(3 : 2 : end) > 1.2)); % still late against the fallback reference; the pause explains it
end

function test_escape_after_non_premature_beat_still_detected(tc)
% Regular dominant rhythm (800 ms), then a 1100 ms pause after an on-time dominant beat, no P-wave data.
fs = 1000;
rr = [800 * ones(1, 6), 1100, 800 * ones(1, 4)];
r = (500 + [0 cumsum(rr)]) * fs / 1000 + 1;
nb = numel(r);
cls = beat_class_rhythm(r, fs, true(1, nb), qrs_ms=90 * ones(1, nb));
tc.verifyEqual(cls{8}, 'junctional_escape');
tc.verifyTrue(all(strcmp(cls([1 : 7, 9 : nb]), 'dominant')));
end
