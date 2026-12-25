function tests = test_ecg_rhythm_conduction
% atrial_rhythm_march, av_conduction_pattern, beat_class_rhythm (ecg-diagnosis ports)
tests = functiontests(localfunctions);
end

function test_atrial_rhythm_march_finds_hidden_p_waves(tc)
fs = 500; n = 5000;
t = 151 : 420 : n;                       % regular P waves, 840 ms
hid = false(1, n);
for k = [4 8]
    hid(t(k) - 30 : t(k) + 30) = true;   % two P waves hidden in QRS complexes
end
det = [t([1:3, 5:7, 9:end]), 2401];      % detections: hidden ones missing, one spurious event
o = atrial_rhythm_march(det(end:-1:1).', fs, n, 'hidden', hid);  % any order, column input
tc.verifyTrue(o.accepted);
tc.verifyEqual(o.cycle_ms, 840);
tc.verifyEqual(o.times, sort(det));
tc.verifyEqual(o.grid, t);               % 1-based grid, the hidden positions included
tc.verifyEqual(o.excused, 2); tc.verifyEqual(o.misses, 0);
tc.verifyTrue(all(isnan(o.event(o.hidden))));
tc.verifyEqual(o.times(o.event(~o.hidden)), o.grid(~o.hidden));
tc.verifyFalse(o.on_grid(o.times == 2401));
tc.verifySize(o.event, size(o.grid));
end

function test_atrial_rhythm_march_edge_cases(tc)
o = atrial_rhythm_march(100, 500, 1000);
tc.verifyFalse(o.accepted); tc.verifyTrue(isnan(o.cycle_ms)); tc.verifyEqual(o.score, -Inf);
tc.verifySize(o.grid, [1 0]); tc.verifySize(o.on_grid, [1 1]);
o = atrial_rhythm_march([], 500, 1000);
tc.verifyFalse(o.accepted); tc.verifySize(o.on_grid, [1 0]);
% non-integer fs: cycle in ms follows fs
o = atrial_rhythm_march(1 + (0 : 9)*200, 257.3, 2100);
tc.verifyTrue(o.accepted); tc.verifyEqual(o.cycle_ms, 200*1000/257.3, 'RelTol', 1e-12);
% hidden must have n_samples samples
tc.verifyError(@() atrial_rhythm_march([101 901 1701], 500, 3000, hidden=false(1, 100)), 'atrial_rhythm_march:hidden');
o = atrial_rhythm_march([101 901 1701], 500, 3000, hidden=false(1, 3000));
tc.verifySize(o.on_grid, [1 3]);
end

function test_av_conduction_one_to_one(tc)
fs = 500; p = 101 + 400*(0 : 11); q = p + 80;
o = av_conduction_pattern(p, q.', fs);
tc.verifyEqual(o.pattern, 'one_to_one'); tc.verifyEqual(o.ratio, '1:1');
tc.verifyEqual(o.pr_ms, 160*ones(1, 12)); tc.verifyEqual(o.p_of_beat, 1 : 12);
tc.verifyEqual(o.p_per_rr, [-1, ones(1, 11)]); tc.verifyEmpty(o.blocked_p);
tc.verifyFalse(o.dissociation); tc.verifyEqual(o.pr_before_drop, 'none');
tc.verifySize(o.drops, [0 3]);
end

function test_av_conduction_blocks(tc)
fs = 500; p = 101 + 400*(0 : 15); k = 0 : 15; c = mod(k, 4) ~= 3;
% Mobitz I (4:3, PR lengthening)
prs = [80 110 130 0]; q = p(c) + prs(mod(k(c), 4) + 1);
o = av_conduction_pattern(p, q, fs);
tc.verifyEqual(o.pattern, 'mobitz_I'); tc.verifyEqual(o.blocked_p, [4 8 12]);  % P 16 follows the last QRS: cannot be told
tc.verifyEqual(o.drops(1, :), [3 4 4]);
% Mobitz II (constant PR)
o = av_conduction_pattern(p, p(c) + 90, fs);
tc.verifyEqual(o.pattern, 'mobitz_II'); tc.verifyEqual(o.pr_before_drop, 'constant');
% 2:1 is not Mobitz II
p = 101 + 350*(0 : 13);
o = av_conduction_pattern(p, p(1:2:end) + 85, fs);
tc.verifyEqual(o.ratio, '2:1'); tc.verifyEqual(o.pattern, 'other');
% complete block
o = av_conduction_pattern(51 + 300.7*(0 : 19), 211 + 760*(0 : 7), fs);
tc.verifyEqual(o.pattern, 'complete_block'); tc.verifyTrue(o.dissociation);
end

function test_av_conduction_edge_cases(tc)
o = av_conduction_pattern(101, [181 601], 500);
tc.verifyEqual(o.pattern, []); tc.verifyEqual(o.ratio, []); tc.verifyEmpty(o.dissociation);
tc.verifyEmpty(o.pp_constant); tc.verifyEqual(o.p_of_beat, [1 NaN]);
tc.verifyTrue(isnan(o.assoc_share));
o = av_conduction_pattern([], [], 500);
tc.verifySize(o.pr_ms, [1 0]); tc.verifyEqual(o.pattern, []);
% the key set is fixed: every field is present, on the early return too (one P wave, one beat)
keys = sort({'pr_ms', 'last_p_to_r_ms', 'p_of_beat', 'p_per_rr', 'blocked_p', 'blocked_on_time', ...
    'pp_constant', 'rr_regular', 'pattern', 'ratio', 'dissociation', 'pr_before_drop', 'drops', 'assoc_share'});
o = av_conduction_pattern(101, 301, 500);
tc.verifyEqual(sort(fieldnames(o)).', keys); tc.verifyTrue(isnan(o.assoc_share));
tc.verifyEqual(o.pr_before_drop, []);
p = 101 + 400*(0 : 11);
o = av_conduction_pattern(p, p + 80, 500);
tc.verifyEqual(sort(fieldnames(o)).', keys); tc.verifyEqual(o.assoc_share, 1);
end

function test_beat_class_rhythm_ectopy(tc)
fs = 360; rr = 288*ones(1, 20);
rr(5) = 200; rr(6) = 376;     % PVC with a compensatory pause (beat 6)
rr(10) = 210;                 % PAC (beat 11)
rr(13) = 150; rr(14) = 140;   % interpolated PVC (beat 14)
rr(17) = 400;                 % ventricular escape (beat 18)
r = cumsum([101, rr]); nb = numel(r);
dom = true(1, nb); dom([6 14 18 20]) = false;
qrs = 90*ones(1, nb); qrs([6 14 18]) = 150; qrs(20) = 130;
pr = 160*ones(1, nb); pr([6 14 18]) = NaN; pr(20) = 100; pr(11) = 200;
pc = 0.95*ones(1, nb); pc(11) = 0.3; pc(6) = NaN;
paced = cell(1, nb); paced{3} = 'ventricular'; paced{4} = 'unknown';
[cls, info] = beat_class_rhythm(r(:), fs, dom, 'qrs_ms', qrs, 'pr_ms', pr, 'p_corr', pc, 'paced', paced);
tc.verifySize(cls, [1 nb]);
tc.verifyEqual(cls([3 4 6 11 14 18 20]), {'ventricular_paced', 'dominant', 'ventricular_premature', ...
    'atrial_premature', 'ventricular_interpolated', 'ventricular_escape', 'fusion'});
tc.verifyTrue(isnan(info.rr_ratio(1))); tc.verifyEqual(info.dominant_qrs_ms, 90);
tc.verifyEqual(info.dominant_pr_ms, 160); tc.verifyTrue(isnan(info.sinus_p(6)));
tc.verifyEqual(info.sinus_p(11), 0); tc.verifySize(info.wide, [1 nb]);
end

function test_beat_class_rhythm_bigeminy_af_and_empty(tc)
fs = 360; r = cumsum([51, repmat([200 330], 1, 8)]); nb = numel(r);
dom = mod(1 : nb, 2) == 1;
[cls, info] = beat_class_rhythm(r, fs, dom, 'qrs_ms', 90 + 50*~dom, 'pr_ms', 150 ./ dom);
tc.verifyTrue(all(strcmp(cls(~dom), 'ventricular_premature')));
tc.verifyTrue(all(strcmp(cls(dom), 'dominant')));
tc.verifyEqual(info.reference_rr_ms(2), 0.5*(200 + 330)*1000/fs, 'RelTol', 1e-12);
% fibrillation: narrow other-shape beats are unclassified, wide on-time ones aberrant
[cls] = beat_class_rhythm([1 101 201 301], 250, [true true false false], 'qrs_ms', [90 90 90 150], ...
    'atrial', 'fibrillation');
tc.verifyEqual(cls, {'dominant', 'dominant', 'unclassified', 'aberrant'});
[cls, info] = beat_class_rhythm(11, 500, true);
tc.verifyEqual(cls, {'dominant'}); tc.verifyTrue(isnan(info.reference_rr_ms));
[cls, info] = beat_class_rhythm([], 500, []);
tc.verifySize(cls, [1 0]); tc.verifyTrue(isnan(info.dominant_qrs_ms));
end

function test_beat_class_rhythm_ref_window_zero(tc)
% ref_window = 0 uses no dominant RR window: the reference is the mean of the RR intervals before and after the
% beat (it was the median of all dominant RR intervals before the beat)
fs = 500; rr_ms = [1000 1000 1000 600 1400];
r = 1 + [0, cumsum(rr_ms)]*fs/1000;
[~, info] = beat_class_rhythm(r, fs, true(1, numel(r)), ref_window=0);
tc.verifyEqual(info.reference_rr_ms(4), 0.5*(rr_ms(3) + rr_ms(4)), 'RelTol', 1e-12);
[~, info] = beat_class_rhythm(r, fs, true(1, numel(r)), ref_window=-1);
tc.verifyEqual(info.reference_rr_ms(4), 0.5*(rr_ms(3) + rr_ms(4)), 'RelTol', 1e-12);
[~, info] = beat_class_rhythm(r, fs, true(1, numel(r)));
tc.verifyEqual(info.reference_rr_ms(4), 1000, 'RelTol', 1e-12);
end
