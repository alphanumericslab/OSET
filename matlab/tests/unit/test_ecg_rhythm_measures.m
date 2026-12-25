function tests = test_ecg_rhythm_measures
% ECG rhythm measures (tools/ecg/rhythm): rr_interval_series, ecg_rate, p_qrs_pairing, rhythm_regularity,
% rhythm_repeat_period, rhythm_runs
tests = functiontests(localfunctions);
end

function test_rr_interval_series_rr_events_beat(tc)
fs = 500; r = [101 501 951 1301];
[v, i] = rr_interval_series(r, fs);
tc.verifyEqual(v, [800 900 700]); tc.verifyEqual(i, [2 3 4]); % the interval goes with the beat that ends it
[v2, i2] = rr_interval_series(r(:), fs, kind='rr'); % column input, row output
tc.verifyEqual(v2, v); tc.verifyEqual(i2, i);
[v, i] = rr_interval_series(r, fs, keep=[true true false true]);
tc.verifyEqual(v, 800); tc.verifyEqual(i, 2); % only between two kept beats
[v, i] = rr_interval_series(r, fs, kind='events', keep=[true true false true]);
tc.verifyEqual(v, [800 900 700]); tc.verifyEqual(i, [2 3 4]); % keep does not apply to events
[v, i] = rr_interval_series([1 NaN 401 801], fs, kind='beat', y=[61 101 NaN 861]);
tc.verifyEqual(v, [120 120]); tc.verifyEqual(i, [1 4]); % beats with a NaN point left out
[v, i] = rr_interval_series([1 201], 257.3, kind='events');
tc.verifyEqual(v, 200*1000/257.3); tc.verifyEqual(i, 2); % non-integer fs
[v, i] = rr_interval_series([], fs);
tc.verifySize(v, [1 0]); tc.verifySize(i, [1 0]);
[v, ~] = rr_interval_series(5, fs);
tc.verifyEmpty(v);
end

function test_rr_interval_series_rr_ratio(tc)
fs = 1000; r = [0 800 1600 2000 3200 4000]; % RR 800 800 400 1200 800
[v, b] = rr_interval_series(r, fs, kind='rr_ratio', reference='previous');
tc.verifyEqual(b, [3 4 5 6]); tc.verifyEqual(v, [1 0.5 3 800/1200], 'AbsTol', 1e-15);
[v, b] = rr_interval_series(r, fs, kind='rr_ratio', reference='mean_before', window=2);
tc.verifyEqual(b, [3 4 5 6]); tc.verifyEqual(v, [1 0.5 1200/600 800/800], 'AbsTol', 1e-15);
[v, b] = rr_interval_series(r, fs, kind='rr_ratio', reference='median_all');
tc.verifyEqual(b, 2 : 6); tc.verifyEqual(v, [1 1 0.5 1.5 1], 'AbsTol', 1e-15);
[v, b] = rr_interval_series(r, fs, kind='rr_ratio', which='following', reference='mean_all');
tc.verifyEqual(b, 1 : 5); tc.verifyEqual(v, [800 800 400 1200 800]/800, 'AbsTol', 1e-15);
% keep limits the reference intervals to those between two kept beats
[v, b] = rr_interval_series(r, fs, kind='rr_ratio', reference='mean_all', keep=[1 1 1 0 1 1]);
tc.verifyEqual(b, 2 : 6); tc.verifyEqual(v, [800 800 400 1200 800]/800, 'AbsTol', 1e-15);
% a zero reference leaves the beat out
[v, b] = rr_interval_series([1 1 401], 500, kind='rr_ratio', reference='previous');
tc.verifyEmpty(v); tc.verifyEmpty(b);
end

function test_rr_interval_series_errors(tc)
tc.verifyError(@() rr_interval_series([1 2], 500, kind='x'), 'rr_interval_series:kind');
tc.verifyError(@() rr_interval_series([1 2], -1), 'rr_interval_series:fs');
tc.verifyError(@() rr_interval_series([1 2], NaN), 'rr_interval_series:fs');
tc.verifyError(@() rr_interval_series([1 2], []), 'rr_interval_series:fs');
tc.verifyError(@() rr_interval_series([1 2 3], 500, keep=[true false]), 'rr_interval_series:keep');
tc.verifyError(@() rr_interval_series([1 2 3], 500, kind='beat', y=1), 'rr_interval_series:y');
tc.verifyError(@() rr_interval_series([1 2 3], 500, kind='rr_ratio', which='x'), 'rr_interval_series:which');
tc.verifyError(@() rr_interval_series([1 2 3], 500, kind='rr_ratio', reference='x'), ...
    'rr_interval_series:reference');
tc.verifyError(@() rr_interval_series([1 2 3], 500, kind='rr_ratio', window=0), 'rr_interval_series:window');
try
    rr_interval_series([1 2], -2);
catch e
    tc.verifyEqual(e.message, 'fs must be positive, got -2.0'); % the Python message text
end
end

function test_ecg_rate(tc)
tc.verifyEqual(ecg_rate(800), 75);
tc.verifyEqual(ecg_rate([800; 0; -5; NaN; 600]), [75 NaN NaN NaN 100]); % row output
tc.verifyEqual(ecg_rate([800 600; 1000 0]), [75 100; 60 NaN]); % an array keeps its shape
tc.verifyEqual(ecg_rate([1 401 801 1201], 500, kind='count'), 75, 'AbsTol', 1e-12);
tc.verifyEqual(ecg_rate([1 258.3], 257.3, kind='count'), 60, 'AbsTol', 1e-12);
tc.verifyTrue(isnan(ecg_rate(5, 500, kind='count'))); % one event: no interval
tc.verifyTrue(isnan(ecg_rate([], 500, kind='count')));
tc.verifyTrue(isnan(ecg_rate([5 5], 500, kind='count'))); % zero span
tc.verifyError(@() ecg_rate(1, kind='x'), 'ecg_rate:kind');
tc.verifyError(@() ecg_rate([1 2], kind='count'), 'ecg_rate:fs'); % fs is required by kind 'count'
end

function test_p_qrs_pairing(tc)
fs = 500;
q = [101 501 901 1301];
p = [21 301 421 821 1350]; % PR 160 ms before beats 1 to 3; P 2 at 400 ms, P 5 after the last beat
out = p_qrs_pairing(p, q, fs, 80, 400);
tc.verifyEqual(fieldnames(out)', {'p_per_rr', 'p_per_rr_beat', 'p_of_beat', 'pr', 'pr_beat', 'unpaired_p', ...
    'beats_without_p'});
tc.verifyEqual(out.p_per_rr, [2 1 0]); tc.verifyEqual(out.p_per_rr_beat, [2 3 4]);
tc.verifyEqual(out.p_of_beat, [1 3 4 NaN]); % the latest unused P in range
tc.verifyEqual(out.pr, [160 160 160]); tc.verifyEqual(out.pr_beat, [1 2 3]);
tc.verifyEqual(out.unpaired_p, [2 5]); tc.verifyEqual(out.beats_without_p, 4);
% a P wave goes with at most one QRS
o2 = p_qrs_pairing(21, [101 121], fs, 0, 1000);
tc.verifyEqual(o2.p_of_beat, [1 NaN]);
% a P time equal to an R time counts for the beat at that R
o3 = p_qrs_pairing([101 301 501], [101 501], fs, 0, 400);
tc.verifyEqual(o3.p_per_rr, 2);
e = p_qrs_pairing([], [], fs, 80, 400);
tc.verifySize(e.p_of_beat, [1 0]); tc.verifySize(e.unpaired_p, [1 0]); tc.verifySize(e.p_per_rr, [1 0]);
o4 = p_qrs_pairing([], [101 501], fs, 80, 400);
tc.verifyEqual(o4.beats_without_p, [1 2]); tc.verifyEqual(o4.p_per_rr, 0);
tc.verifyError(@() p_qrs_pairing(1, 2, 0, 80, 400), 'p_qrs_pairing:fs');
end

function test_rhythm_regularity(tc)
fs = 500;
r = [101 501 951 1301]; % RR 800 900 700
a = [21 421 451 871 1221];
out = rhythm_regularity(r, a, fs);
tc.verifyEqual(fieldnames(out)', {'pp', 'pp_mean', 'pp_sd', 'pp_cv', 'pp_range', 'pp_range_pct', 'rr', ...
    'rr_mean', 'rr_sd', 'rr_cv', 'rr_range', 'rr_range_pct', 'atrial_rate', 'ventricular_rate', ...
    'atrial_per_rr', 'atrial_per_rr_mean', 'atrial_per_rr_mode', 'atrial_count', 'ventricular_count'});
tc.verifyEqual(out.rr, [800 900 700]); tc.verifyEqual(out.rr_mean, 800); tc.verifyEqual(out.rr_sd, 100);
tc.verifyEqual(out.rr_cv, 0.125); tc.verifyEqual(out.rr_range, 200); tc.verifyEqual(out.rr_range_pct, 25);
tc.verifyEqual(out.ventricular_rate, 75);
tc.verifyEqual(out.pp, [800 60 840 700]);
tc.verifyEqual(out.atrial_per_rr, [2 1 1]); tc.verifyEqual(out.atrial_per_rr_mean, 4/3, 'AbsTol', 1e-15);
tc.verifyEqual(out.atrial_per_rr_mode, 1);
tc.verifyEqual(out.atrial_count, 5); tc.verifyEqual(out.ventricular_count, 4);
% NaN: not available (Python None); [] is an empty list of events
na = rhythm_regularity(r, NaN, fs);
tc.verifyTrue(isnan(na.atrial_rate) && isnan(na.pp_mean) && isnan(na.atrial_count) && isnan(na.atrial_per_rr_mean));
tc.verifyEmpty(na.pp); tc.verifyEmpty(na.atrial_per_rr); tc.verifyEqual(na.rr_mean, 800);
em = rhythm_regularity(r, [], fs);
tc.verifyEqual(em.atrial_count, 0); tc.verifyEqual(em.atrial_per_rr, [0 0 0]); tc.verifyEqual(em.atrial_per_rr_mode, 0);
% one interval: a mean and a rate, no SD or range
one = rhythm_regularity([1 401], NaN, fs);
tc.verifyEqual(one.rr_mean, 800); tc.verifyTrue(isnan(one.rr_sd) && isnan(one.rr_range) && isnan(one.rr_range_pct));
% mode: the smaller on ties
tie = rhythm_regularity([1 101 201 301 401], [51 151 161 251 261], fs);
tc.verifyEqual(tie.atrial_per_rr, [1 2 2 0]); tc.verifyEqual(tie.atrial_per_rr_mode, 2);
tie2 = rhythm_regularity([1 101 201], [51 151 161], fs);
tc.verifyEqual(tie2.atrial_per_rr_mode, 1);
tc.verifyError(@() rhythm_regularity(r, a, -1), 'rhythm_regularity:fs');
end

function test_rhythm_repeat_period(tc)
rr = [800 600 800 600 800 600 801];
tc.verifyEqual(rhythm_repeat_period(rr, 5, 4), 2);
tc.verifyTrue(isnan(rhythm_repeat_period(rr, 0.5, 4)));
tc.verifyEqual(rhythm_repeat_period([800 802 799 801]', 5, 3), 1); % constant within tol, column input
c3 = repmat([700 900 1100], 1, 3);
tc.verifyEqual(rhythm_repeat_period(c3, 1, 3), 3);
tc.verifyTrue(isnan(rhythm_repeat_period(c3, 1, 2)));
tc.verifyEqual(rhythm_repeat_period(c3, 1, 5, min_cycles=3), 3);
tc.verifyTrue(isnan(rhythm_repeat_period(c3, 1, 5, min_cycles=4))); % three cycles only
tc.verifyTrue(isnan(rhythm_repeat_period(800, 5, 3))); % fewer than min_cycles values
tc.verifyEqual(rhythm_repeat_period(800, 5, 3, min_cycles=1), 1);
tc.verifyTrue(isnan(rhythm_repeat_period([], 5, 3)));
tc.verifyError(@() rhythm_repeat_period(rr, 5, 0), 'rhythm_repeat_period:period');
tc.verifyError(@() rhythm_repeat_period(rr, 5, 3, min_cycles=0), 'rhythm_repeat_period:period');
tc.verifyError(@() rhythm_repeat_period(rr, -1, 3), 'rhythm_repeat_period:tol');
end

function test_rhythm_runs(tc)
f = logical([0 1 1 0 1 0 0 1 1 1]);
[s, n] = rhythm_runs(f);
tc.verifyEqual(s, [2 5 8]); tc.verifyEqual(n, [2 1 3]);
[s2, n2] = rhythm_runs(f', kind='flags');
tc.verifyEqual(s2, s); tc.verifyEqual(n2, n);
[s, n] = rhythm_runs([]);
tc.verifySize(s, [1 0]); tc.verifySize(n, [1 0]);
[s, n] = rhythm_runs([0 NaN 1 0]); % NaN is flagged, as Python bool(nan)
tc.verifyEqual(s, 2); tc.verifyEqual(n, 2);
% repeating (bigeminy: every 2nd beat flagged)
g = logical([0 1 0 1 0 1 1 0 0 1 0 1]);
[s, c] = rhythm_runs(g, kind='repeating', period=2);
tc.verifyEqual(s, [1 9]); tc.verifyEqual(c, [3 2]); % beat 7 breaks the first stretch
[s, c] = rhythm_runs(g, kind='repeating', period=2, min_cycles=4);
tc.verifyEmpty(s); tc.verifyEmpty(c);
[s, c] = rhythm_runs(logical([0 0 1 0 0 1 0 1]), kind='repeating', period=3);
tc.verifyEqual(s, 1); tc.verifyEqual(c, 2);
% monotone (e.g. lengthening PR); runs need consecutive beats
pr = [160 170 185 150 160 200 190];
[s, n] = rhythm_runs(pr, kind='monotone');
tc.verifyEqual(s, [1 4]); tc.verifyEqual(n, [3 3]);
[s, n] = rhythm_runs(pr, kind='monotone', tol=12);
tc.verifyEqual(s, [2 5]); tc.verifyEqual(n, [2 2]);
[s, n] = rhythm_runs(pr, kind='monotone', increasing=false);
tc.verifyEqual(s, [3 6]); tc.verifyEqual(n, [2 2]);
[s, n] = rhythm_runs(pr, kind='monotone', index=[1 2 4 5 6 7 8]);
tc.verifyEqual(s, [1 5]); tc.verifyEqual(n, [2 3]); % the gap at beat 3 splits the first run
% followed by a flagged beat
[rs, rn] = rhythm_runs(f);
nxt = logical([0 0 0 1 0 0 0 0 0 0]);
[s, n] = rhythm_runs(nxt, kind='followed_by', runs={rs, rn});
tc.verifyEqual(s, 2); tc.verifyEqual(n, 2); % the last run has no next beat
[s, n] = rhythm_runs(nxt, kind='followed_by', runs=[rs; rn]);
tc.verifyEqual(s, 2); tc.verifyEqual(n, 2);
tc.verifyError(@() rhythm_runs(f, kind='x'), 'rhythm_runs:kind');
tc.verifyError(@() rhythm_runs(f, kind='repeating', period=1), 'rhythm_runs:period');
tc.verifyError(@() rhythm_runs([1 2], kind='monotone', index=1), 'rhythm_runs:index');
tc.verifyError(@() rhythm_runs(f, kind='followed_by'), 'rhythm_runs:runs');
end
