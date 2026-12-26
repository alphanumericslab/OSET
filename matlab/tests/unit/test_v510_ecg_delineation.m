function tests = test_v510_ecg_delineation
% Regression tests of the v5.1.0 fixes in tools/ecg/delineation: LSIM delineators on strips with too few beats and
% on constant records, the argument order of ecg_delineate_avg_beat, its parameter checks and next_ms, the per-beat
% median's majority over all beats and the per-beat points it returns, compute_qt_rr_prior on short records, the
% Gaussian-fit QT functions on records of one or no beat, ecg_waves_soi_k with one R-peak, keep of
% ecg_wave_components_nsca, sigmoid_steps of half_gaussian_bounds, and the bayes_gate_ms check and the mains_hz and curves info fields of
% ecg_delineate_12lead. Mirrors python/tests/unit/test_v510_ecg_delineation.py.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));     % the repository root
d = load(fullfile(root, 'datasets', 'sample-data', 'ecg_0006.mat'), 'data');
tc.TestData.x = double(d.data);                                                 % uV, 12 leads x 5000 samples
tc.TestData.fs = 500;                                                           % Hz
tc.TestData.leads = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
tc.TestData.ii = tc.TestData.x(2, :);
[~, r] = peak_det_amp_threshold(tc.TestData.ii, 70/60/tc.TestData.fs, .6, 2, 'MEDIAN');
tc.TestData.r = r(:)';                                                          % R-peaks of lead II (1-based)
% The 12-lead chain with the average beat's own points (no fusion, no wavedet)
tc.TestData.run = ecg_delineate_12lead(tc.TestData.x, tc.TestData.fs, tc.TestData.leads, fiducial_source = 'average');
end

function x = one_beat(fs)
% A record of 600 samples with one beat of Gaussian P, R and T waves (unit amplitude R at 0.5 s)
t = (0 : 599)/fs;
x = exp(-((t - 0.5)/0.012).^2) + 0.25*exp(-((t - 0.8)/0.05).^2) + 0.1*exp(-((t - 0.35)/0.03).^2);
end

function names = lsim_points()
names = {'Pon', 'P', 'Poff', 'QRSon', 'QRSoff', 'Ton', 'T', 'Toff'};      % the LSIM points other than R
end

% 01-01: LSIM delineators on a strip with too few beats for the clustering, and on a constant record

function test_lsim_too_few_beats_is_a_failed_status(tc)
d = tc.TestData;
funs = {@ecg_delineate_lsim, @ecg_delineate_lsim_long};
w = warning('off', 'all'); tc.addTeardown(@() warning(w));
for k = 1 : 2
    rng(0);
    [pos, flag] = funs{k}(d.ii, d.fs, d.r(1 : 4));      % it stopped with "More clusters than observations."
    tc.verifyEqual(flag.status, 'failed');
    tc.verifyClass(flag.message, 'MException');
    tc.verifyEqual(pos.R(:)', d.r(1 : 4));
    names = lsim_points();
    for i = 1 : numel(names)
        tc.verifyEqual(numel(pos.(names{i})), 4);
        tc.verifyTrue(all(isnan(pos.(names{i}))));
    end
end
end

function test_lsim_constant_record_is_a_failed_status(tc)
funs = {@ecg_delineate_lsim, @ecg_delineate_lsim_long};
names = [lsim_points(), {'R'}];
w = warning('off', 'all'); tc.addTeardown(@() warning(w));
for k = 1 : 2
    for c = [0 1]
        [pos, flag] = funs{k}(c + zeros(1, 5000), 500);
        tc.verifyEqual(flag.status, 'failed');
        tc.verifyEqual(flag.message.identifier, [func2str(funs{k}) ':constantRecord']);
        for i = 1 : numel(names)
            tc.verifyEmpty(pos.(names{i}));
        end
    end
end
end

% 01-57: a non-integer sigmoid_steps of half_gaussian_bounds uses its integer part

function test_half_gaussian_bounds_sigmoid_steps(tc)
x = 100*exp(-0.5*(((0 : 599) - 300)/40).^2);
a = half_gaussian_bounds(x, 500, 301, 151, 551, struct('shape', 'sigmoid', 'sigmoid_steps', 12.7));
b = half_gaussian_bounds(x, 500, 301, 151, 551, struct('shape', 'sigmoid', 'sigmoid_steps', 12));
tc.verifyTrue(isequaln(a, b));
end

% 01-02, 01-06, 01-07: ecg_delineate_avg_beat

function test_avg_beat_argument_order(tc)
d = tc.TestData; avg = d.run.avg_beat; c = d.run.avg_center;
prm = struct('t_end_rule', 'zhang');
new = ecg_delineate_avg_beat(avg, d.fs, c, 600, prm);                      % rr_ms, params: the Python order
tc.verifyTrue(isequaln(new, ecg_delineate_avg_beat(avg, d.fs, c, prm, rr_ms = 600)));   % the 5.0.0 form
tc.verifyTrue(isequaln(new, ecg_delineate_avg_beat(avg, d.fs, c, [], prm, rr_ms = 600)));
% rr_ms in the fourth place is used (a number there was dropped as "no params")
tc.verifyTrue(isequaln(ecg_delineate_avg_beat(avg, d.fs, c, 600), ecg_delineate_avg_beat(avg, d.fs, c, rr_ms = 600)));
tc.verifyFalse(isequaln(ecg_delineate_avg_beat(avg, d.fs, c, 600), ecg_delineate_avg_beat(avg, d.fs, c)));
tc.verifyError(@() ecg_delineate_avg_beat(avg, d.fs, c, 600, [], rr_ms = 700), 'ecg_delineate_avg_beat:params');
tc.verifyError(@() ecg_delineate_avg_beat(avg, d.fs, c, prm, prm), 'ecg_delineate_avg_beat:params');
end

function test_avg_beat_unknown_parameter_and_rule_value(tc)
d = tc.TestData; avg = d.run.avg_beat; c = d.run.avg_center;
% a misspelt name ran the defaults
tc.verifyError(@() ecg_delineate_avg_beat(avg, d.fs, c, 900, struct('t_end_rul', 'zhang')), ...
    'ecg_delineate_avg_beat:params');
names = {'t_end_rule', 'qrs_off_floor', 'tan_slope', 'tan_baseline', 'hg_peak_rule', 'p_reference', ...
    'p_bound_rule', 'p_slope_sides', 't_off_lead_rule', 'p_end_edge_rule', 'curve_stat'};
for i = 1 : numel(names)                                                    % most ran another rule silently
    tc.verifyError(@() ecg_delineate_avg_beat(avg, d.fs, c, 900, struct(names{i}, 'bogus')), ...
        ['ecg_delineate_avg_beat:' names{i}]);
end
names = {'t_off_lead_rule', 'p_end_edge_rule', 'p_onset_edge_rule'};       % rules that [] switches off
for i = 1 : numel(names)
    ecg_delineate_avg_beat(avg, d.fs, c, 900, struct(names{i}, []));
end
ecg_delineate_avg_beat(avg, d.fs, c, 900, struct());                       % no field: the defaults
end

function test_avg_beat_next_ms_without_rr_ms(tc)
d = tc.TestData; avg = d.run.avg_beat; c = d.run.avg_center;
next_ms = 300;                                                              % ms: shorter than the default T search
free = ecg_delineate_avg_beat(avg, d.fs, c);
bound = ecg_delineate_avg_beat(avg, d.fs, c, next_ms = next_ms);           % next_ms was ignored without rr_ms
limit = bound.global_points.qrs_onset + round(next_ms*d.fs/1000);
tc.verifyLessThan(bound.curves.t_search_end, free.curves.t_search_end);
tc.verifyLessThanOrEqual(bound.curves.t_search_end, limit);
tc.verifyLessThanOrEqual(bound.global_points.t_offset, limit);
end

% 01-08: the beats whose delineation raised count in the per-beat median's majority rule

function test_merge_beat_points_counts_the_failed_beats(tc)
% delineate_12lead_merge_beat_points is private to tools/ecg/delineation: call it from its folder
old = cd(fullfile(fileparts(which('ecg_delineate_12lead')), 'private'));
tc.addTeardown(@() cd(old));
start = struct('global_points', struct('qrs_onset', 100, 'qrs_offset', 150), 'global_extremes', struct(), ...
    'leads', {{}});
outs = {struct('global_points', struct('qrs_onset', 110, 'qrs_offset', 160), 'leads', {{}}), ...
    struct('global_points', struct('qrs_onset', 112, 'qrs_offset', 162), 'leads', {{}})};
med = struct('qrs_onset', 111, 'qrs_offset', 161);
dl = delineate_12lead_merge_beat_points(start, outs);       % two beats, both with the wave: their median
tc.verifyEqual(dl.global_points, med);
dl = delineate_12lead_merge_beat_points(start, outs, 3);    % two of five beats: the average beat's points
tc.verifyEqual(dl.global_points, start.global_points);
dl = delineate_12lead_merge_beat_points(start, outs, 2);    % two of four: half is enough
tc.verifyEqual(dl.global_points, med);
end

% per_beat_points: the points of every beat before the merge

function test_per_beat_points_reproduce_the_merge(tc)
d = tc.TestData;
rs = RandStream('mt19937ar', 'Seed', 0);
noisy = d.x + 120*randn(rs, size(d.x));                     % uV: noise that makes single beats lose waves
kept = zeros(1, 2); merged = zeros(1, 2);
xs = {d.x, noisy};
for k = 1 : 2
    % the P-synchrony check and the paced-onset clamp follow the merge: off, so that the output is the merge itself
    o = ecg_delineate_12lead(xs{k}, d.fs, d.leads, fiducial_source = 'per_beat_median', p_sync_min = [], ...
        paced_onset_at_spike = false);
    pb = o.info.per_beat_points;
    tc.verifyTrue(all(o.dominant(pb.beats)));
    tc.verifyEqual(pb.n_failed, o.info.per_beat_failed.n);
    tc.verifyTrue(all(isnan(pb.global_points(:, end - 2 : end)), 'all'));   % no global U wave
    n = check_merge(tc, pb, o.named_points.multilead, o.named_points.leads);
    merged(k) = n(1); kept(k) = n(2);
end
tc.verifyGreaterThan(merged(1), 0);
tc.verifyGreaterThan(kept(2), 0);
% the function on its own, with beats outside the record: their rows are left out
o = d.run;
pos = [2, o.r_peaks(o.dominant)];
dl = ecg_delineate_per_beat_median(o.avg_beat, d.fs, o.avg_center, o.ecg_filtered, pos);
tc.verifyEqual(numel(dl.per_beat_points.beats), dl.n_beats);
tc.verifyGreaterThan(dl.per_beat_points.beats(1), 1);
check_merge(tc, dl.per_beat_points, dl.global_points, dl.leads);
none = ecg_delineate_per_beat_median(o.avg_beat, d.fs, o.avg_center, o.ecg_filtered, 2);
tc.verifyEqual(size(none.per_beat_points.global_points), [0 11]);   % no beat: the average beat's points
tc.verifyEqual(size(none.per_beat_points.leads), [0 numel(o.leads) 11]);
check_merge(tc, none.per_beat_points, none.global_points, none.leads);
end

function test_per_beat_points_only_from_the_per_beat_median(tc)
o = ecg_delineate_12lead(tc.TestData.x, tc.TestData.fs, tc.TestData.leads, fiducial_source = 'average');
tc.verifyEmpty(o.info.per_beat_points);
end

function n = check_merge(tc, pb, merged_global, merged_leads)
% The merge of the returned per-beat points pb is the merged output, exactly; n = [waves merged, kept]
[g, n] = merged_from_arrays(pb.global_points, pb.names, pb.average.global_points, pb.n_failed);
tc.verifyEqual(g, merged_global);
for i = 1 : numel(merged_leads)
    [g, m] = merged_from_arrays(reshape(pb.leads(:, i, :), [], numel(pb.names)), pb.names, pb.average.leads{i}, ...
        pb.n_failed);
    tc.verifyEqual(g, merged_leads{i});
    n = n + m;
end
end

function [out, n] = merged_from_arrays(points, names, average, n_failed)
% The documented merge, written from the help: points beats x points (NaN: missing), average the average beat's
% points (a point struct).
out = average; n = [0 0];
if isempty(points), return; end
waves = {{'p_onset', 'p_peak', 'p_offset'}, {'qrs_onset', 'qrs_offset'}, {'t_onset', 't_peak', 't_offset'}, ...
    {'u_onset', 'u_peak', 'u_offset'}};
order = {{'p_onset', 'p_peak', 'p_offset', 'qrs_onset'}, {'qrs_onset', 'qrs_offset'}, ...
    {'qrs_offset', 't_onset', 't_peak', 't_offset'}, {'t_offset', 'u_onset', 'u_peak', 'u_offset'}};
for w = 1 : numel(waves)
    wave = waves{w}(isfield(average, waves{w}));            % a point left out stays left out
    if isempty(wave), continue; end
    [~, col] = ismember(wave, names);
    v = points(:, col);
    whole = v(all(isfinite(v), 2), :);
    if 2*size(whole, 1) < size(points, 1) + n_failed
        n(2) = n(2) + 1;
        continue
    end
    new = out;
    for i = 1 : numel(wave)
        m = median(whole(:, i)) - 1;                        % 0-based sample
        r = round(m);
        if abs(m - fix(m)) == 0.5, r = 2*round(m/2); end    % half to even
        new.(wave{i}) = r + 1;
    end
    ok = true;
    for s = 1 : numel(order)
        if ~all(isfield(new, order{s})), continue; end
        q = cellfun(@(k) new.(k), order{s}, 'UniformOutput', false);
        ok = ok && (any(cellfun(@isempty, q)) || ~any(diff([q{:}]) < 0));
    end
    if ok, out = new; n(1) = n(1) + 1; end
end
end

% 01-04: compute_qt_rr_prior on records of fewer than three beats, without clusters, with an empty cluster

function test_compute_qt_rr_prior_degenerate_inputs(tc)
d = tc.TestData; x = d.ii; r = d.r; fs = d.fs;
n = numel(r); on = r - 20; off = r + 20; q = ones(1, n); rr = [diff(r), r(end) - r(end - 1)];
clus = [(1 : n - 2)', ones(n - 2, 1)];
full = compute_qt_rr_prior(x, r, on, off, q, rr, rr, clus, 1, fs, 10);
tc.verifyEqual(numel(full), 1); tc.verifyGreaterThan(full.num_beats, 0);
for m = 1 : 3
    if m < 3, c = zeros(0, 2); else, c = [1 1]; end
    pr = compute_qt_rr_prior(x, r(1 : m), on(1 : m), off(1 : m), q(1 : m), rr(1 : m), rr(1 : m), c, 1, fs, 10);
    tc.verifyEqual(numel(pr), 1); tc.verifyEqual(pr.num_beats, 0); tc.verifyTrue(isnan(pr.median_QT));
end
none = compute_qt_rr_prior(x, r, on, off, q, rr, rr, clus, [], fs, 10);     % the output was undefined
tc.verifyEqual(size(none), [1 0]);
tc.verifyTrue(isfield(none, 'median_QT'));
two = compute_qt_rr_prior(x, r, on, off, q, rr, rr, clus, [1 2], fs, 10);   % cluster 2 has no beat
tc.verifyEqual([two.cluster_id], [1 2]);
tc.verifyEqual(two(2).num_beats, full.num_beats); tc.verifyEqual(two(2).median_QT, full.median_QT);
end

% 01-51: the Gaussian-fit QT functions on a record with one detected beat, and with none

function test_qt_functions_one_beat(tc)
fs = 500; x = one_beat(fs);
w = warning('off', 'all'); tc.addTeardown(@() warning(w));
fid = qt_estimator_sum_of_gaussians(x, fs);
[qt_ml, qt_bys] = qt_analysis_gaussian_fit(x, fs);
qt_rr = qt_int_gaus_fit(x, fs, 'rr');
qt_k = qt_int_gaus_fit(x, fs, 'knots');
tc.verifyEqual(fid.R_peaks{1}, 251);
names = fieldnames(fid);
for i = 1 : numel(names)                                % one value per beat (the R-peak was read as a heart rate)
    tc.verifyEqual(numel(fid.(names{i}){1}), 1, names{i});
end
tc.verifyGreaterThan(fid.QT_ML{1}, 0.3); tc.verifyLessThan(fid.QT_ML{1}, 0.5);     % s
tc.verifyTrue(isnan(fid.QT_BYS{1}));                    % no prior from one beat
tc.verifyEqual(qt_ml{1}, fid.QT_ML{1}, 'AbsTol', 1e-9); tc.verifyTrue(isscalar(qt_bys{1}) && isnan(qt_bys{1}));
tc.verifyTrue(isscalar(qt_rr) && isnan(qt_rr));         % no RR interval: no segment, NaN
tc.verifyTrue(isscalar(qt_k) && isnan(qt_k));
end

function test_qt_functions_no_beat(tc)
z = zeros(1, 3000);
w = warning('off', 'all'); tc.addTeardown(@() warning(w));
fid = qt_estimator_sum_of_gaussians(z, 500);
[qt_ml, qt_bys] = qt_analysis_gaussian_fit(z, 500);
qt = qt_int_gaus_fit(z, 500, 'rr');
names = fieldnames(fid);
for i = 1 : numel(names)
    tc.verifyEmpty(fid.(names{i}){1}, names{i});
end
tc.verifyEmpty(qt_ml{1}); tc.verifyEmpty(qt_bys{1}); tc.verifyEmpty(qt);
end

% 01-52: ecg_waves_soi_k with one R-peak

function test_waves_soi_k_single_rpeak(tc)
d = tc.TestData; r = d.r(4);
for referenced = [true false]
    [P, Q, R, S, T] = ecg_waves_soi_k(d.ii, r, referenced);
    v = [P(:); Q(:); R(:); S(:); T(:)];
    v = v(isfinite(v));                                 % the Q, S and T points were knots of the whole record
    tc.verifyTrue(all(ismember(v, [0 r])));
end
end

% 01-55: keep of ecg_wave_components_nsca

function test_nsca_keep_is_a_count_of_the_leads(tc)
d = tc.TestData; x = d.x([1 2 8], :);
for bad = [4 -1 2.5]                                    % 4 stopped with an indexing error, -1 and 2.5 ran
    tc.verifyError(@() ecg_wave_components_nsca(x, d.r, struct(), keep = bad), 'ecg_wave_components_nsca:keep');
end
tc.verifyClass(ecg_wave_components_nsca(x, d.r, struct(), keep = 3), 'struct');
tc.verifyClass(ecg_wave_components_nsca(x, d.r, struct(), keep = 0), 'struct');
end

% E-F11: an invalid bayes_gate_ms is named as the caller passed it

function test_12lead_bayes_gate_ms_is_checked_by_name(tc)
d = tc.TestData;
gates = {0, -5, NaN, Inf, 'a', true, [10 20]};          % fusion_blue stopped about its "gate"
for i = 1 : numel(gates)
    tc.verifyError(@() ecg_delineate_12lead(d.x, d.fs, d.leads, wavedet = 'exclude', bayes_gate_ms = gates{i}), ...
        'ecg_delineate_12lead:param');
end
try
    ecg_delineate_12lead(d.x, d.fs, d.leads, wavedet = 'exclude', bayes_gate_ms = 0);
catch err
    tc.verifySubstring(err.message, 'bayes_gate_ms');
end
end

% E-F8: the notched mains frequency and the average beat's curves in info

function test_12lead_info_mains_hz_and_curves(tc)
d = tc.TestData; info = d.run.info;
tc.verifyTrue(isfield(info, 'mains_hz')); tc.verifyEmpty(info.mains_hz);   % no mains line in ecg_0006: no notch
tc.verifyTrue(all(isfield(info.curves, {'sv', 't_rms', 'p_rms', 't_search_end'})));
tc.verifyEqual(numel(info.curves.sv), size(d.run.avg_beat, 2));
notched = ecg_delineate_12lead(d.x, d.fs, d.leads, fiducial_source = 'average', mains = 50);
tc.verifyEqual(notched.info.mains_hz, 50);
off = ecg_delineate_12lead(d.x, d.fs, d.leads, fiducial_source = 'average', mains = []);
tc.verifyEmpty(off.info.mains_hz);
end
