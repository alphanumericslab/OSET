function tests = test_lsim
% LSIM ECG delineation chain: fuzzy c-means, the chmm-lsim functions, the
% delineators and the feature-extraction runners
tests = functiontests(localfunctions);
end

function d = samples()
p = oset_ref.paths();
d = fullfile(fileparts(fileparts(p.inputs)), '..', 'datasets', 'sample-data');
end

function [d, s] = two_state(n, k, seed)
rng(seed);
d = [0.1*rand(1, k), 1 + rand(1, n - k)];
s = [0.2*rand(1, k), 2 + rand(1, n - k)];
end

function m = model()
tr = [0.9 0.1; 0 1];
m.transition_matrices_IM_cell = {tr, tr; tr, tr};
m.pi_0_lsim = {[1; 0]; [1; 0]};
m.coupling_tetha_IM = 0.5*ones(2);
g1(1).P = 1; g1(1).sigma(1).x = 0.01; g1(1).mu(1).x = 0.05;
g1(2).P = 1; g1(2).sigma(1).x = 0.1; g1(2).mu(1).x = 1.5;
g2(1).P = 1; g2(1).sigma(1).x = 0.01; g2(1).mu(1).x = 0.1;
g2(2).P = 1; g2(2).sigma(1).x = 0.1; g2(2).mu(1).x = 2.5;
m.gmm_para_lsim = {struct('gmm_para', g1); struct('gmm_para', g2)};
end

function test_fuzzy_c_means_matches_fcm(tc)
rng(1); X = [randn(40, 2); randn(40, 2) + 6];
rng(0); [c1, U1] = fuzzy_c_means(X, 2, 2, 100);
tc.verifyEqual(sum(U1, 1), ones(1, 80), 'AbsTol', 1e-12);
[~, label] = max(U1);
tc.verifyEqual(numel(unique(label(1:40))), 1);
tc.verifyNotEqual(label(1), label(end));
if exist('fcm', 'file') == 2 % Fuzzy Logic Toolbox: identical results
    rng(0); [c2, U2] = fcm(X, fcmOptions(NumClusters=2, MaxNumIteration=100, Exponent=2, Verbose=0));
    tc.verifyEqual(c1, c2, 'AbsTol', 1e-12);
    tc.verifyEqual(U1, U2, 'AbsTol', 1e-12);
end
tc.verifyError(@() fuzzy_c_means(X, 2, 1), ?MException);
end

function [c, U] = fcm_scaled(X, m, scale, max_iter, min_improvement)
% fuzzy_c_means of scale * X from rng(0), the stopping threshold (units^2 at scale 1) scaled with the data, centers
% sorted; centers / scale and the memberships in the order of the sorted centers (as the Python _fcm).
rng(0);
[c, U] = fuzzy_c_means(scale * X, 2, m, max_iter, min_improvement * scale ^ 2);
[~, order] = sort(c(:, 1));
c = c(order, :) / scale;
U = U(order, :);
end

function test_fuzzy_c_means_is_scale_invariant(tc)
% x and 1000 x (e.g. mV and uV): the same centers (relative) and memberships; with an exponent close to 1 the
% terms dist^(-2/(m-1)) underflow at 1000 x, which made every center and membership NaN (pre-release review,
% item 17); the default exponent 2 is the control (as the Python test).
X = [0; 10; 20; 30];
for m = [1.001 1.01 2]
    [c1, U1] = fcm_scaled(X, m, 1, 10, 1e-5);
    for scale = [1e-3 1e3 1e6]
        [c, U] = fcm_scaled(X, m, scale, 10, 1e-5);
        tc.verifyTrue(all(isfinite([c(:); U(:)])), sprintf('finite at m %g, scale %g', m, scale));
        tc.verifyEqual(sum(U, 1), ones(1, 4), 'AbsTol', 1e-12);
        tc.verifyEqual(c, c1, 'RelTol', 1e-9);
        tc.verifyEqual(U, U1, 'AbsTol', 1e-9);
    end
    if m < 2
        tc.verifyEqual(c1, [5; 25], 'RelTol', 1e-9);
    end
end
end

function test_fuzzy_c_means_ties(tc)
% An observation midway between two symmetric clusters has memberships 1/2 and 1/2 (exponent 1.5, where this
% symmetric partition is stable); at 1e100 every dist^-4 underflows and the memberships come from the distances
% relative to the nearest center. Iterated to a tight threshold (the tie is reached at convergence).
X = [0; 1; 5; 9; 10];
tight = 1e-14;                   % units^2 at scale 1
conv = 1e-6;                     % unitless: agreement reached at that threshold
[c1, U1] = fcm_scaled(X, 1.5, 1, 500, tight);
for scale = [1 1e100]
    [c, U] = fcm_scaled(X, 1.5, scale, 500, tight);
    tc.verifyTrue(all(isfinite([c(:); U(:)])));
    tc.verifyEqual(sum(U, 1), ones(1, 5), 'AbsTol', 1e-12);
    tc.verifyEqual(U(:, 3), [0.5; 0.5], 'AbsTol', conv);
    tc.verifyEqual(c(1) + c(2), 10, 'RelTol', conv);    % symmetric about 5
    tc.verifyEqual(c, c1, 'RelTol', conv);
    tc.verifyEqual(U, U1, 'AbsTol', conv);
end
end

function test_fuzzy_c_means_observation_on_a_center(tc)
% Observations exactly on a center (repeated values) get full membership of it, at any scale.
X = [0; 0; 0; 10; 10; 10];
for scale = [1 1e3]
    [c, U] = fcm_scaled(X, 1.01, scale, 50, 1e-5);
    tc.verifyTrue(all(isfinite([c(:); U(:)])));
    tc.verifyEqual(c, [0; 10], 'AbsTol', 1e-9);
    tc.verifyEqual(U, [1 1 1 0 0 0; 0 0 0 1 1 1], 'AbsTol', 1e-12);
end
end

function test_em_lsim_equivalent_hmm_and_viterbi(tc)
[d, s] = two_state(40, 15, 0);
extra = struct('sigma_diag', 1, 'plot', 0, 'check_convergence', 1, 'left2right', 1);
[pi0, coup, trans, gmm, AIC, ll] = em_lsim({d; s}, [2 2], [1 1], 5, extra, model());
tc.verifyEqual(sum(coup, 1), [1 1], 'AbsTol', 1e-12);
tc.verifyGreaterThanOrEqual(ll(2), ll(1));
tc.verifyEqual(numel(AIC), numel(ll));
[pe, ce, te, ge, idx] = im_para_eqhmm(pi0, gmm, coup, trans);
tc.verifyEqual(sum(te{1}, 2), ones(4, 1), 'AbsTol', 1e-12);
tc.verifyEqual(size(idx), [2 4]);
[~, X] = viterbi_chmm(pe, ce, te, ge, {[d; s]});
tc.verifyEqual([X(1) X(end) find(X == 4, 1)], [1 4 16]);
end

function test_gmm_pdfs_agree(tc)
P = zeros(1, 2, 2); P(1, 1, :) = [0.3 0.7]; P(1, 2, :) = [1 0];
mu = zeros(2, 2, 2); mu(:, 1, 1) = [0; 0.5]; mu(:, 1, 2) = [1; -1]; mu(:, 2, 1) = [2; 0];
v = ones(2, 2, 2); v(:, 1, 1) = [1; 0.4]; v(:, 1, 2) = [2; 1.5]; v(:, 2, 1) = [0.5; 1];
full = zeros(2, 2, 2, 2);
for s = 1:2, for k = 1:2, full(:, :, s, k) = diag(v(:, s, k)); end, end
Y = [0.1 1.2 NaN 2; 0.4 -0.3 0.2 NaN];
a = gmm_pdf_fast(P, mu, v, Y, 2, [0; 2], 2);
b = gmm_pdf(P, mu, full, Y, 2, [0; 2], 2);
tc.verifyEqual(a, b, 'RelTol', 1e-12);
end

function test_gmm_pdf_all_missing_observation_errors(tc)
% matlab_issues item 107: an observation with all dimensions missing errors
% (mvnpdf with no columns), as in the Python port; gmm_pdf_fast does not
Y = [0.1 NaN 0.3; 0.4 NaN NaN];
tc.verifyError(@() gmm_pdf(1, zeros(2, 1), eye(2), Y, 1, [0; 2], 1), ...
    'stats:mvnpdf:TooFewDimensions');
b = gmm_pdf_fast(1, zeros(2, 1), ones(2, 1), Y, 1, [0; 2], 1);
tc.verifyTrue(all(isfinite(b)));
end

function test_em_lsim_requires_plot_field(tc)
% matlab_issues item 107: extra.plot is read without isfield (as Python)
[d, s] = two_state(40, 15, 0);
extra = struct('sigma_diag', 1, 'check_convergence', 1, 'left2right', 1);
tc.verifyError(@() em_lsim({d; s}, [2 2], [1 1], 5, extra, model()), ?MException);
end

function test_lsim_fit_detect_finds_transitions(tc)
obs = cell(2, 6); i1 = cell(1, 6); i2 = cell(1, 6);
for b = 1:6
    [d, s] = two_state(29 + b, 11 + b, 11 + b);
    obs{1, b} = d; obs{2, b} = s; h = floor(numel(d)/2);
    i1{b} = [d(1:h); s(1:h)]; i2{b} = [d(h:end); s(h:end)];
end
on = lsim_fit_detect(obs, 'qrson', i1, i2);
tc.verifyEqual(on(:, 1)', 13:18);
off = lsim_fit_detect(obs, 'off', i1, i2);
tc.verifyEqual(off(:, 1)', 12:17);
end

function test_ecg_delineate_lsim_matches_the_expert_annotations(tc)
rec = load(fullfile(samples(), 'ecg_0005.mat'));
fs = rec.fs; n0 = min(rec.ann_p_on) - fs; n1 = max(rec.ann_t_off) + fs;
x = rec.data(1, n0+1:n1);
rng(0); [pos, ef] = ecg_delineate_lsim(x, fs);
tc.verifyEqual(ef.status, 'succeeded');
[~, k] = min(abs(pos.R(:) - (rec.ann_r - n0)), [], 1);
tc.verifyLessThan(1000*median(abs(pos.QRSon(k) - (rec.ann_qrs_on - n0)), 'omitnan')/fs, 40);
tc.verifyLessThan(1000*median(abs(pos.Toff(k) - (rec.ann_t_off - n0)), 'omitnan')/fs, 40);
rng(0); pos_long = ecg_delineate_lsim_long(x, fs);
tc.verifyEqual(pos_long.QRSon, pos.QRSon);
tc.verifyError(@() ecg_delineate_lsim(x, fs, [], 0, 0, [], [], [], [], 'none', 'bogus'), ?MException);
end

function test_failed_lsim_decoding_becomes_the_block_end(tc)
% matlab_issues item 77 (kept, TODO in the help): a NaN decoding becomes the
% last sample of the search block (min(length(this_index), NaN)), as a
% decoding past the block end; no NaN, no flag. lsim_fit_detect is shadowed
% by a deterministic stub (the block midpoint; FAIL for the first beat of
% each 'qrsoff' call).
stub_dir = tc.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
fid = fopen(fullfile(stub_dir, 'lsim_fit_detect.m'), 'w');
fprintf(fid, '%s\n', 'function v = lsim_fit_detect(obs, type_det, ~, ~)', ...
    'B = size(obs, 2); v = zeros(B, 2);', ...
    'for b = 1:B, v(b, :) = ceil(numel(obs{1, b})/2); end', ...
    'if strcmp(type_det, ''qrsoff'') && B > 0, v(1, :) = getappdata(0, ''oset_test_lsim_fail''); end', ...
    'end');
fclose(fid);
tc.applyFixture(matlab.unittest.fixtures.PathFixture(stub_dir));
tc.addTeardown(@() rmappdata(0, 'oset_test_lsim_fail'));
rec = load(fullfile(samples(), 'ecg_0005.mat'));
fs = rec.fs; n0 = min(rec.ann_p_on) - fs; n1 = max(rec.ann_t_off) + fs;
x = rec.data(1, n0+1:n1);
fails = [5, NaN, 1e6]; % ok, failed, past the block end
pos = cell(1, 3);
for k = 1:3
    setappdata(0, 'oset_test_lsim_fail', fails(k));
    rng(0); pos{k} = ecg_delineate_lsim(x, fs);
end
for f = {'Pon', 'P', 'Poff', 'QRSon', 'QRSoff', 'Ton', 'T', 'Toff'}
    tc.verifyEqual(pos{2}.(f{1}), pos{3}.(f{1}));
end
tc.verifyEqual(isnan(pos{2}.QRSoff), isnan(pos{1}.QRSoff));
tc.verifyFalse(isequaln(pos{2}.QRSoff, pos{1}.QRSoff));
end

function test_delineation_follows_the_global_random_stream(tc)
% matlab_issues item 139 (kept, TODO in the help): the fuzzy c-means
% initialization draws from the global stream: the same seed gives the same
% delineation (also the same as Python), another seed can differ (ecg_0006
% lead III, with post-processing: seeds 0 and 2).
s = load(fullfile(samples(), 'ecg_0006.mat'));
x = s.data(3, :)/1000;
seeds = [0, 0, 2];
pos = cell(1, 3);
for k = 1:3
    rng(seeds(k)); pos{k} = ecg_delineate_lsim(x, 500, [], 1, 1);
end
f = {'Pon', 'P', 'Poff', 'QRSon', 'QRSoff', 'Ton', 'T', 'Toff'};
same = false(1, numel(f));
for i = 1:numel(f)
    tc.verifyEqual(pos{1}.(f{i}), pos{2}.(f{i}));
    same(i) = isequaln(pos{1}.(f{i}), pos{3}.(f{i}));
end
tc.verifyFalse(all(same));
end

function test_load_and_preprocess_ecg_and_feature_runners(tc)
% the OSET MAT-file record ecg_0006 (int16 samples, adc_gain 1000 per mV, units mV)
leads = {"I", "II", "III", "aVR", "aVL", "aVF", "V1", "V2", "V3", "V4", "V5", "V6"};
entry = dir(fullfile(samples(), 'ecg_0006.mat'));
[data, fs, name] = load_and_preprocess_ecg(entry, leads);
s = load(fullfile(samples(), 'ecg_0006.mat'));
tc.verifyEqual({name, fs, size(data)}, {'ecg_0006', 500, [12 5000]});
tc.verifyEqual(data, s.data, 'AbsTol', 1e-9);
tc.verifyEqual(load_and_preprocess_ecg(fullfile(samples(), 'ecg_0006.mat'), leads), data); % a file path
d2 = load_and_preprocess_ecg(entry, {'V6', 'I'}); % char cells
tc.verifyEqual(d2, s.data([12 1], :), 'AbsTol', 1e-9);
d3 = load_and_preprocess_ecg(entry, {"V6", "I"}); % string cells (open issue 13)
tc.verifyEqual(d3, d2);
tc.verifyEqual(ecg_angle_features(data(1:2, :), fs, 0.5, 40, 0.3, 0.15, {"I", "II"}, 1), NaN(1, 18)); % missing aVF (open issue 12)
[~, failed] = evalc('ecg_angle_features(data(1:2, :), fs, 0.5, 40, 0.3, 0.15, {"I", "II", "aVF"}, 1)'); % no row for aVF: caught
tc.verifyEqual(failed, NaN(1, 18));
tc.verifyError(@() load_and_preprocess_ecg(entry, {'I', 'X'}), ?MException);
out = tempname; mkdir(out);
rng(42);
T = extract_ecg_features_leadwise('ecg_0006', data(1:2, :)/1000, fs, 1.2, 1, 0.3, 0.7, 50, 0, 3, {"I", "II"}, out);
tc.verifyEqual(size(T), [4, 1 + 12 + 2 + 29 + 32 + 12 + 3 + 3 + 50]);
tc.verifyTrue(isfile(fullfile(out, 'ecg_0006_features_leadwise.csv')));
rng(42);
extract_ecg_features_multileads('ecg_0006', data, fs, 0.5, 40, 0.3, 0.15, leads, 1, out);
tc.verifyTrue(isfile(fullfile(out, 'ecg_0006_features_multileads.csv')));
end

function test_load_and_preprocess_ecg_oset_record_needs_its_variables(tc)
leads = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
s = load(fullfile(samples(), 'ecg_0006.mat'));
d = tempname; mkdir(d);
r = rmfield(s, 'units'); %#ok<NASGU> saved below: the units are never assumed
save(fullfile(d, 'no_units.mat'), '-struct', 'r', '-v4');
tc.verifyError(@() load_and_preprocess_ecg(fullfile(d, 'no_units.mat'), leads), 'load_and_preprocess_ecg:record');
r = s; r.units = 'mV'; %#ok<NASGU> one unit for all the channels
save(fullfile(d, 'one_unit.mat'), '-struct', 'r', '-v4');
tc.verifyEqual(load_and_preprocess_ecg(fullfile(d, 'one_unit.mat'), leads), ...
    load_and_preprocess_ecg(fullfile(samples(), 'ecg_0006.mat'), leads));
end

function test_load_and_preprocess_ecg_wfdb_record_equals_oset_record(tc)
% the same record written as a WFDB record (format 16, 1000 adu/mV) is read with WFDB-x: same samples
tc.assumeTrue(wfdbx_available(), 'WFDB-x for MATLAB (wfdbx) is not on the path');
leads = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
s = load(fullfile(samples(), 'ecg_0006.mat'));
d = tempname; mkdir(d);
wfdbx.write_record(fullfile(d, 'rec'), s.data', 500, 'fmt', 16, 'gains', 1000, 'adcres', 16, ...
    'units', 'mV', 'names', strsplit(s.channel_names, ','));
ref = load_and_preprocess_ecg(fullfile(samples(), 'ecg_0006.mat'), leads);
[x, fs, name] = load_and_preprocess_ecg(fullfile(d, 'rec.hea'), leads);
tc.verifyEqual({name, fs}, {'rec', 500});
tc.verifyEqual(x, ref);
tc.verifyEqual(load_and_preprocess_ecg(dir(fullfile(d, 'rec.dat')), leads), ref);
end

function test_chmm_cartesian_product_matches_im_para_eqhmm(tc)
[d, s] = two_state(40, 15, 0);
extra = struct('sigma_diag', 1, 'plot', 0, 'check_convergence', 1, 'left2right', 1);
[pi0, coup, trans, gmm] = em_lsim({d; s}, [2 2], [1 1], 5, extra, model());
[pe, ~, te, ~, ~, pi_chmm, trans_chmm, gmm_chmm] = im_para_eqhmm(pi0, gmm, coup, trans);
[pc, cc, tc2, ~, idx] = chmm_cartesian_product(pi_chmm, trans_chmm, gmm_chmm);
tc.verifyEqual(tc2{1}, te{1}, 'AbsTol', 1e-15);
tc.verifyEqual(pc{1}, pe{1}, 'AbsTol', 1e-15);
tc.verifyEqual([cc, size(idx)], [1 2 4]);
end

function test_extract_ecg_features_writes_the_tables(tc)
out = tempname;
rng(42);
evalc('extract_ecg_features(fullfile(samples(), ''ecg_0006.mat''), out)');
tc.verifyTrue(isfile(fullfile(out, 'leadwise_features', 'ecg_0006_features_leadwise.csv')));
tc.verifyTrue(isfile(fullfile(out, 'multileads_features', 'ecg_0006_features_multileads.csv')));
% the reference tables (tests/reference/data/extract_ecg_features/ecg_0006, default options)
ref = fullfile(fileparts(samples()), '..', 'tests', 'reference', 'data', 'extract_ecg_features', 'ecg_0006');
for kind = {'leadwise', 'multileads'}
    f = fullfile([kind{1} '_features'], ['ecg_0006_features_' kind{1} '.csv']);
    tc.verifyEqual(fileread(fullfile(out, f)), fileread(fullfile(ref, f)), f); % exact, the same text
end
tc.verifyError(@() extract_ecg_features(fullfile(samples(), 'ecg_0006.mat'), out, ...
    'Pre_R_peak_segment', 0.5), ?MException);
tc.verifyError(@() extract_ecg_features(fullfile(tempname, 'missing'), out), ?MException);
end
