function tests = test_v510_generic_other
% Regression tests of the v5.1.0 fixes in the generic tools other than the filters: the scale of the innovations
% filters (spatio_temp_innovs_flt_designer), its spectra plot and its error for an unknown spatial filter, a single
% channel in dimension_estimation, single directions in the subspace functions, the weights of
% robust_weighted_average for zero-variance ensembles, the lag tolerance of masked_lag_correlation, and boundary
% inputs (warping_transform, bp_filter_dft, instantaneous_signal_params, fuzzy_c_means,
% markov_model_next_state_gen, load_and_preprocess_ecg); the documented limits of the frozen gmm_pdf_fast. Mirrors
% python/tests/unit/test_v510_generic_other.py.
tests = functiontests(localfunctions);
end

function p = design()
p = struct('spatial_filter_type', 'BY_PASS', 'keep_mean', true, 'spectral_len', 512, 'filter_len', 512, ...
    'smooth_spectrum', false, 'spectral_averaging_method', 'MEAN', 'innovation_filter_type', 'LINEAR_PHASE', ...
    'plot_results', false, 'normalize_records', true);
end

% spatio_temp_innovs_flt_designer: unit-variance white noise through h has the variance of the records

function test_innovations_filter_reproduces_the_record_variance(tc)
rng(1);
for pole = [0 0.9] % white and AR(1) records
    recs = cell(1, 8);
    for k = 1 : 8
        r = filter(1, [1 -pole], randn(1, 20000));
        recs{k} = 3 * r / std(r, 1); % standard deviation 3 (the units are kept when not normalized)
    end
    for normalize = [true false]
        p = design(); p.normalize_records = normalize;
        [h, ~, S_mean] = spatio_temp_innovs_flt_designer(recs, p);
        target = 1; if ~normalize, target = 9; end
        % the spectra stay densities per rad/sample: their mean over the bins is the variance / (2 pi)
        tc.verifyEqual(2 * pi * mean(S_mean(1, :)), target, 'RelTol', 0.1);
        % filter_len = spectral_len: the energy of the taps is the variance (it was the variance / (2 pi))
        tc.verifyEqual(sum(h{1}.^2), target, 'RelTol', 0.1);
        tc.verifyEqual(sum(h{1}.^2), 2 * pi * mean(S_mean(1, :)), 'RelTol', 0.05);
        y = filter(h{1}, 1, randn(1, 200000));
        tc.verifyEqual(var(y), target, 'RelTol', 0.1); % it was target / (2 pi) = 0.16 target
    end
end
end

function test_innovations_min_phase_filter_has_the_same_scale(tc)
tc.assumeTrue(exist('firminphase', 'file') > 0, 'firminphase (DSP System Toolbox) is not available');
rng(2);
x = filter(1, [1 -0.5], randn(1, 20000));
p = design(); p.spectral_len = 129; p.filter_len = 129;
[h_lin, ~, S_mean] = spatio_temp_innovs_flt_designer(x, p);
p.innovation_filter_type = 'MIN_PHASE';
h_min = spatio_temp_innovs_flt_designer(x, p);
tc.verifyEqual(sum(h_min{1}.^2), sum(h_lin{1}.^2), 'RelTol', 1e-3);
tc.verifyEqual(sum(h_lin{1}.^2), 2 * pi * mean(S_mean), 'RelTol', 1e-9); % odd length: all the lags are kept
end

function test_innovations_spectra_plot_one_legend_entry_per_statistic(tc)
rng(3);
x = filter(1, [1 -0.5], randn(2, 4000), [], 2);
p = design(); p.spectral_len = 64; p.filter_len = 65; p.plot_results = true; p.fs = 100;
before = findall(groot, 'Type', 'figure');
spatio_temp_innovs_flt_designer(x, p);
new = setdiff(findall(groot, 'Type', 'figure'), before);
tc.addTeardown(@() close(new));
fig = [];
for k = 1 : numel(new)
    ax = findobj(new(k), 'Type', 'axes');
    if isscalar(ax) && strcmp(ax.Title.String, 'Estimated spectra using different methods')
        fig = new(k);
    end
end
tc.assertNotEmpty(fig);
ax = findobj(fig, 'Type', 'axes');
lg = findobj(fig, 'Type', 'legend');
tc.verifyEqual(lg.String, {'Max', 'Min', 'Mean', 'Median', 'Min-Max Avg.', 'Smoothed MEAN'});
ln = flipud(findobj(ax, 'Type', 'line')); % drawing order
tc.verifyEqual(numel(ln), 12); % two channels x six statistics
colours = cell2mat(get(ln, 'Color'));
% the two channel lines of a statistic share its color; the statistics differ
tc.verifyEqual(colours(1:2:end, :), colours(2:2:end, :));
tc.verifyEqual(size(unique(colours, 'rows'), 1), 6);
% frequency axis only: the first 'Max' line is channel 1 (the channels were swapped by fftshift)
[~, ~, ~, ~, S_max] = spatio_temp_innovs_flt_designer(x, setfield(p, 'plot_results', false)); %#ok<SFLD>
tc.verifyEqual(ln(1).YData, fftshift(10 * log10(S_max(1, :))), 'AbsTol', 1e-12);
% the legend entries are the first lines of six different plot calls
tc.verifyEqual(cell2mat(get(lg.PlotChildren, 'Color')), colours(1:2:end, :));
end

function test_innovations_unknown_filter_types_raise(tc)
x = sin(0 : 1999);
p = design(); p.spatial_filter_type = 'XYZ';
tc.verifyError(@() spatio_temp_innovs_flt_designer(x, p), 'spatio_temp_innovs_flt_designer:spatialFilterType');
p = design(); p.innovation_filter_type = 'XYZ';
try
    spatio_temp_innovs_flt_designer(x, p); msg = '';
catch err
    msg = err.message;
end
tc.verifySubstring(msg, 'Undefined innovations filter type');
end

% dimension_estimation: a single channel (as in Python, which raised an error)

function test_dimension_estimation_single_channel(tc)
x = cos(0.37 * (0 : 999).^1.1);
[lam, AIC, MDL, ~, ENSTh, ENS] = dimension_estimation(x, 0.1);
tc.verifyEqual(lam, var(x, 1), 'RelTol', 1e-12);
tc.verifyEqual(AIC, 0);
tc.verifyEqual(MDL, 0);
tc.verifyEqual(ENSTh, 1 + sqrt(1 / 1000), 'RelTol', 1e-12);
tc.verifyEqual(ENS, 1);
end

% subspace functions: a single direction is a column (the values of the Python 1-D inputs)

function test_single_directions_in_the_subspace_functions(tc)
a = [1; 0; 0]; b = [1; 1; 0]; % 45 degrees apart
[ang, th_min, th_max, th_mean, th_med] = column_subspace_angle(a, b);
tc.verifyEqual(ang, 45, 'AbsTol', 1e-12);
tc.verifyEqual([th_min, th_max, th_mean, th_med], 45 * ones(1, 4), 'AbsTol', 1e-12);
tc.verifyEqual(column_subspace_angle(a, eye(3)), [0 90 90], 'AbsTol', 1e-12);
[c, U, V] = subspace_principal_angles(a, b);
tc.verifyEqual(c, sqrt(0.5), 'AbsTol', 1e-12);
tc.verifySize(U, [3 1]); tc.verifySize(V, [3 1]);
[S, R, e] = subspace_mapping(2 * b, b);
tc.verifyEqual(S * R, 2, 'AbsTol', 1e-12); tc.verifyEqual(e, 0, 'AbsTol', 1e-12);
[U, Sg, V] = generalized_svd(b, eye(3), 1);
tc.verifySize(U, [3 3]); tc.verifySize(Sg, [3 1]); tc.verifySize(V, [1 1]);
tc.verifyEqual(U * Sg * V', b, 'AbsTol', 1e-12);
end

% robust_weighted_average: ensembles with a zero (floored) residual variance

function test_robust_weighted_average_of_zero_ensembles_is_zero(tc)
flags = {'includenan', 'omitnan'};
for f = 1 : 2
    for n = [3 4 100]
        [mn, vr_mn, md, vr_md, bb, vr_bb] = robust_weighted_average(zeros(n, 5), flags{f});
        out = {mn, vr_mn, md, vr_md, bb, vr_bb};
        for k = 1 : 6
            tc.verifyEqual(out{k}, zeros(1, 5)); % 'omitnan' gave NaN from four ensembles on
        end
    end
end
end

function test_robust_weighted_average_of_identical_tiny_ensembles(tc)
% identical ensembles of a tiny amplitude: every residual variance is at the floor (realmin), and their
% inverses overflowed when summed
row = 1e-160 * [1 -2 3 0.5];
flags = {'includenan', 'omitnan'};
for f = 1 : 2
    [mn, ~, md] = robust_weighted_average(repmat(row, 6, 1), flags{f});
    tc.verifyEqual(mn, row, 'RelTol', 1e-12);
    tc.verifyEqual(md, row, 'RelTol', 1e-12);
end
end

function test_robust_weighted_average_omitnan_nan_only_without_support(tc)
x = zeros(6, 4);
x(:, 4) = NaN; % no ensemble has the last sample
x(1, 1) = NaN;
[mn, ~, md] = robust_weighted_average(x, 'omitnan');
tc.verifyEqual(mn, [0 0 0 NaN]);
tc.verifyEqual(md, [0 0 0 NaN]);
end

function test_robust_weighted_average_weights_are_inverse_variances(tc)
% deterministic ensembles with different noise levels: the estimate equals the explicit weighted sum
t = 0 : 39;
s = sin(2 * pi * t / 40);
a = [0.01 0.1 0.5 2.0];
x = zeros(4, 40);
for k = 1 : 4
    x(k, :) = s + a(k) * cos(1.7 * t + k - 1);
end
vr = var(x - mean(x, 1), [], 2);
expected = (1 ./ vr)' * x / sum(1 ./ vr);
tc.verifyEqual(robust_weighted_average(x), expected, 'RelTol', 1e-12, 'AbsTol', 1e-14);
tc.verifyEqual(robust_weighted_average(x, 'omitnan'), expected, 'RelTol', 1e-12, 'AbsTol', 1e-14);
end

% masked_lag_correlation: only the integer lags inside the tolerance are searched

function test_masked_lag_correlation_keeps_the_lag_within_the_tolerance(tc)
x = repmat([1 -1 2 5], 1, 20); % period 4: correlation 1 at lag 4
[c, lag] = masked_lag_correlation(x, 100, 3, band_hz=[]);
tc.verifyEqual(lag, 3); % within 8 % of 3 (lag 4 was returned, with correlation 1)
tc.verifyLessThan(c, 0.5);
[c4, lag4] = masked_lag_correlation(x, 100, 4, band_hz=[]);
tc.verifyEqual(lag4, 4); tc.verifyEqual(c4, 1, 'AbsTol', 1e-12);
% a wider tolerance (40 %: 1.8 to 4.2) reaches lag 4
[~, lag] = masked_lag_correlation(x, 100, 3, band_hz=[], tol_pct=40);
tc.verifyEqual(lag, 4);
end

function test_masked_lag_correlation_candidate_lags(tc)
x = cos(0.3 * (0 : 399).^1.2);
    function [c, lag] = best(L, tol)
        [c, lag] = masked_lag_correlation(x, 100, L, band_hz=[], min_samples_ms=0, tol_pct=tol);
    end
    function [c, lag] = at(lags)
        c = -inf; lag = NaN;
        for l = lags
            v = best(l, 0);
            if v > c, c = v; lag = l; end
        end
    end
% 25 at 8 %: 23.0 to 27.000000000000004, the integers 23..27 (the bounds are kept)
[c, lag] = best(25, 8); [cr, lr] = at(23 : 27);
tc.verifyEqual(lag, lr); tc.verifyEqual(c, cr);
% 30 at 8 %: 27.6 to 32.4, the integers 28..32 (27 and 33 were searched too)
[c, lag] = best(30, 8); [cr, lr] = at(28 : 32);
tc.verifyEqual(lag, lr); tc.verifyEqual(c, cr);
% no integer inside the tolerance: the integer nearest to the lag (half up)
cases = [3.5 4; 1.4 1; 2.5 3; 6.4 6];
for k = 1 : size(cases, 1)
    [c, lag] = best(cases(k, 1), 8);
    tc.verifyEqual(lag, cases(k, 2));
    tc.verifyEqual(c, best(cases(k, 2), 0));
end
end

% boundary inputs

function test_warping_transform_of_one_sample_is_the_identity(tc)
tc.verifyEqual(warping_transform(1, 1, 1), 1); % it was 0
tc.verifyEqual(warping_transform(1, 1, 3), 1);
tc.verifyEqual(warping_transform(1, 1, '2'), 1);
try
    warping_transform(1, 5, 1); msg = ''; % one sample cannot be stretched
catch err
    msg = err.message;
end
tc.verifySubstring(msg, 'monotonically increasing');
end

function test_bp_filter_dft_negative_lower_edge_is_dc(tc)
x = 1 + cos(2 * pi * 0.2 * (0 : 9)); % DC and the bin 2 of 10
tc.verifyEqual(bp_filter_dft(ones(1, 10), -0.1, 0.3), ones(1, 10), 'AbsTol', 1e-12); % zeros in Python
tc.verifyEqual(bp_filter_dft(x, -0.1, 0.3), bp_filter_dft(x, 0, 0.3), 'AbsTol', 1e-12);
tc.verifyEqual(bp_filter_dft(x, -0.1, 0.3), x, 'AbsTol', 1e-12);
tc.verifyEqual(bp_filter_dft(x, -0.2, 0.1), ones(1, 10), 'AbsTol', 1e-12); % DC only
tc.verifyEqual(bp_filter_dft(x, -0.2, -0.1), zeros(1, 10)); % empty band
% up to the Nyquist frequency: everything but the Nyquist bin itself (half-open band)
alt = (-1).^(0 : 9);
tc.verifyEqual(bp_filter_dft(x + alt, -0.1, 0.5), x, 'AbsTol', 1e-12);
% zero-padded variant, N = 20: bins 0..5 of 20 (the component at 0.2 is bin 4)
tc.verifyEqual(bp_filter_dft_varlen(x, -0.1, 0.3, 20), bp_filter_dft_varlen(x, 0, 0.3, 20), 'AbsTol', 1e-12);
tc.verifyGreaterThan(max(abs(bp_filter_dft_varlen(x, -0.1, 0.3, 20))), 0.5);
end

function test_instantaneous_signal_params_of_one_sample(tc)
[A, f0, bw, fskew, sk, kt, f_hilbert, A_hilbert] = instantaneous_signal_params(2, 100, 1, 1, 0); % it was an error
out = {A, f0, bw, fskew, sk, kt, f_hilbert, A_hilbert};
for k = 1 : 8
    tc.verifySize(out{k}, [1 1]);
end
tc.verifyTrue(isnan(f_hilbert)); % no phase derivative
tc.verifyEqual(A, 2); tc.verifyEqual(A_hilbert, 2);
[~, ~, ~, ~, ~, ~, f_hilbert] = instantaneous_signal_params([1 -1], 100, 1, 1, 0);
tc.verifySize(f_hilbert, [1 2]); tc.verifyTrue(all(isfinite(f_hilbert)));
end

function test_fuzzy_c_means_needs_one_iteration(tc)
data = [0; 0.1; 0.2; 5; 5.1; 5.2];
tc.verifyError(@() fuzzy_c_means(data, 2, [], 0), 'fuzzy_c_means:maxIter'); % the outputs were unassigned
tc.verifyError(@() fuzzy_c_means(data, 2, [], -1), 'fuzzy_c_means:maxIter');
rng(0);
[centers, U, obj] = fuzzy_c_means(data, 2, [], 1);
tc.verifySize(centers, [2 1]); tc.verifySize(U, [2 6]); tc.verifySize(obj, [1 1]);
end

function test_markov_model_next_state_gen_checks_state_and_row(tc)
stm = [0 1; 1 0];
bad = {0, 3, 1.5, NaN, [1 2]};
for k = 1 : numel(bad)
    tc.verifyError(@() markov_model_next_state_gen(stm, bad{k}), 'markov_model_next_state_gen:state');
end
tc.verifyError(@() markov_model_next_state_gen([0.5 0.7; 1 0], 1), 'markov_model_next_state_gen:stm'); % accepted
tc.verifyError(@() markov_model_next_state_gen([0.5 0.2; 1 0], 1), 'markov_model_next_state_gen:stm'); % any draw
tc.verifyError(@() markov_model_next_state_gen([1.5 -0.5; 1 0], 1), 'markov_model_next_state_gen:stm');
tc.verifyError(@() markov_model_next_state_gen([NaN 1; 1 0], 1), 'markov_model_next_state_gen:stm');
try
    markov_model_next_state_gen([0.5 0.7; 1 0], 1); msg = '';
catch err
    msg = err.message;
end
tc.verifyEqual(msg, 'STM rows must sum to 1');
% only the row of the current state is checked
tc.verifyEqual(markov_model_next_state_gen([0 1; 3 4], 1), 2);
% a refused call leaves the random stream unchanged
rng(5);
seq = zeros(1, 5);
for k = 1 : 5, seq(k) = markov_model_next_state_gen(ones(3) / 3, 1); end
rng(5);
tc.verifyError(@() markov_model_next_state_gen(stm, 8), 'markov_model_next_state_gen:state');
again = zeros(1, 5);
for k = 1 : 5, again(k) = markov_model_next_state_gen(ones(3) / 3, 1); end
tc.verifyEqual(again, seq);
end

function [file, data] = record(tc, names)
folder = tempname; mkdir(folder);
tc.addTeardown(@() rmdir(folder, 's'));
data = reshape(1 : 4 * numel(names), 4, numel(names))';
rec = struct('data', data, 'fs', 500, 'channel_names', strjoin(names, ','), 'units', 'uV');
file = fullfile(folder, 'rec.mat');
save(file, '-struct', 'rec');
end

function test_load_and_preprocess_ecg_ambiguous_and_repeated_leads(tc)
[file, data] = record(tc, {'I', 'AVR', 'aVR'});
tc.verifyError(@() load_and_preprocess_ecg(file, {'I', 'aVR'}), 'load_and_preprocess_ecg:leads'); % the first was taken
tc.verifyError(@() load_and_preprocess_ecg(file, {'I', 'AVR', 'aVR'}), 'load_and_preprocess_ecg:leads');
try
    load_and_preprocess_ecg(file, {'I', 'aVR'}); msg = '';
catch err
    msg = err.message;
end
tc.verifySubstring(msg, 'More than one channel is named avr');
tc.verifyEqual(load_and_preprocess_ecg(file, {'i'}), data(1, :)); % the ambiguous lead is not asked
[file, data] = record(tc, {'I', 'II', 'V1'});
try
    load_and_preprocess_ecg(file, {'II', 'I', 'ii'}); msg = ''; % one channel was copied twice
catch err
    msg = err.message;
end
tc.verifySubstring(msg, 'A lead is given twice in lead_list (ii)');
tc.verifyEqual(load_and_preprocess_ecg(file, ["v1", "I"]), data([3 1], :));
end

% frozen LSIM family: the documented behavior is unchanged (help and TODO notes only)

function test_gmm_pdf_fast_documented_padding_and_limits(tc)
% channel 1: two dimensions (first observation v); channel 2: one dimension at its mean
two_channels = @(v) gmm_pdf_fast(ones(2, 1), zeros(3, 1), ones(3, 1), [v; 0; 0], [1; 1], [0; 2; 3], [1; 1]);
tc.verifyEqual(two_channels(0), [1 / (2 * pi); 1 / sqrt(2 * pi)], 'RelTol', 1e-12);
% TODO note (kept): a huge residual in channel 1 cancels the terms of channel 2 in the cumulative sum
p = two_channels(1e9);
tc.verifyEqual(p(2), 1, 'RelTol', 1e-12);
% unused component slots (K = [2; 1]) are padded with variance 1; a zero variance there gives NaN
P = zeros(2, 1, 2); P(1, 1, :) = 0.5; P(2, 1, 1) = 1;
sig = ones(2, 1, 2);
ok = gmm_pdf_fast(P, zeros(2, 1, 2), sig, zeros(2, 1), [1; 1], [0; 1; 2], [2; 1]);
tc.verifyEqual(ok, [1; 1] / sqrt(2 * pi), 'RelTol', 1e-12);
sig(2, 1, 2) = 0;
bad = gmm_pdf_fast(P, zeros(2, 1, 2), sig, zeros(2, 1), [1; 1], [0; 1; 2], [2; 1]);
tc.verifyTrue(isnan(bad(2)));
tc.verifyEqual(bad(1), 1 / sqrt(2 * pi), 'RelTol', 1e-12);
end
