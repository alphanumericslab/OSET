% example_lsim_building_blocks - The building blocks of LSIM-Deli: latent structure influence models, fuzzy c-means and the long-record delineator.
%
% LSIM-Deli (ecg_delineate_lsim, Sajjad Karimi and Reza Sameni) decodes the
% transitions between the isoelectric and active parts of the ECG waves with
% a latent structure influence model (LSIM). This example trains an LSIM on a
% toy two-channel signal (em_lsim), builds its equivalent HMM (im_para_eqhmm,
% chmm_cartesian_product), decodes it (viterbi_chmm, with the emission
% probabilities of gmm_pdf_fast and gmm_pdf), runs lsim_fit_detect, and on
% sample record ecg_0005 runs ecg_delineate_lsim_long (compared with the
% expert annotations) and fuzzy_c_means.
%
% Revision History:
%   2026: First release. Python twin: python/examples/ecg/example_lsim_building_blocks.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Overview
% LSIM-Deli (`ecg_delineate_lsim`, Sajjad Karimi and Reza Sameni; see docs/lsim-deli/README.md) groups the beats
% into morphology clusters with fuzzy c-means (`fuzzy_c_means`), computes two features around each wave (a
% difference feature and a local standard deviation), and decodes the transition between the isoelectric and the
% active part of the wave with a two-channel latent structure influence model (LSIM): a network of coupled hidden
% Markov models, one per feature channel, whose states influence each other through coupling coefficients.
%
% This example opens the box on a toy two-channel signal, then runs the pieces on a real ECG:
%
% 1. an LSIM with two states per channel is trained by expectation-maximization (`em_lsim`);
% 2. it is converted into its equivalent hidden Markov model on the joint states (`im_para_eqhmm`, which builds
%    the Cartesian product of the channel states with `chmm_cartesian_product`);
% 3. the most likely joint state sequence is decoded with the Viterbi algorithm (`viterbi_chmm`); the emission
%    probabilities are those of Gaussian mixture models, `gmm_pdf_fast` (diagonal covariances) or `gmm_pdf` (full
%    covariances);
% 4. `lsim_fit_detect` runs these steps for every beat, as the delineator does;
% 5. on sample record ecg_0005 (QT Database, 250 Hz), the beats are clustered with `fuzzy_c_means` and the record is
%    delineated with `ecg_delineate_lsim_long`, the variant for long recordings (Holter, exercise and stress tests),
%    which adds a prior on the QT/RR relation, and compared with the manual annotations of the record.
%
% What to look for: the log-likelihood that increases over the EM iterations, the decoded states that switch at the
% transition of the toy signal (sample 16), the identical emission probabilities of `gmm_pdf_fast` and `gmm_pdf`, the
% fiducial points of the long-record delineator against the experts, and the morphology clusters of the beats. What
% to try: move the transition of the toy signal, change the number of morphology clusters, or compare
% `ecg_delineate_lsim_long` with `ecg_delineate_lsim` beat by beat.
%
% The random draws (the toy signal and the fuzzy c-means initialization) are uniform draws after rng(0), the same in
% MATLAB and Python, so both versions print the same numbers.
%
% References: S. Karimi and M. B. Shamsollahi, "Tractable maximum likelihood estimation for latent structure
% influence models with applications to EEG & ECoG processing," IEEE Trans. Pattern Anal. Mach. Intell.,
% 45(8):10466-10477, 2023, doi:10.1109/TPAMI.2023.3244130 (the LSIM); LSIM-Deli by S. Karimi and R. Sameni, 2024
% (docs/lsim-deli/README.md). J. C. Bezdek, R. Ehrlich and W. Full, "FCM: the fuzzy c-means clustering algorithm,"
% Comput. Geosci., 10(2-3):191-203, 1984, doi:10.1016/0098-3004(84)90020-7. P. Laguna, R. G. Mark, A. Goldberger
% and G. B. Moody, "A database for evaluation of algorithms for measurement of QT and other waveform intervals in
% the ECG," Computers in Cardiology 1997, pp. 673-676, doi:10.1109/CIC.1997.648140. P. de Chazal, M. O'Dwyer and
% R. B. Reilly, "Automatic classification of heartbeats using ECG morphology and heartbeat interval features,"
% IEEE Trans. Biomed. Eng., 51(7):1196-1206, 2004, doi:10.1109/TBME.2004.827359.


clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% A toy two-channel signal
% Two features (arbitrary units) switch from an isoelectric to an active state after sample 15 (of 40): a
% difference feature d (0 to 0.1, then 1 to 2) and a standard deviation feature s (0 to 0.2, then 2 to 3), drawn
% uniformly after rng(0). The figure shows the two features and the true transition (dashed): the model must find
% this switch without being told where it is.
rng(0); % MATLAB's default random state: the same draws in MATLAB and Python
n_iso = 15; n_act = 25; % samples of the isoelectric and active parts
d = [0.1 * rand(1, n_iso), 1 + rand(1, n_act)];
s = [0.2 * rand(1, n_iso), 2 + rand(1, n_act)];
n = 1 : numel(d); % sample numbers
figure('Position', [100 100 1400 350]);
colororder(gcf, line_colors);
plot(n, d, '.-'); hold on; plot(n, s, '.-');
xline(n_iso + 0.5, 'k--');
xlabel('sample'); ylabel('feature (arbitrary units)');
legend('d (difference feature)', 's (standard deviation feature)', 'true transition', 'Location', 'northwest');
title('Toy features: isoelectric for 15 samples, then active');

%% Training an LSIM by expectation-maximization
% Two states per channel (isoelectric, active), one Gaussian per state, a left-to-right model (a state can only
% move forward: tr is upper triangular) and five EM iterations, enough for this simple signal. The initial model
% gives each state a mean and a variance close to those of the toy features, so that the states keep their
% meaning (state 1 isoelectric, state 2 active).
tr = [0.9 0.1; 0 1]; % initial transitions: stay with probability 0.9, then active
init.transition_matrices_IM_cell = {tr, tr; tr, tr};
init.pi_0_lsim = {[1; 0]; [1; 0]};      % start in the isoelectric state
init.coupling_tetha_IM = 0.5 * ones(2); % equal influence of both channels
g1(1).P = 1; g1(1).sigma(1).x = 0.01; g1(1).mu(1).x = 0.05; % d: (mean, variance) per state
g1(2).P = 1; g1(2).sigma(1).x = 0.1;  g1(2).mu(1).x = 1.5;
g2(1).P = 1; g2(1).sigma(1).x = 0.01; g2(1).mu(1).x = 0.1;  % s: (mean, variance) per state
g2(2).P = 1; g2(2).sigma(1).x = 0.1;  g2(2).mu(1).x = 2.5;
init.gmm_para_lsim = {struct('gmm_para', g1); struct('gmm_para', g2)};
extra = struct('sigma_diag', 1, 'plot', 0, 'check_convergence', 1, 'left2right', 1);
max_iterations = 5;
[pi0, coupling, trans, gmm, AIC, loglik] = em_lsim({d; s}, [2 2], [1 1], max_iterations, extra, init);
fprintf('log-likelihood per EM iteration: %s\n', strjoin(compose('%.2f', loglik(:)'), ' '));
fprintf('coupling coefficients: %s\n', strjoin(compose('%.3f', coupling(:)'), ' '));

%% The equivalent HMM and the Viterbi decoding
% The LSIM is equivalent to one HMM whose states are the pairs of channel states (2 x 2 = 4 joint states).
% `im_para_eqhmm` builds it; `chmm_cartesian_product` gives the same transition matrix from the coupled HMM.
% `viterbi_chmm` decodes the joint states: 1 is (isoelectric, isoelectric) and 4 is (active, active). The figure
% shows the decoded state sequence: it jumps from 1 to 4 exactly at the true transition, without passing through
% the mixed states 2 and 3, because both channels switch together.
[pe, ce, te, ge, index_matrix, pi_chmm, trans_chmm, gmm_chmm] = im_para_eqhmm(pi0, gmm, coupling, trans);
disp('channel states of the joint states 1 to 4:'); disp(index_matrix);
[~, ~, te_product] = chmm_cartesian_product(pi_chmm, trans_chmm, gmm_chmm);
fprintf('same transition matrix from chmm_cartesian_product: %s\n', mat2str(max(abs(te_product{1}(:) - te{1}(:))) < 1e-12));
[~, X] = viterbi_chmm(pe, ce, te, ge, {[d; s]});
states = X(:)';
fprintf('decoded joint states: %s\n', strjoin(compose('%d', states), ' '));
fprintf('first active sample (1-based): %d\n', find(states == 4, 1));
figure('Position', [100 100 1400 300]);
colororder(gcf, line_colors);
stairs(n - 0.5, states, 'Color', [0.17 0.63 0.17]); hold on;
xline(n_iso + 0.5, 'k--');
yticks(1 : 4); yticklabels({'1 (iso, iso)', '2 (iso, act)', '3 (act, iso)', '4 (act, act)'}); ylim([0.8 4.2]);
xlabel('sample'); ylabel('joint state');
legend('decoded joint state', 'true transition', 'Location', 'east');
title('Viterbi decoding: both channels switch to active at sample 16');

%% Emission probabilities: diagonal and full covariances
% The probability of each observation in each joint state, from the Gaussians of the equivalent HMM: with
% diagonal covariances (`gmm_pdf_fast`) and with the same covariances given as full matrices (`gmm_pdf`).
n_states = 4;
P_all = ones(1, n_states, 1); % one Gaussian per state, weight 1
mu = zeros(2, n_states, 1); v = zeros(2, n_states, 1); full = zeros(2, 2, n_states, 1);
for k = 1 : n_states
    mu(:, k, 1) = ge{1}.gmm_para(k).mu(1).x(:);
    v(:, k, 1) = ge{1}.gmm_para(k).sigma(1).x(:);
    full(:, :, k, 1) = diag(v(:, k, 1));
end
obs = [d; s];
p_fast = gmm_pdf_fast(P_all, mu, v, obs, n_states, [0; 2], 1);
p_full = gmm_pdf(P_all, mu, full, obs, n_states, [0; 2], 1);
fprintf('gmm_pdf_fast == gmm_pdf: %s\n', mat2str(max(abs(p_fast(:) - p_full(:))) / max(abs(p_full(:))) < 1e-12));
[~, best] = max(p_fast(:, [1 15 16 40]), [], 1);
fprintf('most likely state of samples 1, 15, 16, 40: %s\n', strjoin(compose('%d', best), ' '));

%% lsim_fit_detect: one model for a set of beats
% The delineator trains one LSIM on all the beats of a cluster and decodes every beat. Here two "beats": the toy
% signal and the same signal without its first two samples; the initial states are learned from the first 20
% samples (isoelectric part) and the last 21 samples (active part). The transitions are 1-based sample indexes
% (16, then 14 for the shortened beat).
obs_beats = {d, d(3 : end); s, s(3 : end)};
n_init = 20; % samples of each beat used to initialize the isoelectric state, the rest the active state
init_1 = {[d(1 : n_init); s(1 : n_init)], [d(3 : n_init + 2); s(3 : n_init + 2)]};
init_2 = {[d(n_init : end); s(n_init : end)], [d(n_init + 2 : end); s(n_init + 2 : end)]};
on = lsim_fit_detect(obs_beats, 'qrson', init_1, init_2);
fprintf('lsim_fit_detect, first active sample (1-based): %s\n', strjoin(compose('%d', on(:, 1)'), ' '));

%% Long recordings: ecg_delineate_lsim_long on an annotated QT Database stretch
% The delineator expects an ECG without baseline wander. The annotated stretch of sample record ecg_0005 (lead 1,
% 250 Hz, in mV), with 1 s of margin, is therefore first corrected by a two-stage median filter (200 ms, then
% 600 ms: the QRS complexes, then the P and T waves are removed from the baseline estimate; de Chazal et al.,
% 2004), then delineated by the long-record variant (with post-processing). The record comes with the manual
% annotations of 30 beats (Laguna et al., 1997), against which the delineator is compared.
%
% What to look for: the delineator marks (filled markers) next to the expert marks (dashed lines) on three
% beats. The QRS onsets coincide; the T ends are within a few tens of milliseconds, the hardest point to place
% because the T wave returns slowly to the baseline. The expert R marks are about 12 ms after the maximum of lead
% 1: the QT Database experts annotated each beat on both leads together, not on lead 1 alone.
% TODO (LSIM frozen): the T end of LSIM-Deli is on average 10 ms early against these experts; noted, no algorithm change.
rec = load('ecg_0005.mat');
fs = rec.fs;
n0 = min(rec.ann_p_on) - fs; % 1 s of margin
n1 = max(rec.ann_t_off) + fs;
x_raw = rec.data(1, n0 + 1 : n1);
x = x_raw - baseline_sliding_window_twice(x_raw, round(0.2 * fs), round(0.6 * fs), 'md'); % mV
rng(0); % the fuzzy c-means initialization of the delineator draws from the random stream
[pos, exitflag] = ecg_delineate_lsim_long(x, fs, [], 1);
qt = 1000 * (pos.Toff - pos.QRSon) / fs;
fprintf('%s: %d beats, median QT %.1f ms\n', exitflag.status, numel(pos.R), median(qt, 'omitnan'));

% the expert annotations (1-based indexes of the record) as indexes of the stretch x
fiducials = {'Pon', 'ann_p_on', 'P onset'; 'QRSon', 'ann_qrs_on', 'QRS onset'; 'R', 'ann_r', 'R peak';
    'QRSoff', 'ann_qrs_off', 'QRS end'; 'T', 'ann_t', 'T peak'; 'Toff', 'ann_t_off', 'T end'};
ann = struct();
for i = 1 : size(fiducials, 1)
    ann.(fiducials{i, 1}) = rec.(fiducials{i, 2})(:)' - n0;
end
% each annotated beat is matched to the delineated beat with the nearest R peak
match = zeros(1, numel(ann.R));
for i = 1 : numel(ann.R)
    [~, match(i)] = min(abs(pos.R - ann.R(i)));
end
err = struct();
for i = 1 : size(fiducials, 1)
    key = fiducials{i, 1};
    e = 1000 * (pos.(key)(match) - ann.(key)) / fs; % ms, delineator - expert
    err.(key) = e;
    fprintf('%-10s delineator - expert: mean %6.1f ms, SD %5.1f ms, mean absolute %5.1f ms (%d beats)\n', ...
        fiducials{i, 3}, mean(e, 'omitnan'), std(e, 1, 'omitnan'), mean(abs(e), 'omitnan'), sum(isfinite(e)));
end

t = (0 : numel(x) - 1) / fs; % s
show_s = [1.0 3.3]; % s: three beats
figure('Position', [100 100 1400 400]);
colororder(gcf, line_colors);
h = gobjects(1, 7);
h(1) = plot(t, x, 'k', 'LineWidth', 0.9); hold on;
marks = {'QRSon', '>', 1, 'QRS onset'; 'R', '^', 4, 'R peak'; 'Toff', '<', 3, 'T end'};
for i = 1 : 3
    col = line_colors(marks{i, 3}, :);
    v = pos.(marks{i, 1}); v = v(isfinite(v));
    h(2 * i) = plot(t(v), x(v), marks{i, 2}, 'Color', col, 'MarkerFaceColor', col, 'MarkerSize', 9);
    a = ann.(marks{i, 1});
    for k = 1 : numel(a)
        hl = xline(t(a(k)), '--', 'Color', col, 'LineWidth', 1);
    end
    h(2 * i + 1) = hl;
end
xlim(show_s); xlabel('time (s)'); ylabel('ECG (mV)');
legend(h, 'ECG, lead 1 (baseline removed)', 'QRS onset, ecg_delineate_lsim_long', 'QRS onset, expert', ...
    'R peak, ecg_delineate_lsim_long', 'R peak, expert', 'T end, ecg_delineate_lsim_long', 'T end, expert', ...
    'Location', 'eastoutside', 'Interpreter', 'none', 'FontSize', 9);
title(['ecg_delineate_lsim_long (markers) against the QT Database experts (dashed): QRS onsets coincide, ' ...
    'T ends differ by tens of ms'], 'Interpreter', 'none');

%%
% The errors of all 30 annotated beats, one box per fiducial point (delineator minus expert; positive: the
% delineator is late). What to look for: the QRS onset and the T peak are the most precise points (a few ms); the
% T end and the P onset spread the most, as for the human annotators (the point where a slow wave meets the
% baseline is ill-defined); the R peak is shifted by the choice of lead, not by an error of the delineator.
E = []; G = [];
for i = 1 : size(fiducials, 1)
    e = err.(fiducials{i, 1}); e = e(isfinite(e));
    E = [E, e]; G = [G, i * ones(1, numel(e))]; %#ok<AGROW>
end
figure('Position', [100 100 1000 450]);
colororder(gcf, line_colors);
box_whisker(arrayfun(@(i) E(G == i), 1 : size(fiducials, 1), 'UniformOutput', false), fiducials(:, 3)', 0.5); % base MATLAB (local function below)
for i = 1 : size(fiducials, 1)
    plot(i, mean(E(G == i)), '^', 'Color', line_colors(3, :), 'MarkerFaceColor', line_colors(3, :));
end
yline(0, 'k');
ylabel('delineator - expert (ms)'); grid on;
title('30 annotated beats: QRS onset and T peak within a few ms; T end and P onset spread most');

%% The morphology clusters: fuzzy c-means on the beats
% The beats of the baseline-corrected stretch, from 240 ms before to 440 ms after each R-peak, are clustered into
% two morphologies by fuzzy c-means (Bezdek et al., 1984; fuzziness exponent 1.3, as in the delineator; at most
% 100 iterations). Without the baseline correction the two clusters would differ mainly by their baseline level;
% after it they group the beats by the amplitude of their waves. What to look for: (left) the beats of both
% clusters with their centers: cluster 1 has the taller R waves and the deeper T waves; (right) the objective
% function, which decreases and levels off as the clustering converges.
pre = round(0.24 * fs); post = round(0.44 * fs); % samples before and after the R-peak
r = pos.R(2 : end - 1); % first and last beats left out: their windows may leave the record
beats_ecg = zeros(numel(r), pre + post);
for k = 1 : numel(r)
    beats_ecg(k, :) = x(r(k) - pre : r(k) + post - 1);
end
rng(0);
[centers, U, obj] = fuzzy_c_means(beats_ecg, 2, 1.3, 100);
[~, label] = max(U, [], 1);
fprintf('beats per cluster: [%d %d] | final objective %.4f\n', sum(label == 1), sum(label == 2), obj(end));
tb = (-pre : post - 1) / fs * 1000;
figure('Position', [100 100 1400 450]);
colororder(gcf, line_colors);
subplot(1, 5, 1 : 3); hold on;
col = line_colors(1 : 2, :); hc = gobjects(1, 2);
for c = 1 : 2
    plot(tb, beats_ecg(label == c, :)', 'Color', col(c, :), 'LineWidth', 0.3);
    hc(c) = plot(tb, centers(c, :), 'Color', col(c, :), 'LineWidth', 3);
end
legend(hc, sprintf('cluster 1 center (%d beats)', sum(label == 1)), sprintf('cluster 2 center (%d beats)', sum(label == 2)));
xlabel('time from the R-peak (ms)'); ylabel('ECG (mV)'); title('Baseline-corrected beats (thin) and fuzzy c-means centers (thick)');
subplot(1, 5, 4 : 5); plot(1 : numel(obj), obj, '.-');
xlabel('iteration'); ylabel('objective (weighted squared distances, mV^2)'); title('The objective decreases, then levels off');


function box_whisker(groups, labels, width)
% Box-and-whisker plot in base MATLAB (boxplot needs the Statistics and Machine Learning Toolbox), as
% matplotlib's boxplot of the Python twin: one box per cell of groups at x = 1, 2, ..., from the first to the
% third quartile (numpy's linear percentiles, np_percentile) with the median (red), whiskers to the most
% extreme values within 1.5 interquartile ranges of the box, and the values beyond them (+). NaN are ignored.
hold on
for k = 1 : numel(groups)
    v = groups{k}(:);
    v = v(isfinite(v));
    if isempty(v), continue; end
    q = np_percentile(v, [25 50 75]);
    lo = min(v(v >= q(1) - 1.5*(q(3) - q(1))));
    hi = max(v(v <= q(3) + 1.5*(q(3) - q(1))));
    style = {'HandleVisibility', 'off'};
    plot(k + width/2*[-1 1 1 -1 -1], q([1 1 3 3 1]), 'b', style{:});
    plot(k + width/2*[-1 1], q([2 2]), 'r', 'LineWidth', 1.5, style{:});
    plot([k k], [q(3) hi], 'k--', [k k], [lo q(1)], 'k--', style{:});
    plot(k + width/4*[-1 1], [hi hi], 'k', k + width/4*[-1 1], [lo lo], 'k', style{:});
    out = v(v < lo | v > hi);
    plot(k*ones(size(out)), out, 'r+', style{:});
end
xlim([0.5, numel(groups) + 0.5]);
xticks(1 : numel(groups)); xticklabels(labels);
end
