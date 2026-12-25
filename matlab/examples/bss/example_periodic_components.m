% example_periodic_components - Periodic and lagged second-order source
%   separation of a maternal/fetal ECG mixture.
%
%   PiCA matrices and phase-matched lags (single and double peak trains),
%   AMUSE, the projectors of multidimensional ICA, EASI, and the deflation
%   of the maternal ECG by wavelet denoising, on the DaISy recording.
%
% Revision History:
%   2026: First release. Python twin: python/examples/bss/example_periodic_components.py
%   2026: R-peaks by peak_det_likelihood (consistent fetal polarity); bar
%       charts of the PiCA periodicity, AMUSE autocorrelations and projector
%       energy shares; EASI convergence; 2-s zoom of the deflation.
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Periodic and lagged second-order source separation of a maternal/fetal ECG mixture
% The maternal and fetal ECGs in abdominal recordings are quasi-periodic at two different heart rates. Several
% second-order methods use this:
%
% - `pica_matrices` and `calculate_time_lags`: the matrices of periodic component analysis (PiCA), the
%   covariance of the samples one beat apart (at the same cardiac phase) and the zero-lag covariance; their
%   generalized eigenvalues rate how periodic each component is (1: perfectly periodic);
% - `pica_matrices_double_peaks`: the same matrices for two peak trains (maternal and fetal), to find the
%   components most periodic at one rate and least at the other;
% - `amuse`: the same decomposition with a fixed lag (in samples) instead of the beat-to-beat lag;
% - `mica_projectors`: the projectors that map each component back to the channel space (multidimensional
%   ICA), so that the maternal subspace can be removed or kept;
% - `easi`: an adaptive (sample-by-sample) independent component analysis;
% - `deflation_pica_den_wden`: the deflation of the most periodic (maternal) components by wavelet denoising,
%   which leaves the fetal ECG in the channels.
%
% The data are the DaISy recording (fetal_ecg_0001): 8 channels, 10 s at 250 Hz, channels 1-5 abdominal and
% 6-8 thoracic.
%
% What to look for: the PiCA periodicity close to 1 for the few maternal components; the deflated abdominal
% channel, where the maternal beats are mostly gone and the fetal beats remain. EASI starts from a random matrix
% drawn with randn, which has no NumPy equivalent: its components agree between MATLAB and Python only
% statistically, not sample by sample. Try more deflation iterations, or a larger number of denoised
% components per iteration. The amplitude units of the recording are not documented (a.u.).
%
% References: R. Sameni, C. Jutten and M. B. Shamsollahi, "Multichannel electrocardiogram decomposition using
% periodic component analysis", IEEE Trans. Biomed. Eng. 55(8):1935-1940, 2008,
% doi:10.1109/TBME.2008.919714 (PiCA); L. Tong, V. C. Soon, Y. F.
% Huang and R. Liu, "AMUSE: a new blind identification algorithm", IEEE ISCAS 1990, pp. 1784-1787,
% doi:10.1109/ISCAS.1990.111981, and L. Tong, R.-w. Liu, V. C.
% Soon and Y.-F. Huang, "Indeterminacy and identifiability of blind identification", IEEE Trans. Circuits Syst.
% 38(5):499-509, 1991, doi:10.1109/31.76486 (AMUSE); J.-F. Cardoso and
% B. H. Laheld, "Equivariant adaptive source separation", IEEE Trans. Signal Process. 44(12):3017-3030, 1996,
% doi:10.1109/78.553476 (EASI).

clear
close all
clc

%% Data and R-peaks
% The baseline wander (zero-phase lowpass, 1 Hz cut-off) is removed. The R-peaks are detected by
% `peak_det_likelihood` (the consensus peaks): the maternal ones on the thoracic channel 8, the fetal ones on
% abdominal channel 1 after the removal of the three most maternal PiCA components. `m_peaks` and `f_peaks`
% are the impulse trains of the R-peaks.
rec = load('fetal_ecg_0001.mat');
fs = rec.fs;
x = rec.data - lp_filter_zero_phase(rec.data, 1.0/fs);
t = (0 : size(x, 2) - 1)/fs;
[~, ~, m_idx] = peak_det_likelihood(x(8, :), fs); % 1-based maternal R-peaks
m_peaks = zeros(1, size(x, 2));
m_peaks(m_idx) = 1;
[y_m, W_m, A_m] = pica(x, m_peaks);
k_maternal = 3; % maternal components removed before the fetal R-peak detection
x_res = x - A_m(:, 1 : k_maternal)*y_m(1 : k_maternal, :);
f_src = x_res(1, :);
[~, ~, f_idx] = peak_det_likelihood(f_src, fs); % 1-based fetal R-peaks
f_peaks = zeros(1, size(x, 2));
f_peaks(f_idx) = 1;
fprintf('maternal beats: %d, heart rate %.0f bpm\n', numel(m_idx), 60*fs/median(diff(m_idx)));
fprintf('fetal beats: %d, heart rate %.0f bpm\n', numel(f_idx), 60*fs/median(diff(f_idx)));

%%
% What to look for: a 3-s window of the thoracic channel 8 with the maternal R-peaks (top) and of abdominal
% channel 1 after the removal of the maternal components with the fetal R-peaks (bottom). Every marker sits on
% the positive peak of its beat.
w3 = t < 3.0;
mi = m_idx(t(m_idx) < 3); fi3 = f_idx(t(f_idx) < 3);
figure('Position', [50 50 1400 500]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
nexttile; hold on
plot(t(w3), x(8, w3), 'k', 'LineWidth', 0.8);
plot(t(mi), x(8, mi), 'o', 'Color', [0.12 0.47 0.71], 'MarkerFaceColor', [0.12 0.47 0.71]);
ylabel('ch 8 (a.u.)'); grid on; box on
legend('', 'maternal R-peaks', 'Location', 'eastoutside');
nexttile; hold on
plot(t(w3), f_src(w3), 'k', 'LineWidth', 0.8);
plot(t(fi3), f_src(fi3), 'o', 'Color', [0.84 0.15 0.16], 'MarkerFaceColor', [0.84 0.15 0.16]);
ylabel('ch 1, maternal removed (a.u.)'); xlabel('time (s)'); grid on; box on
legend('', 'fetal R-peaks', 'Location', 'eastoutside');
title(tl, 'Maternal and fetal R-peaks (peak\_det\_likelihood), first 3 s');

%% PiCA matrices and phase-matched lags
% The generalized eigenvalues of the beat-lagged covariance A and the zero-lag covariance B are the
% periodicity of the PiCA components (sorted, largest first). `calculate_time_lags` pairs each sample with the
% sample of the same maternal phase one beat later (here sample 1001, 1-based). With the fetal R-peaks as a
% second train, `pica_matrices_double_peaks` also gives the fetal beat-lagged covariance AA, whose eigenvalues
% relative to B rate the fetal periodicity. The figure shows the PiCA components computed above with the
% maternal R-peaks (`pica`), most periodic first: components 1 and 2 are clean maternal ECGs, while the least
% periodic one (component 8) has no maternal beat left: it holds noise and fetal activity.
[A, B] = pica_matrices(x, m_peaks);
periodicity = sort(eig(A, B), 'descend');
fprintf('PiCA periodicity (maternal): %s\n', strtrim(sprintf('%.3f ', periodicity)));
phase_m = phase_calculator(m_peaks);
[T0, T1] = calculate_time_lags(m_peaks, phase_m);
k = 1001; % sample 1001 (1-based)
fprintf('calculate_time_lags: sample %d has the maternal phase of sample %d of the next beat (1-based)\n', ...
    T0(k), T1(k));
[A2, AA2, B2] = pica_matrices_double_peaks(x, m_peaks, f_peaks);
fetal = sort(eig(AA2, B2), 'descend');
fprintf('PiCA periodicity (fetal):    %s\n', strtrim(sprintf('%.3f ', fetal)));
shown = [1, 2, 3, size(x, 1)]; % the three most and the least maternal-periodic components
figure('Position', [50 50 1400 880]);
tl = tiledlayout(numel(shown), 1, 'TileSpacing', 'compact');
for i = 1 : numel(shown)
    nexttile;
    if i == numel(shown), color = [0.5 0.5 0.5]; else, color = [0.12 0.47 0.71]; end
    plot(t, y_m(shown(i), :), 'Color', color, 'LineWidth', 0.7);
    ylabel(sprintf('comp. %d (a.u.)', shown(i))); grid on
end
xlabel('time (s)');
title(tl, 'PiCA components with the maternal R-peaks (unit power): maternal ECG first, none in the last');

%%
% What to look for: the periodicity (generalized eigenvalue) of every component, sorted, for the maternal
% beat-to-beat lag (blue) and the fetal one (red). A few components are close to 1 for the maternal rhythm (the
% maternal subspace); fewer reach a high fetal periodicity, since the fetal ECG is weaker.
kk = 1 : size(x, 1);
figure('Position', [50 50 1400 360]);
b = bar(kk, [periodicity(:) fetal(:)], 'grouped');
b(1).FaceColor = [0.12 0.47 0.71]; b(2).FaceColor = [0.84 0.15 0.16];
xlabel('component (sorted by periodicity)'); ylabel('periodicity (eigenvalue)');
title('PiCA periodicity of the components at the maternal and at the fetal heart rate');
legend('maternal R-peaks', 'fetal R-peaks', 'Location', 'northeast'); grid on

%% AMUSE
% AMUSE decomposes the channels with a fixed lag of 3 samples (12 ms at 250 Hz, shorter than a QRS complex):
% the components are sorted by their normalized autocorrelation at that lag, a smoothness measure.
lag = 3; % samples
[y_am, W_am, A_am, lam_am] = amuse(x, lag);
fprintf('AMUSE autocorrelations at lag 3: %s\n', strtrim(sprintf('%.3f ', lam_am)));

%%
% What to look for: the normalized autocorrelation at the 12-ms lag of each AMUSE component, sorted: highest
% for the smoothest components, low or negative for the noisy ones.
figure('Position', [50 50 1400 320]);
bar(kk, lam_am(:), 'FaceColor', [0.58 0.40 0.74]);
xlabel('AMUSE component'); ylabel('autocorrelation at lag 3');
title('AMUSE ranks the components by smoothness (normalized autocorrelation at 12 ms)'); grid on

%% Projectors of the maternal components
% The projectors of the PiCA components sum to the identity; the first one maps the most maternal component
% back to the 8 channels. Its share of the energy of each channel is printed: the maternal component carries
% most of the energy of every channel, except the abdominal channels 1 (about half) and 4.
[P_tilde, P] = mica_projectors(A_m);
x_maternal = P_tilde{1}*x;
share = sum(x_maternal.^2, 2)./sum(x.^2, 2);
S = zeros(size(x, 1));
for p = 1 : numel(P_tilde)
    S = S + P_tilde{p};
end
tf = {'False', 'True'};
fprintf('%d projectors, sum = identity: %s\n', numel(P_tilde), tf{1 + (max(abs(S(:) - reshape(eye(size(x, 1)), [], 1))) < 1e-8)});
fprintf('energy share of the first component: %s\n', strtrim(sprintf('%.2f ', share)));

%%
% What to look for: the share of each channel's energy carried by the most maternal PiCA component. It is high
% for most channels, about half for abdominal channel 1 (where the fetal ECG is strongest) and almost zero for
% abdominal channel 4.
figure('Position', [50 50 1400 320]);
b = bar(kk, share, 'FaceColor', 'flat');
b.CData = [repmat([0.17 0.63 0.17], 5, 1); repmat([0.12 0.47 0.71], 3, 1)];
set(gca, 'XTickLabel', {'1 abd.', '2 abd.', '3 abd.', '4 abd.', '5 abd.', '6 thor.', '7 thor.', '8 thor.'});
ylim([0 1]); xlabel('channel'); ylabel('energy share');
title('Energy share of each channel in the projection of the most maternal component'); grid on

%% EASI
% EASI runs on the thoracic channels 6-8, normalized by their standard deviation, with the step 0.005 (fast
% enough to converge in a few thousand samples, small enough to stay stable) and the cubic nonlinearity
% (type 1). The 10-s record is repeated three times, so that the adaptation has converged during the last
% pass; the components of the last pass are then nearly uncorrelated (the largest absolute correlation between
% two of them is printed; it is a statistical, not a sample-by-sample, agreement between the languages).
rng(0);
step = 0.005; % adaptation step
nlin = 1;     % cubic nonlinearity
passes = 3;   % passes over the record
thoracic = x(6 : 8, :);
z = repmat(thoracic/std(thoracic(:)), 1, passes);
[y_easi, B_easi, conv] = easi(z, 3, step, nlin);
last = y_easi(:, end - size(x, 2) + 1 : end);
c = corrcoef(last');
fprintf('EASI: %d components; largest |correlation| in the last pass: %.2f\n', size(last, 1), ...
    max(abs(c(triu(true(3), 1)))));

%%
% What to look for: (a) the largest absolute correlation between two EASI components over successive 2.5-s
% windows of the three passes (dotted lines: the starts of passes 2 and 3): it drops within the first window
% from the random start, then fluctuates at a low level, since a constant step keeps the algorithm adapting;
% (b) a 2-s window of the three components in the last pass.
w_len = round(2.5*fs); % samples per window
starts = 1 : w_len : size(y_easi, 2) - w_len + 1;
max_corr = zeros(size(starts));
for i = 1 : numel(starts)
    cw = corrcoef(y_easi(:, starts(i) : starts(i) + w_len - 1)');
    max_corr(i) = max(abs(cw(triu(true(3), 1))));
end
figure('Position', [50 50 1400 720]);
tl = tiledlayout(4, 1, 'TileSpacing', 'compact');
nexttile; hold on
plot((starts - 1 + w_len/2)/fs, max_corr, 'o-', 'Color', [0.3 0.3 0.3]);
for p = 1 : passes - 1
    xline(p*size(x, 2)/fs, 'k:');
end
ylim([0 1]); xlabel('time over the three passes (s)'); ylabel('largest |correlation|'); grid on; box on
title('(a) EASI convergence: correlation between the components over 2.5-s windows');
w2 = t < 2.0;
for i = 1 : 3
    nexttile;
    plot(t(w2), last(i, w2), 'Color', [0.12 0.47 0.71], 'LineWidth', 0.8);
    ylabel(sprintf('EASI %d (a.u.)', i)); grid on
    if i == 1, title('(b) The EASI components in the last pass, first 2 s'); end
end
xlabel('time in the record (s)');

%%
% The thoracic channels are dominated by the maternal ECG, whose cardiac dipole spans all three of them: the
% EASI components are three nearly uncorrelated projections of the maternal beats, each with its own QRS
% morphology, rather than separate maternal and fetal sources.

%% Deflation by wavelet denoising
% Two iterations; at each one the most periodic component (pairs of samples of equal maternal phase from
% `synchronous_phase_samples`) is denoised by wavelets (Stein's unbiased risk threshold 'rigrsure', soft
% thresholding, level-dependent noise rescaling 'mln', 4 levels, Coiflet 5): the denoised version is its
% maternal ECG part, which is subtracted. The figure shows the three steps on abdominal channel 1: the
% recording, the part removed (the maternal ECG) and what remains, with the fetal R-peaks marked: the fetal
% beats are now the main waves, with small residues of the maternal QRS complexes (more iterations reduce
% them).
[T0s, T1s] = synchronous_phase_samples(m_peaks);
iterations = 2; denoised = 1;
[y_wden, crit] = deflation_pica_den_wden(x, iterations, denoised, T0s, T1s, 'rigrsure', 's', 'mln', 4, 'coif5');
fprintf('periodicity criterion per iteration: %s\n', strtrim(sprintf('%.3f ', crit)));
ch = 1; % abdominal channel 1
z2 = t >= 4.0 & t < 6.0; % a 2-s zoom
f_in = f_idx(t(f_idx) >= 4.0 & t(f_idx) < 6.0);
figure('Position', [50 50 1400 720]);
tl = tiledlayout(3, 7, 'TileSpacing', 'compact');
sigs = {x(ch, :), x(ch, :) - y_wden(ch, :), y_wden(ch, :)};
cols = {[0 0 0], [0.12 0.47 0.71], [0.17 0.63 0.17]};
ttl = {'Abdominal channel 1: maternal and fetal ECG', 'Removed by the deflation: the maternal ECG', ...
    'After the deflation: the fetal ECG (red dots: fetal R-peaks), with small maternal QRS residues'};
for r = 1 : 3
    nexttile([1 5]); hold on
    plot(t, sigs{r}, 'Color', cols{r}, 'LineWidth', 0.7);
    if r == 3, plot(t(f_idx), sigs{r}(f_idx), 'r.', 'MarkerSize', 12); end
    title(ttl{r}); ylabel('ch 1 (a.u.)'); grid on; box on
    if r == 3, xlabel('time (s)'); end
    nexttile([1 2]); hold on
    plot(t(z2), sigs{r}(z2), 'Color', cols{r}, 'LineWidth', 0.7);
    if r == 3, plot(t(f_in), sigs{r}(f_in), 'r.', 'MarkerSize', 12); end
    if r == 1, title('2-s zoom (4-6 s)'); end
    grid on; box on
    if r == 3, xlabel('time (s)'); end
end

%%
% The maternal beats are removed except for small residues of their QRS complexes; the fetal beats, marked by
% their R-peaks, are now the main waves of the channel.
