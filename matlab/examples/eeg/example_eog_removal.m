% example_eog_removal - EOG artifact removal from EEG by iterative subspace
%   denoising (deflation by NSCA).
%
% Revision History:
%   2011: First release.
%   2020: Replaced obsolete psd() with pwelch() for power spectral density estimation.
%   2024: Renamed from deprecated version EOGRemoval().
%   2026: Narrated example in the terms of the paper (w, th, m): the 22 EEG
%       channels with the eog2 reference (the legacy input mixed two EOG
%       channels into the EEG and normalized the channels), 60 s, flagplot 0
%       (3 printed the diagnostic plots); the detection, the eigenvalues
%       with the identifiable-signals threshold, the iterations, the
%       spectrum and the convergence measures. Python twin:
%       python/examples/eeg/example_eog_removal.py
%   2026: Renamed from test_eog_removal (the test_ prefix is reserved for the unit tests).
%
% References:
%   R. Sameni and C. Gouy-Pailler, "An iterative subspace denoising algorithm
%   for removing electroencephalogram ocular artifacts," Journal of
%   Neuroscience Methods, 225:97-105, 2014, doi:10.1016/j.jneumeth.2014.01.024.
%   R. Sameni, C. Jutten and M. B. Shamsollahi, "A deflation procedure for
%   subspace decomposition," IEEE Transactions on Signal Processing,
%   58(4):2363-2374, 2010, doi:10.1109/TSP.2009.2037353.
%
% Reza Sameni, 2011-2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% EOG artifact removal from EEG by iterative subspace denoising (deflation by NSCA)
% Eye blinks and movements produce the electro-oculogram (EOG): large, slow, transient waves that
% spread over the EEG electrodes, mostly the frontal ones. Their timing is easy to see on an EOG
% reference channel, but their spatial spread is not a single source: the ocular activity occupies a
% subspace of a few dimensions of the multichannel EEG. Sameni and Gouy-Pailler (2014) remove it by
% an iterative deflation (Sameni, Jutten and Shamsollahi, 2010), implemented by `eog_canceller_nsca`.
% Each iteration:
%
% 1. Detection: the moving power of the reference, $p(t) = \frac{1}{w}\sum_{\tau} r(t-\tau)^2$
%    over a window $w$ of the duration of a blink, is thresholded ($th$); the samples above the
%    threshold are the active EOG epochs $t_a$.
% 2. Decomposition: a generalized eigenvalue decomposition (`nsca`) finds the linear combinations of
%    the channels $y(t) = B^T x(t)$ whose energy is the most concentrated in the active epochs, i.e.
%    the ratio of their covariance over $t_a$ to their covariance over the whole record; the first
%    components look the most like the EOG.
% 3. Dimension: the number $m$ of ocular components is the effective number of identifiable signals
%    $\hat m_{\mathrm{eff}}$, the number of eigenvalues of the EEG covariance over the active
%    epochs above the noise variance times $1 + \sqrt{n/T}$ ($n$ channels, $T$ samples).
% 4. Denoising: the first $m$ components are replaced by their residual after wavelet denoising (the
%    smooth, large ocular wave is estimated and subtracted, the rest is kept), and the EEG is
%    reconstructed; the other components are kept untouched.
% 5. The reference of the next iteration is the RMS of the $m$ ocular components.
%
% The fraction of the EEG energy in the active epochs, $\Delta = \mathrm{tr}(\sum_{t_a} x x^T) /
% \mathrm{tr}(\sum_t x x^T)$ (and its per-channel version $\delta_i$), decreases as the ocular
% artifacts are removed and shows the convergence.
%
% What to look for: the blinks of the frontal channels disappear after the first iteration and the
% EEG between them is unchanged; the power is removed below a few Hz only; $\Delta$ falls after the
% first iteration and then levels off, the sign that the iterations have converged. Try a fixed $m$
% ('fixed' with `num_noise_gevds`), the 'remove' shrinkage (one iteration), or another threshold
% `th_value`.

clear
close all
clc

%% Data
% 60 s of a 22-channel EEG (Fz to POz) with three EOG channels, at 250 Hz; the EOG channel `eog2`
% (the one with the clearest blinks) is the reference. The amplitude units of the record are not
% documented: the signals are plotted in record units. The record has no power-line interference (see
% the spectrum below: a notch at 50 Hz was applied at the acquisition), so no notch is needed here; otherwise a notch
% at the power-line frequency (50 Hz in Europe, Asia, Africa and Oceania, 60 Hz in the Americas)
% would come first, as in `example_eog_cancel_erp_ext_rwa`.
rec = load('eeg_ecg_0002.mat');
fs = rec.fs;
names = strsplit(rec.channel_names, ',');
EEG = rec.data(1:22, :); % the 22 EEG channels
EOG = rec.data(24, :);   % EOG reference (eog2)
EEG = EEG - mean(EEG, 2);
EOG = EOG - mean(EOG);
[n, T] = size(EEG);
t = (0 : T - 1) / fs;

%% Parameters
% The parameters keep the names of the paper: the power window $w$, the threshold $th$ and the
% number of ocular components $m$.
w = 0.3;                        % power window (s): the duration of a blink
th_method = 'envelope-prctile';
th_value = 75.0;                % th: the 75th percentile of the envelope (the top 25% are active epochs)
m_method = 'opt';               % m: the effective number of identifiable signals of each iteration
num_itr = 3;                    % number of iterations
shrinkage = struct('TPTR', 'heursure', 'SORH', 's', 'SCAL', 'mln', 'NUM', 5, 'WNAME', 'sym5'); % wden
adapt_reference = 'top-few-gevd'; % next reference: the RMS of the m ocular components

%% EOG removal
% `eog_canceller_nsca` returns the denoised EEG and $\Delta$, $\delta$ of each iteration. It is run
% with 1, 2 and 3 iterations to show the output of each iteration (the iterations are deterministic,
% so the first $k$ iterations of the 3-iteration run are the $k$-iteration run).
outputs = cell(1, num_itr);
for k = 1 : num_itr
    [EEG_cleaned, Delta, delta] = eog_canceller_nsca(EEG, EOG, fs, w, k, th_method, th_value, m_method, ...
        'wden', shrinkage, adapt_reference, 0);
    outputs{k} = EEG_cleaned;
end

%% Inside the iterations
% The detection and the dimension estimation of each iteration, recomputed from the function's
% input and outputs as `eog_canceller_nsca` does them: the power envelope $\sqrt{p(t)}$ (a moving RMS
% of $w$ seconds applied forward and backward), its threshold, the active epochs, the NSCA
% components and $\hat m_{\mathrm{eff}}$. For the dimension, each channel is divided by its
% standard deviation outside the active epochs, so that the background (EEG) variance $\sigma^2$
% is about 1; $\sigma^2$ is estimated as the variance of the first normalized channel outside the
% active epochs. The recomputed $\Delta$ equals the function's.
wl = round(w * fs);
r = sqrt(EOG.^2); % reference: the RMS of the EOG channels (one channel here)
m_eff = zeros(1, num_itr);
Delta_check = zeros(num_itr, 1);
for k = 1 : num_itr
    if k == 1, xk = EEG; else, xk = outputs{k - 1}; end
    env = sqrt(max(filtfilt(ones(1, wl), wl, r.^2), 0));
    thr = prctile(env, th_value);
    high = env > thr;
    low = ~high;
    Delta_check(k) = trace(xk(:, high) * xk(:, high)') / trace(xk * xk');
    y = nsca(xk, find(high), 1 : T);
    xn = (xk - mean(xk, 2)) ./ std(xk(:, low), [], 2);
    sigma2 = var(xn(1, low));
    [lam, ~, ~, ~, ens_th, ens] = dimension_estimation(xn(:, high), sigma2);
    m_eff(k) = min(ens, n - 1);
    if k == 1 % kept for the plots of the first iteration
        r1 = r; env1 = env; thr1 = thr; high1 = high;
        lam1 = lam; ens_th1 = ens_th; sigma2_1 = sigma2; n_high1 = sum(high);
    end
    if m_eff(k) > 0
        r = sqrt(mean(y(1 : m_eff(k), :).^2, 1)); % adapted reference ('top-few-gevd')
    end
end
fprintf('iteration   Delta   m_eff\n');
for k = 1 : num_itr
    fprintf('%9d   %.3f   %5d\n', k, Delta(k), m_eff(k));
end
fprintf('max |Delta recomputed - Delta of the function| = %.1e\n', max(abs(Delta_check - Delta(:))));

%% Detection of the active epochs (first iteration)
% The reference $r(t)$, its power envelope $\sqrt{p(t)}$ with the threshold, and the active-epoch
% pulse (1 in the active epochs $t_a$): every blink of the reference is covered by an active epoch.
figure('Units', 'inches', 'Position', [1 1 14 7.5]);
tl = tiledlayout(3, 1, 'TileSpacing', 'compact');
ax1 = nexttile;
plot(t, r1, 'k', 'linewidth', 0.6);
ylabel('|r(t)| (record units)');
title(sprintf('Reference EOG (%s), power envelope over w = %g s and active epochs', names{24}, w));
grid on; box on
ax2 = nexttile;
plot(t, env1, 'k', 'linewidth', 1.5);
hold on
yline(thr1, 'r--');
ylabel('\surd p(t) (record units)');
lgd = legend('\surd p(t)', sprintf('threshold (%gth percentile)', th_value)); lgd.Layout.Tile = 'east';
grid on; box on
ax3 = nexttile;
area(t, double(high1), 'FaceColor', 0.4 * [1 1 1], 'EdgeColor', 'none');
ylabel('Active epoch'); yticks([0 1]);
xlabel('Time (s)');
grid on; box on
linkaxes([ax1, ax2, ax3], 'x'); xlim([t(1), t(end)]);

%% Dimension of the ocular subspace (first iteration)
% The sorted eigenvalues of the covariance of the normalized EEG over the active epochs, on a log
% scale, with the threshold $\sigma^2(1 + \sqrt{n/T})$ ($n$ = 22 channels, $T$ the number of active
% samples): the eigenvalues above it (red) are the effective number of identifiable signals
% $\hat m_{\mathrm{eff}}$, the ocular dimensions denoised in the first iteration. The large gap
% after the first eigenvalues shows the few dominant ocular dimensions.
figure('Units', 'inches', 'Position', [1 1 14 4.5]);
semilogy(1 : n, lam1, 'ko-', 'MarkerFaceColor', 'w', 'HandleVisibility', 'off');
hold on
semilogy(1 : m_eff(1), lam1(1 : m_eff(1)), 'ro', 'MarkerFaceColor', 'r');
yline(sigma2_1 * ens_th1, 'b--');
xticks(1 : 3 : n);
xlabel('Eigenvalue rank'); ylabel('Eigenvalue (normalized units)');
title('Eigenvalues of the EEG covariance over the active epochs (first iteration)');
legend(sprintf('m_{eff} = %d', m_eff(1)), sprintf('\\sigma^2(1+\\surd(n/T)), \\sigma^2 = %.2f, T = %d', sigma2_1, n_high1), 'Location', 'eastoutside');
grid on; box on

%% One frontal channel through the iterations
% Channel Fz before the removal and after each iteration, on the same scale, over 14 s with four
% ocular events: the first iteration removes the blinks; the next two change little, as $\Delta$
% shows below.
I = t >= 14 & t < 28;
figure('Units', 'inches', 'Position', [1 1 14 10.5]);
tl = tiledlayout(num_itr + 1, 1, 'TileSpacing', 'compact');
sigs = [{EEG}, outputs];
lbls = [{'input'}, compose('after iteration %d', 1 : num_itr)];
yl = max(abs(EEG(1, I)));
for k = 1 : num_itr + 1
    nexttile;
    plot(t(I), sigs{k}(1, I), 'k', 'linewidth', 0.7);
    ylim([-yl, yl]); xlim([14, 28]);
    ylabel('Fz (r.u.)');
    title(lbls{k}, 'FontSize', 10, 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0, 1, 0]);
    grid on; box on
end
xlabel('Time (s)');
title(tl, 'Channel Fz before and after each iteration');

%% Four channels before and after, around three blinks
% Fz, FCz, Cz and Pz (from front to back) before (grey) and after (black) the three iterations: the
% blinks are largest at the front and are removed on every channel, while the faster EEG activity
% is kept.
I = t >= 14.5 & t < 19.5;
chs = cellfun(@(c) find(strcmp(names, c)), {'Fz', 'FCz', 'Cz', 'Pz'});
figure('Units', 'inches', 'Position', [1 1 14 10]);
tl = tiledlayout(numel(chs), 1, 'TileSpacing', 'compact');
for i = 1 : numel(chs)
    c = chs(i);
    nexttile;
    plot(t(I), EEG(c, I), 'color', 0.65 * [1 1 1], 'linewidth', 1.5);
    hold on
    plot(t(I), EEG_cleaned(c, I), 'k', 'linewidth', 0.8);
    ylabel(sprintf('%s (r.u.)', names{c}));
    grid on; box on; axis tight
    if i == 1
        lgd = legend('before', 'after'); lgd.Layout.Tile = 'east';
        title('EEG before and after the EOG removal');
    end
end
xlabel('Time (s)');

%% Spectrum before and after
% Welch power spectral density of Fz (4-s Hamming windows, 50% overlap) before and after the
% removal: the change is confined to the low frequencies, where the EOG has its energy; the alpha
% and beta bands are unchanged. The printed numbers are the power changes in two bands.
wlen = round(4 * fs);
[P0, f] = pwelch(EEG(1, :), wlen, wlen / 2, wlen, fs);
P1 = pwelch(EEG_cleaned(1, :), wlen, wlen / 2, wlen, fs);
bands = [0.5, 4.0; 8.0, 30.0];
for b = 1 : 2
    J = f >= bands(b, 1) & f <= bands(b, 2);
    fprintf('Fz power %g-%g Hz: %.1f dB after the removal\n', bands(b, 1), bands(b, 2), 10 * log10(sum(P1(J)) / sum(P0(J))));
end
figure('Units', 'inches', 'Position', [1 1 14 4.5]);
semilogx(f(2:end), 10 * log10(P0(2:end)), 'color', 0.5 * [1 1 1], 'linewidth', 2);
hold on
semilogx(f(2:end), 10 * log10(P1(2:end)), 'k', 'linewidth', 1);
xregion(0.5, 4, 'FaceColor', 0.92 * [1 1 1]);
xlabel('Frequency (Hz)'); ylabel('PSD (dB re 1 record unit^2/Hz)');
title('Spectrum of Fz before and after the EOG removal');
legend('before', 'after', '0.5-4 Hz', 'Location', 'eastoutside');
grid on; box on

%% Convergence
% Left: $\delta_i$, the fraction of the energy of channel $i$ in the active epochs of each iteration;
% right: $\Delta$ for all channels and the number of ocular components $\hat m_{\mathrm{eff}}$ denoised
% in each iteration (2 in every iteration here). Both measures fall after the first iteration, which
% removes most of the ocular energy, and then level off: the active epochs are re-detected on the
% adapted reference in each iteration, so $\Delta$ may even rise slightly, and it does not fall to
% zero (a quarter of the record is active, and the active epochs also hold EEG). In practice the
% iterations are stopped when $\Delta$ stops falling.
figure('Units', 'inches', 'Position', [1 1 14 6]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile;
imagesc(1 : num_itr, 1 : n, delta');
xticks(1 : num_itr); yticks(1 : n); yticklabels(names(1 : n));
set(gca, 'FontSize', 8);
xlabel('Iteration');
title('\delta_i: energy fraction in the active epochs');
cb = colorbar; cb.Label.String = '\delta_i (dimensionless)';
nexttile;
plot(1 : num_itr, Delta, 'ko-', 'linewidth', 2);
for k = 1 : num_itr
    text(k + 0.05, Delta(k) + 0.005, sprintf('m_{eff} = %d', m_eff(k)));
end
xticks(1 : num_itr); xlim([0.7, num_itr + 0.6]);
xlabel('Iteration'); ylabel('\Delta (dimensionless)');
title('\Delta (all channels) and m_{eff}');
grid on; box on
