% example_laplacian_eigenmap - Spectral embedding of multichannel ECG beats with
%   Laplacian eigenmaps of the beat-wise spatial covariance matrices.
%
%   References:
%   M. Belkin and P. Niyogi, "Laplacian eigenmaps for dimensionality
%   reduction and data representation," Neural Computation,
%   15(6):1373-1396, 2003. https://doi.org/10.1162/089976603321780317
%   X. Pennec, P. Fillard and N. Ayache, "A Riemannian framework for tensor
%   computing," International Journal of Computer Vision, 66(1):41-66,
%   2006. https://doi.org/10.1007/s11263-005-3222-z
%
% Revision History:
%   2020: First release (testLaplacianEigenmap)
%   2026: Renamed (snake_case); laplacian_eigenmap replaces
%       LaplacianEigenmap. The R-peaks come from peak_det_likelihood (the
%       legacy local-peak and matched-filter detection and the beat
%       rejection options are dropped); the figures show the R-peaks, the
%       distance matrix and 2-D embedding of one window, the eigenvalues
%       and the signal RMS in separate panels, and the invariance to a
%       mixing of the channels is checked. Python twin:
%       python/examples/ecg/example_laplacian_eigenmap.py
%   2026: Renamed from test_laplacian_eigenmap (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2020
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Spectral embedding of multichannel ECG beats with Laplacian eigenmaps of beat covariances
% An exploratory experiment (Reza Sameni, 2020; the original header reads "A test script for
% Laplacian Eigen-maps for ECG signals"). Each beat of a 15-channel ECG is cut around its R-peak and
% summarized by its spatial covariance matrix $C_k$ (15 by 15). The beats are taken in sliding
% windows of $K$ = 7 consecutive beats, and `laplacian_eigenmap` embeds the 7 matrices of each window
% in three steps:
%
% 1. Distance: $\delta_{ij} = \sum_n \log^2 \lambda_n$, where $\lambda_n$ are the generalized
%    eigenvalues of the pair $(C_i, C_j)$: the squared affine-invariant Riemannian distance (Pennec,
%    Fillard & Ayache, 2006). It is zero for $C_i = C_j$, and it does not change when every $C_k$ is
%    replaced by $A C_k A^T$ with the same invertible matrix $A$ (the same mixing of the channels),
%    or multiplied by the same constant.
% 2. Similarity: $W_{ij} = \exp(-\delta_{ij}/\epsilon)$, with $\epsilon = \kappa$ times the median
%    of the 21 distances between distinct beats of the window ($\kappa$ = 1 here).
% 3. Embedding (Belkin & Niyogi, 2003): eigendecomposition of $D^{-1/2} W D^{-1/2}$, where $D$ is
%    the diagonal matrix of the row sums of $W$. Its eigenvalues $d_1 = 1 \ge d_2 \ge \dots$ are in
%    descending order, with eigenvectors $V$ (7 by 7); $1 - d_m$ are the eigenvalues of the
%    normalized graph Laplacian $I - D^{-1/2} W D^{-1/2}$. The first eigenvector is trivial; row $i$
%    of $V(:, 2{:}3)$ gives the 2-D embedding coordinates of beat $i$ of the window.
%
% Because $\epsilon$ is the median distance of each window, $W$, $d$ and $V$ depend only on the
% distances relative to their median: a large $d_2$ (close to 1) means the beats of the window form
% two well-separated groups, a small one that they are evenly spread.
%
% What to look for: the distance matrix and the 2-D embedding of one window (similar beats are close),
% the eigenvalues $d_2$ to $d_5$ along the record, and the numerical check of the invariance to a
% mixing of the channels.

clear
close all
clc

%% Data and R-peaks
% The sample record `ecg_0011`: 15 channels (12 standard leads and the 3 Frank leads), 60 s at 1 kHz,
% in mV, from the PTB Diagnostic ECG Database. The baseline (a zero-phase lowpass at 3 Hz) is
% subtracted from every channel. The R-peaks are detected on lead I (channel 1) with
% `peak_det_likelihood` (the consensus peaks). Each beat spans 0.3 s before to 0.4 s after its
% R-peak (701 samples).
%
% What to look for: one R-peak (red dot) on every beat of lead I.
rec = load('ecg_0011.mat');
data = rec.data;
fs = rec.fs;
f_cut = 3.0; % cut-off of the baseline filter (Hz)
w_before_R = 0.3; w_after_R = 0.4; % beat window around the R-peak (s)
refch = 1; % lead I
[N, T] = size(data);
wlenL = round(w_before_R*fs);
wlenR = round(w_after_R*fs);
x = data - lp_filter_zero_phase(data, f_cut/fs); % baseline wander removal
[~, ~, peak_indexes] = peak_det_likelihood(x(refch, :), fs); % consensus R-peaks (1-based)
peak_indexes = peak_indexes(:)';
peak_indexes = peak_indexes(peak_indexes - wlenL >= 1 & peak_indexes + wlenR <= T); % whole beats only
rr = diff(peak_indexes)/fs;
fprintf('%d beats, RR %.2f to %.2f s (mean %.2f s)\n', numel(peak_indexes), min(rr), max(rr), mean(rr));

t = (0 : T - 1)/fs;
zoom = t < 10;
pz = peak_indexes(peak_indexes <= nnz(zoom));
figure('Position', [50 50 1400 350]); hold on
plot(t(zoom), x(refch, zoom), 'k', 'LineWidth', 0.8);
plot(t(pz), x(refch, pz), 'r.', 'MarkerSize', 16);
grid on; box on; xlim([0 10]);
xlabel('time (s)'); ylabel('lead I (mV)');
legend('lead I (baseline removed)', 'R-peaks', 'Location', 'northoutside', 'Orientation', 'horizontal');
title('Lead I and its R-peaks (first 10 s)');

%% Beat-wise spatial covariance matrices
% For beat $k$ and each channel, the 701 samples of the beat are taken and the channel's value at the
% R-peak sample is subtracted. With $X_k$ the 15 by 701 matrix of these segments, $C_k = X_k X_k^T$
% (in mV$^2$; a common scale factor would not change the distances). All matrices must be positive
% definite (a singular one gives infinite distances): their smallest eigenvalue is printed.
L = numel(peak_indexes);
C = zeros(N, N, L); % beat-wise spatial covariance matrices
eig_min = inf;
for k = 1 : L
    p = peak_indexes(k);
    X = x(:, p - wlenL : p + wlenR) - x(:, p);
    C(:, :, k) = X*X';
    eig_min = min(eig_min, min(eig(C(:, :, k))));
end
fprintf('smallest eigenvalue of the %d matrices: %.2e mV^2 (positive definite)\n', L, eig_min);

%% One window: distances and embedding
% The first window (beats 1 to 7): (a) the matrix of squared Riemannian distances $\delta_{ij}$
% between its beats (dimensionless); (b) the 2-D embedding of the 7 beats, the rows of
% $V(:, 2{:}3)$, each point labelled by its beat number (eigenvectors are defined up to a sign: each
% is given the sign that makes its largest entry positive). The eigenvalues $d$ of the window are
% printed.
%
% What to look for: beats with a small distance in (a) are close in (b); the embedding is a picture
% of the distance matrix, not of time (consecutive beats need not be neighbours). The distances are
% large (tens) although the beats look alike: every generalized eigenvalue counts equally in
% $\delta_{ij}$, and the 12 standard leads are linearly dependent (only 8 are independent), so 4 or
% more directions of each $C_k$ hold only the noise and the 0.001 mV rounding of the record (the
% smallest eigenvalue printed above); their beat-to-beat changes dominate the distances.
K = 7; % beats per window
kappa = 1.0; % kernel scale, relative to the median distance
[V1, d1, delta1] = laplacian_eigenmap(C(:, :, 1:K), kappa);
[~, imax] = max(abs(V1));
V1 = V1 .* sign(V1(sub2ind(size(V1), imax, 1:K))); % eigenvector signs: largest entry positive
fprintf('eigenvalues d of the first window: %s\n', mat2str(round(d1(:)', 3)));
figure('Position', [50 50 1300 580]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile;
imagesc(delta1); axis image; colormap(gca, parula);
cb = colorbar; cb.Label.String = '\delta_{ij} (dimensionless)';
for i = 1 : K
    for j = 1 : K
        if delta1(i, j) < 0.6*max(delta1(:)), c = 'w'; else, c = 'k'; end
        text(j, i, sprintf('%.2f', delta1(i, j)), 'HorizontalAlignment', 'center', 'FontSize', 9, 'Color', c);
    end
end
set(gca, 'XTick', 1:K, 'YTick', 1:K); xlabel('beat'); ylabel('beat');
title('(a) Squared Riemannian distances \delta_{ij}', 'FontWeight', 'normal');
nexttile;
plot(V1(:, 2), V1(:, 3), 'o', 'MarkerSize', 9, 'MarkerFaceColor', [0.12 0.47 0.71], 'Color', [0.12 0.47 0.71]);
for i = 1 : K
    text(V1(i, 2), V1(i, 3), sprintf('  %d', i), 'FontSize', 12, 'FontWeight', 'bold', 'VerticalAlignment', 'bottom');
end
grid on; box on; axis padded
xlabel('embedding coordinate 1: V(i, 2)'); ylabel('embedding coordinate 2: V(i, 3)');
title('(b) 2-D Laplacian-eigenmap embedding of the 7 beats', 'FontWeight', 'normal');
title(tl, 'The first window of 7 beats: distance matrix and embedding');

%% Laplacian eigenmaps over sliding windows of 7 beats
% The windows of beats $n-6$ to $n$, for $n$ = 7 to the last beat, advance one beat at a time;
% each gives $d(:, n)$ and $V(:, :, n)$ (the first 6 columns stay NaN). (a) The eigenvalues $d_2$
% to $d_5$ of each window (dimensionless, log scale), plotted at the time of its last R-peak.
% (b) For reference, the RMS of the 15 channels at each sample, smoothed by a 1 s moving average
% (forward and backward), in mV.
%
% What to look for: the eigenvalues fluctuate from window to window around stable levels, with no
% trend or jump: this record has no change of beat morphology; the RMS is nearly constant too (its
% drop at the two ends is an edge effect of the smoothing).
d = nan(K, L);
V = nan(K, K, L);
for n = K : L
    [V(:, :, n), d(:, n)] = laplacian_eigenmap(C(:, :, n-K+1:n), kappa);
end
wlen = round(fs); % 1 s moving average
nrm = filtfilt(ones(1, wlen), wlen, sqrt(mean(x.^2, 1)));
figure('Position', [50 50 1400 650]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
nexttile;
semilogy(t(peak_indexes), d(2:5, :)', '.-');
grid on; box on; ylabel('eigenvalue (dimensionless)'); xlim([0 t(end)]);
legend('d_2', 'd_3', 'd_4', 'd_5', 'Location', 'eastoutside');
title('(a) Eigenvalues d_2 to d_5 of each window of 7 beats (at its last R-peak)', 'FontWeight', 'normal');
nexttile;
plot(t, nrm, 'k', 'LineWidth', 1);
grid on; box on; xlim([0 t(end)]);
xlabel('time (s)'); ylabel('smoothed RMS (mV)');
title('(b) RMS of the 15 channels, 1 s moving average', 'FontWeight', 'normal');
title(tl, 'Laplacian-eigenmap eigenvalues along the record');

%% Invariance to a mixing of the channels
% Every $C_k$ of the first window is replaced by $A C_k A^T$, with the same invertible 15 by 15
% matrix $A$ (a fixed matrix: the identity plus 0.3 times a matrix of sines; its condition number
% is printed), and the embedding is recomputed. The largest differences of the distances, the
% eigenvalues and the eigenvectors (up to their sign) are printed.
%
% What to look for: the differences are about a millionth of the values or less (round-off,
% amplified by the poor conditioning of the $C_k$): the Riemannian distance, and so the whole
% embedding, does not see a linear mixing of the channels (e.g. another lead system or electrode
% placement).
ii = 1 : N;
A = eye(N) + 0.3*sin(ii'*ii); % an invertible mixing of the channels
C_mixed = zeros(N, N, K);
for k = 1 : K
    C_mixed(:, :, k) = A*C(:, :, k)*A'; % A C_k A^T
end
[V1m, d1m, delta1m] = laplacian_eigenmap(C_mixed, kappa);
sg = sign(sum(V1 .* V1m, 1)); % eigenvector signs
fprintf('condition number of A: %.1f\n', cond(A));
fprintf('max |delta difference| = %.1e (max delta %.2f)\n', max(abs(delta1m(:) - delta1(:))), max(delta1(:)));
fprintf('max |d difference| = %.1e\n', max(abs(d1m(:) - d1(:))));
fprintf('max |V difference| (up to sign) = %.1e\n', max(max(abs(V1m .* sg - V1))));

%% Things to try
% Change the window length `K` or the kernel scale `kappa`. Keep only the 8 independent leads (I, II,
% V1-V6) and compare the distances. Replace a few beats by beats of another record (or add noise to
% them) and see the distances, the embedding and $d_2$ react.
