% example_linear_algebra - Signal subspace dimension, subspace angles, generalized eigenvectors, polar decomposition and spherical coordinates of a multichannel ECG.
%
%   The linear-algebra tools of OSET on an 8-channel maternal/fetal ECG: the
%   number of signals in the channels (dimension_estimation), the angles
%   between the subspaces of the abdominal and the thoracic channels
%   (column_subspace_angle, subspace_principal_angles), the generalized
%   eigenvectors of a pair of covariance matrices (gevd_spd), the polar
%   decomposition of a cross-covariance matrix (polar_decomposition) and
%   the spherical coordinates of points (cartesian_spherical_transform).
%
% Revision History:
%   2026: First release. Python twin: python/examples/generic/example_linear_algebra.py
%   2026: The 8 channels shown first; the information criteria on a
%       logarithmic scale with their minima marked; figures 14 in wide.
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Signal subspace dimension, subspace angles, generalized eigenvectors, polar decomposition and spherical coordinates
% Multichannel recordings are mixtures of a few sources (here the maternal and the fetal hearts) and
% noise. The eigenvalues of the channel covariance tell how many sources there are; the angles
% between subspaces tell how similar the patterns seen by two groups of channels are; the
% generalized eigenvectors of two covariance matrices give the directions that maximize their ratio
% (the core of the periodic and spectral component analyses of OSET); the polar decomposition writes
% a matrix as a rotation times a stretch; and spherical coordinates give the length and direction of
% vectors, such as a cardiac dipole.
%
% What to look for: eigenvalues that fall by four decades over the eight channels, of which the
% information criteria (which assume a white noise of equal power in all channels) count almost all as
% signals with 2500 samples, while a few dominate; small principal angles (cosines close to 1) for patterns shared by both channel groups;
% the generalized eigenvalues in descending order; and the exact round trips of the decompositions.
% Try the other ENS rule ('mp') of dimension_estimation, or other channel groups.

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% Data
% The 8-channel DaISy record fetal_ecg_0001 (10 s, fs = 250 Hz; channels 1-5 abdominal, 6-8
% thoracic; amplitude units not documented, written "a.u." below), with the mean of each channel
% removed.
%
% What to look for: the first 5 s of the eight channels. The maternal beats (about 1.3 per second) are
% in every channel, largest in the thoracic ones (6-8); the smaller and faster fetal beats are visible
% in some abdominal channels (e.g. 1 and 2); channel 4 also carries a slow, respiration-like
% drift.
rec = load('fetal_ecg_0001.mat');
x = rec.data;
x = x - mean(x, 2);
fprintf('%d channels x %d samples, fs = %g Hz\n', size(x, 1), size(x, 2), rec.fs);
plot_multichannel_data(x, 8, 'k', rec.fs, 'The 8 channels (a.u.): 1-5 abdominal, 6-8 thoracic', [0 5]);

%% Number of signals
% dimension_estimation returns the eigenvalues of the covariance matrix, the AIC, MDL and NEW
% criteria for k = 0, 1, ... signals (the estimate minimizes each one; index k + 1 in MATLAB) and,
% from the noise variance, the effective number of signals ENS. The noise variance is taken as the
% mean of the three smallest eigenvalues (the channels are dominated by noise there).
%
% What to look for: left, the eigenvalues on a logarithmic scale with the ENS threshold (one dominant
% maternal source, then a slow decay over four decades); right, the AIC and MDL criteria against the
% candidate number of signals k, on a logarithmic scale, with their minima circled: both fall steadily
% and are smallest at k = 7, the largest value they can take with 8 channels. The criteria assume a
% white noise of equal power in all channels; with the unequal noise of these channels they count
% almost every eigenvalue as a signal, and the eigenvalue plot is the more useful guide here.
ev = sort(eig(cov(x')));
noisevar = mean(ev(1:3));            % a.u.^2: the noise floor
[lambda, AIC, MDL, NEW, ENSTh, ENS] = dimension_estimation(x, noisevar);
[~, k_aic] = min(AIC);  [~, k_mdl] = min(MDL);
fprintf('eigenvalues (a.u.^2): %s\n', sprintf('%.1f ', lambda));
fprintf('estimated number of signals: AIC %d, MDL %d, effective number of signals %d\n', k_aic-1, k_mdl-1, ENS);
figure('Units', 'inches', 'Position', [1 1 14 5]);
colororder(gcf, line_colors);
subplot(121); semilogy(1:length(lambda), lambda, 'o-'); hold on
yline(noisevar*ENSTh, 'r--', 'ENS threshold');
grid; xlabel('eigenvalue index'); ylabel('eigenvalue (a.u.^2)');
title('Eigenvalues: one dominant source, then a slow decay to the noise floor');
subplot(122);
semilogy(0:length(AIC)-1, AIC, 'o-', 'Color', line_colors(1, :)); hold on
semilogy(0:length(MDL)-1, MDL, 's-', 'Color', line_colors(2, :));
plot([k_aic, k_mdl] - 1, [AIC(k_aic), MDL(k_mdl)], 'ro', 'MarkerSize', 14, 'LineWidth', 2);
grid on; xlabel('candidate number of signals k'); ylabel('criterion'); legend('AIC', 'MDL', 'minimum');
title(sprintf('Information criteria: minimal at k = %d (AIC) and %d (MDL)', k_aic - 1, k_mdl - 1));

%% Angles between subspaces
% The 3 dominant temporal patterns of the abdominal channels (left singular vectors of the channels,
% one column per pattern) are the columns of A, the 2 dominant temporal patterns of the thoracic
% channels those of B; Vb holds the spatial patterns (channel weights) of the thoracic channels.
% column_subspace_angle gives the angles between every column of A and every column of B (they
% depend on the signs of the columns: the largest entry of each column is made positive, since
% singular vectors are defined up to a sign); subspace_principal_angles gives the cosines of the
% principal angles between the two subspaces, which do not depend on the bases.
[Ua, ~, ~] = svd(x(1:5, :)', 'econ');
[Ub, ~, Vb] = svd(x(6:8, :)', 'econ');
A = fix_signs(Ua(:, 1:3));
B = fix_signs(Ub(:, 1:2));
Vb = fix_signs(Vb);
[~, tmin, tmax] = column_subspace_angle(A, B);
cos_t = subspace_principal_angles(A, B);
fprintf('column_subspace_angle: min %.1f, max %.1f degrees\n', tmin, tmax);
fprintf('subspace_principal_angles (cos): %s\n', sprintf('%.3f ', cos_t));

%% Generalized eigenvectors
% gevd_spd solves C1 w = lambda C0 w for the covariance C0 of the channels and the symmetrized
% covariance C1 at a lag of 4 samples (16 ms): the first rows of W are the most "smooth"
% combinations of the channels (largest lagged correlation). gevd_spd is a MATLAB helper of the
% source separation methods (in Python, the private module oset.generic.linear_algebra._gevd; the
% Python twin solves the same problem with scipy.linalg.eigh). The figure shows the first three
% components (the smoothest: a slow, respiration-like activity, then the ECG beats) and the last one
% (the least correlated at the lag: the sharpest spikes and the noise), with their generalized
% eigenvalues.
lag = 4;                             % samples (16 ms at 250 Hz): within the QRS complex
C0 = x*x'/size(x, 2);
C1 = x(:, 1+lag:end)*x(:, 1:end-lag)'/(size(x, 2) - lag);
C1 = (C1 + C1')/2;
[W, gev] = gevd_spd(C1, C0, true);
fprintf('generalized eigenvalues: %s\n', sprintf('%.4f ', gev));
y = W*x;
figure('Units', 'inches', 'Position', [1 1 14 9.2]);
colororder(gcf, line_colors);
for k = [1 2 3 8]
    subplot(4, 1, find([1 2 3 8] == k));
    plot((0:size(x, 2)-1)/rec.fs, y(k, :), 'LineWidth', 0.8); grid; ylabel('component (a.u.)');
    title(sprintf('component %d: generalized eigenvalue %.2f (lag-4 correlation)', k, gev(k)));
end
xlabel('time (s)');

%% Polar decomposition
% polar_decomposition writes the 4 x 4 cross-covariance between channels 1-4 and channels 5-8 as
% Q*P, with Q orthogonal (a rotation or reflection) and P symmetric positive semidefinite (a
% stretch).
M = x(1:4, :)*x(5:8, :)'/size(x, 2);
[Q, P] = polar_decomposition(M);
fprintf('polar_decomposition: |Q*P - M| = %.2e, |Q''*Q - I| = %.2e, eigenvalues of P %s\n', ...
    norm(Q*P - M), norm(Q'*Q - eye(4)), sprintf('%.3f ', sort(eig((P+P')/2), 'descend')));

%% Spherical coordinates
% cartesian_spherical_transform converts points (one per row) to spherical coordinates [r, angles]
% (radians) and back; 'CARTtoSPHR-ISO' gives the physics convention [r, theta, phi] of 3-vectors,
% with theta measured from the z axis. The first two spatial patterns of the thoracic channels (the
% columns of Vb) are 3-vectors: their directions are printed.
pts = [1 1 sqrt(2); 0 0 1; 1 -1 0; Vb(:, 1:2)'];
sph = cartesian_spherical_transform(pts, 'CARTtoSPHR');
back = cartesian_spherical_transform(sph, 'SPHRtoCART');
iso = cartesian_spherical_transform(pts, 'CARTtoSPHR-ISO');
fprintf('[r, phi1, phi2] of (1, 1, sqrt(2)): %s\n', sprintf('%.4f ', sph(1, :)));
fprintf('ISO [r, theta, phi] of the thoracic patterns: %s\n', sprintf('%.4f ', iso(4:5, :)'));
fprintf('round-trip error: %.2e\n', max(abs(back(:) - pts(:))));

%% Local function
function V = fix_signs(V)
% The entry of largest magnitude of each column is made positive (singular vectors are defined up to a sign).
[~, i] = max(abs(V), [], 1);
V = V .* sign(V(sub2ind(size(V), i, 1:size(V, 2))));
end
