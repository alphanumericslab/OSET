% example_ica_distribution - ICA of three sources with different distributions
%   (a smooth periodic wave, a square wave and lowpass-filtered uniform
%   noise) mixed by a fixed matrix.
%
%   Reference: J.-F. Cardoso and A. Souloumiac, "Blind beamforming for
%   non-Gaussian signals," IEE Proceedings F, 140(6):362-370, 1993.
%   https://doi.org/10.1049/ip-f-2.1993.0054
%
% Revision History:
%   2008: First release (testFastICADistribution, with FastICA)
%   2026: Renamed (snake_case). The sources are separated by JADE (jade_r)
%       instead of the third-party FastICA, which has no Python twin in OSET.
%       The estimates are matched to the true sources (order, sign, scale)
%       and compared through their correlation matrix; a case with two
%       Gaussian sources shows where ICA fails.
%       Python twin: python/examples/bss/example_ica_distribution.py
%   2026: Renamed from test_ica_distribution (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2008
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% ICA (JADE) of three sources with different distributions mixed by a fixed matrix
% Independent component analysis (ICA) models multichannel data as an instantaneous linear mixture
% $x(t) = A s(t)$ of statistically independent sources $s(t)$, and estimates a separating matrix $W$
% such that $\hat{s}(t) = W x(t)$ recovers the sources. ICA cannot recover the order, the sign or
% the scale of the sources (they are absorbed by the unknown mixing matrix), and it requires at most
% one Gaussian source: independence is measured by higher-order statistics, which vanish for
% Gaussian variables.
%
% This example mixes three sources with very different amplitude distributions (a smooth
% periodic wave, a binary square wave and filtered uniform noise) and separates them with JADE
% (joint approximate diagonalization of eigenmatrices, `jade_r`; Cardoso and Souloumiac, "Blind
% beamforming for non-Gaussian signals", IEE Proc. F 140(6), 1993,
% doi:10.1049/ip-f-2.1993.0054), which uses
% fourth-order cumulants. The estimates are then matched to the true sources (order, sign and
% scale), and the experiment is repeated with two Gaussian sources, which JADE cannot separate.
%
% What to look for: each matched estimate overlays its true source, and the matrix of absolute
% correlations between true and estimated sources is a permutation of the identity; with two
% Gaussian sources, only the non-Gaussian one is recovered and the two Gaussian ones stay mixed.
% Try changing the mixing matrix `A` (e.g. making two rows nearly equal, which makes the mixture
% ill-conditioned).

clear
close all
clc

%% The sources
% Three sources of 1000 samples: $s_1$ a squared sinusoid (smooth, periodic, sub-Gaussian), $s_2$
% a square wave (binary, strongly sub-Gaussian) and $s_3$ uniform noise lowpass filtered by an
% elliptic filter (close to Gaussian after the filtering, which averages the samples). The sources
% are unitless (a.u.); time is the sample index.
Wp = .2; % elliptic lowpass filter of the noise source
Ws = .25;
Rp = .5;
Rs = 60;
[N, Wn] = ellipord(Wp, Ws, Rp, Rs);
[b_lp, a_lp] = ellip(N, Rp, Rs, Wn);

N = 1000;
n = 0:N-1;
s1 = sin(2*pi*.003*n).^2;
s2 = double(mod(floor(n/53), 2) ~= 0); % square wave
s3 = filter(b_lp, a_lp, .3*(rand(1, N) - .5));
S = [s1 ; s2 ; s3];

%% Mixing and separation
% The sources are mixed by a fixed 3 x 3 matrix and separated by JADE. `jade_r` returns the
% separating matrix $W$; the estimated sources are $\hat{s} = W x$.
A = [1 2 3; 1 -1 4; 3 2 5];
X = A*S;
W = jade_r(X);
Shat = W*X;

%% Matching the estimates to the sources
% Since ICA leaves order, sign and scale undetermined, the estimates are compared with the true
% sources through the matrix of absolute correlation coefficients $|\rho(s_i, \hat{s}_j)|$. Each
% true source is paired with its most correlated estimate (greedy assignment), whose sign and
% scale are then fitted by least squares on the zero-mean signals (the mean is also undetermined).
% (The function match_sources is at the end of this script.)
[C, order, Smatched] = match_sources(S, Shat);
fprintf('estimate matched to each source: %s\n', mat2str(order));
fprintf('|corr(s_i, matched estimate)|: %s\n', mat2str(C(sub2ind(size(C), 1:3, order)), 4));

%% Sources, mixtures and matched estimates
% What to look for: each row is one source. The middle column (the mixtures) shows that every
% sensor sees a blend of all three sources; in the right column the matched JADE estimate (red,
% dashed) lies on the true source (black).
figure('Position', [50 50 1400 720]);
tl = tiledlayout(3, 3, 'TileSpacing', 'compact');
for i = 1 : 3
    nexttile(3*(i-1) + 1);
    plot(n, S(i,:), 'k');
    ylabel(sprintf('s_%d (a.u.)', i));
    if i == 1, title('True sources'); end
    nexttile(3*(i-1) + 2);
    plot(n, X(i,:), 'Color', [0 0.447 0.741]);
    ylabel(sprintf('x_%d (a.u.)', i));
    if i == 1, title('Mixtures x = A s'); end
    nexttile(3*(i-1) + 3); hold on
    plot(n, S(i,:), 'k', 'LineWidth', 1.5);
    plot(n, Smatched(i,:), 'r--');
    ylabel(sprintf('s_%d, ŝ_%d (a.u.)', i, order(i)));
    if i == 1
        title('Matched JADE estimates');
        legend('true source', 'matched JADE estimate', 'Location', 'northoutside', 'NumColumns', 2);
    end
end
for k = 1 : 9
    nexttile(k); grid on; box on
    if k > 6, xlabel('sample index n'); end
end
title(tl, 'JADE recovers the three non-Gaussian sources from their mixtures');

%%
% The matched estimates are indistinguishable from the true sources, although the mixtures look
% nothing like them.

%% The scatter plot of the mixtures
% What to look for: the binary source $s_2$ splits the mixture cloud into two parallel, thin slabs
% (one per level of the square wave), each slab being the image of the $(s_1, s_3)$ plane under
% $A$. Since $s_3$ is small, the slabs look like two parallel strips stretched along the image of
% the $s_1$ axis. ICA finds the directions of these edges.
figure('Position', [50 50 650 600]);
hold on
for lev = 0 : 1
    k = s2 == lev;
    plot3(X(1,k), X(2,k), X(3,k), '.', 'MarkerSize', 4, 'DisplayName', sprintf('s_2 = %d', lev));
end
view(3); grid on
xlabel('x_1 (a.u.)'); ylabel('x_2 (a.u.)'); zlabel('x_3 (a.u.)');
legend('Location', 'northwest');
title('The binary source splits the mixtures into two slabs');

%%
% The two colours (the two levels of $s_2$) occupy two parallel strips: the distribution of the
% mixtures is not a filled parallelepiped, because one source only takes two values.

%% Two Gaussian sources: where ICA fails
% The smooth wave and the filtered noise are replaced by two independent white Gaussian sources
% (unit variance); the square wave is kept. The same mixing matrix and JADE are applied, over 100
% independent draws of the Gaussian sources (`n_trials`). For comparison, the original
% non-Gaussian experiment is also repeated 100 times with new draws of the filtered uniform noise.
% Since any rotation of two independent Gaussian sources is still a pair of independent Gaussian
% sources, JADE returns an arbitrary rotation of them, set by the sampling fluctuations of their
% cumulants: the matched correlation is then $\max(|\cos\theta|, |\sin\theta|)$ for an arbitrary
% angle $\theta$, anywhere between $1/\sqrt{2} \approx 0.71$ (a 45 degree error) and 1.
n_trials = 100;
corr_gauss = zeros(n_trials, 2); % matched |corr| of the two Gaussian sources
corr_square = zeros(n_trials, 1); % matched |corr| of the square wave (with Gaussian sources)
corr_nongauss = zeros(n_trials, 3); % matched |corr| of the three non-Gaussian sources
for k = 1 : n_trials
    Sg = [randn(1, N); s2; randn(1, N)];
    [Cg, og] = match_sources(Sg, jade_r(A*Sg)*(A*Sg));
    cm = Cg(sub2ind([3 3], 1:3, og));
    corr_gauss(k, :) = cm([1 3]);
    corr_square(k) = cm(2);
    Sk = [s1; s2; filter(b_lp, a_lp, .3*(rand(1, N) - .5))];
    [Ck, ok] = match_sources(Sk, jade_r(A*Sk)*(A*Sk));
    corr_nongauss(k, :) = Ck(sub2ind([3 3], 1:3, ok));
end
fprintf('non-Gaussian sources: min matched |corr| over %d trials = %.3f\n', n_trials, min(corr_nongauss(:)));
fprintf('two Gaussian sources: matched |corr| median %.3f, range %.3f-%.3f; square wave min %.3f\n', ...
    median(corr_gauss(:)), min(corr_gauss(:)), max(corr_gauss(:)), min(corr_square));

%%
% What to look for: (a) for the first experiment, every row of the correlation matrix has one entry
% close to 1 (a permutation). (b) Over the repeated draws, the matched correlations of the
% non-Gaussian sources and of the square wave all stay close to 1, whereas those of the two Gaussian
% sources spread between about 0.71 (dotted line) and 1: the Gaussian pair is not separated.
figure('Position', [50 50 1400 500]);
tl = tiledlayout(1, 5, 'TileSpacing', 'compact');
nexttile([1 2]);
imagesc(C, [0 1]);
axis image
for i = 1 : 3
    for j = 1 : 3
        if C(i,j) > 0.5, col = 'k'; else, col = 'w'; end
        text(j, i, sprintf('%.2f', C(i,j)), 'HorizontalAlignment', 'center', 'Color', col);
    end
end
set(gca, 'XTick', 1:3, 'XTickLabel', {'ŝ_1', 'ŝ_2', 'ŝ_3'}, 'YTick', 1:3, 'YTickLabel', {'s_1', 's_2', 's_3'});
xlabel('JADE estimate'); ylabel('true source');
title('(a) |correlation|, non-Gaussian sources: a permutation');
cb = colorbar; cb.Label.String = '|correlation coefficient|';
nexttile([1 3]); hold on
edges = linspace(0.6, 1.0, 41);
histogram(corr_nongauss(:), edges, 'FaceColor', [0.17 0.63 0.17], 'FaceAlpha', 0.7);
histogram(corr_square, edges, 'FaceColor', [1 0.5 0.05], 'FaceAlpha', 0.7);
histogram(corr_gauss(:), edges, 'FaceColor', [0.12 0.47 0.71], 'FaceAlpha', 0.7);
xline(1/sqrt(2), 'k:', 'LineWidth', 1.2);
set(gca, 'YScale', 'log');
grid on; box on
xlabel('|correlation| between a source and its matched estimate');
ylabel(sprintf('count (%d draws)', n_trials));
legend('non-Gaussian sources s_1, s_2, s_3', 'square wave, with two Gaussian sources', ...
    'the two Gaussian sources', '1/\surd2 (45 degree error)', 'Location', 'northwest');
title('(b) Two Gaussian sources come out in an arbitrary rotation');

%%
% With non-Gaussian sources JADE recovers every source in every draw. With two Gaussian sources
% the square wave is still recovered, but the Gaussian pair comes out rotated by an arbitrary
% angle that changes from draw to draw: their matched correlations cover the whole range
% from 0.71 to 1.

function [C, order, Sm] = match_sources(S, Shat)
% Absolute correlations |rho(s_i, shat_j)| and the estimates reordered, signed and scaled to S.
m = size(S, 1);
R = corrcoef([S; Shat]');
C = abs(R(1:m, m+1:end));
order = zeros(1, m);
Cw = C;
for k = 1 : m
    [~, idx] = max(Cw(:));
    [i, j] = ind2sub(size(Cw), idx);
    order(i) = j;
    Cw(i, :) = -1;
    Cw(:, j) = -1;
end
Sm = zeros(size(S));
for i = 1 : m
    y = Shat(order(i), :) - mean(Shat(order(i), :));
    x = S(i, :) - mean(S(i, :));
    Sm(i, :) = (y*x')/(y*y')*y + mean(S(i, :));
end
end
