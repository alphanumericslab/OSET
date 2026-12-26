function [lambda, AIC, MDL, NEW, ENSTh, ENS, fhand] = dimension_estimation(x, noisevar, varargin)
% dimension_estimation - Estimate the signal subspace dimension of noisy multichannel data.
%
%   Estimates the number of signals (sources) mixed in L-channel data x
%   observed in additive white noise, from the eigenvalues
%   lambda_1 >= ... >= lambda_L of the sample covariance of x (normalized by
%   N, mean removed). Three information-theoretic criteria are returned as
%   functions of the candidate number of signals k = 0, 1, ...; the estimate
%   is the k that minimizes each criterion (index k + 1 in MATLAB):
%
%   - AIC (Akaike) and MDL (Rissanen, minimum description length), in the
%     form of Wax and Kailath: with g and a the geometric and arithmetic means
%     of the n - k smallest eigenvalues (n channels, m samples),
%         AIC(k) = -2 (n - k) m log(g/a) + 2 k (2n - k)
%         MDL(k) = -(n - k) m log(g/a) + k (2n - k) log(m) / 2
%     The log-likelihood term measures how far the n - k smallest eigenvalues
%     are from being equal (white noise); the second term penalizes the number
%     of free parameters.
%   - NEW (Nadakuditi-Edelman, real-valued data, beta = 1), designed for few
%     samples per channel (m of the order of n):
%         t(k) = n [ (n - k) sum(l^2) / (sum l)^2 - (1 + n/m) ] - (2/beta - 1) n/m
%         NEW(k) = beta/4 (m/n)^2 t(k)^2 + 2 (k + 1)
%     with the sums over the n - k smallest eigenvalues l.
%
%   With a known noise variance, the effective number of signals ENS is the
%   number of eigenvalues above noisevar*ENSTh, with ENSTh set by ens_rule:
%   - 'bbp' (default): ENSTh = 1 + sqrt(L/N), the threshold used in the
%     ocular artifact removal of Sameni and Gouy-Pailler (2014), where the
%     channels are normalized to a common variance. 1 + sqrt(L/N) is the
%     detectability (BBP) threshold of Baik, Ben Arous and Peche (2005): a
%     population eigenvalue (in units of noisevar) above it produces a sample
%     eigenvalue separated from the noise bulk. It is not the edge of the
%     bulk itself: the sample eigenvalues of pure white noise extend up to
%     (1 + sqrt(L/N))^2 (see Notes), so this rule also counts noise
%     eigenvalues.
%   - 'mp': ENSTh = (1 + sqrt(L/N))^2, the upper edge of the
%     Marchenko-Pastur distribution of white-noise sample eigenvalues
%     (Marchenko and Pastur, 1967): ENS counts the sample eigenvalues above
%     the noise bulk.
%   The criteria do not use noisevar.
%
% Syntax:
%   [lambda, AIC, MDL, NEW, ENSTh, ENS, fhand] = dimension_estimation(x, noisevar)
%   [lambda, AIC, MDL, NEW, ENSTh, ENS, fhand] = dimension_estimation(x, noisevar, flagplot)
%   [lambda, AIC, MDL, NEW, ENSTh, ENS, fhand] = dimension_estimation(x, noisevar, flagplot, ens_rule)
%
% Inputs:
%   x: Input data matrix (L x N), L channels and N samples. A row vector is
%       one channel (L = 1), for which the only eigenvalue is the variance of
%       x and AIC = MDL = 0. Any amplitude unit.
%   noisevar: Noise variance (per channel, in the squared units of x); used
%       for ENS only.
%   flagplot (optional): true to plot the normalized eigenvalues, the three
%       criteria and the eigenvalues with the ENS threshold. Default: false
%       ([] also gives the default).
%   ens_rule (optional): ENS threshold rule, 'bbp' (1 + sqrt(L/N), Sameni
%       and Gouy-Pailler 2014) or 'mp' ((1 + sqrt(L/N))^2, Marchenko-Pastur
%       edge). Default: 'bbp' ([] or '' also gives the default).
%
% Outputs:
%   lambda: Eigenvalues of the covariance matrix in descending order (L x 1);
%       eigenvalues at or below the rank tolerance max(L, N)*eps(lambda(1))
%       are returned as 0. In the squared units of x.
%   AIC: Akaike information criterion for k = 0, ..., min(N, L) - 1 signals
%       (1 x min(N, L)). Dimensionless.
%   MDL: Minimum description length criterion, same size as AIC.
%   NEW: Nadakuditi-Edelman criterion, same size as AIC.
%   ENSTh: Effective number of signals threshold relative to noisevar
%       (dimensionless): 1 + sqrt(L/N) for 'bbp', (1 + sqrt(L/N))^2 for 'mp'.
%   ENS: Effective number of signals: the number of eigenvalues above
%       noisevar*ENSTh.
%   fhand: Handles of the three figures (1 x 3), or [] if not plotted.
%
% Requirements:
%   Statistics and Machine Learning Toolbox (geomean)
%
% Notes:
%   The criteria are computed on the r non-zero eigenvalues only (r, the rank
%   of the covariance, is L for full-rank data with N > L), as an r-channel
%   problem (n = r) with m = max(N, L) samples. For N > L this is the usual
%   definition (r = L channels, N samples); with linearly dependent channels
%   (e.g. the derived leads of a 12-lead ECG) r < L. For N <= L the covariance
%   has at most N - 1 non-zero eigenvalues (the mean is removed); they are,
%   up to a common factor, those of the N x N covariance with the roles of
%   channels and samples exchanged, hence r channels and L samples (the
%   criteria are scale-invariant). Entries k >= r are Inf (no non-zero
%   eigenvalue left to test; never the minimum).
%
%   ENS of pure white noise (zero sources, noisevar the true noise variance,
%   mean over 500 realizations): with 'bbp' about 3.6, 1.6 and 6.2 for
%   (L, N) = (19, 64), (8, 1000) and (32, 256); with 'mp' about 0.1 (the
%   largest noise eigenvalue fluctuates around the edge on the Tracy-Widom
%   scale).
%
% Example:
%   % Three sources mixed in 8 channels with unit-variance white noise
%   s = randn(3, 2000);
%   x = randn(8, 3) * s + randn(8, 2000);
%   [lambda, AIC, MDL, NEW, ENSTh, ENS] = dimension_estimation(x, 1);
%   [~, k] = min(MDL); k - 1 % estimated number of signals
%   % ENS with the Marchenko-Pastur edge (eigenvalues above the noise bulk)
%   [~, ~, ~, ~, ~, ENS_mp] = dimension_estimation(x, 1, false, 'mp')
%
% References:
%   M. Wax and T. Kailath, "Detection of signals by information theoretic
%       criteria," IEEE Transactions on Acoustics, Speech, and Signal
%       Processing, vol. 33, no. 2, pp. 387-392, 1985, doi:10.1109/TASSP.1985.1164557.
%   R. R. Nadakuditi and A. Edelman, "Sample eigenvalue based detection of
%       high-dimensional signals in white noise using relatively few samples,"
%       IEEE Transactions on Signal Processing, vol. 56, no. 7,
%       pp. 2625-2638, 2008, doi:10.1109/TSP.2008.917356.
%   R. Sameni and C. Gouy-Pailler, "An iterative subspace denoising algorithm
%       for removing electroencephalogram ocular artifacts," Journal of
%       Neuroscience Methods, vol. 225, pp. 97-105, 2014.
%       https://doi.org/10.1016/j.jneumeth.2014.01.024
%   V. A. Marchenko and L. A. Pastur, "Distribution of eigenvalues for some
%       sets of random matrices," Mathematics of the USSR-Sbornik, vol. 1,
%       no. 4, pp. 457-483, 1967, doi:10.1070/SM1967v001n04ABEH001994.
%   J. Baik, G. Ben Arous and S. Peche, "Phase transition of the largest
%       eigenvalue for nonnull complex sample covariance matrices," The Annals
%       of Probability, vol. 33, no. 5, pp. 1643-1697, 2005, doi:10.1214/009117905000000233.
%
% Revision History:
%   2013: First release.
%   2023: Renamed from deprecated version EstimateDimension().
%   2026: Rank-deficient covariance (e.g. N <= L): eigenvalues below the rank
%       tolerance are set to 0 and the criteria are computed on the non-zero
%       ones (geomean errored on the rounded-negative eigenvalues). Plots: the
%       threshold line is drawn at noisevar*ENSTh (the detection threshold; it
%       was at ENSTh + noisevar), the first min(N, L) eigenvalues are plotted
%       (error for N < L) and the natural-log axis is no longer labeled dB.
%       ens_rule option: 'mp' uses the Marchenko-Pastur edge
%       (1 + sqrt(L/N))^2 as ENS threshold; 'bbp' (default) keeps
%       1 + sqrt(L/N). The threshold plot label follows the rule.
%   2026 (v5.1.0): Python fixed to accept a single channel, as here (it
%       raised an error); results unchanged here.
%
% Authors:
%   Reza Sameni, 2013-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET


flagplot = nargin > 2 && ~isempty(varargin{1}) && logical(varargin{1});
ens_rule = '';
if nargin > 3 && ~isempty(varargin{2})
    ens_rule = lower(char(varargin{2}));
end
if isempty(ens_rule) % omitted, [], '' or "": default
    ens_rule = 'bbp';
end
if ~ismember(ens_rule, {'bbp', 'mp'})
    error('dimension_estimation:ens_rule', 'ens_rule must be ''bbp'' or ''mp''.');
end

L = size(x, 1);
N = size(x, 2);
% Eigenvalues of the sample covariance (normalized by N)
R = cov(x', 1);
[~, d] = eig(R);
lambda = sort(diag(d), 'descend');
% Numerically zero eigenvalues (rank tolerance as rank(); rounding makes some slightly negative)
lambda(lambda <= max(L, N) * eps(max(lambda(1), 0))) = 0;
P = min(N, L);
AIC = inf(1, P);
MDL = inf(1, P);
NEW = inf(1, P);

% Criteria on the r non-zero eigenvalues: an n-channel problem with m samples (n = L, m = N for
% full-rank data with N > L; see Notes). k signals leave the n - k smallest
% eigenvalues to the noise, which should then be equal.
n = nnz(lambda > 0);
m = max(N, L);
for k = 0:min(P, n)-1
    % Geometric over arithmetic mean of the noise eigenvalues: 1 if they are all equal
    g = geomean(lambda(k+1:n));
    a = mean(lambda(k+1:n));
    AIC(k+1) = -2*(n-k)*m*log(g/a) + 2*k*(2*n - k);
    MDL(k+1) = -(n-k)*m*log(g/a) + 0.5*k*(2*n - k)*log(m);

    % Nadakuditi-Edelman statistic of the noise eigenvalues (beta = 1: real-valued data)
    beta = 1;
    t = n*((n-k)*sum(lambda(k+1:n).^2)/sum(lambda(k+1:n))^2 - (1 + n/m)) - (2/beta - 1)* n/m;
    NEW(k+1) = beta/4*(m/n)^2*t^2 + 2*(k+1);
end

% Effective number of signals: eigenvalues above the scaled noise variance
switch ens_rule
    case 'bbp' % detectability (BBP) threshold, Sameni and Gouy-Pailler (2014)
        ENSTh = 1 + sqrt(L/N);
        th_label = '$\delta^2(1 + \sqrt{N_c/T})$';
    case 'mp' % Marchenko-Pastur upper edge of the white-noise eigenvalues
        ENSTh = (1 + sqrt(L/N))^2;
        th_label = '$\delta^2(1 + \sqrt{N_c/T})^2$';
end

K = find(lambda > noisevar*ENSTh);
ENS = length(K);
fhand = [];

if flagplot
    nn = 1:P;
    
    % Plotting normalized eigenvalues
    f1 = figure;
    hold on;
    plot(nn, log(lambda(1:P)/lambda(1)), 'linewidth', 3);
    plot(nn, log(lambda(1:P)/lambda(1)), 'ro', 'linewidth', 3);
    xlabel('n');
    ylabel('$\log(\lambda_n/\lambda_1)$', 'interpreter', 'latex');
    title('Normalized Eigenvalues');
    grid on;

    % Plotting AIC, MDL, and NEW (index k + 1 for k signals)
    f2 = figure;
    hold on;
    plot(log(AIC), '-', 'linewidth', 4, 'color', 0*ones(1, 3));
    plot(log(MDL), '-.', 'linewidth', 4, 'color', 0.6*ones(1, 3));
    plot(log(NEW), '--', 'linewidth', 4, 'color', 0.3*ones(1, 3));
    grid on;
    legend('AIC', 'MDL', 'NE');
    box on;
    set(gca, 'fontsize', 14);
    xlabel('m');
    hold off;

    % Plotting lambda and ENSTh
    f3 = figure;
    hold on;
    % (the threshold assumes channels normalized to a common noise variance)
    plot(nn, lambda(1:P), 'linewidth', 3, 'color', 0.2*ones(1, 3));
    plot(nn, lambda(1:P), '.', 'markersize', 30, 'color', 0.2*ones(1, 3));
    plot(nn, noisevar*ENSTh*ones(1, length(nn)), '--', 'linewidth', 4, 'color', 0.5*ones(1, 3));
    text(round(max(nn)/2), noisevar*ENSTh, th_label, 'FontSize', 18, 'interpreter', 'latex');
    axis tight;
    grid on;
    set(gca, 'fontsize', 16, 'box', 'on');
    set(gca, 'yscale', 'log');
    xlabel('$n$', 'interpreter', 'latex');
    ylabel('$\log(l_n)$', 'interpreter', 'latex');
    hold off;
    
    fhand = [f1 f2 f3]; % Storing the figure handles
end
