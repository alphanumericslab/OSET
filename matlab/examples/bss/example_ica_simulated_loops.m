% example_ica_simulated_loops - ICA of simulated loops (as the ECG vector
%   loops): a limacon mixed in 3-D with slow random-walk noise (scenario
%   1), and a 3-D limacon with lowpass random-walk noise (scenario 2).
%
% Revision History:
%   2008: First release (testSimulatedLoopsForICA1 and
%       testSimulatedLoopsForICA2, with FastICA)
%   2026: The two legacy scripts are one example (snake_case). The sources
%       are separated by JADE (jade_r) instead of the third-party FastICA,
%       which has no Python twin in OSET. The ICA sources are matched to the
%       true generators (correlation table, overlays), 2-D projections with
%       numbered ICA directions. Python twin:
%       python/examples/bss/example_ica_simulated_loops.py
%   2026: Renamed from test_ica_simulated_loops (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2008
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% ICA (JADE) of simulated loops, as the ECG vector loops
% The cardiac electrical activity is often represented by the vectorcardiogram (VCG): the
% trajectory of the heart's equivalent dipole in 3-D, which forms loops during each beat. Body
% surface ECG leads are, to a first approximation, linear projections (mixtures) of the VCG, so it
% is natural to ask what ICA recovers when it is applied to mixtures of loop-shaped signals.
%
% This example simulates two scenarios with a limacon loop ($r = a(1 - b \sin t)$):
%
% 1. a planar (2-D) loop with very slow random-walk noise, mixed into three channels;
% 2. a 3-D loop with lowpass random-walk noise.
%
% The coordinates of a loop are not independent sources: they are deterministic functions of the
% same angle $t$. The ICA model therefore does not hold, and JADE (Cardoso and Souloumiac, IEE Proc.
% F 140(6), 1993, doi:10.1049/ip-f-2.1993.0054) can only
% return the directions that make the projections as non-Gaussian as possible. The example checks
% this claim by comparing each estimated source with the true generators (the loop coordinates).
%
% What to look for: in a single noise draw, some generators may be matched well by an ICA source
% and others not; repeating the experiment over many noise draws shows that the match is not
% reliable. In scenario 1 the two in-plane coordinates come out rotated by an angle that changes
% with the (tiny) noise; in scenario 2 the coordinates $x$ and $z$ compete for one ICA source. ICA of ECG loops is a geometric decomposition of the
% loops, not a separation of independent generators. Try changing the noise levels or the loop
% parameters `a` and `b`.

clear
close all
clc

%% The loop
% A limacon in polar coordinates, sampled over ten turns with a step of 0.01 rad in the angle $t$
% (the "time" of the example). The coordinates are unitless (a.u.).
a = 2;
b = 2;
t = 0:.01:20*pi;
r = a * (1 - b*sin(t));
[x, y] = pol2cart(t, r);

%% Scenario 1: a planar loop mixed in 3-D
% The third coordinate is a slow random walk only, so the mixture is close to rank 2. JADE
% returns the separating matrix `W1`; its pseudo-inverse `A1` gives the source directions.
% scenario 1: a planar loop with slow random-walk noise, mixed in 3-D
x1 = x + .0001*cumsum(randn(size(t)));
y1 = y + .0002*cumsum(randn(size(t)));
z1 = .0001*cumsum(randn(size(t)));
A0 = [1 1 -2; 1 1 1; -.2 1 1];
data1 = A0*[x1 ; y1 ; z1];
W1 = jade_r(data1);
s1 = W1*data1;
A1 = pinv(W1);

%% Scenario 2: a 3-D loop
% A third coordinate $z = 2 \cos t$ makes the loop three-dimensional; each channel gets its own
% lowpass-filtered random-walk noise (baseline-like drift).
% scenario 2: a 3-D loop with lowpass random-walk noise
z = 2*cos(t);
A0 = [-1 1 -2; 1 1 1; -.2 1 1];
xyz = A0*[x ; y ; z];
data2 = zeros(size(xyz));
for k = 1 : 3
    data2(k, :) = xyz(k, :) + .05*lp_filter_zero_phase(cumsum(randn(size(t))), .001);
end
W2 = jade_r(data2);
s2 = W2*data2;
A2 = pinv(W2);

%% Matching the ICA sources to the true generators
% The true generators are the coordinates before mixing: $(x_1, y_1, z_1)$ in scenario 1 (the
% planar loop and the random-walk third coordinate) and $(x, y, z)$ in scenario 2. The absolute
% correlation coefficients $|\rho(\text{generator}_i, \text{source}_j)|$ are computed, and each
% generator is paired with its most correlated ICA source (greedy assignment), whose sign and scale
% are then fitted by least squares.
gen = {[x1; y1; z1], [x; y; z]};
data_all = {data1, data2};
s_all = {s1, s2};
A_all = {A1, A2};
names = {'Scenario 1 (planar loop)', 'Scenario 2 (3-D loop)'};
labs = {{'x_1', 'y_1', 'z_1'}, {'x', 'y', 'z'}};
C_all = cell(1, 2); order_all = cell(1, 2); Sm_all = cell(1, 2);
for k = 1 : 2
    [C_all{k}, order_all{k}, Sm_all{k}] = match_sources(gen{k}, s_all{k});
    fprintf('%s\n  |corr(generator i, ICA source j)|:\n', names{k});
    disp(round(C_all{k}, 3));
    fprintf('  matched ICA source of each generator: %s\n', mat2str(order_all{k}));
end

%% The data and the ICA directions
% What to look for: the three 2-D projections of the mixtures of each scenario, with the ICA
% directions (the columns of $A = W^{-1}$ normalized to unit length, red: one arrow per source,
% drawn from the data mean in both senses; a short arrow points out of the plane of the
% projection). The directions follow the geometry of the loop (its symmetry axis and its extent),
% not the original coordinate axes, which are not orthogonal after mixing.
pairs = [1 2; 1 3; 2 3];
for k = 1 : 2
    dd = data_all{k};
    A = A_all{k};
    mn = mean(dd, 2);
    L = 0.5*max(max(dd, [], 2) - min(dd, [], 2)); % arrow half-length: half the largest extent of the data
    figure('Position', [50 50 1400 480]);
    tl = tiledlayout(1, 3, 'TileSpacing', 'compact');
    for p = 1 : 3
        i = pairs(p, 1); j = pairs(p, 2);
        nexttile; hold on
        plot(dd(i, :), dd(j, :), '.', 'Color', [0.12 0.47 0.71], 'MarkerSize', 2);
        for c = 1 : 3
            v = L*A([i j], c)/norm(A(:, c)); % projection of the unit direction
            plot(mn(i) + [-v(1) v(1)], mn(j) + [-v(2) v(2)], 'r', 'LineWidth', 2);
            text(mn(i) + 1.1*v(1), mn(j) + 1.1*v(2), sprintf('%d', c), 'Color', 'r', 'FontSize', 11);
        end
        xlabel(sprintf('channel %d (a.u.)', i)); ylabel(sprintf('channel %d (a.u.)', j));
        axis equal; grid on; box on
    end
    title(tl, sprintf('%s: the mixtures and the three ICA directions (numbered)', names{k}));
end

%%
% The ICA directions are oblique to each other and to the loop: they are the axes along which the
% projections of the loop are the most non-Gaussian. In scenario 1, channels 1 and 2 differ only
% by the tiny third coordinate, so their projection collapses onto a line.

%% ICA sources versus true generators
% What to look for: for each true generator (black), its matched ICA source (red, dashed), over the
% same window (the first three turns, $0 \le t < 6\pi$). A matched source that lies on its generator
% (correlation close to 1) is a true recovery; a source that only partly follows it is a mixture
% of several generators.
win = t < 6*pi;
for k = 1 : 2
    figure('Position', [50 50 1400 690]);
    tl = tiledlayout(3, 1, 'TileSpacing', 'compact');
    for i = 1 : 3
        nexttile; hold on
        plot(t(win), gen{k}(i, win), 'k', 'LineWidth', 2);
        plot(t(win), Sm_all{k}(i, win), 'r--', 'LineWidth', 1.2);
        ylabel(sprintf('%s (a.u.)', labs{k}{i}));
        title(sprintf('%s and ICA source %d: |correlation| = %.3f', labs{k}{i}, order_all{k}(i), ...
            C_all{k}(i, order_all{k}(i))), 'FontWeight', 'normal');
        grid on; box on
        if i == 1, legend('true generator', 'matched ICA source (scaled)', 'Location', 'northoutside', 'NumColumns', 2); end
    end
    xlabel('loop angle t (rad)');
    title(tl, sprintf('%s: each true generator and its best-matching ICA source', names{k}));
end

%%
% In a single draw, some generators may be matched well and others not, and which ones depends
% on the noise draw: the repeated draws below show how much the match varies.

%% The correlation matrices
% What to look for: a permutation of the identity (one entry close to 1 in each row and each
% column) would mean that ICA separated the generators in this draw.
figure('Position', [50 50 1100 460]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
for k = 1 : 2
    nexttile;
    C = C_all{k};
    imagesc(C, [0 1]); axis image
    for i = 1 : 3
        for j = 1 : 3
            if C(i,j) > 0.5, col = 'k'; else, col = 'w'; end
            text(j, i, sprintf('%.2f', C(i,j)), 'HorizontalAlignment', 'center', 'Color', col);
        end
    end
    set(gca, 'XTick', 1:3, 'XTickLabel', {'ICA 1', 'ICA 2', 'ICA 3'}, 'YTick', 1:3, 'YTickLabel', labs{k});
    xlabel('ICA source'); ylabel('true generator');
    title(names{k});
end
cb = colorbar; cb.Layout.Tile = 'east'; cb.Label.String = '|correlation coefficient|';
title(tl, 'Correlation between the loop coordinates and the ICA sources (one noise draw)');

%%
% A single draw can look like a separation or not; only repeating the experiment tells.

%% Repeated noise draws
% Both scenarios are repeated `n_trials` = 50 times with new noise draws (the loop and the mixing
% matrices are unchanged), and the absolute correlation of each generator with its matched ICA
% source is collected.
n_trials = 50;
mc = zeros(2, n_trials, 3); % scenario, trial, generator
A01 = [1 1 -2; 1 1 1; -.2 1 1];
A02 = [-1 1 -2; 1 1 1; -.2 1 1];
for k = 1 : n_trials
    g1 = [x + .0001*cumsum(randn(size(t))); y + .0002*cumsum(randn(size(t))); .0001*cumsum(randn(size(t)))];
    d1 = A01*g1;
    [C, order] = match_sources(g1, jade_r(d1)*d1);
    mc(1, k, :) = C(sub2ind([3 3], 1:3, order));
    d2 = A02*gen{2};
    for c = 1 : 3
        d2(c, :) = d2(c, :) + .05*lp_filter_zero_phase(cumsum(randn(size(t))), .001);
    end
    [C, order] = match_sources(gen{2}, jade_r(d2)*d2);
    mc(2, k, :) = C(sub2ind([3 3], 1:3, order));
end
for s = 1 : 2
    fprintf('%s: median matched |corr| per generator %s, min %s\n', names{s}, ...
        mat2str(round(median(squeeze(mc(s, :, :)), 1), 3)), mat2str(round(min(squeeze(mc(s, :, :)), [], 1), 3)));
end

%%
% What to look for: each dot is one draw (spread horizontally for readability), the black bar is
% the median. A generator that ICA recovers would sit at 1 in every draw. The dotted line is
% $1/\sqrt{2} \approx 0.71$, the correlation of a coordinate with a direction rotated by 45 degrees.
figure('Position', [50 50 1400 460]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
jitter = 0.08*linspace(-1, 1, n_trials);
cols = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173];
for s = 1 : 2
    nexttile; hold on
    for i = 1 : 3
        v = squeeze(mc(s, :, i));
        plot(i + jitter, v, 'o', 'Color', cols(i, :), 'MarkerFaceColor', cols(i, :), 'MarkerSize', 4);
        plot([i - 0.2, i + 0.2], median(v)*[1 1], 'k', 'LineWidth', 2.5);
    end
    yline(1/sqrt(2), 'k:');
    set(gca, 'XTick', 1:3, 'XTickLabel', labs{s});
    xlim([0.5 3.5]); ylim([0 1.02]);
    xlabel('true generator');
    if s == 1, ylabel('|correlation| with the matched ICA source'); end
    title(sprintf('%s, %d noise draws', names{s}, n_trials));
    grid on; box on
end
title(tl, 'Over repeated noise draws, ICA does not reliably recover the loop coordinates');

%%
% In scenario 1 the third coordinate (the random walk) is isolated, but the two in-plane
% coordinates come out rotated by an angle that changes from draw to draw (their correlations
% spread down towards 0.71): the loop alone does not fix the ICA rotation within its plane. In
% scenario 2, $y$ is matched in most draws, whereas $x$ and $z = 2\cos t$ compete for the same
% ICA source: $z$ takes it in almost every draw, leaving $x$ with a poor match. The rows of the
% correlation matrices spread over several ICA sources because the coordinates of a loop are not
% independent: there are no independent sources for ICA to recover.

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
    yy = Shat(order(i), :) - mean(Shat(order(i), :));
    xx = S(i, :) - mean(S(i, :));
    Sm(i, :) = (yy*xx')/(yy*yy')*yy + mean(S(i, :));
end
end
