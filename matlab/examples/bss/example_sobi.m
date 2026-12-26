% example_sobi - Second-order blind identification (SOBI): separation by several
%   time lags, compared with the single lag of AMUSE, on Gaussian sources and
%   on a fetal ECG recording.
%
% Revision History:
%   2026 (v5.1.0): First version. Python twin: python/examples/bss/example_sobi.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Second-order blind identification (SOBI): separation by several time lags, compared with AMUSE
% Second-order methods separate mutually uncorrelated sources from their autocorrelations: after whitening, the
% covariance of the data at a lag $\tau$ is diagonal in the source coordinates. `amuse` diagonalizes the covariance
% at one lag, which fails when two sources have the same autocorrelation at that lag. `sobi` (Belouchrani et al.,
% 1997) jointly diagonalizes the covariances at several lags by Jacobi rotations, so that the sources only need to
% differ at one of the lags. Neither method uses higher-order statistics: Gaussian sources are separable.
%
% The example has two parts:
%
% * two Gaussian sources with the same autocorrelation (0.5) at lag 1 and different ones at lag 2, mixed on two
%   channels: the global matrix $G = W A$ (separating matrix times true mixing matrix) of each method shows
%   whether each output holds one source;
% * the eight channels of a maternal abdominal recording (DaISy): the SOBI components, ranked from the slowest.
%
% What to look for: $|G|$ has one large entry per row for SOBI and mixed rows for AMUSE; in the recording, SOBI
% gathers the fetal ECG in components of its own, apart from the maternal ECG.
%
% Reference: A. Belouchrani, K. Abed-Meraim, J.-F. Cardoso and E. Moulines (1997), A blind source separation
% technique using second-order statistics, IEEE Transactions on Signal Processing, 45(2), 434-444,
% doi:10.1109/78.554307.

clear
close all
clc

%% Two Gaussian sources that one lag cannot tell apart
% An AR(1) process $s_1(n) = 0.5\,s_1(n-1) + e_1(n)$ and an MA(1) process $s_2(n) = e_2(n) + e_2(n-1)$ have the same
% normalized autocorrelation at lag 1 (0.5); at lag 2 they differ (0.25 and 0). They are mixed by
% $A = [1, 0.6; -0.4, 1]$ (unitless amplitudes, 100000 samples).
N = 100000;
e = randn(2, N + 1);
s1 = filter(1, [1, -0.5], e(1, :));
s = [s1(2 : end); e(2, 2 : end) + e(2, 1 : end - 1)];
A = [1.0, 0.6; -0.4, 1.0];
x = A * s;
x = x - mean(x, 2);
r1 = mean(s(:, 2 : end) .* s(:, 1 : end - 1), 2) ./ mean(s.^2, 2);
r2 = mean(s(:, 3 : end) .* s(:, 1 : end - 2), 2) ./ mean(s.^2, 2);
fprintf('autocorrelation at lag 1: %.3f and %.3f; at lag 2: %.3f and %.3f\n', r1(1), r1(2), r2(1), r2(2));

%% AMUSE at lag 1 and SOBI with 5 lags
% The interference-to-signal ratio (ISR) of an output is the power of the other source in it, relative to that of
% its own source, read from the rows of $G$; the worst output is reported, in dB.
[~, W_amuse] = amuse(x, 1);
[~, W_sobi] = sobi(x, 5);
G_amuse = abs(W_amuse * A);
G_sobi = abs(W_sobi * A);
fprintf('worst interference-to-signal ratio: AMUSE %.1f dB, SOBI %.1f dB\n', isr_db(G_amuse), isr_db(G_sobi));

%% The global matrices
% $|G| = |W A|$ of the two methods as gray-level images (unitless; white is 0, black is the largest entry), with
% the values written in the cells. Rows: outputs; columns: true sources. What to look for: each SOBI row has one
% dark cell and one near zero (one source per output); the AMUSE rows have two cells of comparable size (each
% output is still a mixture).
G_all = {G_amuse, G_sobi};
titles = {'AMUSE, lag 1', 'SOBI, lags 1 to 5'};
figure('Position', [100, 100, 800, 380]);
tl = tiledlayout(1, 2);
for k = 1 : 2
    nexttile;
    imagesc(G_all{k}, [0, max([G_amuse(:); G_sobi(:)])]);
    colormap(flipud(gray));
    axis image
    for i = 1 : 2
        for j = 1 : 2
            text(j, i, sprintf('%.2f', G_all{k}(i, j)), 'HorizontalAlignment', 'center', 'Color', 'r', 'FontSize', 12);
        end
    end
    set(gca, 'XTick', 1 : 2, 'XTickLabel', {'source 1', 'source 2'}, 'YTick', 1 : 2, 'YTickLabel', {'output 1', 'output 2'});
    title(titles{k});
end
cb = colorbar;
cb.Layout.Tile = 'east';
cb.Label.String = '|G| (unitless)';
title(tl, 'Global matrix: SOBI isolates the sources, AMUSE does not');

%% SOBI of a fetal ECG recording
% The sample record fetal_ecg_0001 (DaISy: 8 channels, 10 s at 250 Hz; 5 abdominal and 3 thoracic leads, units not
% documented) holds the maternal ECG, the weaker and faster fetal ECG, and noise. SOBI with 20 lags (80 ms): the
% components are ranked by decreasing mean autocorrelation, the slowest first.
rec = load('fetal_ecg_0001.mat');
data = rec.data;
fs = rec.fs;
[y, W, A_hat] = sobi(data, 20);
lag_mean = zeros(1, size(y, 1));
for k = 1 : 20
    lag_mean = lag_mean + mean(y(:, k + 1 : end) .* y(:, 1 : end - k), 2)' / 20;
end
fprintf('mean autocorrelation of the components over the 20 lags: %s\n', strjoin(compose('%.2f', lag_mean), ', '));

%% The recording and its SOBI components
% Two figures of eight stacked panels: the channels (units of the record) and the SOBI components (unit variance,
% unitless), against time in s. What to look for: in the abdominal channels (1 to 5) the fetal beats are barely
% visible under the maternal ECG. Among the components, the first is the slow baseline; the maternal QRS
% complexes (about 1.4 per second) are in components 5 and 8, and the fetal ones (about 2.3 per second, the
% faster and narrower beats) stand alone in component 6.
plot_multichannel_data(data, 8, 'b', fs, 'Channels of fetal_ecg_0001');
plot_multichannel_data(y, 8, 'r', fs, 'SOBI components (20 lags), slowest first');

function v = isr_db(G)
% Worst interference-to-signal ratio (dB) of the rows of a global matrix
G2 = sort(G.^2, 2);
v = 10 * log10(max(sum(G2(:, 1 : end - 1), 2) ./ G2(:, end)));
end
