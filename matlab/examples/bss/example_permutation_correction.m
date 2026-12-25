% example_permutation_correction - Matching the ICA components of two halves of
%   a recording: by an orthogonal (SVD) alignment of their cross-covariance
%   and by searches over permutations.
%
% Revision History:
%   2008: First release (testPermutationCorrectionBySVD and
%       testPermutationCorrectionBySearch, with FastICA)
%   2026: The two legacy scripts are one example (snake_case). The sources
%       are separated by JADE (jade_r) instead of the third-party FastICA
%       (no Python twin in OSET); the random permutation is drawn as
%       [~, I] = sort(rand(1, L)) (randperm has no Python twin); the unused
%       random matrices and eigendecompositions were removed;
%       plot_multichannel_data replaces PlotECG; the four cross-covariance
%       images are spaced apart (tiled layout), with 1-based component
%       ticks, axis labels and one shared colorbar. Python twin:
%       python/examples/bss/example_permutation_correction.py
%   2026: Renamed from test_permutation_correction (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2008
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Matching the ICA components of two halves of a recording: SVD alignment and permutation searches
% When ICA is applied separately to different segments of a recording (for example, in sliding
% windows or in different sessions), the components are returned in an arbitrary order and with
% arbitrary signs. Before comparing or concatenating the components of different segments, they
% must be matched: this is the permutation (and sign) ambiguity of ICA.
%
% This example applies JADE to the two halves of a fetal ECG recording (the DaISy data set: 8
% abdominal and thoracic channels) and compares several ways of matching the components of the
% second half to those of the first, using their cross-covariance matrix $C_{12} = x_1 x_2^T / N$:
%
% * the orthogonal Procrustes alignment $Q = V U^T$ from the SVD $C_{12} = U S V^T$, which finds the
%   rotation that best maps one set of components onto the other;
% * a random permutation, kept only if it increases the trace of the cross-covariance;
% * a greedy search that swaps columns while the trace increases.
%
% What to look for: after alignment, the cross-covariance matrix is close to diagonal (the matched
% components are correlated). Note that the Procrustes solution is a general rotation and may mix
% components; the permutation searches only reorder them.

clear
close all
clc

%% ICA of the two halves
% JADE is applied independently to each half; `x1` and `x2` hold the estimated components.
rec = load('fetal_ecg_0001.mat');
data = rec.data;
fs = rec.fs;
half = size(data, 2)/2;
x1 = jade_r(data(:, 1:half)) * data(:, 1:half);
x2 = jade_r(data(:, half+1:end)) * data(:, half+1:end);
N = size(x1, 2);
L = size(x1, 1);

%% Alignment by the SVD of the cross-covariance
% The components of each half, and those of the second half rotated by $Q^T$: three figures of eight
% stacked panels (one per component; time in s, amplitudes in the arbitrary units of the ICA
% components). What to look for: the components of the two halves come in a different order (the
% fetal and maternal beats are not in the same panels); after the rotation, the panels of the second
% half resemble those of the first.
% alignment by SVD of the cross-covariance
C12 = x1*x2'/N;
[U, S, V] = svd(C12);
Q = V*U';
x22 = Q'*x2;
C1 = x1*x2'/N;
C2 = x1*x22'/N;
plot_multichannel_data(x1, 8, 'b', fs, 'First half');
plot_multichannel_data(x2, 8, 'r', fs, 'Second half');
plot_multichannel_data(x22, 8, 'm', fs, 'Second half aligned to the first');

%% Permutation searches
% A random permutation and a greedy column swap search, both judged by the trace of the
% cross-covariance.
% a random permutation, kept if it increases the trace of the cross-covariance
Cx0 = C12;
Cx = Cx0;
[~, I] = sort(rand(1, L));
P = eye(L);
Cxtmp = x1*(P(:, I)*x2)'/N;
if trace(Cxtmp) > trace(Cx0)
    Cx = Cxtmp;
end

% the orthogonal alignment of the covariance and a greedy column swap search
Cy = Q*Cx0;
Cz = Cx0;
for k = 1 : 10
    for i = 1 : L
        temp = Cz;
        [~, J] = max(temp(i, :));
        temp(:, [i J]) = temp(:, [J i]);
        if trace(temp) > trace(Cz)
            Cz(:, [i J]) = Cz(:, [J i]);
        end
    end
end

%% Results
% The cross-covariance matrices before and after the alignments, as gray-level images: a bright
% diagonal means that the components are matched. Each matrix is mapped to gray levels by
% $32 (C - \min C) / \max C$ (the legacy display scale, unitless); the colorbar gives the gray levels
% (0 black, 64 white), shared by the four panels. Rows: the components of the second half; columns:
% those of the first half (1-based, as in MATLAB).
%
% What to look for: light cells are large positive covariances, black cells large negative ones (a
% component matched with the opposite sign: the sign ambiguity of ICA). In the raw cross-covariance (a)
% the matched pairs are scattered over the matrix; after the SVD alignment (b) and in $Q C_{12}$ (c)
% the diagonal stands out from a dark background (the remaining black cells are pairs of opposite
% signs); the greedy column swaps (d) only reorder the columns of (a), so they change it little here.
scaled = @(C) 32*(C - min(C(:)))/max(C(:));
mats = {C1, C2, Cy, Cz};
titles = {'(a) Cross-covariance C_{12}', '(b) After the SVD alignment', ...
    '(c) Q C_{12}', '(d) After the greedy column swaps'};
figure('Position', [100 100 1000 950]);
tl = tiledlayout(2, 2, 'TileSpacing', 'loose', 'Padding', 'loose'); % space between the panels
for k = 1 : 4
    nexttile;
    imagesc(scaled(mats{k})', [0 64]);
    axis image;
    set(gca, 'XTick', 1:L, 'YTick', 1:L);
    title(titles{k}, 'FontWeight', 'normal');
    xlabel('component of the first half');
    ylabel('component of the second half');
end
colormap(gray(256));
cb = colorbar;
cb.Layout.Tile = 'east';
cb.Label.String = 'gray level (unitless)';
title(tl, 'Cross-covariance of the ICA components of the two halves');
