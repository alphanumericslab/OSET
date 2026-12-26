% example_component_matching_greedy - One-to-one matching of the components of two
%   source separation runs with component_matching_greedy, from a similarity matrix
%   of the JADE components of two halves of a maternal abdominal recording.
%
% Revision History:
%   2026 (v5.1.0): First version. Python twin:
%       python/examples/bss/example_component_matching_greedy.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% One-to-one matching of the components of two source separation runs
% A similarity matrix between the components of two source separation runs (`similarity_autocorr_spectral`,
% `similarity_sync_avg_cov`) says how alike each pair is; a matching is still needed, which pairs every component
% of the first run with one component of the second. The simplest rule, the largest entry of each row, treats the
% rows independently: two components of the first run can claim the same component of the second, and another
% one is then left out. `component_matching_greedy` takes the largest entry of the whole matrix first, removes its
% row and its column, and repeats: every component is used once, and the clearest pairs are fixed before the
% doubtful ones.
%
% The example separates the two halves of a 5 min maternal abdominal recording (5 channels) by JADE. The components
% of the second half are then shuffled and some are inverted, as another run or another algorithm could return
% them. The matching is computed from the event covariance similarity of the waveforms and checked against the
% reference given by the mixing matrices, which is available here because both halves use the same sensors.
%
% What to look for: the row-wise maximum of the event covariance similarity names one component of the second half
% twice, so only four of the five pairs are right; the greedy matching is one-to-one and finds the five reference
% pairs; after reordering, the largest similarities are on the diagonal.

clear
close all
clc

%% Two separations of the same sources
% The sample record fetal_ecg_0002 (five channels of maternal and fetal ECG, 300 s at 1000 Hz, units not
% documented) is band-pass filtered (1 to 100 Hz, zero-phase) and decimated to 250 Hz. JADE is applied to each
% half (150 s) separately. The components of the second half are put in the order 4, 1, 5, 3, 2 and the second
% and fourth of them are inverted: `y1` and `y2` are the two sets to match, of unit variance.
rec = load('fetal_ecg_0002.mat');
data = butterworth_filter_zero_phase(rec.data, rec.fs, [1, 100], btype='bandpass', order=2);
data = data(:, 1 : 4 : end);
fs = rec.fs / 4; % Hz
half = floor(size(data, 2) / 2);
d1 = data(:, 1 : half);
d2 = data(:, half + 1 : 2 * half);
B1 = jade_r(d1);
shuffle = [4 1 5 3 2];
signs = [1; -1; 1; -1; 1];
B2 = jade_r(d2);
B2 = signs .* B2(shuffle, :);
y1 = B1 * d1;
y2 = B2 * d2;
L = size(y1, 1);

%% Reference matching from the mixing matrices
% $|B_1 B_2^{+}|$ is the gain from each component of the second half to each component of the first, through the
% sensors: close to a permutation matrix when the two runs found the same sources. Its greedy matching is the
% reference.
reference = abs(B1 * pinv(B2));
P_ref = component_matching_greedy(reference);
[~, match_ref] = max(P_ref, [], 2);
fprintf('reference matching (component of the second half for each component of the first, 1-based): %s\n', ...
    mat2str(match_ref'));

%% Similarity of the waveforms
% The event covariance similarity: the peaks of each component are detected with an expected rate of 1.3 Hz (the
% maternal heart rate) and stacked in windows of 0.3 s; the similarity of two components compares the covariance
% matrices of their stacks. It does not depend on the sign or the scale of a component.
S = similarity_sync_avg_cov(y1, y2, fs, floor(0.3 * fs) + 1, [], [], 1.3);

%% Row-wise maximum and greedy matching
% `pairs` lists the matched (first half, second half) components in the order in which they were matched, from
% the most to the least similar pair; `permutation` has a 1 at each pair.
[~, match_rows] = max(S, [], 2);
[permutation, pairs] = component_matching_greedy(S);
[~, match_greedy] = max(permutation, [], 2);
similarity_of_pairs = S(sub2ind(size(S), pairs(:, 1), pairs(:, 2)))';
fprintf('row-wise maximum: %s (%d of %d as the reference; %d component(s) of the second half never selected)\n', ...
    mat2str(match_rows'), sum(match_rows == match_ref), L, L - numel(unique(match_rows)));
fprintf('greedy matching:  %s (%d of %d as the reference)\n', mat2str(match_greedy'), sum(match_greedy == match_ref), L);
fprintf('pairs in the order of the matching (1-based): %s\n', mat2str(pairs));
fprintf('their similarities: %s\n', mat2str(round(similarity_of_pairs, 2)));

%% The two matchings on the similarity matrix
% The similarity matrix as a gray-level image (unitless; white: smallest entry, black: largest). Rows: components
% of the first half; columns: components of the second half (1-based). What to look for: two red dots (row-wise
% maximum) share a column, and one column has no red dot; the blue squares (greedy matching) are one per row and
% per column, on the black crosses of the reference.
figure('Position', [100, 100, 600, 500]);
imagesc(S);
colormap(flipud(gray));
hold on
h1 = plot(match_ref, 1 : L, 'x', 'Color', 'k', 'MarkerSize', 16, 'LineWidth', 2);
h2 = plot(match_greedy, 1 : L, 's', 'Color', [0 0.45 0.74], 'MarkerSize', 13, 'LineWidth', 2);
h3 = plot(match_rows, 1 : L, 'o', 'Color', 'r', 'MarkerFaceColor', 'r', 'MarkerSize', 6);
set(gca, 'XTick', 1 : L, 'YTick', 1 : L);
xlabel('component of the second half');
ylabel('component of the first half');
cb = colorbar;
ylabel(cb, 'event covariance similarity (unitless)');
title('Row-wise maximum against greedy matching');
legend([h1, h2, h3], 'reference (mixing matrices)', 'greedy matching', 'largest entry of the row', ...
    'Location', 'southoutside', 'Orientation', 'horizontal');

%% Reordering the second set
% `permutation * y2` puts the components of the second half in the order of the first; the signs are then set from
% the mixing vectors (columns of the pseudo-inverses of the separating matrices), whose inner product is negative
% when a component was inverted. The similarity matrix of the reordered components, with its values. What to look
% for: the largest value of every row and of every column is on the diagonal; the first component (the maternal
% ECG, the only one with a repeating beat) is the most distinct, the four others are close to each other, which is
% why their rows are easily confused.
y2_matched = permutation * y2;
A1 = pinv(B1);
A2_matched = pinv(B2) * permutation';
flip = sign(sum(A1 .* A2_matched, 1));
y2_matched = flip' .* y2_matched;
S_matched = S * permutation';
fprintf('signs applied to the reordered components: %s\n', mat2str(flip));

figure('Position', [100, 100, 550, 460]);
imagesc(S_matched);
colormap(flipud(gray));
for i = 1 : L
    for j = 1 : L
        text(j, i, sprintf('%.2f', S_matched(i, j)), 'HorizontalAlignment', 'center', 'Color', 'r');
    end
end
set(gca, 'XTick', 1 : L, 'YTick', 1 : L);
xlabel('component of the second half, reordered');
ylabel('component of the first half');
title('Similarity after the greedy matching');
