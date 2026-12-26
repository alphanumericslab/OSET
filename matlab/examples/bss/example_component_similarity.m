% example_component_similarity - Matching the components of two source separation
%   runs by waveform similarity: autocorrelation, spectrum and event covariance
%   similarities, and the mutual importance of the component pairs.
%
% Revision History:
%   2026 (v5.1.0): First version. Python twin:
%       python/examples/bss/example_component_similarity.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Matching the components of two source separation runs by waveform similarity
% Blind source separation returns its components in an arbitrary order, with arbitrary signs and scales. When a long
% recording is processed in segments (or by two algorithms), the components of two runs must be matched before they
% can be compared or concatenated. When the same sensors are used, the mixing matrices can be compared; a
% similarity of the *waveforms* is needed when they cannot (other sensors, another session), and is what this
% example computes:
%
% * `similarity_autocorr_spectral`, mode 'xcorr': correlation of the normalized autocorrelation functions;
% * `similarity_autocorr_spectral`, mode 'spectral': cosine of the angle between the magnitude spectra;
% * `similarity_sync_avg_cov`: similarity of the covariance matrices of the stacked beats of each component;
% * `similarity_mutual_importance`: the product of the variance fractions of the two components, which tells the
%   strong pairs from the weak ones.
%
% None of the three similarities depends on the sign, scale or delay of a component. The example applies JADE to
% the two halves of a 5 min maternal abdominal recording (5 channels) and matches the components of the second
% half to those of the first. The reference matching comes from the mixing matrices, $|B_1 B_2^{+}|$, which is
% available here because both halves use the same sensors.
%
% What to look for: the largest entry of each row of a similarity matrix names the matched component; the
% autocorrelation and spectral similarities find the five reference pairs; the event covariance similarity
% sets the component that holds the maternal heartbeats apart from the four noise-like ones, which it matches less
% reliably because they have no repeating event.

clear
close all
clc

%% JADE of the two halves
% The sample record fetal_ecg_0002 (five channels of maternal and fetal ECG, 300 s at 1000 Hz, units not
% documented) is band-pass filtered (1 to 100 Hz, zero-phase) and decimated to 250 Hz. JADE is applied to each
% half (150 s) separately: `y1` and `y2` are the components, of unit variance.
rec = load('fetal_ecg_0002.mat');
data = butterworth_filter_zero_phase(rec.data, rec.fs, [1, 100], btype='bandpass', order=2);
data = data(:, 1 : 4 : end);
fs = rec.fs / 4; % Hz
half = floor(size(data, 2) / 2);
d1 = data(:, 1 : half);
d2 = data(:, half + 1 : 2 * half);
B1 = jade_r(d1);
B2 = jade_r(d2);
y1 = B1 * d1;
y2 = B2 * d2;
L = size(y1, 1);

%% Reference matching from the mixing matrices
% $|B_1 B_2^{+}|$ is the gain from each component of the second half to each component of the first, through the
% sensors: close to a permutation matrix when the two runs found the same sources.
reference = abs(B1 * pinv(B2));
[~, match_ref] = max(reference, [], 2);
fprintf('reference matching (component of the second half for each component of the first, 1-based): %s\n', ...
    mat2str(match_ref'));

%% Waveform similarities
% The autocorrelations are compared over the lags up to 1 % of the half (1.5 s, about two maternal beats); the
% spectra are estimated from the same lags, on 512 frequencies. For the event covariances, the peaks of each
% component are detected with an expected rate of 1.3 Hz (the maternal heart rate) and stacked in windows of
% 0.3 s.
S_xcorr = similarity_autocorr_spectral(y1, y2, 'xcorr', 0.01);
S_spec = similarity_autocorr_spectral(y1, y2, 'spectral', 0.01, 512);
S_cov = similarity_sync_avg_cov(y1, y2, fs, floor(0.3 * fs) + 1, [], [], 1.3);
names = {'autocorrelation (''xcorr'')', 'spectrum (''spectral'')', 'event covariance'};
S_all = {S_xcorr, S_spec, S_cov};
for k = 1 : 3
    [~, match] = max(S_all{k}, [], 2);
    fprintf('%s: matching %s, %d of %d as the reference\n', names{k}, mat2str(match'), sum(match == match_ref), L);
end

%% Mutual importance
% JADE components have unit variance, so their importance is in their mixing vectors: each component is scaled by
% the norm of its column of the mixing matrix (its amplitude at the sensors) before the variance fractions are
% taken.
a1 = vecnorm(pinv(B1), 2, 1);
a2 = vecnorm(pinv(B2), 2, 1);
M = similarity_mutual_importance(a1' .* y1, a2' .* y2);
[m_max, i_max] = max(M(:));
[i_strong, j_strong] = ind2sub(size(M), i_max);
fprintf('strongest pair: components %d and %d, %.0f %% of the joint variance\n', i_strong, j_strong, 100 * m_max);

%% The matrices
% The reference $|B_1 B_2^{+}|$ and the three similarity matrices as gray-level images (unitless; each panel is
% scaled from its smallest entry, white, to its largest, black). Rows: components of the first half; columns:
% components of the second half (1-based). The red dot marks the largest entry of each row. What to look for: the
% red dots of the autocorrelation and spectral similarities are on the dark cells of the reference; in the event
% covariance similarity the first component (the maternal ECG, the only one with a repeating beat) is set apart
% from the four noise-like others, whose similarities are close to each other.
S_all = {reference, S_xcorr, S_spec, S_cov};
titles = {'Reference |B_1 B_2^{+}|', 'Autocorrelation similarity', 'Spectral similarity', 'Event covariance similarity'};
figure('Position', [50, 100, 1500, 420]);
tl = tiledlayout(1, 4);
for k = 1 : 4
    nexttile;
    imagesc(S_all{k});
    colormap(flipud(gray));
    axis image
    hold on
    [~, match] = max(S_all{k}, [], 2);
    h = plot(match, 1 : L, 'o', 'Color', 'r', 'MarkerFaceColor', 'r');
    set(gca, 'XTick', 1 : L, 'YTick', 1 : L);
    xlabel('component of the second half');
    title(titles{k});
    if k == 1
        ylabel('component of the first half');
        legend(h, 'largest entry of the row', 'Location', 'southoutside');
    end
end
title(tl, 'Matching the JADE components of two halves of a recording');

%% Importance of the pairs
% The mutual importance of the component pairs (unitless; the entries sum to 1), with the values in percent.
% What to look for: one pair carries most of the joint variance (the dominant maternal ECG components of the two
% halves); a wrong match among the pairs with a few percent or less costs little.
figure('Position', [100, 100, 500, 420]);
imagesc(M, [0, max(M(:))]);
colormap(flipud(gray));
axis image
for i = 1 : L
    for j = 1 : L
        text(j, i, sprintf('%.0f', 100 * M(i, j)), 'HorizontalAlignment', 'center', 'Color', 'r');
    end
end
set(gca, 'XTick', 1 : L, 'YTick', 1 : L);
xlabel('component of the second half');
ylabel('component of the first half');
cb = colorbar;
cb.Label.String = 'mutual importance (unitless)';
title('Mutual importance of the pairs (%)');
