% example_spectral_components - Spectral component analysis: the linear
%   mixtures of channels with the most energy in a frequency band.
%
%   sca_dft, sca_bp, sca_ma, notch_filter_sca and sca_nsca on a 16-channel
%   excerpt of a body-surface ECG.
%
%   Reference: R. Sameni, C. Jutten and M. B. Shamsollahi, "A deflation
%   procedure for subspace decomposition," IEEE Trans. Signal Process.,
%   58(4):2363-2374, 2010. https://doi.org/10.1109/TSP.2009.2037353
%
% Revision History:
%   2026: First release. Python twin: python/examples/bss/example_spectral_components.py
%   2026: Raw channels figure; a synthetic 50 Hz interference with a known
%       spatial pattern for notch_filter_sca (the recording's own mains is
%       weak and is not gathered); sca_nsca components shown band-passed.
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Spectral component analysis
% Spectral component analysis (SCA) finds the spatial filters w (linear combinations of the channels) that
% maximize the fraction of the output energy inside a frequency band: the ratio of the in-band energy w'Bw to
% the total energy w'Cw, a generalized eigenvalue problem. The components are ranked from the most to the least
% in-band. The band energy is computed in several ways:
%
% - sca_dft: an ideal band selected in the Fourier domain;
% - sca_bp: a zero-phase bandpass filter in the time domain;
% - sca_ma: a multi-stage moving-average bandpass filter around a centre frequency;
% - notch_filter_sca: the power-line interference, as the components with the most energy removed by notch
%   filters at the mains frequency and its harmonics;
% - sca_nsca: the in-band energy versus the energy over selected samples (here the first 5 s), combining SCA
%   with nonstationary component analysis.
%
% The data are the first 16 channels and the first 20 s of a 71-channel body-surface ECG (ecg_0012, 1000 Hz,
% units not documented), with the channel means removed.
%
% What to look for: the first components of sca_dft, sca_bp and sca_ma have most of their energy in the
% chosen band (the fraction is printed): the baseline wander for 0.05-1 Hz, the QRS complexes for 5-25 Hz. The
% mains interference of this recording is weak and is not gathered by notch_filter_sca; a synthetic 50 Hz
% interference with a known spatial pattern is therefore added, which notch_filter_sca gathers into its last
% component, whose mixing column is the true pattern. Try other bands, e.g. 0.5-5 Hz for the P and T waves.
%
% Reference for the generalized-eigenvalue subspace decomposition: R. Sameni, C. Jutten and M. B. Shamsollahi,
% "A deflation procedure for subspace decomposition", IEEE Trans. Signal Process. 58(4):2363-2374, 2010,
% doi:10.1109/TSP.2009.2037353.

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% Data
% 16 channels, 20 s at 1000 Hz. band_fraction is the share of the energy of each component between two
% frequencies (Hz), from its DFT; it measures how well each method concentrates the band in its first
% components.
rec = load('ecg_0012.mat');
fs = rec.fs;
n_channels = 16; duration = 20.0; % channels and seconds used (a short, quick excerpt)
x = rec.data(1 : n_channels, 1 : round(duration*fs));
x = x - mean(x, 2);
t = (0 : size(x, 2) - 1)/fs;
show = @(name, v) fprintf('%-44s%s\n', name, sprintf(' %.3f', v));

%% The raw channels
% What to look for: four of the 16 channels (amplitudes in the undocumented units of the record, a.u.) over the
% 20 s. The channels mix the same few things in different proportions: a slow baseline wander (a few tenths
% of a hertz; dominant in channel 14), the QRS complexes of every beat (channels 1 and 12) and high-frequency
% noise (dominant in channel 8). The sources of interest are spread over all channels, which is why a spatial
% filter (a linear combination of the channels) can concentrate them. (Channels 7 and 16, not shown, are
% nearly flat: their RMS is about 0.004 a.u., against 0.03-0.3 a.u. for the others.)
show_ch = [1, 8, 12, 14]; % channels shown
figure('Position', [50 50 1400 880]);
tl = tiledlayout(numel(show_ch), 1, 'TileSpacing', 'compact');
for i = 1 : numel(show_ch)
    nexttile;
    plot(t, x(show_ch(i), :), 'k', 'LineWidth', 0.5);
    ylabel(sprintf('ch %d (a.u.)', show_ch(i)));
    grid on
end
xlabel('time (s)');
title(tl, 'Four of the 16 channels: baseline wander, QRS complexes and noise in every channel');

%% Baseline wander band, 0.05-1 Hz
% The band edges are normalized by fs. sca_dft and sca_bp give nearly the same first components.
f_lo = 0.05; f_hi = 1.0; % baseline wander band (Hz)
[y_dft, W_dft, A_dft] = sca_dft(x, f_lo/fs, f_hi/fs);
[y_bp, W_bp, A_bp] = sca_bp(x, f_lo/fs, f_hi/fs);
show('sca_dft: 0.05-1 Hz fraction, components 1-3', band_fraction(y_dft(1 : 3, :), f_lo, f_hi, fs));
show('sca_bp:  0.05-1 Hz fraction, components 1-3', band_fraction(y_bp(1 : 3, :), f_lo, f_hi, fs));

%% QRS band around 15 Hz
% sca_ma uses two moving-average stages (an even order is zero-phase) with the centre frequency 15 Hz and the
% bandwidth 20 Hz, i.e. about 5 to 25 Hz, where the QRS complexes have most of their energy. The figure shows
% the first component of sca_dft (the whole 20 s: a slow baseline wander) and the first component of
% sca_ma (the first 5 s: the QRS complexes of every beat).
f0 = 15.0; bw = 20.0; order = 2; % centre (Hz), bandwidth (Hz), number of MA stages
[y_ma, W_ma, A_ma] = sca_ma(x, f0/fs, bw/fs, order);
show('sca_ma: 5-25 Hz fraction, components 1-3', band_fraction(y_ma(1 : 3, :), 5.0, 25.0, fs));
first5 = t < 5.0; % the first 5 s, so that the beats can be seen
figure('Position', [50 50 1400 560]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
nexttile;
plot(t, y_dft(1, :), 'Color', line_colors(1, :), 'LineWidth', 0.7);
title(sprintf('sca_dft, component 1: %.1f %% of its energy at 0.05-1 Hz, the baseline wander', ...
    100*band_fraction(y_dft(1, :), f_lo, f_hi, fs)), 'Interpreter', 'none');
xlabel('time (s)'); ylabel('component (a.u.)'); grid on
nexttile;
plot(t(first5), y_ma(1, first5), 'Color', [0.84 0.15 0.16], 'LineWidth', 0.7);
title(sprintf('sca_ma, component 1 (first 5 s): %.1f %% at 5-25 Hz, the QRS complexes', ...
    100*band_fraction(y_ma(1, :), 5.0, 25.0, fs)), 'Interpreter', 'none');
xlabel('time (s)'); ylabel('component (a.u.)'); grid on
title(tl, 'The first component of each method concentrates its band');

%%
% The top component is the slow baseline wander, the bottom one the sharp QRS complexes, with the slow wander
% and the P and T waves removed.

%% Power-line interference in the recording
% notch_filter_sca uses notches at 50 Hz and its harmonics 100 and 150 Hz (the mains of this recording), of
% quality factor 30 (a -3 dB bandwidth of about 1.7 Hz at 50 Hz). Its components are sorted by decreasing
% share of the power that the notches keep: the last ones carry the interference. The 49-51 Hz share of the
% energy is printed for channel 8 (the channel with the most mains) and for the last components.
mains = [50.0, 100.0, 150.0]; % Hz
q = [30.0, 30.0, 30.0];       % quality factors of the notches
[s_n, W_n, A_n, B_n, C_n] = notch_filter_sca(x, mains, q, fs);
r50 = band_fraction(s_n, 49.0, 51.0, fs);
show('channel 8: 49-51 Hz fraction', band_fraction(x(8, :), 49.0, 51.0, fs));
show('notch_filter_sca: 49-51 Hz fraction, last 3', r50(end - 2 : end));
[~, i50] = max(r50);
fprintf('strongest 50 Hz component: %d of %d\n', i50, numel(r50));

%%
% The mains is weak in this recording (about 6 % of the energy of channel 8 lies at 49-51 Hz), and the best
% component holds no larger share than channel 8 itself: there is no strong, spatially coherent interference
% for the method to gather. To see what the method does when there is one, a synthetic interference is added.

%% A synthetic 50 Hz interference with a known spatial pattern
% A 50 Hz sinusoid (random phase) is added to every channel with the gain a_true(c) of channel c (Gaussian
% random gains, a single spatial pattern, i.e. a rank-one interference). Its RMS over the channels is half the
% RMS of the data (pl_scale). notch_filter_sca is applied to the contaminated channels; the interference
% should come out in the last component, and the last column of the mixing matrix $A$ should be the spatial
% pattern a_true up to a scale factor (fitted by least squares).
pl_scale = 0.5; % RMS of the interference relative to the RMS of the data
a_true = randn(n_channels, 1);
a_true = a_true/sqrt(mean(a_true.^2));
phase = 2*pi*randn(1, 1);
pl = pl_scale*sqrt(mean(x(:).^2))*a_true*sin(2*pi*50.0*t + phase);
x_pl = x + pl;
[s_p, W_p, A_p, B_p, C_p] = notch_filter_sca(x_pl, mains, q, fs);
r50_p = band_fraction(s_p, 49.0, 51.0, fs);
a_last = A_p(:, end);
a_hat = a_last*(a_last'*a_true)/(a_last'*a_last); % scaled to a_true
fprintf('49-51 Hz share of the last component: %.3f; largest share among the others: %.3f\n', r50_p(end), max(r50_p(1 : end - 1)));
cc = corrcoef(a_true, a_hat);
fprintf('correlation between the true and the recovered spatial patterns: %.4f\n', cc(1, 2));

%%
% What to look for: (a) the power spectral densities (Welch, 2-s Hamming windows, 50 % overlap; each
% normalized by its total power) of channel 1 with the interference, of the first component and of the last
% component: the 50 Hz line is in the channel and in the last component, not in the first one. (b) The true
% spatial pattern (bars) and the last column of $A$ scaled to it (dots): they agree channel by channel.
c_pl = 1; % channel shown
w_psd = round(2.0*fs); % Welch window: 2 s, a 0.5 Hz resolution
figure('Position', [50 50 1400 460]);
tl = tiledlayout(1, 5, 'TileSpacing', 'compact');
nexttile([1 3]); hold on
curves = {x_pl(c_pl, :), s_p(1, :), s_p(end, :)};
names = {sprintf('channel %d with the interference', c_pl), 'component 1', sprintf('component %d (last)', n_channels)};
colors = {[0 0 0], [1.00 0.50 0.05], [0.17 0.63 0.17]};
widths = [2.0, 1.0, 1.0];
for i = 1 : 3
    [pxx, f] = pwelch(curves{i}, w_psd, floor(w_psd/2), w_psd, fs);
    plot(f, 10*log10(pxx/sum(pxx)), 'Color', colors{i}, 'LineWidth', widths(i));
end
xlim([0 160]);
xlabel('frequency (Hz)');
ylabel('normalized PSD (dB)');
title('(a) The 50 Hz line goes to the last component');
legend(names, 'Location', 'northeast');
grid on; box on
nexttile([1 2]); hold on
bar(1 : n_channels, a_true, 'FaceColor', [0.75 0.75 0.75], 'EdgeColor', 'none');
plot(1 : n_channels, a_hat, 'o', 'Color', [0.17 0.63 0.17], 'MarkerFaceColor', [0.17 0.63 0.17]);
yline(0, 'k');
xlabel('channel');
ylabel('interference gain (dimensionless)');
title('(b) Its mixing column is the spatial pattern');
legend('true pattern a\_true', 'last column of A (scaled)', 'Location', 'northwest');
grid on; box on
title(tl, 'notch\_filter\_sca gathers a spatially coherent 50 Hz interference into one component');

%%
% A single component now holds nearly all the 50 Hz energy, and its mixing column reproduces the spatial
% pattern of the interference: the method gathers an interference that has one spatial pattern.

%% Removing the interference component
% The channels are rebuilt from all the components but the last one, $x_{clean} = A_{:, 1:15} s_{1:15}$.
% What to look for: in a 0.3-s window of channel 1, the cleaned channel (red) lies on the
% original channel without the synthetic interference (black), whereas the contaminated one (grey) oscillates
% around them at 50 Hz.
x_clean = A_p(:, 1 : end - 1)*s_p(1 : end - 1, :);
err_db = 10*log10(mean((x_clean(:) - x(:)).^2)/mean(pl(:).^2));
fprintf('residual error after removing the last component: %.1f dB relative to the added interference\n', err_db);
win = t >= 10.0 & t < 10.3;
figure('Position', [50 50 1400 360]);
hold on
plot(t(win), x_pl(c_pl, win), 'Color', [0.6 0.6 0.6], 'LineWidth', 1.0);
plot(t(win), x(c_pl, win), 'k', 'LineWidth', 2.0);
plot(t(win), x_clean(c_pl, win), 'r--', 'LineWidth', 1.2);
xlabel('time (s)');
ylabel(sprintf('ch %d (a.u.)', c_pl));
title('Removing the last component restores the channel');
legend('with the synthetic interference', 'original channel', 'cleaned (last component removed)', 'Location', 'eastoutside');
grid on; box on

%%
% The cleaned channel follows the original one; the printed residual error is the part of the recording that
% was removed with the interference component (including the recording's own weak mains).

%% In-band versus nonstationary energy
% sca_nsca ranks the components by their 0.5-40 Hz (ECG band) power over the whole record relative to their
% power over the first 5 s ('forward' order: the first components are in band and quiet during those 5 s, the
% last ones active during them). The ratio of the two powers is printed for the first and last components.
% Neither matrix sees the power outside the band after the first 5 s, so a component may carry a large slow
% drift there without affecting its rank; the components are therefore shown band-passed to 0.5-40 Hz (DFT
% masking, bp_filter_dft), the band that the ranking measures.
segment = 1 : round(5.0*fs); % the first 5 s (1-based samples)
[y_sn, W_sn, A_sn] = sca_nsca(x, 0.5/fs, 40.0/fs, segment, 'forward');
ratio = band_power(y_sn, 0.5, 40.0, fs)./mean(y_sn(:, segment).^2, 2);
show('sca_nsca: in-band / first-5-s power, first 3', ratio(1 : 3));
show('sca_nsca: in-band / first-5-s power, last 3', ratio(end - 2 : end));

%%
% What to look for: every component has unit power over the first 5 s (the normalization of W), so the
% printed ratio is its in-band power. The first component (top), band-passed, is smaller during the shaded
% first 5 s than after; the last component (bottom) has almost no in-band power (note its scale): it is
% mostly slow, out of band.
comps = [1, size(x, 1)];
y_sn_band = bp_filter_dft(y_sn(comps, :), 0.5/fs, 40.0/fs);
figure('Position', [50 50 1400 560]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
labels = {'first component: in band, smaller during the first 5 s', 'last component: little in-band power'};
for i = 1 : 2
    nexttile;
    lims = [min(y_sn_band(i, :)), max(y_sn_band(i, :))];
    patch([0 5 5 0], lims([1 1 2 2]), [0.9 0.9 0.9], 'EdgeColor', 'none');
    hold on
    plot(t, y_sn_band(i, :), 'Color', [0.12 0.47 0.71], 'LineWidth', 0.6);
    title(sprintf('sca_nsca, %s (ratio %.3f)', labels{i}, ratio(comps(i))), 'Interpreter', 'none');
    ylabel('0.5-40 Hz part (a.u.)');
    legend('first 5 s', 'Location', 'eastoutside');
    grid on
end
xlabel('time (s)');
title(tl, 'sca\_nsca ranks the components by in-band power relative to the power during the first 5 s');

%%
% The first component is in band and its activity grows after the first 5 s; the last one is nearly empty in
% the band. The ratios printed above summarize the same ranking.

function r = band_fraction(y, lo, hi, fs)
% Fraction of the energy of each row of y between lo and hi (Hz), from the one-sided DFT.
n = size(y, 2);
f = (0 : floor(n/2))*fs/n;
p = abs(fft(y, [], 2)).^2;
p = p(:, 1 : floor(n/2) + 1);
r = sum(p(:, f >= lo & f <= hi), 2)./sum(p, 2);
end

function pw = band_power(y, lo, hi, fs)
% Mean power of each row of y between lo and hi (Hz), from the DFT (positive and negative bins).
n = size(y, 2);
f = (0 : floor(n/2))*fs/n;
p = abs(fft(y, [], 2)).^2;
p = p(:, 1 : floor(n/2) + 1);
pw = 2.0*sum(p(:, f >= lo & f <= hi), 2)/n^2;
end
