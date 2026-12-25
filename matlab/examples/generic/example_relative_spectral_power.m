% example_relative_spectral_power - Relative spectral power: what fraction of a
%   signal's power lies in a band, and how to read it (mains interference in
%   a 15-lead ECG).
%
% Revision History:
%   2022: First release (testPowerlineHarmonicsAnalysis)
%   2026: Renamed (snake_case); relative_spectral_power replaces
%       RelativeSpectralPower. Python twin:
%       python/examples/generic/example_relative_spectral_power.py
%   2026: Rewritten as a tutorial: an interference of fixed amplitude (mV) in
%       all the leads, the spectrum and the bands, the relative powers before
%       and after the interference, sliding windows, the effect of the gain
%       and a comparison with a Welch band-power ratio.
%   2026: Renamed from test_relative_spectral_power (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2022
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Relative spectral power: what fraction of a signal's power lies in a band, and how to read it (mains interference in a 15-lead ECG)
% **What it is.** The relative spectral power of a band is the power of the signal in that band divided
% by its total power. The ratio does not depend on the gain of the amplifier or on the amplitude unit
% (mV or uV), so it can be compared across channels, recordings and devices, where absolute powers
% cannot. Common uses include:
%
% - the EEG rhythms, e.g. the relative delta, theta, alpha and beta powers, with the band edges set
%   by the user;
% - ECG signal quality, e.g. the power of the QRS band relative to a wider band (the pSQI of Q. Li,
%   R. G. Mark and G. D. Clifford, Physiol. Meas. 29:15-32, 2008,
%   https://doi.org/10.1088/0967-3334/29/1/002);
% - heart rate variability, where the LF (0.04-0.15 Hz) and HF (0.15-0.4 Hz) powers are reported in
%   normalized units (Task Force of the ESC and NASPE, Circulation 93:1043-1065, 1996,
%   https://doi.org/10.1161/01.CIR.93.5.1043);
% - the power-line interference in a recording, the use this example studies.
%
% **What `relative_spectral_power` computes.** For each channel and each frequency $f_k$ it isolates
% a narrow band around $f_k$ as the residual of a zero-phase notch filter: $x$ minus
% $x$ notch-filtered at $f_k$, with quality factor $Q_k$, so that the -3 dB bandwidth of a single pass
% is $f_k/Q_k$. The result is the energy of that residual divided by the energy of the channel. It
% measures line components (mains and its harmonics, a pacing artifact, a stimulation frequency),
% and a wide band if $Q$ is small.
%
% This example adds a 50 Hz interference and its third harmonic to a 15-lead ECG and measures them.
% It shows the signal and its spectrum with the bands, compares the relative powers of the channels
% before and after the interference is added, follows the relative power in sliding windows across a
% change of the interference, shows that the ratio does not change with the gain, and compares the
% notch-based measure with a Welch band-power ratio.

clear
close all
clc

%% The ECG and the added interference
% The 15 leads of a PTB record (the first 15 s, 1 kHz, mV, baseline removed with a 1 Hz lowpass). A
% mains interference common to all the leads is added: 0.05 mV at 50 Hz and 0.05 mV at 150 Hz.
% The relative powers are measured at 50, 100 and 150 Hz with Q = 35, which gives single-pass
% bandwidths of 1.4, 2.9 and 4.3 Hz. No interference is added at 100 Hz, which serves as a control.
rec = load('ecg_0011.mat');
fs = rec.fs; % Hz
names = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6', 'vx', 'vy', 'vz'};
data = rec.data(:, 1:15000);
data = data - lp_filter_zero_phase(data, 1/fs);
t = (0 : size(data, 2) - 1)/fs;
f0 = 50; % Hz
mains = 0.05*sin(2*pi*f0*t + pi/9) + 0.05*sin(2*pi*3*f0*t + pi/6); % mV
x = data + mains;
freqs = [f0, 2*f0, 3*f0]; % Hz
Q_factor = 35;
harmonics_ratios_percentage = 100*relative_spectral_power(x, fs, freqs, Q_factor);
clean_ratios_percentage = 100*relative_spectral_power(data, fs, freqs, Q_factor);
for k = 1 : numel(names)
    fprintf('%3s: RMS %5.0f uV; relative power (%%) at 50/100/150 Hz: recorded %.3f/%.4f/%.4f, with the interference %.2f/%.4f/%.2f\n', ...
        names{k}, 1000*std(data(k, :)), clean_ratios_percentage(k, 1), clean_ratios_percentage(k, 2), ...
        clean_ratios_percentage(k, 3), harmonics_ratios_percentage(k, 1), harmonics_ratios_percentage(k, 2), ...
        harmonics_ratios_percentage(k, 3));
end
[~, i_big] = max(std(data, [], 2));
[~, i_small] = min(std(data, [], 2));

%% Figure 1: the same interference in a large and a small lead
% What to look for: the same 0.05 mV interference is barely visible on the lead of largest amplitude
% (top) but dominates the lead of smallest amplitude (bottom, same mV scale). Its relative power
% is therefore very different in the two leads, although its absolute power is the same.
seg = t >= 5 & t < 6.5;
figure('Units', 'inches', 'Position', [1 1 14 6]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
leads = [i_big, i_small];
ax = gobjects(1, 2);
for j = 1 : 2
    k = leads(j);
    ax(j) = nexttile;
    plot(t(seg), x(k, seg), 'LineWidth', 0.9);
    ylabel([names{k} ' (mV)']);
    title(sprintf('Lead %s: relative power %.2f %% at 50 Hz, %.2f %% at 150 Hz', names{k}, ...
        harmonics_ratios_percentage(k, 1), harmonics_ratios_percentage(k, 3)), 'FontSize', 10);
    grid on
end
linkaxes(ax);
xlabel('Time (s)');
title(tl, 'Figure 1. ECG with a 50 and 150 Hz interference of 0.05 mV each (1.5 s, two leads, same scale)');

%% Figure 2: the spectrum and the measured bands
% The Welch spectrum of the smallest lead (Hamming windows of 2 s, 0.5 Hz resolution), with the
% nominal bands $f_k \pm f_k/(2Q)$ shaded and labelled with their relative powers.
% What to look for: the two added lines stand far above the ECG spectrum, and the narrow bands
% capture them. The band at 100 Hz holds only the ECG spectrum, whose power there is a tiny
% fraction of the total. The ECG power is concentrated below 40 Hz, which is why the line
% components dominate their narrow bands but stay small in the total.
nw = 2000;
[S, f] = pwelch(x(i_small, :), hamming(nw), nw/2, nw, fs);
figure('Units', 'inches', 'Position', [1 1 14 5.5]);
hold on
for k = 1 : numel(freqs)
    fk = freqs(k);
    patch(fk + fk/(2*Q_factor)*[-1 1 1 -1], [-95 -95 -15 -15], [0.84 0.15 0.16], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
    text(fk + 4, -32, sprintf('%g Hz: %.2g %%', fk, harmonics_ratios_percentage(i_small, k)), 'FontSize', 10, ...
        'Color', [0.84 0.15 0.16]);
end
plot(f, 10*log10(S), 'LineWidth', 1);
xlim([0 200]);
ylim([-95 -15]);
xlabel('Frequency (Hz)');
ylabel('PSD (dB re 1 mV^2/Hz)');
grid on
box on
title(sprintf('Figure 2. Spectrum of lead %s with the measured bands (shaded, Q = %d)', names{i_small}, Q_factor));

%% Figure 3: relative powers of all the leads, before and after the interference
% What to look for: the recorded ECG (top) already has a little 50 Hz power of its own, from the
% real mains of the recording: 0.01-0.4 %, most in lead III. With the added interference (bottom),
% the 50 and 150 Hz shares are nearly equal within each lead, as the two lines have the same
% amplitude. They range from 0.27 % in V5, the lead of largest amplitude, to 15-17 % in III, the
% smallest. The 100 Hz control stays below 0.015 % in every lead (log scale).
figure('Units', 'inches', 'Position', [1 1 14 7]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
ratios = {clean_ratios_percentage, harmonics_ratios_percentage};
titles = {'recorded ECG', 'with the added 50 and 150 Hz interference'};
ax = gobjects(1, 2);
for j = 1 : 2
    ax(j) = nexttile;
    b = bar(1 : numel(names), ratios{j}, 'grouped');
    b(1).FaceColor = [0.84 0.15 0.16]; b(2).FaceColor = [0.17 0.63 0.17]; b(3).FaceColor = [1 0.5 0.05];
    set(gca, 'YScale', 'log', 'XTick', 1 : numel(names), 'XTickLabel', names);
    ylabel('Relative power (%)');
    title(titles{j}, 'FontSize', 10);
    grid on
    if j == 1
        lgd = legend(arrayfun(@(fk) sprintf('%g Hz', fk), freqs, 'UniformOutput', false));
        lgd.Layout.Tile = 'east';
    end
end
linkaxes(ax);
xlabel('Lead');
title(tl, sprintf('Figure 3. Relative power at 50, 100 and 150 Hz (Q = %d) per lead, before (top) and after (bottom) adding the interference', Q_factor));

%% Relative power over time
% Lead II with a 50 Hz interference of 0.01 mV for the first 8 s, rising to 0.1 mV at t = 8 s (an
% electrode losing contact, for example). The relative power at 50 Hz is measured in sliding windows
% of 2 s, every 0.25 s.
amp = 0.01 + 0.09*(t >= 8); % mV
x_step = data(2, :) + amp.*sin(2*pi*f0*t);
win = round(2*fs);
hop = round(0.25*fs);
starts = 0 : hop : numel(t) - win;
t_win = (starts + win/2)/fs;
r_win = zeros(size(starts));
for i = 1 : numel(starts)
    r_win(i) = 100*relative_spectral_power(x_step(starts(i) + 1 : starts(i) + win), fs, f0, Q_factor);
end
fprintf('Lead II, sliding windows: %.3f %% before the change, %.2f %% after it\n', ...
    median(r_win(t_win < 6)), median(r_win(t_win > 10)));

%% Figure 4: the relative power follows the interference
% What to look for: the relative power at 50 Hz (bottom) jumps by a factor of about 100 at the change
% (dotted), which multiplies the interference amplitude by 10, and it stays flat on either side. The
% transition lasts one window (2 s): each window mixes the two levels while it overlaps the change.
figure('Units', 'inches', 'Position', [1 1 14 6.5]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
ax = gobjects(1, 2);
ax(1) = nexttile;
plot(t, x_step, 'LineWidth', 0.5);
ylabel('Lead II (mV)');
xline(8, 'k:');
grid on
ax(2) = nexttile;
semilogy(t_win, r_win, 'o-', 'MarkerSize', 3);
ylabel('Relative power at 50 Hz (%)');
xlabel('Time (s), window centre');
xline(8, 'k:');
grid on
linkaxes(ax, 'x');
title(tl, 'Figure 4. Lead II with a 50 Hz interference that rises at 8 s (dotted, top) and its relative power in 2-s windows (bottom)');

%% Robustness to the gain
% The same signal recorded with a gain 10 times larger (or in units 10 times smaller): the absolute
% power of the band is multiplied by 100, its relative power is unchanged.
lead = i_small;
gains = [1, 10];
band_power = zeros(1, 2);
rel_power = zeros(1, 2);
for j = 1 : 2
    xs = gains(j)*x(lead, :);
    rel_power(j) = 100*relative_spectral_power(xs, fs, f0, Q_factor);
    band_power(j) = rel_power(j)/100*mean(xs.^2); % mean power of the 50 Hz band (mV^2)
    fprintf('gain %g: power of the 50 Hz band %.3e mV^2, relative power %.4f %%\n', gains(j), band_power(j), rel_power(j));
end

%% Figure 5: absolute against relative power
% What to look for: the absolute band power (left, log scale) is 100 times larger with the gain of
% 10; the relative power (right) is the same to all the printed digits.
figure('Units', 'inches', 'Position', [1 1 12 4.5]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
labels = categorical({'gain 1', 'gain 10'});
nexttile;
bar(labels, band_power);
set(gca, 'YScale', 'log');
ylabel('Power of the 50 Hz band (mV^2)');
grid on
nexttile;
bar(labels, rel_power);
ylabel('Relative power at 50 Hz (%)');
grid on
title(tl, sprintf('Figure 5. Lead %s at two gains: absolute (left) and relative (right) power of the 50 Hz band', names{lead}));

%% The choice of estimator and band
% The same quantity, the share of the 50 Hz line in the power of the smallest lead, measured by
% `relative_spectral_power` for Q from 5 to 200, and by a Welch band-power ratio over the same
% nominal band $50 \pm 25/Q$ Hz (the sum of the PSD bins in the band over the sum of all the bins)
% with Hamming windows of 0.5, 2 and 8 s.
Q_sweep = [5, 10, 20, 35, 50, 100, 200];
r_notch = zeros(size(Q_sweep));
for i = 1 : numel(Q_sweep)
    r_notch(i) = 100*relative_spectral_power(x(i_small, :), fs, f0, Q_sweep(i));
end
wls = [0.5, 2, 8]; % s
r_welch = zeros(numel(wls), numel(Q_sweep));
for j = 1 : numel(wls)
    nwl = round(wls(j)*fs);
    [Sw, fw] = pwelch(x(i_small, :), hamming(nwl), floor(nwl/2), nwl, fs);
    for i = 1 : numel(Q_sweep)
        r_welch(j, i) = 100*sum(Sw(abs(fw - f0) <= f0/(2*Q_sweep(i))))/sum(Sw);
    end
end
fprintf('Relative power at 50 Hz (%%) per Q: %s\n', strjoin(arrayfun(@(q, r) sprintf('%d: %.3f', q, r), ...
    Q_sweep, round(r_notch, 3), 'UniformOutput', false), ', '));
for j = 1 : numel(wls)
    fprintf('  Welch, %g s windows: %s\n', wls(j), strjoin(arrayfun(@(q, r) sprintf('%d: %.3f', q, r), ...
        Q_sweep, round(r_welch(j, :), 3), 'UniformOutput', false), ', '));
end

%% Figure 6: the number depends on how it is measured
% What to look for: for a wide band (small Q), all the estimates are close (15-17 %), because the
% band holds the whole line and some of the ECG around it. As the band narrows, the notch estimate
% (black) decreases slowly toward the share of the line itself, 14.8 % at Q = 35 and 13.9 % at
% Q = 200, where its band no longer holds all of the line. The Welch estimate depends on its
% window. With 0.5 s windows (2 Hz bins) the band holds a single bin for Q of 20 and more, which
% holds only part of the line spread by the leakage of the window (10.6 %). With 2 s windows the
% same happens from Q = 100 on (11.5 %). 8 s windows follow the notch estimate. The window must
% resolve the band, and its leakage spreads a line over neighbouring bins.
figure('Units', 'inches', 'Position', [1 1 11 5.5]);
semilogx(Q_sweep, r_notch, 'ko-', 'LineWidth', 2);
hold on
for j = 1 : numel(wls)
    semilogx(Q_sweep, r_welch(j, :), 's--');
end
xlabel('Quality factor Q (band = f0/Q)');
ylabel(sprintf('Relative power at 50 Hz, lead %s (%%)', names{i_small}));
grid on
legend([{'relative\_spectral\_power (notch residual)'}, arrayfun(@(w) sprintf('Welch band ratio, %g s windows', w), ...
    wls, 'UniformOutput', false)], 'Location', 'eastoutside');
title('Figure 6. The 50 Hz relative power measured by two estimators and several bands');

%% How to read these numbers
% A relative power is a share: it says how much of the signal is in the band, not how strong the
% band is. A large value can mean a strong component or a weak signal elsewhere, as for the small
% leads above. For narrow line components, 0.1 % of the power is already a visible line, and a few
% percent is a line that dominates the trace of a small lead. For the wide EEG bands, the shares
% add to about 100 % only if the bands cover the analysed range without gaps or overlaps; this
% function measures each band separately, and its bands may overlap. Pitfalls:
%
% - the mains and its harmonics fall in some bands (e.g. 50 Hz in the EEG gamma band) and should be
%   removed or excluded first;
% - bins near 0 Hz (baseline wander) and near fs/2 (anti-aliasing filter) can dominate the total
%   power, so remove the baseline or restrict the total to the band of interest;
% - a narrow band needs a long record, both for the notch transients and for the frequency
%   resolution of a spectral estimate;
% - compare values only when they were computed with the same estimator, band edges and window.
