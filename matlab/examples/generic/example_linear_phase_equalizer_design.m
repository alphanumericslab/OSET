% example_linear_phase_equalizer_design - Linear-phase equalizers: why a
%   constant group delay preserves the ECG morphology.
%
% Revision History:
%   2024: First release
%   2026: Rewritten as a tutorial: three linear-phase FIR targets designed
%       by equalizer_filter_design, the group delay against a Butterworth
%       IIR filter, the effect on the QRS complex and the ST level of real
%       ECG beats, and the filter length/accuracy trade-off. Python twin:
%       python/examples/generic/example_linear_phase_equalizer_design.py
%   2026: Renamed from test_linear_phase_equalizer_design (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2024
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Linear-phase equalizers: why a constant group delay preserves the ECG morphology.
% A filter changes both the magnitude and the phase of each frequency component of a signal. The
% group delay $\tau_g(f) = -\frac{1}{2\pi}\frac{d\phi}{df}$ is the time by which the components near
% $f$ are delayed. If it is the same at all frequencies, the filtered signal is the original
% (reshaped in magnitude only) shifted by that delay, which can be removed. A symmetric FIR filter of
% $N$ taps has exactly this property (linear phase), with the delay $(N - 1)/2$ samples. A causal
% IIR filter (e.g. a Butterworth) or a minimum-phase FIR filter delays the frequencies unequally, so
% the components of a waveform are shifted against each other and the waveform is distorted even
% where the magnitude response is flat. In the ECG this changes the QRS shape and the ST level. The
% AHA/ACCF/HRS recommendations (P. Kligfield et al., Circulation 115:1306-1324, 2007,
% https://doi.org/10.1161/CIRCULATIONAHA.106.180200) therefore require a 0.05 Hz low-frequency
% cut-off for filters with a phase distortion, and allow a higher cut-off (0.67 Hz) only for
% zero-phase digital filters.
%
% The linear-phase filters here are designed with `equalizer_filter_design`, with a flat source
% spectrum (Sx = 1) and the squared target magnitude as Sy: the filter is the central part of the
% inverse DFT of the target magnitude, made exactly symmetric. This is the same design as the device
% equalizer of generic/example_equalizer_filter_design, where it maps the spectrum of one ECG device onto
% that of another; this example concentrates on the linear-phase property. It designs three targets
% at fs = 1 kHz, compares their phase with Butterworth IIR filters, measures the
% effect on the beats of a real ECG and shows how the filter length sets the accuracy.

clear
close all
clc

%% Three target magnitude responses
% The targets are defined on a grid of N = 4000 DFT bins (0.25 Hz apart), with raised-cosine
% transitions:
%
% - a lowpass (1 up to 35 Hz, 0 from 45 Hz), as in ECG monitoring;
% - a high-frequency boost (+12 dB over 100-150 Hz, back to 0 dB at 250 Hz), as in an equalizer
%   that restores a front-end roll-off;
% - a highpass at 0.67 Hz (0 below 0.3 Hz), the zero-phase baseline filter of the recommendations.
fs = 1000; % sampling frequency (Hz)
N = 4000; % DFT bins of the target (0.25 Hz)
ff = fs*(0 : N - 1)/N; % bin frequencies (Hz), DFT order
fa = min(ff, fs - ff); % |frequency| of each bin (two-sided spectrum)
taper = @(f, f1, f2) 0.5 - 0.5*cos(pi*min(max((f - f1)/(f2 - f1), 0), 1)); % raised-cosine step: 0 below f1 (Hz), 1 above f2 (Hz)
names = {'lowpass 35-45 Hz', 'boost +12 dB at 100-150 Hz', 'highpass 0.67 Hz'};
target_functions = {@(f) 1 - taper(f, 35, 45), ...
    @(f) 10.^(12*taper(f, 30, 100).*(1 - taper(f, 150, 250))/20), ...
    @(f) taper(f, 0.3, 0.67)};
lengths = [201 101 4001];
f_fine = 0 : 0.05 : fs/2 - 0.05; % evaluation grid (Hz), finer than the bins
filters = cell(1, 3);
for j = 1 : 3
    filters{j} = design(target_functions{j}(fa), lengths(j), N);
    h = filters{j};
    fprintf('%s: %d taps, symmetric: %s, delay %g ms\n', names{j}, length(h), ...
        yesno(max(abs(h - fliplr(h))) <= 1e-8 + 1e-5*max(abs(h))), (length(h) - 1)/2/fs*1000);
end

%% Figure 1: target and achieved magnitude
% The responses are evaluated on a 0.05 Hz grid, finer than the 0.25 Hz bins of the design.
% What to look for: each filter follows its target (gray). The error (bottom, achieved minus target,
% in linear magnitude) is largest in the transitions. It stays within +/-0.025 for the lowpass and
% +/-0.008 for the boost. The 4001-tap highpass errs by up to 0.11 in its 0.3-0.67 Hz transition,
% which its 4-s length resolves only coarsely, and is accurate above it.
xlims = {[0 100], [0 400], [0 3]};
figure('Units', 'inches', 'Position', [1 1 15 7]);
tl = tiledlayout(2, 3, 'TileSpacing', 'compact');
for j = 1 : 3
    H = freqz(filters{j}, 1, f_fine, fs);
    g = target_functions{j}(f_fine);
    nexttile(j);
    plot(f_fine, g, 'Color', [0.6 0.6 0.6], 'LineWidth', 4); hold on
    plot(f_fine, abs(H), 'k', 'LineWidth', 1);
    title(sprintf('%s (%d taps)', names{j}, lengths(j))); xlim(xlims{j}); grid on
    if j == 1, ylabel('Magnitude (linear)'); end
    if j == 3, legend('target', 'linear-phase FIR', 'Location', 'southeast'); end
    nexttile(j + 3);
    plot(f_fine, abs(H) - g, 'k', 'LineWidth', 1);
    xlabel('Frequency (Hz)'); xlim(xlims{j}); grid on
    if j == 1, ylabel('Error (achieved - target)'); end
    fprintf('%s: maximum magnitude error %.4f\n', names{j}, max(abs(abs(H) - g)));
end
title(tl, 'Figure 1. Target and achieved magnitude of three linear-phase FIR filters (top) and their error (bottom)');

%% Phase and group delay against the alternatives
% For the lowpass, two filters of similar magnitude: the linear-phase FIR (201 taps) and a
% fourth-order Butterworth IIR lowpass at 40 Hz. The group delay is computed from the unwrapped phase
% of the frequency response, by finite differences (0.25 Hz steps). (The `'MIN_PHASE'` option of
% `equalizer_filter_design` is not used here: for a target with a stopband its spectral factor does
% not reproduce the target magnitude.)
h_lin = filters{1};
[b_bw, a_bw] = butter(4, 40/(fs/2));
lp_names = {'linear-phase FIR', 'Butterworth IIR (4th order)'};
lp_b = {h_lin, b_bw}; lp_a = {1, a_bw};
colors = {[0 0 0], [0.84 0.15 0.16]};
f_half = ff(1 : N/2);
f_gd = f_half(f_half > 0 & f_half <= 60);
for j = 1 : 2
    [gd, f_mid] = group_delay_ms(lp_b{j}, lp_a{j}, f_gd, fs);
    pb = f_mid <= 30;
    fprintf('%s: group delay over 0-30 Hz from %.1f to %.1f ms\n', lp_names{j}, min(gd(pb)), max(gd(pb)));
end

%% Figure 2: the group delay
% What to look for: the magnitudes (top) are similar in the passband. The group delay (bottom) of
% the linear-phase FIR is a constant 100 ms, the (201 - 1)/2 samples, which is removed after the
% filtering. That of the Butterworth filter is shorter but changes with the frequency: from 10 to
% 15 ms over 0-30 Hz, and more near the cut-off. The QRS components (10-40 Hz) are therefore
% delayed unequally.
figure('Units', 'inches', 'Position', [1 1 14 7]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile; ax2 = nexttile;
for j = 1 : 2
    H = freqz(lp_b{j}, lp_a{j}, f_gd, fs);
    plot(ax1, f_gd, 20*log10(abs(H)), 'Color', colors{j}, 'LineWidth', 1.5); hold(ax1, 'on');
    [gd, f_mid] = group_delay_ms(lp_b{j}, lp_a{j}, f_gd, fs);
    plot(ax2, f_mid, gd, 'Color', colors{j}, 'LineWidth', 1.5); hold(ax2, 'on');
end
ylabel(ax1, 'Magnitude (dB)'); ylim(ax1, [-60 5]); grid(ax1, 'on');
legend(ax1, lp_names, 'Location', 'eastoutside');
ylabel(ax2, 'Group delay (ms)'); xlabel(ax2, 'Frequency (Hz)'); ylim(ax2, [0 120]); grid(ax2, 'on');
linkaxes([ax1 ax2], 'x');
title(tl, 'Figure 2. Magnitude (top) and group delay (bottom) of two lowpass filters');

%% The effect on real ECG beats
% Leads II and V5 of a PTB record (60 s, 1 kHz, mV). The R-peaks of lead II are detected by
% `peak_det_likelihood`, and the median beat is formed from 250 ms before to 450 ms after them, for
% the original and the filtered leads. Each filter is applied causally and the linear-phase FIR is
% then advanced by its delay. Two measures are taken on the median beats: the R-wave width at half
% its height (above the PR baseline, the median over R - 100 to R - 60 ms) and the ST level at
% R + 80 ms (minus the PR baseline).
rec = load('ecg_0011.mat');
lead_names = {'II', 'V5'};
leads = {rec.data(2, :), rec.data(11, :)};
n = length(leads{1});
[~, ~, peaks] = peak_det_likelihood(leads{1}, fs);
pre = round(0.25*fs); post = round(0.45*fs);
peaks = peaks(peaks - 1 >= pre & peaks - 1 < n - post);
t_beat = (-pre : post - 1)/fs*1000; % ms from the R-peak
i_r = pre + 1;
median_beat = @(x) median(cell2mat(arrayfun(@(r) x(r - pre : r + post - 1)', peaks(:)', 'UniformOutput', false)), 2)';

%% Lowpass filters
beats_lp = cell(2, 3);
lp_keys = {'original', 'linear-phase FIR', 'Butterworth IIR (4th order)'};
for i = 1 : 2
    x = leads{i};
    beats_lp{i, 1} = median_beat(x);
    beats_lp{i, 2} = median_beat(apply_fir(h_lin, x));
    beats_lp{i, 3} = median_beat(filter(b_bw, a_bw, x));
    for j = 1 : 3
        beat = beats_lp{i, j};
        [w, ~] = measures(beat, i_r, fs);
        [bmax, im] = max(beat);
        fprintf('%s, %s: R width %.0f ms, R-peak at %+.0f ms, R amplitude %.3f mV\n', lead_names{i}, lp_keys{j}, ...
            w, t_beat(im), bmax - median(beat(i_r - 100 : i_r - 60)));
    end
end

%% Figure 3: lowpass filtering of the QRS complex
% What to look for: on the QRS complex (zoom), the linear-phase lowpass (black) is centered on the
% original R wave (gray) and is only smoothed. Its R-peak moves by at most 2 ms, its width at half
% height by 1 ms, and its amplitude drops by 0.09-0.15 mV, as with any 40 Hz lowpass. The Butterworth
% filter (red) delays the R-peak by 9-11 ms and widens the R wave by 7-9 ms (27 to 34 ms in lead II).
% It also makes the complex asymmetric: a change of shape, not only of bandwidth.
zoom_ = t_beat >= -60 & t_beat <= 100;
lp_style = {{[0.6 0.6 0.6], 4}, {[0 0 0], 1.3}, {[0.84 0.15 0.16], 1.3}};
figure('Units', 'inches', 'Position', [1 1 14 5]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
for i = 1 : 2
    nexttile;
    for j = 1 : 3
        plot(t_beat(zoom_), beats_lp{i, j}(zoom_), 'Color', lp_style{j}{1}, 'LineWidth', lp_style{j}{2}); hold on
    end
    title(['Lead ' lead_names{i}]); xlabel('Time from the R-peak (ms)'); grid on
    if i == 1, ylabel('Amplitude (mV)'); end
end
legend(lp_keys, 'Location', 'eastoutside');
title(tl, 'Figure 3. Median QRS complex filtered by two lowpass filters of similar magnitude');

%% Highpass filters: the ST level
% The 4001-tap linear-phase highpass at 0.67 Hz against a causal first-order Butterworth highpass at
% the same cut-off, and at the 0.05 Hz of the recommendations.
h_hp = filters{3};
[b67, a67] = butter(1, 0.67/(fs/2), 'high');
[b05, a05] = butter(1, 0.05/(fs/2), 'high');
hp_keys = {'original', 'linear-phase FIR, 0.67 Hz', 'Butterworth IIR, 0.67 Hz', 'Butterworth IIR, 0.05 Hz'};
beats_hp = cell(2, 4);
for i = 1 : 2
    x = leads{i};
    beats_hp{i, 1} = median_beat(x);
    beats_hp{i, 2} = median_beat(apply_fir(h_hp, x));
    beats_hp{i, 3} = median_beat(filter(b67, a67, x));
    beats_hp{i, 4} = median_beat(filter(b05, a05, x));
    fprintf('Lead %s: ST level at R + 80 ms (uV):', lead_names{i});
    for j = 1 : 4
        [~, st] = measures(beats_hp{i, j}, i_r, fs);
        fprintf(' %s %.0f', hp_keys{j}, st);
        if j < 4, fprintf(','); end
    end
    fprintf('\n');
end

%% Figure 4: highpass filtering and the ST segment
% What to look for: the linear-phase 0.67 Hz highpass (black) keeps the ST segment and the T wave of
% the original beat (gray); the ST level at R + 80 ms changes by 4-19 uV. The causal Butterworth at
% the same cut-off (red) lowers the ST segment after the large R wave, by 111 uV in lead II and
% 271 uV in V5. That is in the range of the clinical ST criteria, which are around 100 uV. At 0.05 Hz
% (orange) the causal filter changes the ST level by only 1-24 uV, as the recommendations intend.
hp_style = {{[0.6 0.6 0.6], 4}, {[0 0 0], 1.3}, {[0.84 0.15 0.16], 1.3}, {[0.93 0.5 0.1], 1.3}};
figure('Units', 'inches', 'Position', [1 1 14 5]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
for i = 1 : 2
    nexttile;
    for j = 1 : 4
        beat = beats_hp{i, j};
        plot(t_beat, beat - median(beat(i_r - 100 : i_r - 60)), 'Color', hp_style{j}{1}, 'LineWidth', hp_style{j}{2}); hold on
    end
    xline(80, ':', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
    title(sprintf('Lead %s (PR baseline at 0; dotted: R + 80 ms)', lead_names{i}));
    xlabel('Time from the R-peak (ms)'); ylim([-0.5 1]); grid on
    if i == 1, ylabel('Amplitude from the PR baseline (mV)'); end
end
legend(hp_keys, 'Location', 'eastoutside');
title(tl, 'Figure 4. Median beat highpass filtered at 0.67 Hz: linear-phase FIR against a causal IIR filter');

%% Filter length and accuracy
% The RMS error of the magnitude (linear) of the lowpass and of the highpass versus the filter
% length. The error is evaluated on a grid of 0.05 Hz from 0 to fs/2, finer than the 0.25 Hz bins of
% the design, so that it includes the response between the bins.
len_sweep = [51 101 201 401 801 1601 3201];
sweep_idx = [1 3];
rms_err = zeros(2, length(len_sweep));
for s = 1 : 2
    j = sweep_idx(s);
    T = target_functions{j}(f_fine);
    for m = 1 : length(len_sweep)
        H = freqz(design(target_functions{j}(fa), len_sweep(m), N), 1, f_fine, fs);
        rms_err(s, m) = sqrt(mean((abs(H) - T).^2));
    end
    fprintf('%s: RMS magnitude error per length:', names{j}); fprintf(' %d: %.2g', [len_sweep; rms_err(s, :)]); fprintf('\n');
end

%% Figure 5: the length/accuracy trade-off
% What to look for: the error falls quickly once the filter is longer than the inverse of the
% narrowest transition of the target (10 Hz for the lowpass: about 100 taps, 0.37 Hz for the
% highpass: several thousand taps); every doubling of the length doubles the delay to be removed and
% the cost of the filtering, and needs a record longer than the filter.
figure('Units', 'inches', 'Position', [1 1 10 5]);
loglog(len_sweep, rms_err(1, :), 'o-', 'Color', [0 0.447 0.741]); hold on
loglog(len_sweep, rms_err(2, :), 'o-', 'Color', [0.84 0.15 0.16]);
xlabel('Filter length (taps; delay = (length - 1)/2 ms at 1 kHz)'); ylabel('RMS magnitude error'); grid on
legend(names{1}, names{3});
title('Figure 5. Accuracy of the linear-phase design versus the filter length');

function h = design(T, filter_len, N)
% FIR filter of magnitude T (DFT order) by equalizer_filter_design (flat source spectrum)
p = struct('filter_len', filter_len, 'smooth_spectrum', false, 'innovation_filter_type', 'LINEAR_PHASE');
h = equalizer_filter_design(ones(1, N), T.^2, p);
h = h(:)';
end

function [gd, f_mid] = group_delay_ms(b, a, f_gd, fs)
% Group delay (ms) by finite differences of the unwrapped phase
H = freqz(b, a, f_gd, fs);
phi = unwrap(angle(H(:).'));
gd = -diff(phi)./(2*pi*diff(f_gd))*1000;
f_mid = (f_gd(2 : end) + f_gd(1 : end - 1))/2;
end

function y = apply_fir(h, x)
% Linear-phase FIR, causal filtering followed by the removal of its (length(h) - 1)/2 delay
d = (length(h) - 1)/2;
y = conv(x, h);
y = y(d + 1 : d + length(x));
end

function [w, st] = measures(beat, i_r, fs)
% R-wave width at half height (ms) and ST level at R + 80 ms (uV), from the PR baseline
y = beat - median(beat(i_r - 100 : i_r - 60));
above = y >= y(i_r)/2;
left = i_r;
while left > 1 && above(left - 1)
    left = left - 1;
end
right = i_r;
while right < length(y) && above(right + 1)
    right = right + 1;
end
w = (right - left + 1)/fs*1000;
st = 1000*y(i_r + 80);
end

function s = yesno(c)
% 'yes' or 'no'
if c, s = 'yes'; else, s = 'no'; end
end
