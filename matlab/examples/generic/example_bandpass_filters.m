% example_bandpass_filters - Band-pass, low-pass, complex band-pass and equalizing filters, and causal polyphase decimation, on an abdominal ECG.
%
%   An abdominal ECG with an added 50 Hz power-line interference is filtered
%   by the DFT-domain band-pass filters (bp_filter_dft_varlen,
%   bp_filter_dft_windowed), a zero-phase second-order low-pass
%   (lp_filter_zero_phase_2nd) and Butterworth filters
%   (butterworth_filter_zero_phase); the 50 Hz component itself is extracted
%   by the complex band-pass filters (bp_filter_complex_ma_alt,
%   bp_filter_complex_ma_fixed_tap, bp_filter_complex_equiripple); the
%   power-line peak is reduced by frequency-domain equalization
%   (freq_domain_equalizer); and the record is decimated block by block by a
%   causal polyphase filter (polyphase_decimate_causal).
%
% Revision History:
%   2026: First release. Python twin: python/examples/generic/example_bandpass_filters.py
%   2026: The time figure split into DFT-domain and recursive filters; the
%       magnitude responses with 50 Hz marked; the whole equalized spectrum
%       and 0.5 s of the equalized ECG; figures 14 in wide.
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Band-pass, low-pass, complex band-pass and equalizing filters, and causal polyphase decimation
% A band-pass filter keeps the frequencies of interest (for the ECG, about 1 to 40 Hz) and removes
% the baseline wander below and the noise and power-line interference above. OSET has several kinds:
% DFT-domain filters (a mask on the Fourier transform of the whole record: zero phase, sharp edges),
% recursive filters run forward and backward (zero phase), and complex band-pass filters that shift a
% band to zero frequency, low-pass filter it and shift it back, which extract a narrow component such
% as the 50 Hz interference with its amplitude and phase. Frequency-domain equalization flattens the
% narrow spectral peaks without a notch per peak, and polyphase decimation reduces the sampling rate
% after an anti-aliasing filter, in blocks, as in real-time processing.
%
% What to look for: the 50 Hz amplitude printed for each output (10 a.u. in the input; close to zero
% after the DFT band-pass filters; only reduced by the recursive filters, whose roll-off between their
% 40 Hz cutoff and 50 Hz is gradual; about 10 a.u. in the extracted 50 Hz components), and the
% block-wise decimation that equals the decimation of the whole record. Try other bands, windows and
% block lengths.
%
% Notes on MATLAB/Python: the equiripple prototype of bp_filter_complex_equiripple is designed by
% firpmord/firpm in MATLAB and by its scipy port in Python; the other outputs agree to rounding.

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% Data
% 10 s of the abdominal ECG fetal_ecg_0006 (fs = 1600 Hz; amplitude units not documented, written
% "a.u." below), with its mean removed. This excerpt has little power-line interference: a 50 Hz
% sinusoid of amplitude 10 a.u. (about a third of the RMS of the ECG) is added, so that the filters
% can be judged against a known interference. The helper amp50 returns the amplitude of the 50 Hz
% component of a signal from its DFT: with 10 s of signal, 50 Hz falls exactly on DFT bin 500.
rec = load('fetal_ecg_0006.mat');
fs = rec.fs;                         % Hz
duration = 10;                       % s
N = round(duration*fs);
x = rec.data(1, 1:N);
x = x - mean(x);
t = (0:N-1)/fs;                      % s
f_mains = 50;                        % Hz: the power-line frequency of the recording
a_mains = 10;                        % a.u.: amplitude of the added interference
phase_mains = 0.4;                   % rad: its phase at t = 0
x = x + a_mains*sin(2*pi*f_mains*t + phase_mains);
amp50 = @(y) 2*abs(sum(y(:).' .* exp(-1j*2*pi*f_mains*(0:numel(y)-1)/fs)))/numel(y);
fprintf('input: RMS %.3f a.u., 50 Hz amplitude %.3f a.u.\n', sqrt(mean(x.^2)), amp50(x));
f_dft = (0:N-1)*fs/N;                % Hz: the DFT bins
spec_db = @(y) 20*log10(abs(fft(y(:).'))/N + eps);   % dB (a.u.)

%% Band-pass and low-pass filters (1-40 Hz)
% bp_filter_dft_varlen applies a rectangular DFT mask between 1 and 40 Hz with a DFT of 2^14 points
% (zero-padded); bp_filter_dft_windowed weights the band 1-39 Hz (centre 20 Hz, width 38 Hz) by a
% Hamming window (full gain at the centre of the band only: the QRS complexes are attenuated);
% lp_filter_zero_phase_2nd is a second-order low-pass run forward and backward (zero phase) at 40 Hz;
% butterworth_filter_zero_phase is a Butterworth band-pass 1-40 Hz of order 4 run forward and backward
% (sosfiltfilt).
%
% What to look for: the input (grey) and the outputs over 2 s, the two DFT-domain filters in the middle
% panel and the two recursive filters in the bottom one. The DFT filters remove the baseline wander and
% the 50 Hz ripple; the windowed one also shrinks the QRS complexes; the Butterworth band-pass keeps a
% faint ripple; the low-pass keeps the baseline wander (it has no low cutoff) and part of the ripple.
f_low = 1;  f_high = 40;             % Hz: the ECG band
n_dft = 2^14;                        % points: a power of two longer than the record
bw_order = 4;                        % order of the Butterworth prototype (the band-pass has twice this order)
outputs = bandpass_outputs(x, fs, f_low, f_high, n_dft, bw_order);
names = outputs(:, 1);
for k = 1:size(outputs, 1)
    y = real(outputs{k, 2});
    fprintf('%-30s RMS %.3f a.u., 50 Hz amplitude %.4f a.u.\n', outputs{k, 1}, sqrt(mean(y.^2)), amp50(y));
end
figure('Units', 'inches', 'Position', [1 1 14 8.4]);
tl = tiledlayout(3, 1, 'TileSpacing', 'compact');
axs = gobjects(3, 1);
axs(1) = nexttile;
plot(t, x, 'Color', 0.4*[1 1 1], 'LineWidth', 0.8);
title('Input: abdominal ECG + 50 Hz interference');
ttl = {'DFT-domain filters: baseline and 50 Hz removed', 'Recursive zero-phase filters: the low-pass keeps the baseline'};
for k = 0:1
    axs(k + 2) = nexttile;
    plot(t, x, 'Color', 0.8*[1 1 1], 'LineWidth', 0.8); hold on;
    for m = 2*k + 1 : 2*k + 2
        plot(t, real(outputs{m, 2}), 'Color', line_colors(m, :), 'LineWidth', 1.1);
    end
    title(ttl{k + 1});
    legend(['input'; strrep(names(2*k + 1 : 2*k + 2), '_', '\_')], 'Location', 'northeastoutside', 'FontSize', 8);
end
for k = 1:3
    ylabel(axs(k), 'ECG (a.u.)'); grid(axs(k), 'on');
end
linkaxes(axs); xlim(axs(1), [1 3]); ylim(axs(1), [-80 90]);
xlabel(axs(3), 'time (s)');
title(tl, '1-40 Hz filters on an abdominal ECG');

%% Frequency responses
% The magnitude response of each filter, measured on a unit impulse at the middle of a record of the
% same length (the DFT of the output: every filter here is linear and zero phase or nearly so).
%
% What to look for: at 50 Hz (dashed) the rectangular DFT mask is near -60 dB (the leakage of its
% zero-padded DFT) and the windowed one is zero (below the plot) beyond 39 Hz; the Butterworth
% band-pass is about -20 dB and the second-order low-pass only about -5 dB, which is why they only
% attenuate the interference. The Hamming taper of the windowed filter falls to 0.08 (-22 dB) at the
% edges of its band, which is why it shrinks the QRS complexes. Below 1 Hz the band-pass filters cut
% the baseline wander, the low-pass passes it.
impulse = zeros(1, N);
impulse(N/2 + 1) = 1;
H = bandpass_outputs(impulse, fs, f_low, f_high, n_dft, bw_order);
figure('Units', 'inches', 'Position', [1 1 14 5]);
half = 2 : N/2;
for k = 1:size(H, 1)
    Hk = abs(fft(real(H{k, 2}(:).')));
    semilogx(f_dft(half), 20*log10(Hk(half) + 1e-12), 'Color', line_colors(k, :), 'LineWidth', 1.5);
    hold on;
end
xline(f_low, ':', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
xline(f_high, ':', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
xline(f_mains, 'k--');
ylim([-100 5]); xlim([0.1 fs/2]);
xlabel('frequency (Hz)'); ylabel('|H(f)| (dB)'); grid on;
title('Magnitude responses: only the DFT filters are deep at 50 Hz (dotted: the 1 and 40 Hz band edges)');
legend([strrep(names, '_', '\_'); {'50 Hz'}], 'Location', 'northeastoutside', 'FontSize', 8);

%% Extracting the 50 Hz component
% The complex band-pass filters keep a narrow band around 50 Hz: bp_filter_complex_ma_alt (moving
% averages, band 4 Hz, order 2), bp_filter_complex_ma_fixed_tap (a 101-tap moving average: a
% complex, one-sided output whose real part is the component at half its amplitude, see its help)
% and bp_filter_complex_equiripple (an equiripple low-pass prototype of band 4 Hz, transition factor
% 0.5: a wide transition, hence a short filter; with factors close to 1 the equiripple design of so
% narrow a band at 1600 Hz may not converge). The amplitude of the 50 Hz component of each real
% output is compared with the input's.
%
% What to look for: the outputs, over 0.2 s, on the added interference (dashed): they follow its
% amplitude and phase (the shift back to 50 Hz restores the phase), and the ECG content near 50 Hz
% makes their amplitude fluctuate.
bw50 = 4;                            % Hz: the band kept around 50 Hz
ma_order = 2;                        % number of cascaded moving averages
n_taps = 101;                        % taps of the fixed moving average (about 63 ms at 1600 Hz)
transition = 0.5;                    % transition sharpness of the equiripple prototype (0 < factor < 1)
comp = {'bp_filter_complex_ma_alt', real(bp_filter_complex_ma_alt(x, f_mains/fs, bw50/fs, ma_order));
    'bp_filter_complex_ma_fixed_tap', 2*real(bp_filter_complex_ma_fixed_tap(x, f_mains/fs, n_taps));
    'bp_filter_complex_equiripple', real(bp_filter_complex_equiripple(x, f_mains/fs, bw50/fs, transition))};
figure('Units', 'inches', 'Position', [1 1 14 4.4]); hold on
colororder(gcf, line_colors);
for k = 1:size(comp, 1)
    fprintf('%-30s 50 Hz amplitude %.3f a.u.\n', comp{k, 1}, amp50(comp{k, 2}));
    plot(t, comp{k, 2}, 'LineWidth', 1);
end
plot(t, a_mains*sin(2*pi*f_mains*t + phase_mains), 'k--');
xlim([1 1.2]); grid; box on; xlabel('time (s)'); ylabel('50 Hz component (a.u.)');
legend([strrep(comp(:, 1), '_', '\_'); {'added interference'}], 'Location', 'eastoutside');
title('Extracted 50 Hz components: they follow the added interference (dashed); the ECG near 50 Hz adds fluctuations');

%% Frequency-domain equalization
% freq_domain_equalizer smooths the magnitude of the DFT of each channel across frequency (a
% Tikhonov smoothness prior of order 2, regularization 10) and keeps its phase. It takes channels x
% samples: the 10 s above and the next 10 s of the record are equalized as two channels.
%
% What to look for: left, the whole magnitude spectrum before and after (logarithmic frequency axis):
% the equalizer is not a notch, it smooths the magnitude of every bin, over the whole spectrum; the
% narrow 50 Hz line, far above its neighbours, is the most reduced. Right, a zoom on 30-70 Hz.
x2 = rec.data(1, N+1:2*N);
x2 = x2 - mean(x2);
eq_params = struct('diff_order_or_filter_coefs', 2, 'lambda', 10);  % second-order differences; moderate smoothing
y_eq = freq_domain_equalizer([x; x2], 'GLOBAL_EQ', eq_params);
cc = corrcoef(x, y_eq(1, :));
fprintf('freq_domain_equalizer: 50 Hz amplitude %.3f -> %.3f a.u.; correlation of the output with the input %.2f\n', ...
    amp50(x), amp50(y_eq(1, :)), cc(1, 2));
figure('Units', 'inches', 'Position', [1 1 14 4.8]);
tiledlayout(1, 5, 'TileSpacing', 'compact');
nexttile([1 3]);
sx = spec_db(x); sy = spec_db(y_eq(1, :));
semilogx(f_dft(half), sx(half), 'Color', 0.6*[1 1 1], 'LineWidth', 0.6); hold on;
semilogx(f_dft(half), sy(half), 'r', 'LineWidth', 0.6);
xlim([0.1 fs/2]);
title('Whole spectrum: every bin is smoothed, not only 50 Hz');
ax1 = gca;
nexttile([1 2]);
plot(f_dft, sx, 'Color', 0.6*[1 1 1]); hold on;
plot(f_dft, sy, 'r');
xlim([30 70]);
title('30-70 Hz: the 50 Hz line is reduced towards its neighbourhood');
for a_ = [ax1, gca]
    ylim(a_, [-60 10]); grid(a_, 'on');
    xlabel(a_, 'frequency (Hz)'); ylabel(a_, 'magnitude (dB re 1 a.u.)');
    legend(a_, 'input', 'freq\_domain\_equalizer', 'Location', 'northeast', 'FontSize', 8);
end

%%
% What to look for: 0.5 s of the input and the equalized signal. Since every bin's magnitude changed,
% the waveform changes too (the printed correlation with the input is about 0.9): the 50 Hz ripple is
% smaller, and the ECG waves are reshaped as well.
w05 = t >= 1.3 & t < 1.8;
figure('Units', 'inches', 'Position', [1 1 14 4.2]);
plot(t(w05), x(w05), 'Color', 0.6*[1 1 1], 'LineWidth', 1.0); hold on;
plot(t(w05), y_eq(1, w05), 'r', 'LineWidth', 1.0);
grid on; xlabel('time (s)'); ylabel('ECG (a.u.)');
legend('input', 'freq\_domain\_equalizer', 'Location', 'northeastoutside', 'FontSize', 8);
title('Equalized ECG: a smaller 50 Hz ripple, and reshaped ECG waves');

%% Causal polyphase decimation in blocks
% The record is decimated by 4 (1600 Hz -> 400 Hz) with an anti-aliasing FIR low-pass: a 101-tap
% Hamming-windowed sinc with its cutoff at 0.1 of the input sampling frequency (160 Hz, below the
% output Nyquist frequency of 200 Hz). polyphase_decimate_causal runs the filter in its polyphase
% form and returns the state of the filter, so that consecutive blocks (here of 2.5 s) give exactly
% the decimation of the whole record (MATLAB's filter followed by keeping one sample in four). The
% printed difference between the block-wise and the whole-record decimation is at rounding level.
%
% What to look for: the decimated samples (dots) follow the input, delayed by the group delay of the
% linear-phase filter, (101 - 1)/2 = 50 input samples (31 ms).
dec_rate = 4;                        % decimation factor
n_fir = 101;                         % taps of the anti-aliasing filter
fc_aa = 0.1;                         % cutoff, normalized by the input sampling frequency
n = (0:n_fir-1) - (n_fir-1)/2;
h = 2*fc_aa*ones(1, n_fir);
h(n ~= 0) = sin(2*pi*fc_aa*n(n ~= 0))./(pi*n(n ~= 0));
h = h .* (0.54 - 0.46*cos(2*pi*(0:n_fir-1)/(n_fir-1)));   % Hamming window
direct = filter(h, 1, x);
direct = direct(1:dec_rate:end);
block_len = round(2.5*fs);           % samples: 2.5 s blocks
blocks = [];
state = [];
for start = 1:block_len:N
    [yb, state] = polyphase_decimate_causal(x(start:min(start+block_len-1, N)), h, dec_rate, state);
    blocks = [blocks, yb(:).']; %#ok<AGROW>
end
L = min(length(blocks), length(direct));
fprintf('polyphase decimation: %d -> %d samples, |blocks - direct| = %.3e a.u.\n', N, length(blocks), ...
    norm(blocks(1:L) - direct(1:L)));
figure('Units', 'inches', 'Position', [1 1 14 4.4]);
colororder(gcf, line_colors);
plot(t, x, 'color', 0.7*[1 1 1]); hold on
plot((0:L-1)*dec_rate/fs, blocks(1:L), '.-', 'MarkerSize', 6);
xlim([1.3 1.7]); ylim([-60 100]); grid; xlabel('time (s)'); ylabel('ECG (a.u.)');
legend('input (1600 Hz)', 'decimated in 2.5 s blocks (400 Hz)', 'Location', 'southwest');
title('Causal decimation by 4: the anti-aliased samples follow the input, delayed by 50 input samples (31 ms)');

function outputs = bandpass_outputs(v, fs, f_low, f_high, n_dft, bw_order)
% the four 1-40 Hz filters of the example applied to v
outputs = {'bp_filter_dft_varlen', bp_filter_dft_varlen(v, f_low/fs, f_high/fs, n_dft);
    'bp_filter_dft_windowed', bp_filter_dft_windowed(v, 20/fs, 38/fs, @hamming);
    'lp_filter_zero_phase_2nd', lp_filter_zero_phase_2nd(v, f_high/fs);
    'butterworth_filter_zero_phase', butterworth_filter_zero_phase(v, fs, [f_low, f_high], btype='bandpass', order=bw_order)};
end
