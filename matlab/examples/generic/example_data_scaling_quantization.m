% example_data_scaling_quantization - Scaling and quantization of biosignals:
%   bit depth, range, clipping and what they cost (ECG and EEG).
%
% Revision History:
%   2023: First release (test_data_scaling_quantization of the WFDB
%       read/write tests)
%   2026: Renamed and rewritten as a tutorial: SQNR versus bit depth against
%       the theory, the scaling choices, the error distribution, R-peak
%       detection and R-wave amplitudes versus bit depth, and a binary file
%       round trip. Python twin:
%       python/examples/generic/example_data_scaling_quantization.py
%   2026: Renamed from test_data_scaling_quantization (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2023
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Scaling and quantization of biosignals: bit depth, range, clipping and what they cost.
% Biomedical recordings are stored and transmitted as integers: an analog-to-digital converter (ADC)
% delivers b-bit samples, and file formats such as WFDB and EDF store (usually 16-bit) integers with a
% gain and an offset per channel to restore the physical units. Writing floating-point data to such
% a file requires the same steps: remove an offset, choose a gain that maps the signal range onto the
% integer range, and round. The gain sets the quantization step $\Delta$ (one integer unit, in
% physical units), and with it the rounding error, uniform in $\pm\Delta/2$ with a power
% $\Delta^2/12$. A range too wide for the signal wastes levels (a coarse step); a range too narrow
% clips the large waves. For a full-scale sinusoid, each bit adds 6.02 dB to the signal to
% quantization noise ratio (SQNR), $6.02 b + 1.76$ dB; a real biosignal, with a few tall waves (the
% R-waves of the ECG) above a small typical amplitude, uses the range less efficiently.
%
% `data_scaling_quantization` performs these steps per channel: optional mean removal, an optional
% amplitude limitation ('clip' at a fixed level, or a soft 'tanh_sat' saturation at k standard
% deviations; 'max_scale' for none), scaling to the full signed range $\pm(2^{b-1} - 1)$ and rounding;
% it returns the integers, the offsets and gains, and the SQNR of each channel. This example uses it
% on lead II of a 12-lead ECG (PTB database, 1 kHz, mV) and on an EEG segment (Bonn database, 173.61
% Hz, uV), measures the SQNR against the theory, compares the scaling choices, checks the error
% distribution, measures the effect of the bit depth on R-peak detection and R-wave amplitudes, and
% writes the integers to a binary file and reads them back.

clear
close all
clc

%% Data
% 10 s of lead II of a PTB record (mV), whose baseline wander is removed first (a 0.5 Hz zero-phase
% lowpass estimate subtracted, as the highpass filter of an ECG front end does), and one Bonn EEG
% segment (uV, 23.6 s). The crest factor (peak over RMS amplitude, after the mean removal) measures
% how much of the range the large waves take.
rec = load('ecg_0011.mat');
fs = rec.fs; % 1000 Hz
ecg = rec.data(2, 1 : 10*fs); % lead II (mV)
ecg = ecg - lp_filter_zero_phase(ecg, 0.5/fs); % baseline wander removal
t = (0 : length(ecg) - 1)/fs;
rec_eeg = load('eeg_0002.mat');
eeg = rec_eeg.data(1, :); % Bonn EEG, set Z, segment 1 (uV)
names = {'ECG', 'EEG'};
signals = {ecg, eeg};
crest = zeros(1, 2);
for k = 1 : 2
    xc = signals{k} - mean(signals{k});
    crest(k) = max(abs(xc))/std(xc);
    fprintf('%s: crest factor %.2f (%.1f dB; a sinusoid has 1.41, 3.0 dB)\n', names{k}, crest(k), 20*log10(crest(k)));
end

%% Figure 1: the ECG at 4, 8 and 12 bits
% What to look for: at 4 bits the ECG is a staircase and the error (bottom, up to about 115 uV) is as
% large as the P wave; at 8 bits the error is a few uV; at 12 bits it is below 0.4 uV. The error is
% bounded by half the quantization step $\Delta/2$ (dashed lines).
beat = t >= 2.3 & t < 3.3; % one beat
figure('Units', 'inches', 'Position', [0, 0, 14, 7]);
tl = tiledlayout(2, 3, 'TileSpacing', 'compact');
bits_shown = [4, 8, 12];
for k = 1 : 3
    [y, snr, gain] = quantize(ecg, bits_shown(k), 'max_scale', []);
    nexttile(k)
    plot(t(beat), ecg(beat), 'k', 'linewidth', 1.5); hold on
    plot(t(beat), y(beat), 'color', [0.84 0.15 0.16], 'linewidth', 1);
    title(sprintf('%d bits: step %.3g uV, SQNR %.1f dB', bits_shown(k), 1000/gain, snr));
    legend('original', sprintf('%d bits', bits_shown(k)), 'Location', 'northeast');
    grid on
    if k == 1, ylabel('ECG (mV)'); end
    nexttile(k + 3)
    plot(t(beat), 1000*(y(beat) - ecg(beat)), 'color', [0.84 0.15 0.16], 'linewidth', 1); hold on
    yline(500/gain, 'k--'); yline(-500/gain, 'k--');
    xlabel('Time (s)');
    grid on
    if k == 1, ylabel('Quantization error (uV)'); end
end
title(tl, 'Figure 1. Lead II quantized at 4, 8 and 12 bits (full-range scaling) and the quantization error');

%% Figure 2: SQNR versus bit depth
% The theory for a full-scale sinusoid is $6.02 b + 1.76$ dB. For a signal of crest factor $C$ that
% uses the whole range (its peak at full scale), the step is $\Delta = 2 x_{max} / 2^b$ and the SQNR
% becomes $6.02 b + 4.77 - 20 \log_{10} C$ dB.
% What to look for: the measured SQNRs grow by 6 dB per bit, as the theory says, but lie about 10 dB
% (EEG) and 13 dB (ECG) below the sinusoid line: the EEG and the ECG have crest factors of 4.6 and
% 6.6 (a sinusoid 1.41), so their typical samples use a small part of the range. The crest-factor
% lines match the measurements from 4 bits on.
bit_range = 2 : 16;
sqnr = zeros(2, length(bit_range));
for k = 1 : 2
    for j = 1 : length(bit_range)
        [~, sqnr(k, j)] = quantize(signals{k}, bit_range(j), 'max_scale', []);
    end
end
figure('Units', 'inches', 'Position', [0, 0, 11, 6]);
plot(bit_range, 6.02*bit_range + 1.76, 'k-'); hold on
colors = [0 0.447 0.741; 0.85 0.325 0.098];
lgd = {'full-scale sinusoid: 6.02 b + 1.76 dB'};
for k = 1 : 2
    plot(bit_range, sqnr(k, :), 'o', 'color', colors(k, :), 'MarkerFaceColor', colors(k, :));
    plot(bit_range, 6.02*bit_range + 4.77 - 20*log10(crest(k)), '--', 'color', colors(k, :));
    lgd = [lgd, {sprintf('%s, measured', names{k}), sprintf('%s, theory with its crest factor (%.2f)', names{k}, crest(k))}]; %#ok<AGROW>
end
xlabel('Bits'); ylabel('SQNR (dB)');
legend(lgd, 'Location', 'northwest');
grid on
title('Figure 2. Signal to quantization noise ratio versus bit depth');

%% Figure 3: the choice of the scaling (8 bits)
% Four ways of setting the range of the 8-bit integers: the full range of the signal ('max_scale'),
% a robust range at the 99th percentile of the absolute amplitude ('clip'), a fixed range of +/-1 mV
% such as a fixed ADC gain ('clip'), and a soft tanh saturation at 3 standard deviations ('tanh_sat').
% What to look for: the full range keeps the R-waves at the cost of a coarser step; the narrower
% ranges give a finer step for the small waves, but clip (red dots) or compress the R-waves, and the
% SQNR, which includes this distortion, drops.
xc = ecg - mean(ecg);
p99 = percentile_linear(abs(xc), 99);
titles = {'full range (max_scale)', sprintf('99th percentile, +/-%.2f mV (clip)', p99), ...
    'fixed range, +/-1 mV (clip)', 'tanh saturation at 3 SD (tanh_sat)'};
methods = {'max_scale', 'clip', 'clip', 'tanh_sat'};
levels = {[], p99, 1.0, []};
two_beats = t >= 2.3 & t < 4.3;
figure('Units', 'inches', 'Position', [0, 0, 13, 11]);
tl = tiledlayout(4, 1, 'TileSpacing', 'compact');
clear ax
for k = 1 : 4
    [y, snr, gain] = quantize(ecg, 8, methods{k}, levels{k});
    ax(k) = nexttile; %#ok<SAGROW>
    plot(t(two_beats), ecg(two_beats), 'k', 'linewidth', 1.5); hold on
    plot(t(two_beats), y(two_beats), 'color', [0 0.447 0.741], 'linewidth', 1);
    lgd = {'original', '8 bits'};
    if ~isempty(levels{k})
        clipped = two_beats & abs(xc) > levels{k};
        plot(t(clipped), y(clipped), 'r.', 'markersize', 8);
        lgd = [lgd, {'clipped samples'}]; %#ok<AGROW>
    end
    title(sprintf('%s: step %.3g uV, SQNR %.1f dB', titles{k}, 1000/gain, snr), 'Interpreter', 'none');
    ylabel('ECG (mV)');
    legend(lgd, 'Location', 'northeast');
    grid on
end
linkaxes(ax);
xlabel(tl, 'Time (s)');
title(tl, 'Figure 3. The scaling choice at 8 bits');

%% Figure 4: the distribution of the quantization error (8 bits)
% What to look for: with a full-range scaling and no clipping, the error is uniform between
% $-\Delta/2$ and $\Delta/2$ (the model of the dashed line), which gives the error power $\Delta^2/12$
% used by the theory of Figure 2.
[y, ~, gain] = quantize(ecg, 8, 'max_scale', []);
err = 1000*(y - ecg); % uV
step = 1000/gain; % uV
figure('Units', 'inches', 'Position', [0, 0, 10, 5]);
histogram(err, 40, 'Normalization', 'pdf', 'FaceAlpha', 0.7); hold on
plot([-step/2, -step/2, step/2, step/2], [0, 1/step, 1/step, 0], 'k--');
xlabel('Quantization error (uV)'); ylabel('Probability density (1/uV)');
legend('measured error', 'uniform model', 'Location', 'northwest');
grid on
title(sprintf('Figure 4. Error histogram at 8 bits (step %.2f uV): RMS %.2f uV, model %.2f uV', step, std(err), step/sqrt(12)));

%% Figure 5: how many bits are enough? R-peaks and R-wave amplitudes
% The R-peaks of the quantized ECG are detected by `peak_det_likelihood` and matched to those of the
% original ECG (within 10 ms); the R-wave amplitude error is measured at the R-peaks of the original.
% What to look for: the R-peaks are all found from 4 bits on, but the R-wave amplitudes need more:
% their error falls below 10 uV (the 0.01 mV resolution of a typical ECG amplitude measurement)
% only from 7 bits on.
[~, ~, ref] = peak_det_likelihood(ecg, fs);
tol = round(0.010*fs); % matching tolerance (samples)
f1 = zeros(1, length(bit_range));
amp_err = zeros(1, length(bit_range));
for j = 1 : length(bit_range)
    y = quantize(ecg, bit_range(j), 'max_scale', []);
    [~, ~, det] = peak_det_likelihood(y, fs);
    tp = 0;
    for r = ref
        if ~isempty(det) && min(abs(det - r)) <= tol
            tp = tp + 1;
        end
    end
    f1(j) = 2*tp/(length(ref) + length(det));
    amp_err(j) = 1000*median(abs(y(ref) - ecg(ref)));
end
fprintf('R-peak F1 score per bit depth (bits 2 to 16): %s\n', mat2str(round(f1, 2)));
figure('Units', 'inches', 'Position', [0, 0, 11, 7]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
nexttile
plot(bit_range, f1, 'o-');
ylabel('R-peak F1 score'); ylim([0, 1.05]); grid on
nexttile
semilogy(bit_range, amp_err, 'o-'); hold on
yline(10, 'k--');
ylabel('Amplitude error (uV)'); xlabel('Bits');
legend('median R-wave amplitude error', '10 uV', 'Location', 'northeast');
grid on
title(tl, sprintf('Figure 5. R-peak detection and R-wave amplitudes versus bit depth (%d beats, lead II)', length(ref)));

%% Round trip through a binary file
% The 12-bit integers are written with `write_binary_signal` and read back with `read_binary_signal`.
% What to look for: the integers and the sampling frequency are read back exactly; the gain and the
% offset are not stored in this format (nor the units), so they must be kept with the file to restore
% the physical values, whose error is then the quantization error only.
[~, ~, gain12, q12] = quantize(ecg, 12, 'max_scale', []);
bias12 = mean(ecg);
fname = fullfile(tempdir, 'oset_quantized_ecg.bin');
write_binary_signal(double(q12), fs, fname);
[q_read, fs_read] = read_binary_signal(fname);
delete(fname);
restored = bias12 + q_read/gain12;
fprintf('integers identical: %d | fs identical: %d\n', isequal(q_read, double(q12)), fs_read == fs);
fprintf('maximum error of the restored ECG: %.3f uV (half the step: %.3f uV)\n', 1000*max(abs(restored - ecg)), 500/gain12);

function [y, snr, gain, q] = quantize(x, bits, method, clip_level)
% reconstruction, SQNR (dB), gain and integers of a single channel x by data_scaling_quantization
params.plot_mode = 'noplots';
params.quant_bits = bits;
params.remove_mean = true;
if ~isempty(clip_level)
    params.clip_level = clip_level;
end
if strcmp(method, 'tanh_sat')
    params.k_sigma_sat = 3;
end
[q, bias, gains, ~, snr] = data_scaling_quantization(x, method, params);
gain = gains(1);
y = bias(1) + double(q)/gain;
end

function v = percentile_linear(x, p)
% p-th percentile with linear interpolation between the sorted samples (as numpy.percentile)
x = sort(x(:));
pos = (length(x) - 1)*p/100 + 1;
lo = floor(pos);
hi = min(lo + 1, length(x));
v = x(lo) + (pos - lo)*(x(hi) - x(lo));
end
