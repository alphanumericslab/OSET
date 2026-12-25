% example_fecg_preprocessing - Preprocessing of a noisy maternal-fetal
%   recording (white and random-walk noise): lowpass and bandpass filtering
%   and wavelet denoising.
%
% Revision History:
%   2018: First release (testfECGPreprocessing)
%   2026: Renamed (snake_case); the spectra are drawn with pwelch outputs.
%       Python twin: python/examples/fetal-ecg/example_fecg_preprocessing.py
%   2026: Renamed from test_fecg_preprocessing (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2018
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Preprocessing of a noisy maternal-fetal recording: lowpass/bandpass filters and wavelet denoising
% Abdominal maternal-fetal recordings are noisy, and a preprocessing stage is needed before fetal
% ECG extraction. This example applies three simple preprocessing steps in cascade to a recording with
% added white and colored (random-walk) noise:
%
% * a zero-phase lowpass filter (-3 dB at 100 Hz; the record is sampled at 250 Hz, and the 150 Hz of
%   the legacy script was above the Nyquist frequency, where `lp_filter_zero_phase` aliases it to the
%   same 100 Hz filter), which removes the white noise above 100 Hz;
% * a bandpass filter (the lowpass output minus its 0.01 Hz lowpass), which removes the offset and the
%   slowest part of the random-walk drift;
% * wavelet denoising (`wden`, Daubechies db4, 8 levels, SURE soft thresholds rescaled at each level).
%
% What to look for: the time plots of one channel after each step, the power spectral densities of
% the original and noisy channels, and the printed RMS errors of each step against the original
% recording (all channels, in the units of the record, which are not documented). In this run the
% errors are about 33 (noisy), 33 (lowpass), 22 (bandpass) and 33 to 34 (wavelet; the decimals
% depend on the noise draw, since the normal generators of MATLAB and Python agree only
% statistically): the noise is dominated by the random walk, most of whose power is below 1 Hz and
% stays after the 0.01 Hz cut-off, and with these settings the wavelet step does not reduce the
% error. Try a higher cut-off of the baseline filter (e.g. 0.5 Hz).

clear
close all
clc

%% Noisy data
% The DaISy recording with white noise (standard deviation 5) and colored random-walk noise (the
% cumulative sum of white noise of unit variance).
rec = load('fetal_ecg_0001.mat');
data = rec.data;
fs = rec.fs;
N = size(data, 2);
rng(0); % noise seed, so that the printed errors are reproducible
wgn = randn(size(data));
colored = cumsum(randn(size(data, 1), size(data, 2)), 2);
x = data + 5*wgn + 1*colored;

%% Filters and wavelet denoising
ylp = lp_filter_zero_phase(x, 100/fs);
ybpf = ylp - lp_filter_zero_phase(ylp, 0.01/fs);
ywdn = zeros(size(x));
for k = 1 : size(x, 1)
    ywdn(k,:) = wden(ybpf(k,:), 'rigrsure', 's', 'mln', 8, 'db4');
end
rms_errors = cellfun(@(y) sqrt(mean((y(:) - data(:)).^2)), {x, ylp, ybpf, ywdn});
fprintf('RMS error to the original (noisy, LPF, BPF, wavelet): %s\n', mat2str(round(rms_errors, 1)));

%% Results
% **Figure: channel 1 after each step, against the original recording, 2 to 5 s.** One panel per
% step, on the same amplitude axis (a.u.: the units of the record are not documented); the panel
% titles give the RMS error of the step on this channel. The random-walk drift stays in every
% output and dominates the error: the lowpass filter changes little, the bandpass filter removes
% part of the drift, and on this channel the wavelet step smooths the remaining noise (on other
% channels it raises the error, see the printed errors of all channels).
t = (0:N-1)/fs;
ch = 1;
z = t >= 2 & t <= 5;
steps = {x, ylp, ybpf, ywdn};
names = {'noisy input', 'lowpass (100 Hz)', 'bandpass (0.01-100 Hz)', 'wavelet denoised'};
colors = {0.5 * [1 1 1], [0.17 0.63 0.17], [0.09 0.75 0.81], [0.58 0.40 0.74]};
figure('Position', [100 100 1400 1000]);
for k = 1 : 4
    ax(k) = subplot(4, 1, k); %#ok<SAGROW>
    plot(t(z), data(ch, z), 'k'); hold on;
    plot(t(z), steps{k}(ch, z), 'Color', colors{k});
    title(sprintf('%s: RMS error %.1f on channel 1', names{k}, sqrt(mean((steps{k}(ch,:) - data(ch,:)).^2))));
    ylabel('amplitude (a.u.)'); grid on;
    legend('original', names{k}, 'Location', 'eastoutside');
end
xlabel('time (s)');
linkaxes(ax);

%% What each step removed
% **Figure: what each step removed (channel 1, 2 to 5 s).** The lowpass filter removes broadband
% white noise; the baseline filter removes a slow ramp, a small part of the drift; the wavelet step
% removes the noise and the slow fluctuations between the beats, and leaves the QRS complexes.
removed = {x - ylp, ylp - ybpf, ybpf - ywdn};
rnames = {'removed by the lowpass filter', 'removed by the baseline (0.01 Hz) filter', 'removed by the wavelet denoising'};
figure('Position', [100 100 1400 750]);
for k = 1 : 3
    bx(k) = subplot(3, 1, k); %#ok<SAGROW>
    plot(t(z), removed{k}(ch, z), 'Color', [0.84 0.15 0.16]);
    title(rnames{k}); ylabel('amplitude (a.u.)'); grid on;
end
xlabel('time (s)');
linkaxes(bx, 'x');

%% Power spectral densities
% **Figure: power spectral densities of the original and noisy channel 1.** The white noise raises
% the floor at all frequencies; the random walk raises the low frequencies.
figure('Position', [100 100 1400 450]);
hold on
[p, f] = pwelch(data(ch,:), [], [], 1024, fs); plot(f, 10*log10(p));
[p, f] = pwelch(x(ch,:), [], [], 1024, fs); plot(f, 10*log10(p));
grid
legend('original', 'noisy', 'Location', 'northeast');
xlabel('Frequency (Hz)');
ylabel('PSD (dB/Hz)');
title('Power spectral density, channel 1');
