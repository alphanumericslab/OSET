% example_equalizer_filter_design - Device signatures and their equalization:
%   mapping the spectrum of one ECG front end onto another with an FIR
%   equalizer (equalizer_filter_design).
%
% Revision History:
%   2025: First release (under-development/test_equalizer_filter_design.m)
%   2026: Narrated example in examples/generic (the function moved to the toolbox after the
%       fixes of its review, B1-B5); lambda removed (it had no effect).
%       Rewritten as a tutorial on device signatures: a 12-lead record through
%       two synthetic front ends, their spectral fingerprint, a device
%       equalizer, its effect on the spectra, the beats, the R-peaks, the QRS
%       amplitude and the ST level, the noise amplification of a noise-unaware
%       design, and a device-identifying feature. Python twin:
%       python/examples/generic/example_equalizer_filter_design.py
%   2026: Renamed from test_equalizer_filter_design (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2025-2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Device signatures and their equalization: mapping the spectrum of one ECG front end onto another with an FIR equalizer.
% ECG devices from different manufacturers (e.g. GE or Philips) apply different analog and digital
% front-end filters and sampling rates. The same heart recorded by two devices therefore gives
% recordings with different spectra: a spectral fingerprint of the device. Machine-learning models
% trained on one device can learn this fingerprint along with the physiology, and lose accuracy on
% another (a domain shift). The diagnostic bandwidth of the AHA/ACCF/HRS recommendations
% (P. Kligfield et al., Circulation 115:1306-1324, 2007, https://doi.org/10.1161/CIRCULATIONAHA.106.180200)
% is 0.05-150 Hz for adults, but monitoring and some recording modes use narrower bands.
%
% An equalizer is a filter that gives the recordings of one device the spectrum of another. A signal
% of power spectral density (PSD) Sx filtered by h has the PSD $|H|^2 S_x$, so the equalizer has the
% squared magnitude response $H^2 = S_y/S_x$, where Sy is the target PSD. `equalizer_filter_design`
% builds it from the two spectra and returns an FIR filter (linear-phase or minimum-phase).
%
% This example simulates two devices. The front ends are synthetic and do not reproduce the settings
% of any manufacturer. Device A is diagnostic: a first-order 0.05 Hz highpass and a fourth-order
% 150 Hz lowpass (Butterworth). Device B is narrower and has a gentler roll-off: a first-order 0.5 Hz
% highpass and a second-order 40 Hz lowpass. Both are causal, as analog front ends are. Each device
% adds its own white noise of 5 uV RMS (the amplifier and ADC noise), and both sample at 1 kHz (a
% record at another rate is resampled first). The 12 standard leads of a PTB record (60 s, mV) are
% passed through both devices. The example then designs an equalizer from device B to device A,
% applies it to all leads and checks three things: whether the spectra match; whether the ECG is
% preserved (beats, R-peaks, QRS amplitude, ST level); and whether a simple spectral feature can
% still tell the devices apart.

clear
close all
clc

%% The record and the two synthetic devices
rec = load('ecg_0011.mat');
fs = rec.fs; % 1000 Hz
ecg = rec.data(1 : 12, :); % 12 standard leads (mV)
names = {'I', 'II', 'III', 'aVR', 'aVL', 'aVF', 'V1', 'V2', 'V3', 'V4', 'V5', 'V6'};
[L, n] = size(ecg);
t = (0 : n - 1)/fs;
rng(1)
noise_rms = 0.005; % device noise (mV RMS): 5 uV
noise = (rand(2*L, n) - 0.5)*sqrt(12)*noise_rms;
A = device(ecg, 0.05, 150, 4, noise(1 : L, :), fs); % device A: 0.05-150 Hz
B = device(ecg, 0.5, 40, 2, noise(L + 1 : end, :), fs); % device B: 0.5-40 Hz, gentler roll-off
show = [1 2 8 11]; % leads shown: I, II, V2, V5
c_a = [0 0.447 0.741]; c_b = [0.85 0.15 0.15]; c_o = [0.93 0.5 0.1];

%% Figure 1: the same heart through two devices
% What to look for: on 3 s of four leads, device B gives smoother QRS complexes with smaller peaks
% (its 40 Hz lowpass) and a slightly shifted baseline after each beat (its 0.5 Hz highpass); the
% differences are small to the eye, but systematic.
seg = t >= 10 & t < 13;
figure('Units', 'inches', 'Position', [1 1 14 9]);
tl = tiledlayout(length(show), 1, 'TileSpacing', 'compact');
axs = gobjects(1, length(show));
for j = 1 : length(show)
    k = show(j);
    axs(j) = nexttile;
    plot(t(seg), A(k, seg), 'Color', c_a, 'LineWidth', 1); hold on
    plot(t(seg), B(k, seg), 'Color', c_b, 'LineWidth', 1);
    ylabel([names{k} ' (mV)']); grid on
end
legend(axs(1), 'device A (0.05-150 Hz)', 'device B (0.5-40 Hz)', 'Location', 'eastoutside');
linkaxes(axs, 'xy'); xlabel(axs(end), 'Time (s)');
title(tl, 'Figure 1. The same ECG recorded by two synthetic devices (3 s, four leads)');

%% Spectra of the two devices
% Two-sided Welch spectra of each lead (Hamming windows of 8 s with 50 % overlap, 8000 bins of
% 0.125 Hz; the long window resolves the 0.05 and 0.5 Hz highpass cut-offs).
nfft = 8000;
window = hamming(nfft);
ff = fs*(0 : nfft - 1)/nfft; % bin frequencies (Hz), DFT order
half = ff > 0 & ff <= fs/2;
SA = spectra(A, window, nfft, fs);
SB = spectra(B, window, nfft, fs);

%% Figure 2: the device fingerprint
% What to look for: the average spectra of the 12 leads (top) differ below 0.5 Hz and above 40 Hz.
% The ratio B/A (bottom) is almost the same for every lead (grey). It is the device responses, not
% the ECG, and it flattens at about 150 Hz, where both spectra reach their noise floors.
figure('Units', 'inches', 'Position', [1 1 14 8]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile;
semilogx(ff(half), 10*log10(mean(SA(:, half), 1)), 'Color', c_a); hold on
semilogx(ff(half), 10*log10(mean(SB(:, half), 1)), 'Color', c_b);
ylabel('PSD (dB re 1 mV^2/Hz)'); grid on
legend('device A', 'device B', 'Location', 'eastoutside');
ax2 = nexttile;
hg = semilogx(ff(half), 10*log10(SB(:, half)./SA(:, half))', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.6); hold on
hm = semilogx(ff(half), 10*log10(mean(SB(:, half), 1)./mean(SA(:, half), 1)), 'k', 'LineWidth', 1.5);
ylabel('Ratio B/A (dB)'); xlabel('Frequency (Hz)'); ylim([-25 10]); grid on
legend(hm, 'mean of the leads', 'Location', 'eastoutside');
linkaxes([ax1 ax2], 'x');
title(tl, 'Figure 2. Average spectra of the two devices (top) and their ratio per lead (bottom, grey)');

%% The equalizer from device B to device A
% One equalizer for the device, designed from the spectra averaged over the 12 leads: Sx is the
% spectrum of B and Sy that of A. Its length is 4001 taps (4 s), which is needed to shape the
% response down to 0.25 Hz (about fs/filter_len). It is linear-phase, so its delay is a constant
% 2000 samples (2 s), which is removed after the filtering. The equalized ECG is then aligned in
% time with the input, and every frequency is delayed equally, so the waveform keeps its shape.
% A minimum-phase equalizer ('MIN_PHASE') has a shorter delay, but it delays each frequency
% differently, which distorts the waveform. The equalizer corrects the magnitude only. The phase of
% device B (the delay and dispersion of its causal filters) is kept.
filter_len = 4001;
params = struct('filter_len', filter_len, 'smooth_spectrum', false, 'innovation_filter_type', 'LINEAR_PHASE');
[h, H2] = equalizer_filter_design(mean(SB, 1), mean(SA, 1), params);
h = h(:)';
delay = (filter_len - 1)/2;
w_h = ff(half);
Hh = freqz(h, 1, w_h, fs);
fprintf('Equalizer: %d taps, delay %g s, maximum gain %.1f dB\n', filter_len, delay/fs, 10*log10(max(H2)));

%% Figure 3: the equalizer
% What to look for: the magnitude response (top) follows the target $S_y/S_x$ (the gain in dB is
% the same for both). It boosts 40-150 Hz by up to about 12 dB, where B rolls off, and the band
% below 0.5 Hz by up to 17 dB, where B's highpass acts. Above about 200 Hz the gain is 0 dB,
% because both devices give only noise there. Between 0.3 and 3 Hz the 4-s filter ripples by
% +/-2 dB about the target: it cannot follow the target more finely than about fs/filter_len =
% 0.25 Hz. After the 2-s delay is removed, the phase (bottom) is zero at all frequencies: the
% filter is zero-phase.
figure('Units', 'inches', 'Position', [1 1 14 7]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile;
semilogx(ff(half), 10*log10(H2(half)), 'Color', [0.6 0.6 0.6], 'LineWidth', 3); hold on
semilogx(w_h, 20*log10(abs(Hh)), 'k', 'LineWidth', 1);
ylabel('Gain (dB)'); grid on
legend('target S_y/S_x', 'equalizer |H|', 'Location', 'eastoutside');
ax2 = nexttile;
semilogx(w_h, angle(Hh.*exp(2j*pi*w_h/fs*delay))*180/pi, 'k.', 'MarkerSize', 2);
ylabel('Phase, delay removed (deg)'); xlabel('Frequency (Hz)'); yticks([-180 -90 0 90 180]); ylim([-180 180]); grid on
linkaxes([ax1 ax2], 'x');
title(tl, sprintf('Figure 3. Equalizer from device B to device A (%d taps, linear phase)', filter_len));

%% Equalization of all the leads
% The log-spectral distance between two spectra is the RMS difference of their logarithms (dB) over
% 0.5-150 Hz, the band where the devices differ and the ECG is above the noise.
E = zeros(L, n);
for k = 1 : L
    e = conv(B(k, :), h);
    E(k, :) = e(delay + 1 : delay + n); % equalized B, delay removed
end
SE = spectra(E, window, nfft, fs);
band = ff >= 0.5 & ff <= 150;
lsd = @(P, Q) sqrt(mean((10*log10(P(:, band)./Q(:, band))).^2, 2));
lsd_before = lsd(SB, SA); lsd_after = lsd(SE, SA);
fprintf('Log-spectral distance to device A (dB), before -> after:\n ');
for k = 1 : L
    fprintf(' %s %.1f -> %.1f', names{k}, lsd_before(k), lsd_after(k));
    if k < L, fprintf(','); end
end
fprintf('\n');

%% Figure 4: spectra before and after, per lead
% What to look for: in each lead, the spectrum of the equalized B (black) lies on the target, the
% spectrum of A (blue), and no longer on the spectrum of B (red). The equalizer was designed once
% for all the leads.
figure('Units', 'inches', 'Position', [1 1 14 8]);
tl = tiledlayout(2, 2, 'TileSpacing', 'compact');
axs = gobjects(1, 4);
for j = 1 : 4
    k = show(j);
    axs(j) = nexttile;
    semilogx(ff(half), 10*log10(SB(k, half)), 'Color', c_b, 'LineWidth', 1); hold on
    semilogx(ff(half), 10*log10(SA(k, half)), 'Color', c_a, 'LineWidth', 2.5);
    semilogx(ff(half), 10*log10(SE(k, half)), 'k', 'LineWidth', 0.8);
    title(['Lead ' names{k}]); grid on
    if mod(j, 2) == 1, ylabel('PSD (dB re 1 mV^2/Hz)'); end
    if j > 2, xlabel('Frequency (Hz)'); end
end
legend(axs(2), 'device B', 'device A (target)', 'B equalized', 'Location', 'eastoutside');
linkaxes(axs, 'xy');
title(tl, 'Figure 4. Spectra of four leads: device B, equalized B and the target device A');

%% Figure 5: the spectral distance per lead
% What to look for: the log-spectral distance to device A falls from 6-9 dB to 1.5-3 dB in every
% lead. The rest is mostly the estimation noise of the spectra and the noise of the two devices.
figure('Units', 'inches', 'Position', [1 1 14 4.5]);
bar(1 : L, [lsd_before, lsd_after]);
colororder([c_b; 0 0 0]);
set(gca, 'XTick', 1 : L, 'XTickLabel', names);
ylabel('Log-spectral distance to A (dB)'); grid on
legend('device B', 'B equalized', 'Location', 'eastoutside');
title('Figure 5. Log-spectral distance to device A over 0.5-150 Hz, per lead');

%% Is the equalization harmful to the ECG?
% R-peaks are detected by `peak_det_likelihood` in lead II of each version. The beats are averaged
% (median) around the R-peaks of device A, from 250 ms before to 450 ms after. Two measures are
% taken on the median beats. The QRS amplitude is the maximum minus the minimum within R +/- 60 ms.
% The ST level is the value at R + 80 ms minus the PR baseline, which is the median over R - 100 to
% R - 60 ms. These fixed offsets suit this record's heart rate of 60 beats/min.
keys = {'A', 'B', 'B equalized'};
X_all = {A, B, E};
peaks = cell(1, 3);
for j = 1 : 3
    [~, ~, peaks{j}] = peak_det_likelihood(X_all{j}(2, :), fs);
end
r_ref = peaks{1};
for j = 2 : 3
    d = arrayfun(@(r) min(abs(peaks{j} - r)), r_ref);
    fprintf('R-peaks of %s: %d (A: %d); all within %.0f ms of those of A (median offset %+.0f ms)\n', ...
        keys{j}, length(peaks{j}), length(r_ref), max(d), median(peaks{j}(1 : length(r_ref)) - r_ref));
end
pre = round(0.25*fs); post = round(0.45*fs);
r_ok = r_ref(r_ref - 1 >= pre & r_ref - 1 < n - post);
t_beat = (-pre : post - 1)/fs*1000; % ms from the R-peak
beats = cell(1, 3);
for j = 1 : 3
    seg3 = zeros(L, pre + post, length(r_ok));
    for b = 1 : length(r_ok)
        seg3(:, :, b) = X_all{j}(:, r_ok(b) - pre : r_ok(b) + post - 1);
    end
    beats{j} = median(seg3, 3);
end
i_r = pre + 1;
qrs = i_r - 60 : i_r + 60;
pr = i_r - 100 : i_r - 60;
fprintf('%5s | %26s | %26s\n', 'lead', 'QRS amplitude (mV)    ', 'ST level at R + 80 ms (uV)');
fprintf('%5s | %8s%8s%8s   | %8s%8s%8s\n', '', 'A', 'B', 'B eq', 'A', 'B', 'B eq');
for k = show
    q = cellfun(@(bt) max(bt(k, qrs)) - min(bt(k, qrs)), beats);
    st = cellfun(@(bt) 1000*(bt(k, i_r + 80) - median(bt(k, pr))), beats);
    fprintf('%5s | %8.3f%8.3f%8.3f   | %8.1f%8.1f%8.1f\n', names{k}, q, st);
end

%% Figure 6: the median beats
% What to look for: the QRS complexes of the three versions nearly coincide (the QRS amplitudes in
% the table differ by less than 0.15 mV), and the equalizer finds the same 59 R-peaks. The beat of
% device B differs from that of A after the QRS. Its ST segment and T wave are lowered in I, II and
% V5 and raised in V2, by 40 to 190 uV, and the equalized beat keeps this error. This is the
% limit of a magnitude equalizer. The equalizer restores the overall level of the beat, lost by
% B's highpass, but not the ST level relative to the PR baseline (table). The ST distortion of B
% comes from the phase of its causal 0.5 Hz
% highpass: the filter delays the low frequencies unequally, which is why the recommendations above
% require 0.05 Hz for such filters and allow a higher cut-off only for zero-phase digital filters.
% The equalizer restores the power spectrum, but not this phase. It also keeps B's timing (R-peaks
% 2 to 3 ms after those of A). A band that a device removes entirely cannot be restored either, and any
% boost amplifies the noise of the device in that band (see the next section). An equalized
% recording is therefore suited to spectral features and to models trained on another device, not to
% ST measurements.
figure('Units', 'inches', 'Position', [1 1 14 4.5]);
tl = tiledlayout(1, length(show), 'TileSpacing', 'compact');
for j = 1 : length(show)
    k = show(j);
    nexttile;
    plot(t_beat, beats{2}(k, :), 'Color', c_b, 'LineWidth', 1.2); hold on
    plot(t_beat, beats{1}(k, :), 'Color', c_a, 'LineWidth', 2.5);
    plot(t_beat, beats{3}(k, :), 'k', 'LineWidth', 1);
    title(['Lead ' names{k}]); xlabel('Time from R (ms)'); grid on
    if j == 1, ylabel('Amplitude (mV)'); end
end
legend('device B', 'device A', 'B equalized', 'Location', 'eastoutside');
title(tl, 'Figure 6. Median beats of four leads: device A, device B and B equalized');

%% The limit: boosting the noise
% The equalizer above was designed from spectra measured on the recordings. Above about 150 Hz
% these spectra contain the noise of each device, so the gain falls back to about 0 dB there. A
% design from the device responses alone, $|H_A|^2/|H_B|^2$, ignores the noise. It boosts B by up
% to 21 dB around 150 Hz, where B has mostly noise. The `epsilon` parameter floors Sx at
% epsilon*max(Sx), which caps the gain at $\sqrt{\max S_y/(\epsilon \max S_x)}$; here
% epsilon = 0.01 caps it at 20 dB.
RA = response(0.05, 150, 4, nfft, fs); RB = response(0.5, 40, 2, nfft, fs);
hf = ff > 150 & ff < 500;
hf_noise_uV = @(S) 1000*sqrt(2*sum(S(hf))*fs/nfft); % RMS (uV) over 150-500 Hz, from a two-sided PSD (mV^2/Hz)
dkeys = {'measured spectra', 'device responses, epsilon = 2.2e-16', 'device responses, epsilon = 0.01'};
hds = {h, [], []};
eps_list = [eps, 0.01];
for j = 1 : 2
    hd = equalizer_filter_design(RB, RA, struct('filter_len', filter_len, 'smooth_spectrum', false, 'epsilon', eps_list(j)));
    hds{j + 1} = hd(:)';
end
fprintf('Noise of lead II over 150-500 Hz: device A %.1f uV, device B %.1f uV\n', hf_noise_uV(SA(2, :)), hf_noise_uV(SB(2, :)));
E_designs = cell(1, 3);
for j = 1 : 3
    e = conv(B(2, :), hds{j});
    E_designs{j} = e(delay + 1 : delay + n);
    fprintf('  B equalized from the %s: %.1f uV\n', dkeys{j}, hf_noise_uV(spectra(E_designs{j}, window, nfft, fs)));
end

%% Figure 7: a noise-unaware equalizer amplifies the device noise
% What to look for: the equalizer designed from the device responses (red) boosts 100-300 Hz, where
% B holds little ECG. The equalized lead II (bottom, on the T wave) then carries 19.3 uV of noise
% over 150-500 Hz, against 4.4 uV for device A. The epsilon floor (orange) caps the boost (7.7 uV),
% and the design from the measured spectra (black, 4.5 uV) avoids it altogether.
colors = {[0 0 0], c_b, c_o};
figure('Units', 'inches', 'Position', [1 1 14 8]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
nexttile;
for j = 1 : 3
    Hd = freqz(hds{j}, 1, ff(half), fs);
    semilogx(ff(half), 20*log10(abs(Hd) + 1e-12), 'Color', colors{j}, 'LineWidth', 1.2); hold on
end
xlabel('Frequency (Hz)'); ylabel('Equalizer gain (dB)'); ylim([-40 25]); grid on
legend(dkeys, 'Location', 'eastoutside');
nexttile;
zoom_ = t >= 10.75 & t < 11.05;
plot(t(zoom_), A(2, zoom_), 'Color', c_a, 'LineWidth', 2.5); hold on
for j = 1 : 3
    plot(t(zoom_), E_designs{j}(zoom_), 'Color', colors{j}, 'LineWidth', 0.8);
end
xlabel('Time (s)'); ylabel('Lead II (mV)'); grid on
legend([{'device A'}, strcat('B equalized (', dkeys, ')')], 'Location', 'eastoutside');
title(tl, 'Figure 7. Equalizers from the measured spectra and from the device responses (top), and lead II equalized (bottom, 0.3 s of the T wave)');

%% Can a feature still tell the devices apart?
% A simple spectral feature is the power over 40-100 Hz relative to the power over 0.5-100 Hz, in
% dB, per lead. A classifier could use it to recognise the device instead of the physiology.
hf_ratio_db = @(S) 10*log10(sum(S(:, ff >= 40 & ff <= 100), 2)./sum(S(:, ff >= 0.5 & ff <= 100), 2));
feat = {hf_ratio_db(SA), hf_ratio_db(SB), hf_ratio_db(SE)};
for j = 1 : 3
    fprintf('40-100 Hz relative power, %s: %.1f to %.1f dB\n', keys{j}, min(feat{j}), max(feat{j}));
end
for j = 2 : 3
    d = feat{j} - feat{1};
    fprintf('Difference %s - A, per lead: %+.1f to %+.1f dB\n', keys{j}, min(d), max(d));
end

%% Figure 8: the device feature before and after the equalization
% What to look for: the feature varies from lead to lead by more than 10 dB, but in every lead
% device B lies 3.9 to 5.3 dB below device A. A model that compares the leads with each other, or
% that is given the lead, separates the two devices perfectly. After the equalization, B lies
% within -0.1 to +0.7 dB of A in every lead, and the device is no longer visible in the feature.
figure('Units', 'inches', 'Position', [1 1 14 4.5]);
cl = {c_a, c_b, [0 0 0]};
for j = 1 : 3
    plot((1 : L) + (j - 2)*0.2, feat{j}, 'o', 'Color', cl{j}, 'MarkerFaceColor', cl{j}); hold on
end
set(gca, 'XTick', 1 : L, 'XTickLabel', names);
ylabel('40-100 Hz / 0.5-100 Hz power (dB)'); grid on
legend(keys, 'Location', 'eastoutside');
title('Figure 8. A spectral feature that identifies the device, before and after the equalization');

function y = device(x, f_hp, f_lp, order_lp, v, fs)
% Causal front end: 1st-order Butterworth highpass at f_hp (Hz), lowpass of order order_lp at
% f_lp (Hz), plus the device noise v
[b, a] = butter(1, f_hp/(fs/2), 'high');
y = filter(b, a, x, [], 2);
[b, a] = butter(order_lp, f_lp/(fs/2));
y = filter(b, a, y, [], 2) + v;
end

function S = spectra(X, window, nfft, fs)
% Two-sided Welch spectra of the rows of X (50 % overlap)
S = zeros(size(X, 1), nfft);
for k = 1 : size(X, 1)
    S(k, :) = pwelch(X(k, :), window, nfft/2, nfft, fs, 'twosided')';
end
end

function R = response(f_hp, f_lp, order_lp, nfft, fs)
% Squared magnitude response of a device front end at the nfft DFT bins
[b, a] = butter(1, f_hp/(fs/2), 'high');
H1 = freqz(b, a, nfft, 'whole');
[b, a] = butter(order_lp, f_lp/(fs/2));
H2 = freqz(b, a, nfft, 'whole');
R = abs(H1.*H2).^2;
end
