% example_ecg_spectrum - The ECG in time, time-scale (continuous wavelet
%   transform), time-frequency (spectrogram) and frequency (periodogram and
%   Welch PSDs with several windows, segment lengths and overlaps): a
%   tutorial on ECG spectral analysis.
%
%   Requirements: none beyond OSET (the windows, Welch's method, the
%   spectrogram and the CWT are written out in the local functions at the
%   end of this script).
%
% Revision History:
%   2007: First release (testECGSpectrum)
%   2026: Renamed (snake_case); the obsolete psd function is replaced by
%       pwelch (500-sample Hamming windows, no overlap, 500-point DFT).
%   2026: Rewritten as a tutorial: a 4 s time segment, the periodogram and
%       Welch's method, windows, segment lengths and overlaps, the
%       spectrogram and a Morlet CWT, all computed by explicit local
%       functions (no toolbox), identical to the Python twin; the baseline is
%       removed at 0.7 Hz (was 5 Hz, which removed the P and T waves).
%       Python twin: python/examples/ecg/example_ecg_spectrum.py
%   2026: Renamed from test_ecg_spectrum (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2007
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% The ECG in time, time-scale, time-frequency and frequency: a tutorial on ECG spectral analysis.
% An ECG can be looked at in several domains, each showing something the others hide:
%
% * in time, the shape of every beat (P wave, QRS complex, T wave);
% * in frequency, the power spectral density (PSD), which shows where the energy of the whole record
%   lies: the line structure at multiples of the heart rate, the P and T waves at the low end, the QRS
%   complex up to about 40 Hz, and possibly the powerline interference (50 or 60 Hz);
% * in time-frequency (the spectrogram, a short-time Fourier transform), how that spectrum changes from
%   beat to beat, at a resolution set by the window length;
% * in time-scale (the continuous wavelet transform, CWT), the same with a resolution that adapts to the
%   frequency: short windows at high frequencies (the QRS), long windows at low frequencies (P and T).
%
% This example goes through the four views on one lead of a PTB record, and shows how the choices of a
% spectral estimate (periodogram or Welch, window, segment length, overlap) change the PSD: the
% trade-offs between bias (leakage), variance and frequency resolution.
%
% What to look for: the heart-rate harmonics in the PSD and how the segment length resolves them; the
% leakage of the rectangular window; the variance reduction of Welch's averaging; the vertical QRS
% stripes of the spectrogram and the scalogram, and their time-frequency trade-off.
%
% All the estimates are computed in the example by explicit formulas (the windows, Welch's method, the
% short-time Fourier transform and a Morlet CWT computed through the FFT), so that the MATLAB twin gives
% the same numbers without any toolbox.
%
% References: P. Welch, "The use of fast Fourier transform for the estimation of power spectra," IEEE
% Trans. Audio Electroacoust., 15(2):70-73, 1967, doi:10.1109/TAU.1967.1161901. F. J. Harris, "On the use
% of windows for harmonic analysis with the discrete Fourier transform," Proc. IEEE, 66(1):51-83, 1978,
% doi:10.1109/PROC.1978.10837. C. Torrence and G. P. Compo, "A practical guide to wavelet analysis,"
% Bull. Amer. Meteor. Soc., 79(1):61-78, 1998, doi:10.1175/1520-0477(1998)079<0061:APGTWA>2.0.CO;2.
% S. Mallat, A Wavelet Tour of Signal Processing, 3rd ed., Academic Press, 2009. P. S. Addison, "Wavelet
% transforms and the ECG: a review," Physiol. Meas., 26(5):R155-R199, 2005,
% doi:10.1088/0967-3334/26/5/R01. N. V. Thakor, J. G. Webster and W. J. Tompkins, "Estimation of QRS
% complex power spectra for design of a QRS filter," IEEE Trans. Biomed. Eng., 31(11):702-706, 1984,
% doi:10.1109/TBME.1984.325393. G. D. Clifford, F. Azuaje and P. E. McSharry (eds.), Advanced Methods and
% Tools for ECG Data Analysis, Artech House, 2006.

clear
close all
clc

%% Spectral estimators, written out
% The windows (symmetric, $n = 0, \dots, L-1$; Harris, 1978), Welch's PSD (Welch, 1967: the
% periodograms of the windowed segments, averaged; a single segment with the rectangular window is the
% periodogram), the short-time Fourier transform (the PSD of each windowed frame) and a Morlet CWT. The
% PSDs are one-sided, in (units of x)$^2$/Hz: $|X(f)|^2 / (f_s \sum_n w[n]^2)$, doubled except at 0 Hz
% and Nyquist, so that their integral over frequency is the power of the signal.
%
% The CWT uses the analytic Morlet wavelet in the frequency domain, $\hat\psi(s\omega) =
% 2 e^{-(s\omega - \omega_0)^2/2}$ for $\omega > 0$ (Torrence and Compo, 1998, without their
% normalization constant): a Gaussian band-pass filter centered on $\omega_0 / s$ whose relative
% bandwidth is the same at every scale $s$. The scale of the pseudo-frequency $f$ (Hz) is
% $s = \omega_0 / (2 \pi f)$, and the peak gain 2 makes $|W|$ the amplitude of a sinusoid of frequency $f$
% (the analytic filter keeps the positive half of its spectrum). It is computed for every scale by one
% FFT product, which is the convolution of the signal with the wavelet (circular: the edges of the record
% are affected, the cone of influence, so the plots show the middle of the record).
% (the local functions window_named, one_sided, welch_psd, stft_psd, cwt_morlet and psd_figure at
% the end of this script)

%% Data
% Lead V3 (lead 9) of sample record ecg_0011 (PTB, 15 leads, 60 s at 1 kHz, in mV). The baseline wander
% is removed by subtracting a zero-phase lowpass at 0.7 Hz (below the heart rate, so that the P and T
% waves are kept). The heart rate, from the R-peaks (`peak_det_local_search`, given an approximate rate
% of 1 Hz), sets the markers of its multiples in the spectra; PTB was recorded in Germany, so a mains
% line would be at 50 Hz.
rec = load('ecg_0011.mat');
fs = rec.fs;
data = rec.data(9, :);
x = data - lp_filter_zero_phase(data, 0.7/fs); % baseline wander removal
t = (0:length(x)-1)/fs;
peaks = peak_det_local_search(x, 1/fs); % approximate heart rate: 1 Hz
hr = 1/median(diff(find(peaks))/fs); % heart rate (Hz)
markers = struct('hr', hr, 'qrs_band', [5 15], 'mains', 50, 'fs', fs);
fprintf('%.0f s at %.0f Hz; heart rate %.3f Hz (%.1f beats per minute)\n', length(x)/fs, fs, hr, 60*hr);
C = [0.122 0.467 0.706; 1 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157]; % colors C0-C3 of matplotlib

%% 1. The ECG in time
% A 4 s segment (20-24 s, about four beats): long enough to show the rhythm, short enough to see the
% shape of each beat. What to look for: the P wave, the QRS complex (the fast, large deflection, which
% carries the high frequencies) and the T wave (slow, low frequencies) of every beat.
seg = t >= 20 & t < 24;
figure('Position', [50 50 1500 400]);
plot(t(seg), x(seg), 'b', 'LineWidth', 1);
grid on; box on
xlabel('time (s)');
ylabel('amplitude (mV)');
legend('ECG, lead V3', 'Location', 'northeast');
title('1. The ECG in time (ecg\_0011, lead V3, 20-24 s)');

%% 2. Periodogram and Welch's method
% The periodogram (the squared magnitude of the DFT of the whole 60 s, rectangular window) has the finest
% resolution ($1/60$ Hz) but its variance does not decrease with the record length: each bin fluctuates
% by about its own mean (a chi-square variable with two degrees of freedom). Welch's method (1967) cuts the
% record into segments (here Hann windows of 4 s with 50% overlap), and averages their periodograms: the
% variance drops roughly with the number of segments, at the cost of a coarser resolution
% (about $1/4$ Hz, the reciprocal of the segment length, widened by the window).
%
% What to look for: the periodogram (gray) scatters over about 20 dB; the Welch estimate (blue) is a
% smooth curve through it. In the zoom (b), the peaks at multiples of the heart rate (dotted lines), the
% line structure of a quasi-periodic signal. Most of the energy lies below 40 Hz; the QRS band (gray,
% 5-15 Hz, where the QRS energy peaks: Thakor et al., 1984) holds the QRS complexes.
N = length(x);
[p_per, f_per] = welch_psd(x, window_named('rectangular', N), 0, N, fs); % the periodogram
L4 = fix(4*fs); % 4 s segments: 0.25 Hz bins, a quarter of the heart rate
[p_welch, f_welch, K] = welch_psd(x, window_named('hann', L4), fix(L4/2), L4, fs);
fprintf('Welch: %d segments of %.0f s\n', K, L4/fs);
psd_figure({f_per, p_per, [0.6 0.6 0.6], 'periodogram (60 s, rectangular)'; ...
    f_welch, p_welch, [0 0 1], sprintf('Welch (Hann, 4 s, 50%% overlap, %d segments)', K)}, ...
    '2. The periodogram and Welch''s method', 10, markers);

%% 3. Windows: leakage
% Every segment is a product of the signal with the window, so the spectrum is convolved with the
% spectrum of the window: its main lobe blurs the peaks, and its side lobes leak power from the strong
% low frequencies to the whole band (Harris, 1978). The rectangular window has the narrowest main lobe
% but high side lobes (-13 dB, decaying slowly); Hann (-31 dB), Hamming (-43 dB, but decaying slowly) and
% Blackman (-58 dB) trade a wider main lobe for lower side lobes. All here with 4 s segments and 50%
% overlap.
%
% What to look for: above about 100 Hz the rectangular window's estimate stays tens of dB above the
% others: that floor is the leakage of the low-frequency power, not the ECG; Hann and Blackman reach the
% lowest floor. In the zoom, the harmonics are sharper with the rectangular window and wider with
% Blackman (the main-lobe width).
names = {'rectangular', 'hamming', 'hann', 'blackman'};
curves = cell(4, 4);
for i = 1 : 4
    [pxx, f] = welch_psd(x, window_named(names{i}, L4), fix(L4/2), L4, fs);
    curves(i, :) = {f, pxx, C(i, :), sprintf('%s (4 s, 50%% overlap)', names{i})};
end
psd_figure(curves, '3. The window: leakage and main-lobe width (Welch, 4 s segments)', 10, markers);

%% 4. Segment length: resolution versus variance
% Hann windows with 50% overlap, of 16 s, 4 s and 1 s. A longer segment gives a finer resolution (bins of
% 0.0625, 0.25 and 1 Hz) but fewer segments to average, hence more variance.
%
% What to look for: with 1 s segments the harmonics of the heart rate are merged into a smooth envelope
% (the resolution is the heart rate itself); with 4 s they are resolved; with 16 s they are sharp but the
% estimate is noisier between them.
lengths = [16 4 1]; % the noisiest first, under the others
colors = C([4 1 2], :);
curves = cell(3, 4);
for i = 1 : 3
    L = fix(lengths(i)*fs);
    [pxx, f, K] = welch_psd(x, window_named('hann', L), fix(L/2), L, fs);
    curves(i, :) = {f, pxx, colors(i, :), sprintf('Hann, %d s segments (%d segments)', lengths(i), K)};
end
psd_figure(curves, '4. The segment length: frequency resolution versus variance (Welch, Hann, 50% overlap)', 10, markers);

%% 5. Overlap
% Hann windows of 2 s with 0%, 50% and 75% overlap. Overlap gives more segments from the same record; with
% a tapered window it recovers the data that the window attenuates at the segment edges, so up to about
% 50% overlap the variance decreases, beyond it the segments are too correlated to help much (Welch,
% 1967). The table gives the number of segments and an empirical measure of the variance: the
% bin-to-bin fluctuation of the estimate over 150-450 Hz (the standard deviation of the differences of
% adjacent bins in dB, divided by $\sqrt{2}$; the true PSD changes little from one 0.5 Hz bin to the next
% there, so the differences are mostly estimation noise).
%
% What to look for: the curves have the same shape and resolution; the fluctuation drops from 0% to 50%
% overlap and not further at 75%, although the number of segments doubles again.
L2 = fix(2*fs);
overlaps = [0 0.5 0.75];
colors = C([2 1 4], :);
curves = cell(3, 4);
fprintf('%8s %9s %33s\n', 'overlap', 'segments', 'fluctuation over 150-450 Hz (dB)');
for i = 1 : 3
    [pxx, f, K] = welch_psd(x, window_named('hann', L2), fix(overlaps(i)*L2), L2, fs);
    band = f >= 150 & f <= 450;
    fluctuation = std(diff(10*log10(pxx(band))))/sqrt(2);
    fprintf('%7.0f%% %9d %33.2f\n', 100*overlaps(i), K, fluctuation);
    curves(i, :) = {f, pxx, colors(i, :), sprintf('Hann, 2 s, %.0f%% overlap (%d segments)', 100*overlaps(i), K)};
end
psd_figure(curves, '5. The overlap (Welch, Hann, 2 s segments)', 10, markers);

%% 6. Time-frequency: the spectrogram
% The short-time Fourier transform: the PSD of Hann-windowed frames every 20 ms (`hop`), with a 4096-point
% DFT (zero padding, for a smooth display), computed on the whole record and shown over 15-25 s and
% 0-40 Hz in dB re 1 mV$^2$/Hz (60 dB of dynamic range below the maximum). The
% window length sets the trade-off: (a) 0.25 s frames resolve each beat in time but blur frequency (about
% 4 Hz); (b) 2 s frames resolve the harmonics of the heart rate (0.5 Hz) but smear the beats over 2 s
% (the uncertainty principle: the product of the time and frequency resolutions is bounded below).
%
% What to look for: in (a), a vertical stripe for each QRS complex, reaching 40 Hz and above, between
% beats only the low frequencies; in (b), horizontal lines at the multiples of the heart rate, nearly
% constant in time.
hop = fix(0.02*fs); % 20 ms between frames
nfft = 4096; % DFT length (zero padding of the frames)
view_ = t >= 15 & t < 25; % 10 s shown
frame_s = [0.25 2];
labels = {'(a) 0.25 s frames: fine time, coarse frequency', '(b) 2 s frames: fine frequency, coarse time'};
figure('Position', [50 50 1500 550]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
for i = 1 : 2
    nexttile;
    [S, f, tc] = stft_psd(x, window_named('hann', fix(frame_s(i)*fs)), hop, nfft, fs);
    keep = f <= 40;
    shown = tc >= 15 & tc <= 25;
    SdB = 10*log10(S(keep, shown));
    imagesc(tc(shown), f(keep), SdB);
    axis xy
    colormap(gca, parula);
    clim([max(SdB(:)) - 60, max(SdB(:))]); % 60 dB of dynamic range
    xlim([15 25]);
    xlabel('time (s)');
    ylabel('frequency (Hz)');
    title(labels{i}, 'FontWeight', 'normal');
    cb = colorbar;
    cb.Label.String = 'PSD (dB re 1 mV^2/Hz)';
end
title(tl, '6. Time-frequency: the spectrogram (Hann frames every 20 ms)');

%% 7. Time-scale: the continuous wavelet transform
% The Morlet CWT ($\omega_0 = 6$ rad, a common choice that keeps the wavelet nearly analytic: Torrence and
% Compo, 1998) at 64 pseudo-frequencies log-spaced from 0.5 to 80 Hz, computed on the whole record and
% shown over 15-25 s (away from the edges), as the scalogram $|W|$ in dB re 1 mV, with the ECG above it on
% the same time axis. The time resolution of the wavelet at frequency $f$ is about $\omega_0 / (2\pi f)$
% (1 s at 1 Hz, 0.1 s at 10 Hz) and its frequency resolution about $f / \omega_0$: unlike the
% spectrogram, the trade-off changes with the frequency (Mallat, 2009; Addison, 2005).
%
% What to look for: each QRS complex is a narrow vertical ridge reaching high frequencies, sharply located
% in time; the T waves show as blobs at a few Hz after each QRS; below about 2 Hz the beats merge into
% bands at the heart rate (the long wavelets span several beats).
freqs = logspace(log10(0.5), log10(80), 64); % pseudo-frequencies (Hz)
W = cwt_morlet(x, freqs, fs, 6);
figure('Position', [50 50 1500 800]);
tl = tiledlayout(7, 1, 'TileSpacing', 'compact');
ax1 = nexttile(1, [2 1]);
plot(t(view_), x(view_), 'b', 'LineWidth', 1);
ylabel('amplitude (mV)');
grid on; box on
legend('ECG, lead V3', 'Location', 'northeast');
title('(a) The ECG', 'FontWeight', 'normal');
ax2 = nexttile(3, [5 1]);
tv = t(view_);
scal = 20*log10(abs(W(:, view_)));
pcolor(tv(1:5:end), freqs, scal(:, 1:5:end)); % every 5 ms
shading flat
colormap(gca, parula);
clim([max(scal(:)) - 50, max(scal(:))]); % 50 dB of dynamic range
set(gca, 'YScale', 'log');
xlabel('time (s)');
ylabel('pseudo-frequency (Hz)');
title('(b) Scalogram |W| (Morlet, \omega_0 = 6 rad)', 'FontWeight', 'normal');
cb = colorbar;
cb.Label.String = '|W| (dB re 1 mV)';
cb.Layout.Tile = 'east'; % beside the layout: both panels keep one width
linkaxes([ax1 ax2], 'x');
xlim(ax2, [15 25]);
title(tl, '7. Time-scale: the continuous wavelet transform');

%% Local functions
function w = window_named(name, L)
% Symmetric window of L samples: rectangular, hann, hamming or blackman (Harris, 1978).
n = (0:L-1);
c = cos(2*pi*n/(L-1));
switch name
    case 'rectangular'
        w = ones(1, L);
    case 'hann'
        w = 0.5 - 0.5*c;
    case 'hamming'
        w = 0.54 - 0.46*c;
    case 'blackman'
        w = 0.42 - 0.5*c + 0.08*cos(4*pi*n/(L-1));
    otherwise
        error('unknown window %s', name);
end
end

function P = one_sided(P, nfft)
% One-sided spectrum (the rows of P are the nfft DFT bins): bins 0 ... floor(nfft/2), doubled except at
% 0 Hz and (for an even nfft) Nyquist.
P = P(1:floor(nfft/2)+1, :);
P(2:floor((nfft+1)/2), :) = 2*P(2:floor((nfft+1)/2), :);
end

function [pxx, f, K] = welch_psd(x, w, noverlap, nfft, fs)
% Welch PSD of x with the window w (segments of length(w) samples overlapping by noverlap), nfft-point
% DFT: pxx in (units of x)^2/Hz (row), f in Hz, K the number of segments.
L = length(w);
hop = L - noverlap;
K = floor((length(x) - noverlap)/hop); % number of full segments
P = zeros(nfft, 1);
for k = 0 : K-1
    P = P + abs(fft(x(k*hop+1 : k*hop+L).*w, nfft)').^2;
end
pxx = one_sided(P/(K*fs*sum(w.^2)), nfft)';
f = (0:length(pxx)-1)*fs/nfft;
end

function [S, f, tc] = stft_psd(x, w, hop, nfft, fs)
% Spectrogram of x: the PSD of the frames x(k*hop+1 : k*hop+length(w)).*w ((units of x)^2/Hz,
% frequencies x frames), the frequencies (Hz) and the frame centers (s from the start of x).
L = length(w);
K = floor((length(x) - L)/hop) + 1;
S = zeros(floor(nfft/2)+1, K);
for k = 0 : K-1
    S(:, k+1) = one_sided(abs(fft(x(k*hop+1 : k*hop+L).*w, nfft)').^2, nfft);
end
S = S/(fs*sum(w.^2));
f = (0:floor(nfft/2))*fs/nfft;
tc = ((0:K-1)*hop + (L-1)/2)/fs;
end

function W = cwt_morlet(x, freqs, fs, w0)
% CWT of x with the analytic Morlet wavelet (central angular frequency w0, rad) at the
% pseudo-frequencies freqs (Hz): complex array, length(freqs) x length(x), in the units of x.
N = length(x);
X = fft(x(:).');
omega = 2*pi*(0:N-1)*fs/N; % angular frequencies of the DFT bins (rad/s)
positive = (0:N-1) > 0 & (0:N-1) < N/2;
W = zeros(length(freqs), N);
for i = 1 : length(freqs)
    s = w0/(2*pi*freqs(i)); % scale (s) of the pseudo-frequency
    W(i, :) = ifft(X.*2.*exp(-((s*omega - w0).^2)/2).*positive);
end
end

function psd_figure(curves, ttl, zoom_hz, markers)
% Two panels of PSDs (dB re 1 mV^2/Hz): (a) 0 to fs/2, (b) zoom 0 to zoom_hz with the heart-rate
% harmonics; curves: rows {f, pxx, color, label}.
figure('Position', [50 50 1500 550]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
inside = [];
for panel = 1 : 2
    nexttile; hold on
    h = gobjects(0);
    for i = 1 : size(curves, 1)
        h(end+1) = plot(curves{i, 1}, 10*log10(curves{i, 2}), 'Color', curves{i, 3}, 'LineWidth', 1, ...
            'DisplayName', curves{i, 4}); %#ok<AGROW>
        if panel == 2
            inside = [inside, 10*log10(curves{i, 2}(curves{i, 1} <= zoom_hz))]; %#ok<AGROW>
        end
    end
    if panel == 1
        yl = ylim;
        b = markers.qrs_band;
        h(end+1) = patch([b(1) b(2) b(2) b(1)], [yl(1) yl(1) yl(2) yl(2)], [0.85 0.85 0.85], ...
            'EdgeColor', 'none', 'DisplayName', 'QRS band (5-15 Hz)');
        uistack(h(end), 'bottom');
        h(end+1) = xline(markers.mains, 'k:', 'LineWidth', 1, 'DisplayName', sprintf('%d Hz (mains)', markers.mains));
        ylim(yl);
        xlim([0 markers.fs/2]);
        title('(a) 0 to fs/2', 'FontWeight', 'normal');
    else
        hk = xline((1:floor(zoom_hz/markers.hr))*markers.hr, 'r:', 'LineWidth', 1);
        hk(1).DisplayName = 'multiples of the heart rate';
        h(end+1) = hk(1);
        xlim([0 zoom_hz]);
        ylim([min(inside) - 3, max(inside) + 12]); % the curves of the zoom, with room for the legend
        title(sprintf('(b) Zoom on 0-%d Hz', zoom_hz), 'FontWeight', 'normal');
    end
    grid on; box on
    xlabel('frequency (Hz)');
    ylabel('PSD (dB re 1 mV^2/Hz)');
    legend(h, 'Location', 'northeast', 'FontSize', 9);
end
title(tl, ttl);
end
