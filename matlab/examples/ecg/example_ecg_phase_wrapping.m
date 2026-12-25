% example_ecg_phase_wrapping - Lagged-product maps of an ECG (legacy scripts
%   "RunningXcorr for ECG phase wrapping analysis"): smoothed products
%   x(n)x(n+l) versus the lag l, and the outer product of an ECG with one of
%   its segments.
%
%   Reference: R. Sameni, C. Jutten and M. B. Shamsollahi, "Multichannel
%   electrocardiogram decomposition using periodic component analysis,"
%   IEEE Trans. Biomed. Eng., 55(8):1935-1940, 2008.
%   https://doi.org/10.1109/TBME.2008.919714
%
% Revision History:
%   2012: First release (testECGPhaseWrapping1; testECGPhaseWrapping2, 2015)
%   2026: The two legacy scripts are one example (snake_case). R-peaks by
%       peak_det_likelihood and the expected lags RR(n), RR(n)+RR(n+1) on the
%       map; sqrt(|r|) image with a colourbar, lag axis l/fs, a zoom; the
%       outer product with axes in s, a diverging colour scale and a zoom.
%       Python twin: python/examples/ecg/example_ecg_phase_wrapping.py
%   2026: Renamed from test_ecg_phase_wrapping (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2012-2015
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Lagged-product maps of an ECG: smoothed products x(n)x(n+l) versus the lag l, and an outer product
% Two exploratory time-lag pictures of the ECG, from two legacy test scripts whose only comment reads
% "function RunningXcorr for ECG phase wrapping analysis":
%
% 1. smoothed lagged products (the "RunningXcorr" of the legacy comment): the products $x(n)\, x(n + \ell)$ of the ECG with itself delayed by
%    $\ell = 0, \ldots, 1999$ samples (up to 2 s at 1 kHz), each smoothed over time by a short window
%    and drawn as an image of lag versus time;
% 2. the outer product $x(n)\, y(k)$ of 5 s of an ECG and a 0.9 s segment of the same ECG that
%    contains one QRS complex.
%
% Background. In OSET the ECG phase (`phase_calculator`) grows linearly from 0 to $2\pi$ between
% consecutive R-peaks, so every RR interval, whatever its duration, is wrapped onto one phase cycle.
% Periodic component analysis (PiCA; R. Sameni, C. Jutten and M. B. Shamsollahi, "Multichannel
% electrocardiogram decomposition using periodic component analysis", IEEE Trans. Biomed. Eng.,
% 55(8):1935-1940, 2008, doi:10.1109/TBME.2008.919714) uses, in the words of its abstract, "a
% phase-wrapping of the RR-interval": OSET's `calculate_time_lags` pairs each sample with the sample of
% the same phase one beat later, a lag that changes from beat to beat with the RR interval. These maps
% come from that phase-wrapping work: part 1 shows, on this record, that the lag at which two beats
% line up is the local RR interval, which changes along the record, so no single fixed lag lines up
% all the beats.
%
% Part 2 is exploratory: a template-matching picture in which one beat of the ECG (the segment)
% is compared with every sample of the ECG by an outer product. The matrix has rank one and is bright
% where the QRS peaks of the ECG meet the QRS peak of the segment.
%
% What to look for: in part 1, the bright spots at the time of each beat and at a lag equal to the
% interval to the next beat (0.77 to 0.85 s in this record) or to the beat after it (1.54 to 1.69 s):
% they sit on the expected lags RR(n) and RR(n) + RR(n+1) computed from the detected R-peaks, which
% change from beat to beat. In part 2, the bright spots where a QRS peak of the ECG meets the QRS peak
% of the segment.

clear
close all
clc

%% Part 1: smoothed lagged products
% 12 s (12000 samples) of the single-lead record `ecg_0001` (fs = 1000 Hz; the amplitude
% units of the sample record are not documented, so amplitudes are in arbitrary units, a.u.). The
% baseline is removed by subtracting a zero-phase lowpass filtered copy (`lp_filter_zero_phase`,
% -3 dB cut-off at 5 Hz), and the result is lowpass filtered (-3 dB cut-off at 50 Hz). The resulting
% band-pass is not a 5 to 50 Hz band: the baseline removal keeps 0.29 of the amplitude at 5 Hz
% (1 - 0.707) and reaches -3 dB at about 12 Hz, and the overall gain peaks at about 0.83 near 25 Hz and
% is within 3 dB of that peak from about 9 to 65 Hz (computed from the impulse responses of the two
% filters at fs = 1000 Hz). In this lead the QRS complexes point downward.
%
% The R-peaks are detected by `peak_det_likelihood` on the whole 20 s of the filtered record (a
% longer record gives the detector more beats to learn from), and those within the 12 s are kept.
% They give the RR intervals, from which the expected lags of the bright spots are drawn on the maps.
%
% For each lag $\ell = m - 1$ ($m = 1, \ldots, 2000$), the products $x(n)\, x(n + \ell)$ are filtered
% forward and backward (`filtfilt`, zero phase) with a 10-sample Hamming window (not normalized to unit
% gain) and padded with $\ell$ zeros at the end. As the window is applied twice, each value averages
% about 19 samples (19 ms), much less than a beat: the map shows the individual products rather than
% an average over beats.
% Part 1: smoothed lagged products
rec = load('ecg_0001.mat');
fs = rec.fs;
data = lp_filter_zero_phase(rec.data - lp_filter_zero_phase(rec.data, 5/fs), 50/fs);
x = data(1:12000);
y = data(1:12000);
m = 1:round(fs/.5);
len = 10;
r1 = zeros(length(m), length(x));
for k = 1:length(m)
    zz = x(1:end-m(k)+1).*y(m(k):end);
    rr = filtfilt(hamming(len), 1, zz);
    r1(k,:) = [rr zeros(1, m(k)-1)];
end
r1_sub = r1(1:10:end, 1:10:end);

[~, ~, r_peaks] = peak_det_likelihood(data, fs); % R-peaks of the 20 s (1-based)
r_peaks = r_peaks(r_peaks <= length(x));
t_r = (r_peaks - 1)/fs; % R-peak times (s)
rr = diff(t_r); % RR intervals (s)
rr2 = rr(1:end-1) + rr(2:end);
fprintf('%d R-peaks in the 12 s; RR intervals %.3f to %.3f s; two-beat intervals %.3f to %.3f s\n', ...
    numel(r_peaks), min(rr), max(rr), min(rr2), max(rr2));

%% The whole map
% (a) The filtered ECG with its R-peaks. (b) The map of the smoothed products versus the time $n/f_s$
% and the lag $\ell/f_s$ (both in s). The products span a large range (they are largest where two
% QRS peaks meet), so the image shows $\sqrt{|r|}$ normalized to its 99.9th percentile (the 0.1 % of
% larger values, the brightest spots, are clipped to 1), which brings out the weaker streaks; the sign
% of the products is discarded. The black triangle at the lower right is the zero padding: there,
% $n + \ell$ is beyond the 12 s. The open circles mark, at each R-peak time
% $t_n$, the expected lags $RR(n) = t_{n+1} - t_n$ (white) and $RR(n) + RR(n+1) = t_{n+2} - t_n$
% (cyan).
%
% What to look for: the bright spots fall on the circles, in two rows near 0.8 s and 1.6 s that are
% not horizontal lines: the lag at which a beat meets the next one follows the RR interval.
t = (0 : length(x) - 1)/fs;
lags = (m - 1)/fs;
r = sqrt(abs(r1));
r = min(r/np_percentile(r(:), 99.9), 1); % clipped at the 99.9th percentile (numpy's percentile)
figure('Position', [50 50 1400 750]);
tiledlayout(3, 1, 'TileSpacing', 'compact');
ax1 = nexttile;
plot(t, x, 'b', 'LineWidth', 0.8); hold on;
plot(t_r, x(r_peaks), 'ro', 'MarkerSize', 6, 'LineWidth', 1.5);
grid on; axis tight; ylim(ylim + [-1 1]*0.15*diff(ylim));
ylabel('amplitude (a.u.)');
legend('filtered ECG', 'R-peaks (peak_det_likelihood)', 'Location', 'northoutside', 'Orientation', 'horizontal', 'Interpreter', 'none', 'Box', 'off');
title('(a) The filtered ECG (lead of ecg\_0001) and its R-peaks');
ax2 = nexttile([2 1]);
imagesc(t, lags, r); colormap(ax2, hot); hold on;
plot(t_r(1:end-1), rr, 'wo', 'MarkerSize', 8, 'LineWidth', 1.2);
plot(t_r(1:end-2), rr2, 'co', 'MarkerSize', 8, 'LineWidth', 1.2);
xlabel('time (s)'); ylabel('lag (s)');
cb = colorbar; cb.Label.String = 'sqrt(|r|) / 99.9th percentile (dimensionless)';
legend('RR(n)', 'RR(n) + RR(n+1)', 'Location', 'northeast', 'Orientation', 'horizontal', 'Color', [0.85 0.85 0.85]);
title('(b) Smoothed lagged products sqrt(|r(n, l)|) with the expected lags');
linkaxes([ax1 ax2], 'x');
sgtitle('The lag at which beats line up follows the RR interval');

% The two rows of bright spots are the products of each QRS peak with the next one and with the one
% after it; the lags printed above (0.77 to 0.85 s and 1.54 to 1.69 s) are where they sit.
%
%% A zoom on four beats
% The map between 2 and 5.5 s and for lags of 0.6 to 1.8 s, with the same circles, and with the
% lines of constant $n + \ell = t_k$ (dashed grey, slope -1) through the later R-peaks $t_k$: along
% such a line the delayed sample $x(n + \ell)$ stays on the QRS peak of beat $k$, and the products
% form the diagonal streaks of the map; the faint vertical lines at the R-peak times are the products
% with the QRS peak at $n$ itself.
%
% What to look for: each bright spot is where a vertical line (the QRS at $n$) crosses a diagonal
% streak (the QRS at $n + \ell$), exactly at the expected lag.
zoom_t = [2.0 5.5]; zoom_lag = [0.6 1.8];
figure('Position', [50 50 1400 550]);
imagesc(t, lags, r); colormap(hot); hold on;
for k = 1:numel(t_r)
    hd = plot([t_r(k) - zoom_lag(2), t_r(k) - zoom_lag(1)], [zoom_lag(2), zoom_lag(1)], '--', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.8);
end
h1 = plot(t_r(1:end-1), rr, 'wo', 'MarkerSize', 12, 'LineWidth', 1.5);
h2 = plot(t_r(1:end-2), rr2, 'co', 'MarkerSize', 12, 'LineWidth', 1.5);
xlim(zoom_t); ylim(zoom_lag);
xlabel('time (s)'); ylabel('lag (s)');
cb = colorbar; cb.Label.String = 'sqrt(|r|) / 99.9th percentile (dimensionless)';
legend([hd h1 h2], {'n + lag = an R-peak time', 'RR(n)', 'RR(n) + RR(n+1)'}, 'Location', 'southoutside', 'Orientation', 'horizontal', 'Box', 'off');
title('Zoom: the bright spots are where a beat meets the next beats, at lags RR(n) and RR(n) + RR(n+1)');

% The spots move up and down with the RR interval: a fixed-lag (time-domain) periodicity measure
% would line up only some of the beats, which is why PiCA pairs the samples by their cardiac phase
% instead (phase wrapping).
%
%% Part 2: outer product of an ECG and one of its segments
% The first 5 s of the record `ecg_0002` (fs = 1000 Hz, inferred for the legacy file as its sample
% record description states; amplitude units not documented, a.u.), filtered as in part 1, and the
% segment $y$ of samples 601 to 1500 (0.6 to 1.5 s), which contains one QRS complex (its QRS peak is
% about 0.45 s into the segment). The R-peaks are detected by `peak_det_likelihood` on the whole 20 s
% of the filtered record. The matrix $r(n, k) = x(n)\, y(k)$ (5000 x 900) is the segment $y$ multiplied
% by every sample $x(n)$, so it has rank one: it holds nothing beyond $x$ and $y$, and its pattern
% repeats at every beat because $x$ does.
% Part 2: outer product of an ECG and one of its segments
rec = load('ecg_0002.mat');
fs = rec.fs;
data = lp_filter_zero_phase(rec.data - lp_filter_zero_phase(rec.data, 5/fs), 50/fs);
x = data(1:5000);
y = data(601:1500);
r2 = x'*y;
r2_sub = r2(1:10:end, 1:10:end);
[~, ~, r_peaks2] = peak_det_likelihood(data, fs);
r_peaks2 = r_peaks2(r_peaks2 <= length(x));
[~, k_qrs] = min(y); % QRS peak of the segment (downward)
fprintf('R-peaks of the 5 s (s): %s ; QRS peak of the segment at %.3f s into it\n', ...
    mat2str(round((r_peaks2 - 1)/fs, 3)), (k_qrs - 1)/fs);

% (a) The 5 s of ECG with its R-peaks and the segment $y$ shaded. (b) The outer product, with the
% time of $x$ (s) horizontally and the time within the segment (s) vertically, in a diverging colour
% scale centred on zero (red positive, blue negative, in a.u.$^2$), clipped at a quarter of the
% largest value so that the weaker products (the P and T waves, the QRS of the segment against the
% whole of $x$) are visible; the QRS-QRS products saturate. The dotted line is the row of the
% segment's QRS peak. (c) A zoom on one beat of $x$ (0.9 to 1.25 s) and the QRS of the segment.
%
% What to look for: the largest positive values (dark red) are at the R-peaks of $x$ on the row of the
% segment's QRS peak: both deflections are negative, so their product is positive. Every column is the
% segment scaled by $x(n)$, and the whole pattern repeats at every beat.
t2 = (0 : length(x) - 1)/fs;
tk = (0 : length(y) - 1)/fs;
lim = 0.25*max(abs(r2(:))); % colour scale clipped at a quarter of the largest product
cmap = interp1([0 0.5 1], [0.02 0.19 0.38; 0.97 0.97 0.97; 0.40 0 0.05], linspace(0, 1, 256)); % blue-white-red
figure('Position', [50 50 1400 800]);
tiledlayout(3, 3, 'TileSpacing', 'compact');
nexttile([1 2]);
patch([600 1500 1500 600]/fs, [-1 -1 1 1]*0.2, [1 0.85 0.6], 'EdgeColor', 'none', 'FaceAlpha', 0.6); hold on;
plot(t2, x, 'b', 'LineWidth', 0.8);
plot((r_peaks2 - 1)/fs, x(r_peaks2), 'ro', 'MarkerSize', 6, 'LineWidth', 1.5);
grid on; xlim([t2(1) t2(end)]); ylim([min(x) max(x)] + [-1 1]*0.15*(max(x) - min(x)));
ylabel('amplitude (a.u.)');
legend('segment y (0.6-1.5 s)', 'filtered ECG x', 'R-peaks (peak_det_likelihood)', 'Location', 'northoutside', 'Orientation', 'horizontal', 'Interpreter', 'none', 'Box', 'off');
title('(a) 5 s of ecg\_0002, its R-peaks and the segment y');
axb = nexttile(4, [2 2]);
axc = nexttile(6, [2 1]);
for a = [axb axc]
    axes(a); %#ok<LAXES>
    imagesc(t2, tk, r2', [-lim lim]); colormap(gca, cmap); hold on;
    yline((k_qrs - 1)/fs, 'k:', 'LineWidth', 1);
    xlabel('time of x (s)'); ylabel('time within y (s)');
end
xlim([0.9 1.25]); ylim([0.35 0.55]);
title('(c) Zoom: one beat of x, the QRS of y');
cb = colorbar; cb.Label.String = 'x(n) y(k) (a.u.^2)';
axes(axb);
title('(b) Outer product x(n) y(k)');
legend('QRS peak of the segment', 'Location', 'northoutside', 'Box', 'off');
sgtitle('Outer product of an ECG with one of its beats: bright where the QRS peaks meet');

% The outer product is a template-matching picture without any averaging: its largest values mark
% the beats of $x$ that resemble the segment's QRS, at the R-peak times listed above. In (c), the
% cross of alternating signs is the QRS of $x$ (along the columns) times the QRS of $y$ (along the
% rows): the product of two waveforms, which is all a rank-one matrix can hold.
