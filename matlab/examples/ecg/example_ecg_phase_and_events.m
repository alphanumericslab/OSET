% example_ecg_phase_and_events - Cardiac phase and beat events: in-phase
%   samples, phase kernels, average beats, beat stacking, cancellation and SNR.
%
% Revision History:
%   2026: First release. Python twin:
%       python/examples/ecg/example_ecg_phase_and_events.py
%
% Reza Sameni, 2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Cardiac phase and beat events: in-phase samples, phase kernels, average beats, beat stacking, cancellation and SNR
% Once the R-peaks of an ECG are known, every sample can be given a cardiac phase (from -pi to pi,
% 0 at the R-peaks; `phase_calculator`), and the beats can be handled as repeated events. This
% example goes through the OSET tools built on these two ideas:
%
% * `synchronous_phase_samples` and `find_in_phase_samples`: pairs of samples (T0, T1) at the same
%   cardiac phase in consecutive beats, the basis of the periodic component analysis (PiCA);
% * `phase2kernel`: a soft assignment of the samples to phase bins (a circular Gaussian kernel),
%   from which a phase-domain average beat is a weighted mean;
% * `avg_beat_calculator`: the mean and standard deviation of the beats around the R-peaks (time
%   domain), and `ecg_mean_phase_beat`: the mean beat in the phase domain as a feature vector;
% * `event_stacker`, `event_canceller` and `event_snr`: the beats stacked as the rows of a matrix,
%   a beat template subtracted at every R-peak, and the SNR of each beat against the template.
%
% What to look for: the in-phase samples are one RR interval apart, and the ECG is strongly
% correlated with itself one beat later; the time- and phase-domain average beats have the same
% P, QRS and T waves, but the phase kernel lowers the narrow R-wave by about a quarter (a wider kernel
% lowers it more); cancelling the template leaves a small residual, mostly beat-to-beat baseline steps,
% and the beat SNRs are high on this clean record. Try another lead, or a record with a variable heart
% rate (the phase-domain tools follow it).
%
% Reference: R. Sameni, C. Jutten and M. B. Shamsollahi, "Multichannel electrocardiogram decomposition
% using periodic component analysis," IEEE Trans. Biomed. Eng., 55(8):1935-1940, 2008,
% doi:10.1109/TBME.2008.919714 (the cardiac phase and the in-phase samples of PiCA).

clear
close all
clc
% matplotlib's default colour cycle (tab10): the figures have the same colours as in the Python twin
line_colors = [0.122 0.467 0.706; 1.000 0.498 0.055; 0.173 0.627 0.173; 0.839 0.153 0.157; 0.580 0.404 0.741;
    0.549 0.337 0.294; 0.890 0.467 0.761; 0.498 0.498 0.498; 0.737 0.741 0.133; 0.090 0.745 0.812];

%% Data, R-peaks and cardiac phase
% 10 s of lead II of record ecg_0011 (PTB, 1000 Hz, mV), baseline removed by a zero-phase lowpass
% at 0.7 Hz (below the heart rate). The R-peaks are detected by `peak_det_likelihood` (default
% parameters) as an impulse train; their sample indexes are 1-based in MATLAB and 0-based in Python.
rec = load('ecg_0011.mat');
fs = rec.fs;
duration = 10.0; % s: about ten beats, quick to run
data = rec.data(2, 1 : round(duration*fs));
x = data - lp_filter_zero_phase(data, 0.7/fs); % 0.7 Hz: below the heart rate
t = (0 : length(x) - 1)/fs;
peaks = peak_det_likelihood(x, fs);
r = find(peaks); % R-peak sample indexes
rr = diff(r); % samples
phase = phase_calculator(peaks);
fprintf('%d R-peaks at samples %s; median RR %.0f ms\n', length(r), mat2str(r), median(rr)/fs*1000);

%% Samples of equal phase in consecutive beats
% `synchronous_phase_samples(peaks)` (R-peaks-only mode) pairs each sample with the sample at the same
% position in the next beat; `find_in_phase_samples(peaks, phase)` searches, for every sample, the
% sample of the same phase within the next beat (between the shortest and the longest RR interval
% later). The correlation of x[T0] with x[T1] measures how periodic the ECG is: it is the beat-lagged
% covariance used by PiCA.
%
% The figure: (top) three samples of the second beat, on its P wave (170 ms before the R-peak), its
% R-peak and its T wave (290 ms after), joined to their in-phase samples of the next beat; (middle)
% the cardiac phase, a sawtooth from -pi to pi that restarts at every R-peak; (bottom) the lag
% T1 - T0 of every sample: it follows the RR intervals, between the shortest and the longest.
[T0s, T1s] = synchronous_phase_samples(peaks);
[T0, T1] = find_in_phase_samples(peaks, phase);
lag = T1 - T0;
fprintf('synchronous_phase_samples: %d pairs, lags %d to %d samples\n', length(T0s), min(T1s - T0s), max(T1s - T0s));
fprintf('find_in_phase_samples    : %d pairs, lags %d to %d samples (RR %d to %d samples)\n', ...
    length(T0), min(lag), max(lag), min(rr), max(rr));
c = corrcoef(x(T0), x(T1));
fprintf('correlation of x(T0) and x(T1): %.4f\n', c(1, 2));
examples = r(2) + round([-0.17, 0.0, 0.29]*fs); % P wave, R-peak, T wave of beat 2
figure('Position', [50 50 1400 800]);
colororder(gcf, line_colors);
ax1 = subplot(3, 1, 1);
plot(t, x, 'k', 'LineWidth', 0.8); hold on;
plot(t(r), x(r), 'ro');
labels = {'ECG', 'R-peaks'};
colors = lines(3);
for k = 1 : numel(examples)
    n0 = examples(k); n1 = T1(n0);
    plot([t(n0), t(n1)], [x(n0), x(n1)], 'o--', 'Color', colors(k, :), 'LineWidth', 1);
    labels{end+1} = sprintf('T0 = %.3f s -> T1 = %.3f s', t(n0), t(n1)); %#ok<SAGROW>
end
title('find_in_phase_samples: each sample and the sample of the same phase in the next beat', 'Interpreter', 'none');
ylabel('mV'); legend(labels, 'Location', 'northeastoutside', 'FontSize', 8); grid on;
ax2 = subplot(3, 1, 2);
plot(t, phase, 'b'); grid on;
title('phase_calculator: the cardiac phase, 0 at the R-peaks', 'Interpreter', 'none'); ylabel('phase (rad)');
ax3 = subplot(3, 1, 3);
plot(t(T0), lag/fs*1000); grid on;
title('The lag T1 - T0 follows the RR intervals'); ylabel('T1 - T0 (ms)'); xlabel('time of T0 (s)');
linkaxes([ax1 ax2 ax3], 'x'); xlim([0 4]);

%% Phase kernels and the phase-domain average beat
% `phase2kernel` gives, for every sample, the weights of 100 phase bins over [-pi, pi) (bins of
% 2 pi / 100 = 0.063 rad, 10 ms at a 1 s RR interval) as a circular Gaussian of 0.05 rad standard
% deviation (about one bin, a light smoothing, which still lowers the narrow R-wave). The
% kernel-weighted mean of the samples of each bin is the phase-domain average beat.
num_bins = 100; % phase bins over [-pi, pi)
sigma = 0.05; % rad: about one bin
K = phase2kernel(phase, num_bins, sigma);
avg_phase_beat = (K*x(:))./sum(K, 2);
bin_phase = -pi + 2*pi*(0 : num_bins - 1)'/num_bins;
[pk, ipk] = max(avg_phase_beat);
fprintf('phase2kernel: %d bins x %d samples; average beat peak %.3f mV at phase %.3f rad\n', ...
    size(K, 1), size(K, 2), pk, bin_phase(ipk));

%% Average beats in the time and phase domains
% `avg_beat_calculator` averages the windows of 400 ms on each side of the R-peaks (half window
% 400 samples, less than half the shortest RR interval) after removing the mean of each window
% ('mean': the local baseline); its second output is the beat-to-beat standard deviation.
% `ecg_mean_phase_beat` returns the phase-domain mean beat in microvolts on 100 phase bins, as a
% feature vector (with its baseline aligned to zero, flag 1).
%
% What to look for in the figure: (left) the three mean beats on one time axis, the phase bins converted to ms
% with the median RR interval (one turn of 2 pi = one median RR), and the beat-to-beat standard deviation of the
% time-domain beat as a band (narrow: the beats of this record are very similar). The P, QRS and T waves are at
% the same places, but both phase-domain beats have a lower R wave (printed: 1.11 and 1.42 mV against 1.49 mV in
% time). (Right) why: the phase-kernel beat for a range of kernel widths, on the QRS complex; each bin averages
% the samples within about one kernel width of its phase (0.05 rad is 8 ms at this RR), so the narrow R wave is
% smoothed, the more so the wider the kernel.
wlen = round(0.4*fs); % samples: 400 ms on each side of the R-peaks
[mean_beat, sd_beat] = avg_beat_calculator(x, peaks, wlen, 'mean');
[feat, info] = ecg_mean_phase_beat(1000*x, peaks, num_bins, 1); % mV -> uV
fprintf('avg_beat_calculator: %d samples, peak %.3f mV, median beat-to-beat SD %.4f mV\n', ...
    length(mean_beat), max(mean_beat), median(sd_beat));
fprintf('ecg_mean_phase_beat: %d bins, peak %.1f uV\n', numel(feat), max(feat, [], 'omitnan'));
rr_med_ms = median(rr)/fs*1000; % ms: one turn of the phase
to_ms = rr_med_ms/(2*pi); % ms per rad
tb = ((0 : length(mean_beat) - 1) - wlen)/fs*1000; % ms from the R-peak
sigmas = [0.01 0.02 0.05 0.1 0.2]; % rad: kernel widths of the sweep
sweep = zeros(num_bins, numel(sigmas));
for i = 1 : numel(sigmas)
    Ks = phase2kernel(phase, num_bins, sigmas(i));
    sweep(:, i) = (Ks*x(:))./sum(Ks, 2);
    fprintf('phase kernel sigma %4.2f rad (%4.1f ms): R-wave peak %.3f mV\n', sigmas(i), sigmas(i)*to_ms, max(sweep(:, i)));
end
figure('Position', [50 50 1400 450]);
colororder(gcf, line_colors);
subplot(1, 2, 1);
fill([tb, fliplr(tb)], [mean_beat(:)' + sd_beat(:)', fliplr(mean_beat(:)' - sd_beat(:)')], [0.7 0.7 0.7], ...
    'EdgeColor', 'none', 'FaceAlpha', 0.6); hold on;
plot(tb, mean_beat, 'k', 'LineWidth', 1.5);
plot(bin_phase*to_ms, avg_phase_beat, 'o-', 'Color', line_colors(1, :), 'MarkerSize', 3);
plot(bin_phase*to_ms, feat(:)/1000, 's-', 'Color', line_colors(2, :), 'MarkerSize', 3);
xlim([-400 400]); grid on;
title('Time and phase mean beats: the phase-domain R waves are lower');
xlabel('time from the R-peak (ms; phase bins x median RR / 2 pi)'); ylabel('lead II (mV)');
legend('time domain +/- SD', 'avg\_beat\_calculator (time)', 'phase2kernel mean (phase)', ...
    'ecg\_mean\_phase\_beat / 1000 (phase)', 'Location', 'northwest', 'FontSize', 8);
subplot(1, 2, 2);
plot(tb, mean_beat, 'k', 'LineWidth', 2); hold on;
cols = parula(numel(sigmas) + 1);
labels = {'time domain'};
for i = 1 : numel(sigmas)
    plot(bin_phase*to_ms, sweep(:, i), 'o-', 'Color', cols(i, :), 'MarkerSize', 3);
    labels{end+1} = sprintf('sigma = %g rad (%.0f ms)', sigmas(i), sigmas(i)*to_ms); %#ok<SAGROW>
end
xlim([-100 100]); grid on;
title('A wider phase kernel lowers and widens the R wave');
xlabel('time from the R-peak (ms)'); ylabel('lead II (mV)');
legend(labels, 'Location', 'northeastoutside', 'FontSize', 8);

%%
% Caption: with the narrowest kernels the phase-domain R wave approaches the time-domain one, but the bins
% (2 pi / 100, 10 ms) then hold few samples each; the kernel width trades the smoothing of narrow waves against
% the noise of the average.

%% Beat stacking, template cancellation and beat SNR
% `event_stacker` puts the 801-sample windows (400 ms on each side) of the inner R-peaks (the first
% and last beats may be cut by the ends of the excerpt) as the rows of a matrix; their sample-wise
% median is a beat template. `event_canceller` subtracts the template at every R-peak: the residual
% holds what differs from beat to beat (noise, beat-to-beat variability). `event_snr` gives the SNR
% of each beat against the median and mean templates (in dB).
%
% What to look for in the first figure: (left) the stacked beats and their median template; (right) the SNR of
% each beat, lowest for the beats that differ most from the template.
width = 2*wlen + 1; % samples: odd window centred on the R-peak
inner = r(2 : end - 1);
[stacked, n_nonzero] = event_stacker(x, inner, width);
template = median(stacked, 1);
residual = event_canceller(x, template, inner);
[snr_median, snr_mean] = event_snr(x, inner, width);
seg = inner(1) - wlen : inner(end) + wlen;
fprintf('event_stacker: %d beats x %d samples\n', size(stacked, 1), size(stacked, 2));
fprintf('event_canceller: RMS %.4f mV before, %.4f mV after\n', sqrt(mean(x(seg).^2)), sqrt(mean(residual(seg).^2)));
fprintf('event_snr (median template): %.1f to %.1f dB, median %.1f dB\n', min(snr_median), max(snr_median), median(snr_median));
tw = ((0 : width - 1) - wlen)/fs*1000;
figure('Position', [50 50 1400 400]);
colororder(gcf, line_colors);
subplot(1, 2, 1);
plot(tw, stacked', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.5); hold on;
plot(tw, template, 'r', 'LineWidth', 1.5); grid on;
title(sprintf('event_stacker: %d beats (gray) and their median (red)', size(stacked, 1)), 'Interpreter', 'none');
xlabel('time from the R-peak (ms)'); ylabel('lead II (mV)');
subplot(1, 2, 2);
bar(1 : length(snr_median), snr_median); grid on;
title('event_snr: SNR of each beat against the median template', 'Interpreter', 'none');
xlabel('inner beat'); ylabel('SNR (dB)');

%%
% What to look for in the second figure: (top) the ECG and the residual after cancellation over the inner beats;
% (bottom) a zoom on two beats. The residual is small; most of it is a level that changes from beat to beat: the
% template is subtracted window by window, so a baseline that differs between beats leaves a flat offset in each
% 801-sample window, with steps at the window ends. Short spikes remain at the QRS complexes whose shape or timing
% differs slightly from the template (here the last two inner beats).
zoom = [(r(end - 2) - 1)/fs - 0.5, (r(end - 1) - 1)/fs + 0.5]; % s: the last two inner beats
figure('Position', [50 50 1400 600]);
for i = 1 : 2
    subplot(2, 1, i);
    for n = inner
        patch(t([n - wlen, n + wlen, n + wlen, n - wlen]), [-2 -2 2 2], line_colors(1, :), 'FaceAlpha', 0.06, ...
            'EdgeColor', 'none', 'HandleVisibility', 'off'); hold on;
    end
    plot(t, x, 'Color', [0.6 0.6 0.6], 'LineWidth', 0.8);
    plot(t, residual, 'Color', line_colors(4, :), 'LineWidth', 1);
    xlabel('time (s)'); ylabel('lead II (mV)'); grid on;
end
subplot(2, 1, 1);
xlim([t(seg(1)) t(seg(end))]); ylim([min(x(seg)) max(x(seg))] + [-0.1 0.1]);
title('event_canceller: the median beat subtracted at every inner R-peak (shaded: the 801-sample windows)', 'Interpreter', 'none');
legend('ECG', 'residual after event_canceller', 'Location', 'northeastoutside', 'Interpreter', 'none', 'FontSize', 8);
subplot(2, 1, 2);
xlim(zoom); ylim([-0.25 0.25]);
title('Zoom on two beats (amplitude zoomed too): baseline steps at the window ends, QRS spikes');
