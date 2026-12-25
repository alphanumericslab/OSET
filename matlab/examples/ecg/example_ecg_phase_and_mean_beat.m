% example_ecg_phase_and_mean_beat - ECG phase from the R-peaks (and the
%   phase-wrapped ECG), phase shifting, and the mean beat in the phase
%   domain.
%
% Revision History:
%   2006: First release (testPhaseCalculation, testPhaseShifting and
%       testMeanECGExtraction)
%   2026: The three legacy scripts are one example (snake_case);
%       peak_det_local_search, phase_calculator, phase_shifter and
%       avg_beat_calculator_phase_domain replace PeakDetection,
%       PhaseCalculation, PhaseShifting and MeanECGExtraction. The time
%       plots are wider and show a 5 s window (two panels: the ECG and its
%       R-peaks, the phases); part 2 shows the baseline-removed ECG at its
%       own fs; titles, captions, units and legends for every figure.
%       Python twin:
%       python/examples/ecg/example_ecg_phase_and_mean_beat.py
%   2026: Renamed from test_ecg_phase_and_mean_beat (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2006
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% ECG phase from the R-peaks (phase-wrapped ECG), phase shifting and the phase-domain mean beat
% The cardiac phase is a key concept of OSET (Sameni et al., 2008): between two consecutive R-peaks,
% the phase increases linearly from $-\pi$ to $\pi$, with the R-peak at 0 (`phase_calculator`). It
% maps every sample to a position in the cardiac cycle, independently of the heart rate, so that beats
% of different lengths can be compared and averaged in the phase domain
% (`avg_beat_calculator_phase_domain`), and synchronous samples of different beats can be found.
%
% What to look for: in part 1, the ECG wrapped around a cylinder by its phase (each beat makes one
% turn); in part 2, the effect of a phase shift (`phase_shifter`), which moves the phase origin (e.g.
% to start the cycle before the P wave); in part 3, the mean beat and its standard deviation in the
% phase domain. The time plots show a 5 s window of the records (about six beats), so that each beat
% and each turn of the phase can be seen; the phase is computed on the whole record.

clear
close all
clc

%% Data
% Sample record ecg_0011 (PTB, 15 leads, 1 kHz, in mV) for parts 1 and 3, and the single-lead sample
% record ecg_0001 (1 kHz; amplitude unit not documented, a.u.) for part 2. `f` is the approximate heart
% rate (Hz) given to the R-peak detector, and `window` the 5 s window shown in the time plots (about six
% beats: the whole 60 s record would squeeze about 70 beats into the width of a figure).
f = 1; % approximate R-peak frequency (Hz)
rec = load('ecg_0011.mat');
fs = rec.fs;
window = [10 15]; % time window of the time plots (s)

%% Part 1: the ECG phase
% Lead vz (lead 15) of the 15-lead ECG, baseline removed (zero-phase lowpass at 0.7 Hz subtracted). (a)
% The ECG and its R-peaks; (b) its phase $\phi$ in $[-\pi, \pi)$ (zero at the R-peaks) and the same
% phase in $[0, 2\pi)$ ($\phi_{positive}$), with the R-peaks as dotted lines; (c) the ECG plotted versus
% the phase in 3-D, on the unit circle $(\cos\phi, \sin\phi)$: the whole 60 s record.
%
% What to look for: in (b) the phase increases linearly between consecutive R-peaks and wraps from
% $\pi$ to $-\pi$ half-way between them, whatever the length of the beat; in (c) every beat makes one
% turn of the cylinder and the beats are superimposed, with the R-peaks at $\phi = 0$ (the point
% $(1, 0)$).
data = rec.data(15, :);
t = (0:length(data)-1)/fs;
x = data - lp_filter_zero_phase(data, .7/fs); % baseline wander removal
peaks1 = peak_det_local_search(x, f/fs);
[phase1, phasepos1] = phase_calculator(peaks1);
I = find(peaks1);
w = t >= window(1) & t <= window(2);
Iw = I(t(I) >= window(1) & t(I) <= window(2));
figure('Position', [50 50 1400 700]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile; hold on
h1 = plot(t(w), x(w), 'b');
h2 = plot(t(Iw), x(Iw), 'ro', 'MarkerFaceColor', 'r');
ylabel('amplitude (mV)');
title('(a) The ECG and its R-peaks', 'FontWeight', 'normal');
legend([h1 h2], 'ECG (lead vz)', 'R-peaks', 'Location', 'northeast', 'NumColumns', 3);
ax2 = nexttile; hold on
h1 = plot(t(w), phasepos1(w), 'c--');
h2 = plot(t(w), phase1(w), 'g', 'LineWidth', 2);
h3 = xline(t(Iw), 'r:', 'LineWidth', 1);
ylabel('phase (rad)');
xlabel('time (s)');
title('(b) The ECG phase', 'FontWeight', 'normal');
legend([h1 h2 h3(1)], '\phi_{positive} in [0, 2\pi)', '\phi in [-\pi, \pi)', 'R-peaks', 'Location', 'northeast', 'NumColumns', 3);
for a = [ax1 ax2]
    grid(a, 'on'); box(a, 'on');
    axis(a, 'tight');
    yl = ylim(a); ylim(a, yl + [-0.2 0.2]*diff(yl));
end
linkaxes([ax1 ax2], 'x');
title(tl, sprintf('ECG phase from the R-peaks (ecg_0011, lead vz, %d-%d s)', window), 'Interpreter', 'none');
[X, Y, Z] = pol2cart(phase1, 1, x);
figure('Position', [50 50 800 700]);
plot3(X, Y, Z, 'LineWidth', 0.5);
grid on
title('(c) The phase-wrapped ECG (ecg_0011, lead vz, whole record)', 'Interpreter', 'none');
xlabel('cos\phi'); ylabel('sin\phi'); zlabel('amplitude (mV)');
legend('ECG (lead vz), 60 s', 'Location', 'northwest');
view(-37.5, 30);

%% Part 2: phase shifting
% A shift of $-\pi/5$ of the phase of the single-lead ECG ecg_0001, baseline removed as above. (a) The
% ECG and its R-peaks; (b) the phase and the shifted phase.
%
% What to look for: the shifted phase is the phase delayed by $\pi/5$ (a tenth of a cycle): its zero
% crossings come a tenth of a beat after the R-peaks, and its wraps from $\pi$ to $-\pi$ move
% likewise; the shift moves the origin of the cycle, not the R-peaks.
rec2 = load('ecg_0001.mat');
fs2 = rec2.fs;
data = rec2.data;
t = (0:length(data)-1)/fs2;
x2 = data - lp_filter_zero_phase(data, .7/fs2); % baseline wander removal
peaks2 = peak_det_local_search(x2, f/fs2);
phase2 = phase_calculator(peaks2);
pphase2 = phase_shifter(phase2, -pi/5);
I2 = find(peaks2);
w = t >= window(1) & t <= window(2);
Iw = I2(t(I2) >= window(1) & t(I2) <= window(2));
figure('Position', [50 50 1400 700]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
ax1 = nexttile; hold on
h1 = plot(t(w), x2(w), 'b');
h2 = plot(t(Iw), x2(Iw), 'ro', 'MarkerFaceColor', 'r');
ylabel('amplitude (a.u.)');
title('(a) The ECG and its R-peaks', 'FontWeight', 'normal');
legend([h1 h2], 'ECG', 'R-peaks', 'Location', 'northeast', 'NumColumns', 3);
ax2 = nexttile; hold on
h1 = plot(t(w), phase2(w), 'c--');
h2 = plot(t(w), pphase2(w), 'g');
h3 = xline(t(Iw), 'r:', 'LineWidth', 1);
ylabel('phase (rad)');
xlabel('time (s)');
title('(b) The phase and the shifted phase', 'FontWeight', 'normal');
legend([h1 h2 h3(1)], 'phase', 'phase shifted by -\pi/5', 'R-peaks', 'Location', 'northeast', 'NumColumns', 3);
for a = [ax1 ax2]
    grid(a, 'on'); box(a, 'on');
    axis(a, 'tight');
    yl = ylim(a); ylim(a, yl + [-0.2 0.2]*diff(yl));
end
linkaxes([ax1 ax2], 'x');
title(tl, sprintf('Phase shifting (ecg_0001, %d-%d s)', window), 'Interpreter', 'none');

%% Part 3: the mean beat in the phase domain
% Lead aVL (lead 5) of ecg_0011, the first 15 s, baseline removed; 500 phase bins (`bins` = fs/2, a
% bin of 2π/500 rad, about 2 ms at 60 beats per minute). The mean beat (red) with a band of plus or minus
% half the standard deviation of the beats in each bin (blue, the legacy display), versus the phase.
%
% What to look for: the P wave before $\phi = 0$, the QRS complex at $\phi = 0$ and the T wave after
% it; the band is widest where the beats differ most (the QRS, where a small jitter of the R-peaks
% gives a large amplitude difference, and the T wave).
data = rec.data(5, 1:15000);
x = data - lp_filter_zero_phase(data, .7/fs);
peaks3 = peak_det_local_search(x, f/fs);
phase3 = phase_calculator(peaks3);
pphase3 = phase_shifter(phase3, 0);
bins = fs/2; % number of phase bins
[ECGmean, ECGsd, meanphase] = avg_beat_calculator_phase_domain(x, pphase3, bins, 1);
figure('Position', [50 50 1400 500]);
h1 = fill([meanphase, fliplr(meanphase)], [ECGmean - ECGsd/2, fliplr(ECGmean + ECGsd/2)], 'b', ...
    'FaceAlpha', 0.3, 'EdgeColor', 'none');
hold on;
h2 = plot(meanphase, ECGmean, 'r');
legend([h1 h2], 'mean \pm SD/2', 'mean beat', 'Location', 'northwest');
xlabel('phase (rad)');
ylabel('amplitude (mV)');
xlim([-pi pi]);
grid on; box on
title('The mean beat in the phase domain (ecg_0011, lead aVL, first 15 s, 500 phase bins)', 'Interpreter', 'none');
