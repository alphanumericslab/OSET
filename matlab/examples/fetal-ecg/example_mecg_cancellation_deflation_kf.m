% example_mecg_cancellation_deflation_kf - Maternal ECG cancellation by
%   deflation (periodic component analysis and extended Kalman smoothing of
%   the most periodic component), fetal components (PiCA and JADE) and
%   their mean beats, and fetal ECG extraction by a second deflation.
%
%   Reference: Sameni, Jutten and Shamsollahi, "A deflation procedure for
%   subspace decomposition," IEEE Trans. Signal Processing 58(4), 2010.
%
% Revision History:
%   2008: First release (testAveragefECGbyDeflationAndKF,
%       testfECGExtractionDeflationAndKF1, testfECGExtractionDeflationAndKF2
%       and testICAPiCAAfterMECGCancellation)
%   2018: Modified
%   2026: The four legacy scripts are one example (snake_case). Their
%       deflation loop is deflation_pica_den_kf; its Gaussian kernels start at
%       the prominent extrema of the mean beat and are fitted without
%       interaction (the legacy scripts opened the interactive beat fitter at
%       every iteration), with 2 maternal and 1 fetal iterations (the further
%       components were too weak for an automatic fit: degenerate kernels,
%       and a rank-deficient covariance in Python);
%       jade_r, pica, peak_det_local_search,
%       phase_calculator, avg_beat_calculator_phase_domain and
%       plot_multichannel_data replace jadeR, PiCA, PeakDetection,
%       PhaseCalculation, MeanECGExtraction and PlotECG. Python twin:
%       python/examples/fetal-ecg/example_mecg_cancellation_deflation_kf.py
%   2026: Tutorial: maternal R-peaks by peak_det_likelihood on thoracic
%       channel 8, fetal R-peaks by peak_det_likelihood, figures per
%       iteration, a convergence measure and fetal-synchronous power shares.
%   2026: Renamed from test_mecg_cancellation_deflation_kf (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2008
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Overview
% **The problem.** On the abdomen of a pregnant woman, the fetal ECG is mixed with a maternal ECG
% that is ten or more times larger, on every channel and with overlapping spectra, so neither
% filtering nor a single projection separates them cleanly.
%
% **Deflation** (Sameni, Jutten and Shamsollahi, 2010) removes the maternal ECG one dimension at a
% time. The maternal ECG of a multichannel recording spans a few dimensions (about three for a dipole
% heart model), and each iteration of `deflation_pica_den_kf` removes one of them:
%
% 1. *Find* the most maternal component: periodic component analysis (PiCA; Sameni, Jutten and
%    Shamsollahi, 2008) with the maternal R-peaks gives the linear combination of the channels that
%    is most periodic at the maternal rhythm.
% 2. *Estimate* the maternal ECG in that component only: an extended Kalman smoother (EKS) of the
%    Gaussian-kernel ECG model (Sameni et al., 2007), whose state is driven by the maternal cardiac
%    phase, tracks the maternal beats of the component.
% 3. *Remove* it: the estimate is subtracted from the component and the data are projected back to
%    the channels.
%
% Unlike discarding the component (as a plain subspace projection would), step 3 keeps the fetal ECG
% and the noise of the component, which the maternal beat model does not follow. The next iteration
% then finds the next most maternal component of what remains. After the maternal cancellation, the
% fetal ECG is analyzed with JADE and PiCA (with the fetal R-peaks), and extracted by a second
% deflation on the fetal R-peaks.
%
% **What to look for.** On an abdominal channel, the maternal QRS complexes shrink with each
% iteration while the fetal beats stay, including a fetal beat hidden under a maternal QRS. The
% convergence figure measures what remains of the maternal ECG on each channel: the RMS of its
% maternal-synchronous average beat, relative to its value before the cancellation (about 0.1 to 0.5
% after two iterations, printed below). Two iterations remove most, but not all, of the maternal ECG:
% a maternal residual remains, largest on channel 4. A third iteration removes a little more. Both
% decompositions of the cancelled data concentrate the fetal beat in two components: PiCA, which
% ranks the components by their periodicity with the fetal R-peaks, puts them among its first, whereas in JADE
% they have to be found by inspection.
%
% References:
%
% - R. Sameni, C. Jutten and M. B. Shamsollahi, "A deflation procedure for subspace decomposition,"
%   IEEE Transactions on Signal Processing 58(4): 2363-2374, 2010, doi:10.1109/TSP.2009.2037353.
% - R. Sameni, C. Jutten and M. B. Shamsollahi, "Multichannel electrocardiogram decomposition using
%   periodic component analysis," IEEE Transactions on Biomedical Engineering 55(8): 1935-1940, 2008,
%   doi:10.1109/TBME.2008.919714.
% - R. Sameni, M. B. Shamsollahi, C. Jutten and G. D. Clifford, "A nonlinear Bayesian filtering
%   framework for ECG denoising," IEEE Transactions on Biomedical Engineering 54(12): 2172-2185, 2007,
%   doi:10.1109/TBME.2007.897817.

clear
close all
clc

%% Data and maternal R-peaks
% The 8 channels of the DaISy recording (channels 1-5 abdominal, 6-8 thoracic; 250 Hz; the
% amplitude units are not documented). The maternal R-peaks drive both PiCA and the EKS phase, so
% they are detected where the maternal ECG dominates: on the thoracic channel 8, after baseline
% wander removal (zero-phase lowpass at 0.7 Hz subtracted), with `peak_det_likelihood` and these
% settings: `filter_type` 'WAVELET' (the QRS-band wavelet details, its filter for raw ECG) and
% `PEAK_SIGN` 'AUTO' (the R-peak polarity is taken from the data). On an abdominal channel the same
% detector also takes a fetal beat for a maternal one. The beat models of the deflation start their
% Gaussian kernels at the prominent extrema of the mean beat (non-interactive fit).
rec = load('fetal_ecg_0001.mat');
data = rec.data;
fs = rec.fs;
nch = size(data, 1);
time = (0 : size(data, 2) - 1) / fs;
fitter = struct('init_phases', 'extrema'); % kernels at the prominent extrema of the mean beats
mref = data(8, :) - lp_filter_zero_phase(data(8, :), 0.7/fs);
[~, ~, mind] = peak_det_likelihood(mref, fs, struct('filter_type', 'WAVELET', 'PEAK_SIGN', 'AUTO')); % consensus R-peaks
mpeaks = zeros(1, size(data, 2));
mpeaks(mind) = 1; % impulse train at the maternal R-peaks
mphase = phase_calculator(mpeaks);
fprintf('%d maternal R-peaks, median RR %.0f ms\n', length(mind), 1000 * median(diff(mind)) / fs);
zoom = time <= 4; % the excerpt of the figures (s)
ab = 1; % abdominal channel 1, the channel of the figures
blue = [0.12 0.47 0.71]; green = [0.17 0.63 0.17]; red = [0.84 0.15 0.16];
tab = [0.12 0.47 0.71; 1.00 0.50 0.05; 0.17 0.63 0.17; 0.84 0.15 0.16; 0.58 0.40 0.74; ...
    0.55 0.34 0.29; 0.89 0.47 0.76; 0.50 0.50 0.50]; % eight distinct colours, one per channel or component

%% The abdominal mixture
% **Figure: the abdominal mixture with the maternal R-peaks, 0 to 4 s.** The large deflections are
% the maternal QRS complexes (marked); the small regular ones between them are the fetal beats.
x0 = data(ab, :) - lp_filter_zero_phase(data(ab, :), 0.7/fs); % baseline removed for display
zm = mind(time(mind) <= 4);
figure('Position', [100 100 1400 400]);
plot(time(zoom), x0(zoom), 'k', 'LineWidth', 0.8); hold on;
plot(time(zm), x0(zm), 'rv', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
xlabel('time (s)'); ylabel('amplitude (units not documented)');
title('Abdominal mixture: maternal ECG (large) and fetal ECG (small)');
legend('abdominal channel 1', 'maternal R-peaks (channel 8)', 'Location', 'northeastoutside'); grid on;

%% Maternal ECG cancellation, iteration by iteration
% One, two and three deflation iterations on the maternal R-peaks (the example keeps two, `data2`,
% for the rest). The mean beat has `fs` phase bins (one per sample at 60 beats per minute, finer
% than the 250 Hz sampling at the maternal rate); the baseline below 0.7 Hz is removed before the
% deflation and added back after it; the EKS windows are 0.5 s (innovation monitoring) and 3 s
% (observation covariance adaptation, inactive here: no adaptation rate is given).
outs = {data};
crit = [];
for itr = 1 : 3
    [out, crit] = deflation_pica_den_kf(data, itr, mpeaks, fs, 0.7, fs, fitter, 0.5, 3);
    outs{end + 1} = out; %#ok<SAGROW>
end
data2 = outs{3};
fprintf('Periodicity criterion of the component removed at each iteration: %s\n', mat2str(round(crit(:)', 3)));

%% Iterations on one channel
% **Figure: abdominal channel 1 after 0 to 3 iterations, on the same amplitude scale.** Each
% iteration removes part of the maternal QRS complexes; the fetal beats keep their amplitude.
figure('Position', [100 100 1400 1000]);
ttl = {'mixture (before the cancellation)', 'after 1 iteration', 'after 2 iterations', 'after 3 iterations'};
ax = gobjects(1, 4);
for k = 1 : 4
    ax(k) = subplot(4, 1, k); hold on;
    y = outs{k}(ab, :) - lp_filter_zero_phase(outs{k}(ab, :), 0.7/fs);
    if k == 1, c = 'k'; else, c = blue; end
    plot(time(zoom), y(zoom), 'Color', c, 'LineWidth', 0.8);
    for r = zm, xline(time(r), ':', 'Color', 'r'); end
    title(ttl{k}); ylabel('amplitude (a.u.)'); grid on; box on;
end
linkaxes(ax);
xlabel('time (s); dotted lines: maternal R-peaks');

%% Convergence
% What remains of the maternal ECG on each channel: the RMS of its maternal-synchronous average beat
% (`avg_beat_calculator_phase_domain` with the maternal phase and 100 phase bins, fewer than the
% about 185 samples of a maternal beat, so that no bin is empty), relative to the mixture.
%
% **Figure: the maternal residual of each channel after 0 to 3 iterations.** Most of the maternal
% ECG goes in the first two iterations; the third removes little more, and some maternal residual
% remains, most on channel 4.
rel = zeros(4, nch);
for k = 1 : 4
    rel(k, :) = maternal_rms(outs{k}, mphase);
end
rel = rel ./ rel(1, :);
for k = 2 : 4
    fprintf('After %d iteration(s), maternal average-beat RMS relative to the mixture: %s\n', k - 1, mat2str(round(rel(k, :), 2)));
end
figure('Position', [100 100 1400 500]); hold on;
for c = 1 : nch
    if c <= 5, st = 'o-'; typ = 'abdominal'; else, st = 's--'; typ = 'thoracic'; end
    plot(0 : 3, rel(:, c), st, 'Color', tab(c, :), 'DisplayName', sprintf('channel %d (%s)', c, typ));
end
xticks(0 : 3); ylim([0 1.05]);
xlabel('deflation iterations'); ylabel('maternal average-beat RMS (relative to the mixture)');
title('Convergence of the maternal ECG cancellation');
legend('Location', 'northeastoutside'); grid on; box on;

%% All channels before and after
% **Figure: all channels before and after two iterations, 0 to 4 s.** The maternal ECG is removed on
% the abdominal channels, where the fetal beats appear; on the thoracic channels 6 to 8, which carry
% little fetal ECG, a small maternal residual and noise remain.
figure('Position', [100 100 1400 1800]);
for c = 1 : nch
    subplot(nch, 1, c); hold on;
    b = data(c, :) - lp_filter_zero_phase(data(c, :), 0.7/fs);
    a = data2(c, :) - lp_filter_zero_phase(data2(c, :), 0.7/fs);
    plot(time(zoom), b(zoom), 'Color', 0.7 * [1 1 1], 'LineWidth', 0.8);
    plot(time(zoom), a(zoom), 'Color', blue, 'LineWidth', 0.8);
    ylabel(sprintf('ch %d', c)); grid on; box on;
    if c == 1
        legend('mixture', 'after 2 iterations', 'Location', 'northeastoutside');
        title('All channels before and after the maternal ECG cancellation (amplitudes in a.u.)');
    end
    if c < nch, set(gca, 'XTickLabel', []); end
    xlim([0 4]); axs(c) = gca; %#ok<SAGROW>
end
xlabel('time (s)');
same_width(axs);

%% Fetal R-peaks on the residual
% The fetal R-peaks are detected on channel 1 after the cancellation (baseline removed, zero-phase
% lowpass at 1.5 Hz subtracted), with `peak_det_likelihood`: `min_peak_distance` 0.15 s (fetal RR
% intervals stay above 0.3 s, so two fetal beats cannot fall in one window; the default, 0.2 s, is
% set for adult heart rates) and the settings of the maternal detection.
%
% **Figure: the fetal R-peaks on the cancelled abdominal channel, 0 to 4 s.** The maternal QRS
% complexes (dotted lines) are gone and every fetal beat is detected.
fref = data2(ab, :) - lp_filter_zero_phase(data2(ab, :), 1.5/fs);
[~, ~, find_] = peak_det_likelihood(fref, fs, struct('filter_type', 'WAVELET', 'PEAK_SIGN', 'AUTO', ...
    'min_peak_distance', 0.15));
fpeaks = zeros(1, size(data, 2));
fpeaks(find_) = 1;
fphase = phase_calculator(fpeaks);
fprintf('%d fetal R-peaks, median RR %.0f ms\n', length(find_), 1000 * median(diff(find_)) / fs);
zf = find_(time(find_) <= 4);
figure('Position', [100 100 1400 400]); hold on;
plot(time(zoom), fref(zoom), 'Color', blue, 'LineWidth', 0.8);
plot(time(zf), fref(zf), '^', 'Color', green, 'MarkerFaceColor', green, 'MarkerSize', 8);
for r = zm, xline(time(r), ':', 'Color', 'r', 'HandleVisibility', 'off'); end
xlabel('time (s); dotted lines: maternal R-peaks'); ylabel('amplitude (units not documented)');
title('Fetal ECG on the abdominal channel after the maternal ECG cancellation');
legend('channel 1 after the cancellation', 'fetal R-peaks', 'Location', 'northeastoutside'); grid on; box on;

%% A fetal beat under a maternal QRS
% **Figure: the maternal beat whose QRS overlaps a fetal beat, before and after.** In the mixture
% (grey) the fetal QRS (green line) sits on the onset of the maternal QRS (red line); after the
% cancellation (blue) the maternal QRS is gone, apart from a small residual, and the fetal beat keeps
% its amplitude: the maternal beat model removed the maternal waveform, not the fetal one.
pairs = [];
for f = find_(:)'
    for mm = mind(:)'
        if abs(f - mm) < 0.04 * fs, pairs(end + 1, :) = [f, mm]; end %#ok<AGROW> % fetal R-peaks within 40 ms of a maternal one
    end
end
f_ov = pairs(1, 1); m_ov = pairs(1, 2);
fprintf('Fetal R-peak at %.3f s, %.0f ms from the maternal R-peak\n', time(f_ov), 1000 * (f_ov - m_ov) / fs);
w = m_ov - floor(0.25 * fs) : m_ov + floor(0.25 * fs);
figure('Position', [100 100 1400 450]); hold on;
plot(time(w), x0(w), 'Color', 0.6 * [1 1 1], 'LineWidth', 1.5);
plot(time(w), fref(w), 'Color', blue, 'LineWidth', 1.5);
xline(time(m_ov), ':', 'Color', 'r');
xline(time(f_ov), '--', 'Color', green);
xlim(time(w([1 end])));
xlabel('time (s)'); ylabel('amplitude (units not documented)');
title('A fetal beat hidden under a maternal QRS survives the cancellation');
legend('mixture', 'after 2 iterations', 'maternal R-peak', 'fetal R-peak', 'Location', 'northeastoutside'); grid on; box on;

%% Fetal components and their mean beats
% JADE and PiCA (on the fetal R-peaks) of the cancelled data, and the fetal-synchronous mean beat of
% each component (fs/2 phase bins). The share of the component power that is fetal-synchronous (the
% power of its mean fetal beat over its power) tells which components carry the fetal ECG.
s1 = jade_r(data2) * data2;
s2 = pica(data2, fpeaks);
bins = fs/2;
fECGmean1 = zeros(nch, bins);
fECGmean2 = zeros(nch, bins);
for i = 1 : nch
    fECGmean1(i, :) = avg_beat_calculator_phase_domain(s1(i, :), fphase, bins, 1);
    fECGmean2(i, :) = avg_beat_calculator_phase_domain(s2(i, :), fphase, bins, 1);
end
share1 = mean(fECGmean1.^2, 2)' ./ var(s1, 1, 2)';
share2 = mean(fECGmean2.^2, 2)' ./ var(s2, 1, 2)';
fprintf('Fetal-synchronous power share, JADE components: %s\n', mat2str(round(share1, 2)));
fprintf('Fetal-synchronous power share, PiCA components: %s\n', mat2str(round(share2, 2)));

%% Mean fetal beats
% **Figure: the mean fetal beat of each component, JADE (left) and PiCA (right).** In both, two
% components carry a clear fetal beat (the largest shares printed above); PiCA ranks them among its
% first three.
ph = linspace(-pi, pi, bins + 1); ph = ph(1 : end - 1);
figure('Position', [100 100 1400 500]);
means = {fECGmean1, fECGmean2}; names = {'JADE', 'PiCA'};
for k = 1 : 2
    ax(k) = subplot(1, 2, k); hold on;
    mk = means{k};
    set(gca, 'ColorOrder', tab, 'NextPlot', 'add');
    plot(ph, mk' / max(abs(mk(:))), 'LineWidth', 2);
    xlim([-pi pi]);
    xlabel('fetal cardiac phase (rad; 0 at the fetal R-peak)');
    title(sprintf('Mean fetal beats of the %s components', names{k})); grid on; box on;
end
linkaxes(ax(1 : 2), 'y');
ylabel(ax(1), 'normalized amplitude');
legend(ax(2), arrayfun(@(i) sprintf('component %d', i), 1 : nch, 'UniformOutput', false), 'Location', 'northeastoutside');
same_width(ax(1 : 2));

%% Fetal ECG extraction
% One deflation iteration on the fetal R-peaks estimates the fetal ECG subspace, with the same
% settings as the maternal iterations.
%
% **Figure: the cancelled data and the extracted fetal ECG on the abdominal channels, 0 to 4 s.**
% The second deflation keeps the fetal beats and removes most of the noise between them.
fetal_ecg = data2 - deflation_pica_den_kf(data2, 1, fpeaks, fs, 0.7, fs, fitter, 0.5, 3);
figure('Position', [100 100 1400 1150]);
for c = 1 : 5
    subplot(5, 1, c); hold on;
    a = data2(c, :) - lp_filter_zero_phase(data2(c, :), 0.7/fs);
    plot(time(zoom), a(zoom), 'Color', 0.6 * [1 1 1], 'LineWidth', 0.8);
    plot(time(zoom), fetal_ecg(c, zoom), 'Color', red, 'LineWidth', 1);
    ylabel(sprintf('ch %d', c)); grid on; box on;
    if c == 1
        legend('after the maternal cancellation', 'fetal ECG (second deflation)', 'Location', 'northeastoutside');
        title('Fetal ECG extracted by a second deflation (amplitudes in a.u.)');
    end
    if c < 5, set(gca, 'XTickLabel', []); end
    xlim([0 4]); axf(c) = gca; %#ok<SAGROW>
end
xlabel('time (s)');
same_width(axf);

%% Things to try
% Maternal R-peaks of an abdominal channel instead of the thoracic one (the detector then takes a
% fetal beat for a maternal one), a different number of phase bins, or an observation covariance
% adaptation rate (`gamma`, with the 3 s window above).

function r = maternal_rms(x, mphase)
% RMS of the maternal-synchronous average beat of each channel.
r = zeros(1, size(x, 1));
for c = 1 : size(x, 1)
    r(c) = sqrt(mean(avg_beat_calculator_phase_domain(x(c, :), mphase, 100, 1).^2));
end
end

function same_width(axs)
% Keeps the legend inside the figure and gives all the axes the same width,
% ending left of the legend.
lg = findobj(ancestor(axs(1), 'figure'), 'Type', 'Legend');
pos = vertcat(axs.Position);
w = min(pos(:, 3));
if ~isempty(lg)
    lg(1).Position(1) = min(lg(1).Position(1), 0.995 - lg(1).Position(3));
    w = min(w, lg(1).Position(1) - 0.01 - max(pos(:, 1)));
end
for k = 1 : numel(axs)
    axs(k).Position(3) = w;
end
end
