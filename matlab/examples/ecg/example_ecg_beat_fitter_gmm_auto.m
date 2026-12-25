% example_ecg_beat_fitter_gmm_auto - Automatic Gaussian-kernel fits of the mean
%   ECG beat (phase domain): the segment-based kernel placement of
%   ecg_beat_fitter_gmm_auto_segments (best of six placements), the
%   'min error' search of ecg_beat_fitter_gmm_auto, its significant-point
%   rule (2026 update) compared with the legacy rule of ECGBeatFitterAuto,
%   and an ill-conditioned fit.
%
% Revision History:
%   2008: First release (testECGBeatFitterAuto0, which placed the kernels
%       inline and fitted them with nlinfit, and testECGBeatFitterAuto2)
%   2026: The two legacy scripts are one example (snake_case). The inline
%       placement of testECGBeatFitterAuto0 is ecg_beat_fitter_gmm_auto_segments
%       (legacy ECGBeatFitterAuto0); testECGBeatFitterAuto2 called
%       ECGBeatFitterAuto with the signature of ECGBeatFitterAuto0 (two
%       inputs) and failed, so it also uses ecg_beat_fitter_gmm_auto_segments;
%       the 'min error' search of ecg_beat_fitter_gmm_auto is shown on the same
%       beat. peak_det_likelihood, phase_calculator, phase_shifter and
%       avg_beat_calculator_phase_domain replace PeakDetection,
%       PhaseCalculation, PhaseShifting and MeanECGExtraction. Python twin:
%       python/examples/ecg/example_ecg_beat_fitter_gmm_auto.py
%   2026: Side-by-side fits with the legacy and the 2026 significant-point
%       rules of ecg_beat_fitter_gmm_auto (2026 update) on lead Vz, and an
%       ill-conditioned fit (two large opposite kernels) on lead V3.
%   2026: Renamed from test_ecg_beat_fitter_gmm_auto (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2008
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Automatic Gaussian-kernel fits of the mean ECG beat: segment-based placement and 'min error'
% `ecg_beat_fitter_gmm_auto` fits the Gaussian-kernel model (McSharry et al., 2003; Sameni et al.,
% 2007) to a mean ECG beat without user interaction. It can place the initial kernels by rules on the
% segments of the beat (`ecg_beat_fitter_gmm_auto_segments`), or search for the kernel positions that
% minimize the model error over candidate sets ('min error'). This example compares the automatic
% fits of two leads of a 15-lead ECG and the 'min error' search on one of them; it then compares the
% 'min error' fits started from the significant points of the 2026 rule (default) and of the legacy
% rule of ECGBeatFitterAuto (legacy = true), and shows a fit whose kernels are ill-conditioned.
%
% What to look for: the mean beats, the fitted models and their errors. The errors of both fitters are
% percentages of the energy of a *smoothed* copy of the beat (see `example_ecg_beat_fitter_gmm` and the
% helps), so a model can miss a few percent of a sharp R-peak and still report an error well below
% 1%. The legacy rule stores the first candidate twice when its single sample holds more than
% energyth of the beat energy (two identical initial kernels) and, after skipped peaks, can start a
% segment before the last kept peak (counting its energy again), so it can keep peaks that the 2026
% rule (each segment measured from the last kept point) does not.
%
% References: P. E. McSharry, G. D. Clifford, L. Tarassenko and L. A. Smith, "A dynamical model for
% generating synthetic electrocardiogram signals," IEEE Trans. Biomed. Eng., 50(3):289-294, 2003,
% doi:10.1109/TBME.2003.808805. R. Sameni, M. B. Shamsollahi, C. Jutten and G. D. Clifford, "A
% nonlinear Bayesian filtering framework for ECG denoising," IEEE Trans. Biomed. Eng.,
% 54(12):2172-2185, 2007, doi:10.1109/TBME.2007.897817.

clear
close all
clc

%% Mean beats and automatic fits
% Leads V1 and I (MATLAB channels 7 and 1) of a 15-lead ECG (sample record ecg_0011, 1 kHz, in mV),
% first 15 s, baseline removed; R-peaks by `peak_det_likelihood`; mean beats over 500 phase bins.
% Each beat is fitted by `ecg_beat_fitter_gmm_auto_segments` (best of six kernel placement rules),
% and lead I also by the 'min error' search of `ecg_beat_fitter_gmm_auto` (target 5% error, 10
% divisions, 2 random trials).
rec = load('ecg_0011.mat');
fs = rec.fs;
names = upper(strsplit(rec.channel_names, ',')); % lead names
names = regexprep(names, '^A', 'a');
bins = 500; % number of phase bins
channels = [7, 1]; % V1, I
models = cell(1, 2);
for c = 1 : 2
    [ECGmean, meanphase] = mean_beat(rec, channels(c), bins);
    [params, model, error_pct, approach] = ecg_beat_fitter_gmm_auto_segments(ECGmean, meanphase);
    models{c} = struct('mean', ECGmean, 'phase', meanphase, 'model', model, 'error', error_pct, ...
        'approach', approach, 'L', numel(params)/3);
end
model_ch7 = models{1}.model;
error_ch7 = models{1}.error;
model_ch1 = models{2}.model;
error_ch1 = models{2}.error;

% the 'min error' search on channel 1 (lead I)
[params2, model2, error2, indexes2, method2] = ecg_beat_fitter_gmm_auto(models{2}.mean, models{2}.phase, 'min error', 5, 10, 2);
for c = 1 : 2
    fprintf('lead %s: segments rule %d, %d kernels, error %.2f %%\n', names{channels(c)}, models{c}.approach, models{c}.L, models{c}.error);
end
fprintf('lead I, ''min error'': %d kernels, error %.2f %% (candidate set %d)\n', numel(params2)/3, error2, method2);

%%
% What to look for: in both leads the models lie on the mean beats except at the sharpest extrema
% (the S wave of V1, the R-peak of I), where the smoothed beat that is fitted is lower than the mean
% beat; the 'min error' search reaches a similar fit of lead I with fewer kernels.
figure('Position', [50 50 1000 700]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
for c = 1 : 2
    ax(c) = nexttile; %#ok<SAGROW>
    plot(models{c}.phase, models{c}.mean, 'k', 'linewidth', 2);
    hold on;
    plot(models{c}.phase, models{c}.model, 'r');
    lg = {'mean beat', sprintf('segments: rule %d, %d kernels, %.2f %%', models{c}.approach, models{c}.L, models{c}.error)};
    if c == 2
        plot(models{c}.phase, model2, 'g--');
        lg{end + 1} = sprintf('min error: %d kernels, %.2f %%', numel(params2)/3, error2); %#ok<SAGROW>
    end
    legend(lg, 'Location', 'northwest', 'FontSize', 9);
    yl = ylim; ylim([yl(1), yl(2) + 0.35*diff(yl)]); % room for the legend
    grid on
    ylabel('amplitude (mV)');
    title(sprintf('(%s) Lead %s', char('a' + c - 1), names{channels(c)}));
end
xlabel('cardiac phase (rad)');
linkaxes(ax, 'x');
title(tl, 'Automatic Gaussian-kernel fits of two mean beats (errors: % of the smoothed beat energy)');

%% Significant points: the 2026 rule and the legacy rule
% The significant peaks of each rule are the first candidate set of the search: with stopth = inf the
% search stops there (method 0) and returns them as the initial kernel positions. The 'min error'
% search (target 1% error, 10 divisions, 2 random trials) is then run with each rule from the same
% random state (rng(1)), so the two fits differ only by the rule. Lead Vz (MATLAB channel 15) is the
% lead of this record on which the two rules keep different peaks, with the R-peaks of
% `peak_det_likelihood` (on the other leads they keep the same ones and give the same fit).
compare_channel = 15; % Vz
[ECGmean, meanphase] = mean_beat(rec, compare_channel, bins);
for legacy = [true, false]
    [~, ~, ~, sig_points] = ecg_beat_fitter_gmm_auto(ECGmean, meanphase, 'min error', inf, 10, 2, [], [], false, legacy);
    rng(1);
    [p, model, er, idx, method] = ecg_beat_fitter_gmm_auto(ECGmean, meanphase, 'min error', 1, 10, 2, [], [], false, legacy);
    cmp(legacy + 1) = struct('sig_points', sig_points, 'params', p, 'model', model, 'error', er, 'method', method); %#ok<SAGROW>
end
error_legacy_ch15 = cmp(2).error;
error_new_ch15 = cmp(1).error;
rule_names = {'2026 rule', 'legacy rule'};
for r = 1 : 2
    fprintf('lead Vz, %s: %d significant points, %d kernels, error %.3f %%\n', rule_names{r}, ...
        numel(cmp(r).sig_points), numel(cmp(r).params)/3, cmp(r).error);
end

%% Side-by-side fits of lead Vz
% Each panel: the mean beat referred to its initial isoelectric level (the fitted signal is its
% smoothed version), the significant points of the rule (circles; a duplicate would be marked by a
% square), the fitted sum of Gaussians and its kernels (dotted).
%
% What to look for: the legacy rule keeps one more point on the PR segment, before the QRS complex,
% which gives one more kernel and the smaller error here; the 2026 rule fits the same beat with one
% kernel less. In the legacy fit the two QRS kernels overshoot the waves (about 0.7 and -0.75 mV for
% waves of about 0.55 and -0.5 mV) and partly cancel each other, a milder case of the ill-conditioned
% fit shown next. Neither rule is better on every lead.
N = numel(ECGmean);
beat = ECGmean - median(ECGmean(1 : ceil(N/10)));
figure('Position', [50 50 1400 550]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
for r = 1 : 2 % 2026 rule on the left, legacy on the right
    ax(r) = nexttile;
    s = cmp(r);
    h = draw_fit(beat, meanphase, s, sprintf('(%s) Lead Vz, %s: error %.3f %%, %d kernels (method %d)', ...
        char('a' + r - 1), rule_names{r}, s.error, numel(s.params)/3, s.method));
    if r == 1
        legend(h, {'mean beat', 'sum of Gaussians', 'kernels', 'significant points'}, 'Location', 'southwest');
    end
end
linkaxes(ax, 'y');
if error_legacy_ch15 < error_new_ch15, winner = 'legacy'; else, winner = '2026'; end
title(tl, sprintf('Lead Vz: the two significant-point rules (the %s rule gives the smaller error here)', winner));

%% Ill-conditioned kernels
% Lead V3 (MATLAB channel 9), 'min error' search with the 2026 rule (both rules keep the same points
% on this lead). The fit reaches a small error, but two of its kernels are wide (widths above 0.5
% rad), nearly opposite in amplitude (larger than the R wave) and almost at the same center: their
% sum (thick green) is a small wave, the difference of two large ones. Such a pair is
% ill-conditioned: many combinations of the two amplitudes give nearly the same sum, so their values
% are not physiological and can change with small changes of the beat or of the linear-algebra
% library, while the sum (and the model) stays the same.
%
% What to look for: the two large opposite kernels (dash-dotted), centered on the QRS complex and
% spanning most of the beat, and their small sum (about 0.2 mV, in the ST-T segment).
ill_channel = 9; % V3
[ECGmean9, meanphase9] = mean_beat(rec, ill_channel, bins);
rng(1);
[p9, model9, er9, idx9, method9] = ecg_beat_fitter_gmm_auto(ECGmean9, meanphase9, 'min error', 1, 10, 2);
[~, ~, ~, sig9] = ecg_beat_fitter_gmm_auto(ECGmean9, meanphase9, 'min error', inf, 10, 2);
L9 = numel(p9)/3;
area = abs(p9(1 : L9)).*p9(L9 + 1 : 2*L9); % |amplitude| x width of each kernel
[~, order] = sort(area);
pair = sort(order(end - 1 : end)); % the two kernels of largest |amplitude| x width
pair_sum = ecg_gen_from_phase(p9([pair, L9 + pair, 2*L9 + pair]), meanphase9);
fprintf('lead V3: %d kernels, error %.3f %%\n', L9, er9);
for k = pair
    fprintf('  kernel %d: alpha %6.2f mV, b %.2f rad, theta %5.2f rad\n', k, p9(k), p9(L9 + k), p9(2*L9 + k));
end
fprintf('  largest |sum| of the pair: %.2f mV\n', max(abs(pair_sum)));

N9 = numel(ECGmean9);
beat9 = ECGmean9 - median(ECGmean9(1 : ceil(N9/10)));
figure('Position', [50 50 1000 600]);
h = draw_fit(beat9, meanphase9, struct('sig_points', sig9, 'params', p9, 'model', model9), ...
    sprintf('Lead V3: error %.3f %%, %d kernels (method %d)', er9, L9, method9));
colors = get(groot, 'defaultAxesColorOrder');
lg = {'mean beat', 'sum of Gaussians', 'kernels', 'significant points'};
cc = [2, 5];
for j = 1 : 2
    k = pair(j);
    h(end + 1) = plot(meanphase9, ecg_gen_from_phase(p9([k, L9 + k, 2*L9 + k]), meanphase9), '-.', ...
        'Color', colors(cc(j), :), 'LineWidth', 2); %#ok<SAGROW>
    lg{end + 1} = sprintf('kernel %d: alpha %.2f mV, b %.2f rad', k, p9(k), p9(L9 + k)); %#ok<SAGROW>
end
h(end + 1) = plot(meanphase9, pair_sum, 'g', 'LineWidth', 3);
lg{end + 1} = 'sum of the two';
legend(h, lg, 'Location', 'southwest', 'FontSize', 9);
sgtitle('Two large opposite kernels cancel each other: an ill-conditioned fit');

%%
% A smaller number of kernels, or bounds on the kernel widths, avoids such pairs; the interactive
% fitter (`ecg_beat_fitter_gmm_gui`) lets the user remove one of them and refit.

function [ecg_mean, mphase] = mean_beat(rec, ch, bins)
% Mean beat (mV) and its phase (rad) of channel ch over the first 15 s: baseline removed (0.7 Hz
% zero-phase lowpass subtracted), R-peaks of peak_det_likelihood, bins phase bins.
fs = rec.fs;
data = rec.data(ch, 1 : round(15*fs));
x = data - lp_filter_zero_phase(data, 0.7/fs); % baseline wander removal
[~, ~, r] = peak_det_likelihood(x, fs); % consensus R-peaks
peaks = zeros(size(x));
peaks(r) = 1;
pphase = phase_shifter(phase_calculator(peaks), 0);
[ecg_mean, ~, mphase] = avg_beat_calculator_phase_domain(x, pphase, bins, 1);
end

function h = draw_fit(beat, phase, s, ttl)
% Mean beat, sum of Gaussians, its kernels and the significant points of one fit.
h = plot(phase, beat, 'k', 'linewidth', 1.5);
hold on;
h(2) = plot(phase, s.model, 'r', 'linewidth', 1.5);
L = numel(s.params)/3;
for k = 1 : L
    hk = plot(phase, ecg_gen_from_phase(s.params([k, L + k, 2*L + k]), phase), 'b:');
    if k == 1, h(3) = hk; end
end
sp = s.sig_points;
h(4) = plot(phase(sp), beat(sp), 'go', 'linewidth', 2, 'markersize', 7);
dup = sp([false, diff(sp) == 0]);
plot(phase(dup), beat(dup), 'ms', 'linewidth', 2, 'markersize', 12);
grid on
title(ttl, 'FontSize', 10);
xlabel('cardiac phase (rad)');
ylabel('amplitude (mV)');
end
