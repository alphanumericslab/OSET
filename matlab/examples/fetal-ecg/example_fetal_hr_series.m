% example_fetal_hr_series - Fetal heart rate series from three R-peak detectors,
%   and the repair of the rate series by a conditional median filter.
%
% Revision History:
%   2006: First release (testFetalHRSeries)
%   2026: Renamed (snake_case); peak_det_matched_filter and
%       peak_det_local_search replace PeakDetection3 and PeakDetection.
%       Python twin: python/examples/fetal-ecg/example_fetal_hr_series.py
%   2026: peak_det_likelihood added for comparison; FHR outliers repaired by
%       hr_smoother_conditional.
%   2026: Renamed from test_fetal_hr_series (the test_ prefix is reserved for the unit tests).
%
% Reza Sameni, 2006-2026
% The Open-Source Electrophysiological Toolbox
% https://github.com/alphanumericslab/OSET

%% Fetal heart rate series from three R-peak detectors, and the repair of the rate series by a conditional median filter.
% The fetal heart rate (FHR) is the most widely used clinical information of the fetal ECG. It is
% obtained from the fetal R-peaks, which are harder to detect than adult R-peaks (low amplitude, high
% heart rate around 2-2.5 Hz, residual maternal ECG and artefacts). This example compares three R-peak
% detectors on a fetal ECG extracted from an abdominal recording:
%
% * a matched filter (`peak_det_matched_filter`) with a template cut from the signal itself;
% * a local peak search (`peak_det_local_search`) at the expected fetal heart rate;
% * the probabilistic detector `peak_det_likelihood`, which needs no template and no heart rate.
%
% A missed beat halves the heart rate of one RR interval and an extra beat splits one interval into
% two fast ones, so detection errors appear as outliers of the FHR series. A conditional median filter
% (`hr_smoother_conditional`) then replaces the outliers by the local median of the series.
%
% What to look for: the beats on which the detectors disagree (circled on the zooms); the three FHR
% series and the table of their outliers outside the physiological range; and the repaired series. On
% this signal the two detectors with a fetal heart rate prior (matched filter and local search) find
% nearly every beat, while `peak_det_likelihood` misses a few low-amplitude beats (its candidate level
% is set from the whole record, so a beat much smaller than the typical one falls below it). The
% conditional median filter repairs these outliers in the rate series; it does not recover the
% missing R-peak times, so analyses that need the beats themselves (beat averaging, morphology) need
% a better detection, not a smoother series.

clear
close all
clc

%% Helpers
% `quantile_lin` is the linear-interpolation quantile (that of NumPy's default), written out so that
% the interquartile range is computed identically in Python and MATLAB; `unmatched` lists the beats of
% one detector with no beat of another within a tolerance.

%% Data
% A fetal ECG extracted from abdominal channel 1 of an abdominal recording (62.5 s at 1600 Hz; the
% units are not documented); it is bandpass filtered between 50 and 150 Hz to enhance the QRS
% complexes.
rec = load('fetal_ecg_0007.mat');
fecg = rec.data;
fs = rec.fs;
N = length(fecg);
t = (0:N-1)/fs;
fecg2 = fecg - lp_filter_zero_phase(fecg, 50/fs);
fecg2 = lp_filter_zero_phase(fecg2, 150/fs);

%% R-peak detection
% - Matched filter: the template `h` is one fetal QRS complex (samples 110 to 150), the expected
%   heart rate 2.5 Hz (150 beats per minute, a typical fetal rate), and 0.001 the threshold of the
%   legacy example.
% - Local search: the expected heart rate 2 Hz (120 beats per minute, the lower end of the normal
%   fetal range, so that the search window covers one beat), positive peaks.
% - `peak_det_likelihood`: `filter_type` 'WAVELET' (the QRS-band wavelet details, its filter for raw
%   ECG), `min_peak_distance` 0.15 s (fetal RR intervals stay above 0.3 s, so two fetal beats
%   cannot fall in one window; the default, 0.2 s, is set for adult heart rates) and `PEAK_SIGN`
%   'AUTO' (the polarity is taken from the data). The detector warns that the record is long (its
%   candidate level is set once for the whole record; `peak_det_likelihood_long_recs` sets it segment
%   by segment); the whole record is processed at once here, as by the two other detectors.
h = fecg2(110:150);
peaks1 = peak_det_matched_filter(fecg2, fs, h, .001, 2.5);
peaks2 = peak_det_local_search(fecg2, 2/fs, 1);
[~, ~, I3] = peak_det_likelihood(fecg2, fs, struct('filter_type', 'WAVELET', 'min_peak_distance', 0.15, ...
    'PEAK_SIGN', 'AUTO'));
I1 = find(peaks1);
I2 = find(peaks2);
names = {'matched filter', 'local search', 'peak_det_likelihood'};
beats = {I1(:)', I2(:)', I3(:)'};

%% Where the detectors disagree
% A beat of one detector is an extra beat when neither other detector has a beat within 50 ms (a
% fetal QRS complex lasts about 50 ms), and a beat that both other detectors find is missed when this
% detector has none within 50 ms.
%
% **Figure: the R-peaks of the three detectors on two excerpts, with the disagreements circled.**
% Top: near 40 s, the local search takes a spike 0.14 s after a beat that the two other detectors
% mark. Bottom: near 55 s, `peak_det_likelihood` misses low-amplitude beats that the detectors with a
% rate prior find.
tol = round(0.05 * fs); % 50 ms
extra = cell(1, 3);
missed = cell(1, 3);
fmt = @(v) ['[' strjoin(arrayfun(@(x) sprintf('%.2f', x), v, 'UniformOutput', false), ' ') ']'];
for k = 1 : 3
    j = setdiff(1 : 3, k);
    extra{k} = unmatched(beats{k}, [beats{j(1)}, beats{j(2)}], tol);
    agreed = setdiff(beats{j(1)}, unmatched(beats{j(1)}, beats{j(2)}, tol)); % beats of both other detectors
    missed{k} = unmatched(agreed, beats{k}, tol);
    fprintf('%s: %d beats; extra beats at %s s; missed beats at %s s\n', names{k}, length(beats{k}), ...
        fmt(t(extra{k})), fmt(t(missed{k})));
end
mk = {'o', 's', 'x'};
cl = [0.12 0.47 0.71; 0.17 0.63 0.17; 0.84 0.15 0.16];
mag = [0.75 0 0.75];
win = [39.5 41.8; 53.8 56.5];
figure('Position', [100 100 1400 700]);
for p = 1 : 2
    a = win(p, 1); b = win(p, 2);
    subplot(2, 1, p); hold on;
    z = t >= a & t <= b;
    hh = plot(t(z), fecg2(z), 'k', 'LineWidth', 0.7);
    for k = 1 : 3
        off = 1.5 * k; % vertical offset of the markers of detector k
        Iz = beats{k}(t(beats{k}) >= a & t(beats{k}) <= b);
        hh(k + 1) = plot(t(Iz), fecg2(Iz) + off, mk{k}, 'Color', cl(k, :), 'MarkerSize', 8, 'LineWidth', 1.5);
        bad = [extra{k}, missed{k}];
        bad = bad(t(bad) >= a & t(bad) <= b);
        plot(t(bad), fecg2(bad) + off, 'o', 'Color', mag, 'MarkerSize', 20, 'LineWidth', 2);
    end
    hh(5) = plot(NaN, NaN, 'o', 'Color', mag, 'MarkerSize', 20, 'LineWidth', 2); % legend entry
    xlim([a b]); xlabel('time (s)'); ylabel('amplitude (units not documented)');
    title(sprintf('R-peaks of the three detectors, %g to %g s (markers offset upward by detector)', a, b));
    legend(hh, [{'fetal ECG (50-150 Hz)'}, strrep(names, '_', '\_'), {'extra or missed beat'}], ...
        'Location', 'eastoutside'); grid on; box on;
end

%% Fetal heart rate series
% The heart rate of each RR interval (beats per minute), at the time of the R-peak that ends it. The
% physiological fetal range `hr_range` is an input: 100 to 200 beats per minute, wider than the
% normal baseline (110 to 160) so that only detection errors, not fetal bradycardia or tachycardia,
% fall outside it.
%
% **Figure: the FHR series of the three detectors.** The series agree except at a few beats: the
% missed beats of `peak_det_likelihood` drop its series to about 68 beats per minute (half the rate),
% and the spike taken by the local search near 40 s gives one fast and one slow interval, both still
% inside the range.
hr_range = [100.0, 200.0]; % beats per minute
hr = cellfun(@(I) 60 * fs ./ diff(I), beats, 'UniformOutput', false);
figure('Position', [100 100 1400 800]);
for k = 1 : 3
    subplot(3, 1, k); hold on;
    v = hr{k}; tk = t(beats{k}(2:end));
    patch([0 t(end) t(end) 0], hr_range([1 1 2 2]), 0.92 * [1 1 1], 'EdgeColor', 'none');
    plot(tk, v, '.-', 'Color', cl(k, :));
    out = v < hr_range(1) | v > hr_range(2);
    plot([tk(out), NaN], [v(out), NaN], 'o', 'Color', mag, 'MarkerSize', 10); % NaN: a legend entry if none
    ylim([60 210]); xlim([0 t(end)]);
    ylabel('FHR (beats/min)'); grid on; box on;
    legend('physiological range', strrep(names{k}, '_', '\_'), 'outside the range', 'Location', 'eastoutside');
    if k == 1, title('Fetal heart rate series'); end
end
xlabel('time (s)');

%% Repair of the rate series by a conditional median filter
% `hr_smoother_conditional` compares each sample of the series with the median of the samples within
% `wlen` beats on each side, and replaces it by that median when it deviates by `FilterHR` or more
% (`mode` 'normal'). Here `FilterHR` = 20 beats per minute (well above the beat-to-beat changes of
% this series, a few beats per minute, and well below the jump of a missed or extra beat, tens of
% beats per minute) and `wlen` = 5 beats (11 samples, about 4.5 s: wide enough for the median to
% ignore isolated outliers, short enough to follow slow FHR changes). It is the legacy HRSmoother2;
% the legacy conditional_median_filter is outlier_filter_median in v5, the same test followed by a
% lowpass filter.
%
% The table gives, for each detector, the number of beats, the number of RR intervals outside
% `hr_range` before and after the repair, the median and the interquartile range (IQR) of the raw
% FHR (beats per minute), and the number of repaired samples.
FilterHR = 20.0;
wlen = 5;
hr_fixed = cellfun(@(v) hr_smoother_conditional(v, FilterHR, wlen, 'normal'), hr, 'UniformOutput', false);
fprintf('%-20s %5s %10s %9s %5s %8s %16s\n', 'detector', 'beats', 'RR outside', 'median HR', 'IQR', 'repaired', ...
    'RR outside after');
for k = 1 : 3
    v = hr{k}; w = hr_fixed{k}(:)';
    out = sum(v < hr_range(1) | v > hr_range(2));
    out2 = sum(w < hr_range(1) | w > hr_range(2));
    iqr_ = quantile_lin(v, 0.75) - quantile_lin(v, 0.25);
    fprintf('%-20s %5d %10d %9.1f %5.1f %8d %16d\n', names{k}, length(beats{k}), out, median(v), iqr_, ...
        sum(w ~= v), out2);
end

%% The repaired series
% **Figure: the FHR series of `peak_det_likelihood` before and after the conditional median filter,
% with the repaired samples marked.** Each half-rate sample of a missed beat is replaced by the local
% median, and the series returns to the fetal rhythm; the beat itself is still missing from the R-peak
% list.
k = 3;
tk = t(beats{k}(2:end));
figure('Position', [100 100 1400 450]); hold on;
patch([0 t(end) t(end) 0], hr_range([1 1 2 2]), 0.92 * [1 1 1], 'EdgeColor', 'none');
plot(tk, hr{k}, '.-', 'Color', 0.5 * [1 1 1]);
plot(tk, hr_fixed{k}, '-', 'Color', cl(3, :), 'LineWidth', 2);
rep = hr_fixed{k}(:)' ~= hr{k};
plot(tk(rep), hr_fixed{k}(rep), 'o', 'Color', mag, 'MarkerFaceColor', mag, 'MarkerSize', 8);
xlim([0 t(end)]);
xlabel('time (s)'); ylabel('FHR (beats/min)');
title('FHR of peak\_det\_likelihood, repaired by the conditional median filter');
legend('physiological range', 'raw FHR', 'after hr\_smoother\_conditional', 'repaired samples', ...
    'Location', 'eastoutside'); grid on; box on;

function q = quantile_lin(v, p)
% Quantile p (0 to 1) of v by linear interpolation between the sorted samples.
s = sort(v(:));
h = (length(s) - 1) * p;
lo = floor(h);
if lo + 1 >= length(s)
    q = s(lo + 1);
else
    q = s(lo + 1) + (h - lo) * (s(lo + 2) - s(lo + 1));
end
end

function u = unmatched(a, b, tol)
% Samples of a with no sample of b within tol samples.
u = a(arrayfun(@(p) min(abs(b - p)) > tol, a));
end
