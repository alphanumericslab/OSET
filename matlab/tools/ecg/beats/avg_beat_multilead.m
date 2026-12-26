function [avg, n_beats] = avg_beat_multilead(x, peaks, pre, post, opts)
% avg_beat_multilead - Median (or mean) beat of every lead on one common time axis, aligned on the R-peaks.
%
%   All leads are cut at the same samples (R-peak minus pre to R-peak plus
%   post), so sample k of the average beat is the same instant in every lead,
%   as required for the global (all-lead) wave boundaries of the 12-lead ECG.
%   The beats are stacked as beats x leads x samples and averaged over the
%   beats at every sample, lead by lead. Beats whose window leaves the record
%   contribute only their samples inside it (NaN outside; the median or mean
%   ignores them), and NaN or infinite values of the signal are left out per
%   lead and per sample. The default is the median beat, the representative complex of the
%   diagnostic programs (GE 12SL: "A median is better than an average"), which
%   is insensitive to a few ectopic or noisy beats. Each beat keeps its level
%   as recorded (no per-beat offset): amplitudes are later measured against
%   the reference level (e.g. the PR or QRS-onset level) of the beat itself.
%   Unlike avg_beat_calculator (single channel, mean of an impulse-train
%   window, optional offset), this function is multilead and offers the
%   median, two robust weighted averages and the best recorded beat.
%
% Syntax:
%   [avg, n_beats] = avg_beat_multilead(x, peaks, pre, post)
%   [avg, n_beats] = avg_beat_multilead(..., Name=Value)
%
% Inputs:
%   x: ECG, channels x samples (a vector of either orientation is one
%       channel), any unit; the average has the same unit.
%   peaks: 1-based alignment samples (R-peaks) of the beats to average.
%   pre, post: Samples before and after the alignment sample (integers); the
%       beat has pre + post + 1 samples and its alignment sample is index
%       pre + 1.
%   Name-Value options:
%   method: 'median' (default), 'mean', 'robust_median', 'robust_mean' or
%       'best_beat'.
%       'robust_median' / 'robust_mean': the robust weighted average of
%       Leski, lead by lead (robust_weighted_average: each beat weighted by
%       the inverse of its residual variance about the median / the mean
%       beat, so outlying beats are down-weighted).
%       'best_beat': one recorded beat, the beat closest to the median beat
%       (least squared deviation summed over all leads, so all leads come
%       from the same beat), which carries no averaging artifacts. Among
%       beats equally close (within a relative 1e-9; always the case with
%       exactly two whole beats, whose median is their mean) the earliest is
%       returned.
%       The robust and best-beat methods use only the whole beats: the beats
%       whose window lies wholly inside the record and has no NaN or infinite
%       sample in any lead (one missing sample in one lead leaves the beat
%       out of all leads). With fewer than two whole beats the median of all
%       beats is returned. n_beats is the coverage of all beats, not of the
%       whole beats.
%   min_beats: A sample of a lead covered by fewer finite beat values is
%       NaN in that lead. Default 1.
%
% Outputs:
%   avg: Channels x (pre + post + 1) average beats; NaN where a lead has
%       fewer than min_beats finite values.
%   n_beats: 1 x (pre + post + 1): per sample, the minimum over the leads of
%       the number of beats with a finite value there (all zeros when x has
%       no lead).
%
% Example:
%   % Median beat of a 12-lead ECG (12 x N, sampled at fs), 300 ms before
%   % and 500 ms after the R-peaks, with at least 3 beats per sample
%   [~, r] = peak_det_local_search(ecg(2, :), 1.2/fs);
%   [beat, n] = avg_beat_multilead(ecg, r, round(0.3*fs), round(0.5*fs), min_beats=3);
%
% References:
%   - Kligfield, P., et al. (2007). Recommendations for the standardization
%     and interpretation of the electrocardiogram, Part I. Circulation,
%     115(10), 1306-1324. doi:10.1161/CIRCULATIONAHA.106.180200 (the
%     representative complex, pp. 4-5).
%   - GE Healthcare. Marquette 12SL ECG Analysis Program, Physician's Guide,
%     2056246-002C (12SL v23, Rev C, 2019), Median Formation, pp. 24-26.
%   - Leski, J. M. (2002). Robust weighted averaging of biomedical signals.
%     IEEE Transactions on Biomedical Engineering, 49(8), 796-804,
%     doi:10.1109/TBME.2002.800757.
%   Page numbers are PDF page indices.
%
% Revision History:
%   2026: First release (Python, ecg-diagnosis project), derived from
%       avg_beat_calculator; robust weighted averages and best beat added;
%       n_beats is the minimum coverage over the leads and min_beats applies
%       per lead; MATLAB port
%   2026 (v5.1.0): Infinite samples are left out like NaN samples (the count
%       left them out but the mean and median kept them, so the average was
%       Inf). 'best_beat': among beats equally close to the median beat
%       (always the case with two whole beats) the earliest is returned (the
%       choice depended on round-off and differed between MATLAB and Python).
%       Help: the robust and best-beat methods use the beats without a
%       missing sample in any lead.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumeric}
    peaks {mustBeNumeric}
    pre (1,1) double
    post (1,1) double
    opts.method {mustBeTextScalar} = 'median'
    opts.min_beats (1,1) double = 1
end
method = char(opts.method);
min_beats = opts.min_beats;
if ~ismember(method, {'median', 'mean', 'robust_median', 'robust_mean', 'best_beat'})
    error('avg_beat_multilead:method', 'unknown method ''%s''', method);
end
% Channels x samples; 0-based alignment samples, as in the Python reference
x = double(x);
if isvector(x), x = x(:).'; end
[nch, n] = size(x);
p0 = fix(double(peaks(:))) - 1; % 0-based
nb = numel(p0);
pre = fix(double(pre)); post = fix(double(post));
w = pre + post + 1;
% Beats x leads x samples; the part of a window outside the record stays NaN
stack = nan(nb, nch, w);
for i = 1 : nb
    lo = p0(i) - pre; hi = p0(i) + post + 1; % hi exclusive: the window ends at p + post
    a = max(0, lo); b = min(n, hi);
    if b > a
        stack(i, :, a - lo + 1 : b - lo) = reshape(x(:, a + 1 : b), [1, nch, b - a]); % offsets inside the window
    end
end
stack(~isfinite(stack)) = NaN; % infinite samples are missing, like NaN
count = reshape(sum(isfinite(stack), 1), nch, w); % leads x samples: finite beat values
% The coverage of a sample is that of its least covered lead
if nch > 0
    n_beats = min(count, [], 1);
else % min over zero leads would give an empty coverage
    n_beats = zeros(1, w);
end
% Sample-by-sample average over the finite values; a sample with no finite value gives NaN
if strcmp(method, 'mean')
    avg = reshape(mean(stack, 1, 'omitnan'), nch, w);
else
    avg = reshape(median(stack, 1, 'omitnan'), nch, w);
end
% The robust and best-beat methods need whole beats: only the beats whose window lies wholly
% inside the record and has no missing sample in any lead. With fewer than two such beats the
% median above is kept.
full = false(nb, 1);
if nb > 0
    full = all(isfinite(reshape(stack, nb, [])), 2);
end
if ismember(method, {'robust_median', 'robust_mean', 'best_beat'}) && sum(full) >= 2
    s = stack(full, :, :);
    if strcmp(method, 'best_beat')
        % The recorded beat with the least squared deviation from the median beat, summed over
        % leads and samples; among beats equally close (up to round-off: e.g. two whole beats,
        % whose median is their mean) the earliest. The relative tolerance 1e-9 is far above the
        % round-off of the sums of squares and far below any real difference
        md0 = median(s, 1);
        dev = sum(sum((s - md0).^2, 3), 2);
        j = find(dev <= min(dev) * (1 + 1e-9), 1);
        avg = reshape(s(j, :, :), nch, w);
    else
        % Leski's robust weighted average, lead by lead
        for c = 1 : nch
            [mn, ~, md] = robust_weighted_average(reshape(s(:, c, :), [], w));
            if strcmp(method, 'robust_median')
                avg(c, :) = md;
            else
                avg(c, :) = mn;
            end
        end
    end
end
% Samples covered by too few beats in a lead are NaN in that lead (at least one beat always required)
avg(count < max(1, fix(min_beats))) = NaN;
end
