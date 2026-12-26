function [avg, n_beats] = avg_beat_trimmed_multilead(x, peaks, pre, post, opts)
% avg_beat_trimmed_multilead - Trimmed-mean beat of every lead on one common time axis, aligned on the R-peaks.
%
%   At each sample of the beat window, the values of the beats are sorted, a
%   fraction trim of them is cut from each end and the rest is averaged. The
%   trimmed mean lies between the mean (trim 0) and the median (trim -> 0.5):
%   it averages out the noise like the mean while rejecting the extreme
%   values of a few ectopic or noisy beats like the median. This is "a
%   combination of both averaging and median techniques", the words with
%   which the Mortara VERITAS manual describes its "median" beat ("although
%   the term 'median' is used, the median beat is not a statistical median in
%   the formal mathematical sense", VERITAS Physician's Guide, pp. 12-13).
%   The manual does not give the combination; the default trim 0.25 (the
%   interquartile mean) is not from the manual and is a parameter. The window
%   and coverage rules are those of avg_beat_multilead: all leads are cut at
%   the same samples, and a beat whose window leaves the record contributes
%   only its samples inside it. NaN samples are left out lead by lead and
%   sample by sample: the trim is applied to the finite values of each lead
%   at each sample.
%
% Syntax:
%   [avg, n_beats] = avg_beat_trimmed_multilead(x, peaks, pre, post)
%   [avg, n_beats] = avg_beat_trimmed_multilead(..., Name=Value)
%
% Inputs:
%   x: ECG, channels x samples (a vector of either orientation is one
%       channel), any unit; the average has the same unit.
%   peaks: 1-based alignment samples (R-peaks) of the beats to average.
%   pre, post: Samples before and after the alignment sample (integers); the
%       beat has pre + post + 1 samples and its alignment sample is index
%       pre + 1.
%   Name-Value options:
%   trim: Fraction of the beats cut from each end of the sorted values at
%       every sample, 0 <= trim < 0.5 (0: the mean); floor(trim*k) values
%       are cut from each end of k finite values, and at least one value is
%       always kept. Default 0.25.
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
%   % Interquartile-mean beat of a 12-lead ECG (12 x N, sampled at fs),
%   % 300 ms before and 500 ms after the R-peaks
%   [~, r] = peak_det_local_search(ecg(2, :), 1.2/fs);
%   beat = avg_beat_trimmed_multilead(ecg, r, round(0.3*fs), round(0.5*fs), trim=0.25);
%
% References:
%   - Welch Allyn / Baxter. Physician's Guide: VERITAS with Adult and
%     Pediatric Resting ECG Interpretation, Software V7.3.0, 7.3.1, 7.4.0,
%     9515-001-53-ENG Rev E (2025), Median Beat Formation, pp. 12-13.
%   - Kligfield, P., et al. (2007). Recommendations for the standardization
%     and interpretation of the electrocardiogram, Part I. Circulation,
%     115(10), 1306-1324. doi:10.1161/CIRCULATIONAHA.106.180200 (the
%     representative complex, pp. 4-5).
%   Page numbers are PDF page indices.
%
% Revision History:
%   2026: First release (Python, ecg-diagnosis project), derived from
%       avg_beat_calculator via avg_beat_multilead; NaN-aware per lead and
%       per sample, n_beats the minimum coverage over the leads; MATLAB port
%   2026 (v5.1.0): Infinite samples are left out like NaN samples (the count
%       left them out but a -Inf sorted first and entered the average).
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
    opts.trim (1,1) double = 0.25
    opts.min_beats (1,1) double = 1
end
trim = opts.trim;
min_beats = opts.min_beats;
if ~(trim >= 0 && trim < 0.5)
    error('avg_beat_trimmed_multilead:trim', 'trim must lie in [0, 0.5)');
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
srt = sort(stack, 1); % NaNs sort to the end
avg = nan(nch, w);
% Trimmed mean per lead and per sample. Samples of a lead with the same number k of finite values
% share one cut: the finite values are the first k of the sorted column.
for c = 1 : nch
    for k = unique(count(c, :))
        if k == 0
            continue
        end
        cols = count(c, :) == k;
        cut = floor(trim * k);
        % Guard: at least one value is kept (the middle one or two); trim < 0.5 already ensures it
        if k - 2 * cut < 1
            cut = floor((k - 1) / 2);
        end
        avg(c, cols) = reshape(mean(srt(cut + 1 : k - cut, c, cols), 1), 1, sum(cols));
    end
end
% Samples covered by too few beats in a lead are NaN in that lead; the coverage of a sample is
% that of its least covered lead
avg(count < max(1, fix(min_beats))) = NaN;
if nch > 0
    n_beats = min(count, [], 1);
else % min over zero leads would give an empty coverage
    n_beats = zeros(1, w);
end
end
