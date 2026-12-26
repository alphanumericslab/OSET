function [labels, lags, corr, incomplete] = beat_clustering_correlation(x, fs, peaks, opts)
% beat_clustering_correlation - Groups the beats of a multilead ECG by the shape of their QRS complex and names the dominant group.
%
%   Greedy template matching by correlation. Each beat is represented by
%   the concatenation over leads of a window around its R-peak (each lead's
%   window minus its mean, so that the baseline level does not enter the
%   correlation). The beats are visited from the most typical one (largest
%   median correlation with all others) to the least, so that the first
%   templates are typical beats rather than ectopic or noisy ones. A beat
%   joins the cluster whose running median template it matches best: the
%   largest correlation coefficient over the clusters and over the lags of a
%   search of +/- max_lag_ms around the R-peak (which absorbs R-peak jitter),
%   among the matches whose amplitude ratio (the ratio of the Euclidean norms
%   of the beat's window and of the template) lies within
%   [1/amp_ratio, amp_ratio]. It joins when that correlation is at least
%   corr_threshold, else it starts a new cluster; optionally a beat also
%   needs a QRS width close to the cluster's (width_tol_ms). The template of
%   a cluster is the sample-by-sample median of its members, each at its own
%   lag, which keeps it robust to a misassigned member.
%
%   Clusters are numbered by size (1 = the dominant shape, the most frequent
%   one). Near ties (sizes within tie_beats, e.g. a bigeminy of 6 + 5 or
%   5 + 5 beats) go to the cluster of the highest origin as the RR intervals
%   and the width show it: the one whose beats are not premature, then the
%   narrower one. GE chooses its primary beat type by "the RR intervals and
%   the location of any pacer spikes ... which beat type has the highest
%   level of origin", not by the number of beats (GE 12SL Physician's Guide,
%   p. 25). Remaining ties go to the larger cluster, then to the cluster of
%   the more typical beat. Cluster 1 is the "same QRS shape as the dominant
%   beat" reading of a normal beat.
%
%   Incomplete beats. A QRS that the record does not wholly contain cannot
%   be compared with a template. A beat is incomplete when its window with
%   the lag search, R - pre_ms - max_lag_ms to R + post_ms + max_lag_ms,
%   leaves the record, or enters a run at the start or the end of the record
%   in which every lead is constant (a record padded with a flat tail, whose
%   last QRS is cut). No threshold is involved: the run is of exactly equal
%   samples in all leads, up to the record's edge, and its first sample
%   (last, at the start) still counts as recorded. With exclude_incomplete
%   (default) such a beat gets no cluster (label 0), is left out of the
%   typicality, the templates, the cluster sizes and the near-tie rule, and
%   is flagged in incomplete; its R peak stays in peaks, so the RR intervals
%   of the near-tie rule (and of the caller) are unchanged.
%
% Syntax:
%   [labels, lags, corr, incomplete] = beat_clustering_correlation(x, fs, peaks)
%   [labels, lags, corr, incomplete] = beat_clustering_correlation(x, fs, peaks, Name=Value)
%
% Inputs:
%   x: Baseline-free ECG, channels x samples (a vector of either orientation is one
%       channel), any unit
%   fs: Sampling frequency (Hz)
%   peaks: 1-based R-peak indexes, increasing (an error otherwise). A beat whose window
%       leaves the record is incomplete (see above). With exclude_incomplete=false its
%       window is NaN outside the record, and its NaN samples count as zeros in the
%       correlations (a window wholly outside the record is a zero vector)
%   Name-Value options:
%     'pre_ms', 'post_ms': Window before and after the R peak that represents the QRS
%         (ms). Defaults 60, 80
%     'corr_threshold': Minimum correlation coefficient (unitless) with a cluster template. Default 0.9
%     'amp_ratio': Maximum ratio of the Euclidean norm (amplitude) of the beat's window
%         to that of the template (either way; a norm ratio, not an energy ratio).
%         Default 2
%     'max_lag_ms': Lag search for the best match (ms). Default 10
%     'width_tol_ms': A beat joins a cluster only when its QRS width (the span where the
%         spatial velocity of its window reaches width_frac of its maximum) differs from
%         the median width of the cluster's beats by at most this (ms). [] (default): no
%         width condition
%     'width_frac': Fraction of the spatial-velocity maximum that delimits the width. Default 0.2
%     'tie_beats': Clusters whose size is within this many beats of the largest one (and
%         of at least tie_min_beats beats) compete for cluster 1: the first not premature
%         (median ratio of the preceding RR interval to the record's median RR >=
%         premature_ratio), then the narrowest, then the largest. 0: by size only. Default 1
%     'premature_ratio': RR ratio below which a beat is premature (unitless). Default
%         0.9, empirical (no record)
%     'tie_min_beats': Fewest beats (count) of a cluster that competes in a near tie
%         (tie_beats). Default 3
%     'exclude_incomplete': true (default): an incomplete beat gets no cluster and no
%         template contribution. false: every beat is clustered, a window that leaves the
%         record being zero-padded (the behavior of OSET 5.0.0); incomplete is still
%         returned
%     'edge_signal': The record on which the constant runs at the edges are looked for
%         (channels x samples, or a vector, of the length of x; any unit). Default []: x.
%         Give the recorded ECG when x was filtered: a filter turns a flat tail into a
%         transient that is no longer constant
%     'return_incomplete': Accepted for the Python signature (Python returns incomplete
%         only with return_incomplete=True); here incomplete is the fourth output whenever
%         it is requested, so the option changes nothing (default false)
%
% Outputs:
%   labels: 1 x beats cluster of every beat; 1 is the dominant cluster, 0 an incomplete
%       beat (no cluster) (the Python labels + 1)
%   lags: 1 x beats lag (samples) of the best match of every beat with its cluster
%       template: the beat's samples from R-peak + lag - pre to R-peak + lag + post
%       match the template, i.e. sample R-peak + lag of the beat sits at the
%       template's R-peak position; 0 for an incomplete beat
%   corr: 1 x beats correlation (unitless) of every beat with its cluster template (1 for the
%       beat that started a cluster, NaN for an incomplete beat)
%   incomplete: 1 x beats logical, true for the beats the record does not wholly contain
%       (see above), whatever exclude_incomplete
%
% Notes:
%   The thresholds are not given by the cited documents; their defaults
%   (correlation 0.9, amplitude (norm) ratio 2, lag 10 ms, tie of 1 beat,
%   width fraction 0.2) were chosen and checked against the 12SL beat
%   classification on PTB-XL, and are parameters; the premature RR ratio 0.9
%   is empirical (no published source).
%
% Example:
%   % QRS shape clusters of a 12-lead ECG (12 x N, baseline removed, sampled
%   % at fs); beats outside cluster 1 are candidate ectopic beats
%   [~, r] = peak_det_local_search(ecg(2, :), 1.2/fs);
%   [labels, lags, corr, incomplete] = beat_clustering_correlation(ecg, fs, r);
%   ectopic = r(labels > 1);
%
% References:
%   - Kligfield, P., et al. (2007). Recommendations for the standardization
%     and interpretation of the electrocardiogram, Part I. Circulation,
%     115(10), 1306-1324. doi:10.1161/CIRCULATIONAHA.106.180200
%     (classification of the complexes and the representative complex of
%     the dominant type, pp. 3-5).
%   - GE Healthcare. Marquette 12SL ECG Analysis Program, Physician's Guide,
%     2056246-002C (12SL v23, Rev C, 2019), p. 25 (the primary beat type:
%     highest origin from the RR intervals, not the beat count).
%   Page numbers are PDF page indices.
%
% Revision History:
%   2026: First release (Python, ecg-diagnosis project, R90); MATLAB port
%   2026: The premature RR ratio 0.9 is empirical; the vendor citation is
%       removed
%   2026 (v5.1.0): A beat the record does not wholly contain is incomplete: its
%       window with the lag search leaves the record, or enters a run at the
%       record's edge in which every lead is constant (a flat tail or head). It
%       gets no cluster (label 0, lag 0, correlation NaN), does not enter the
%       typicality or a template, and is reported in the new fourth output
%       incomplete. Before, its window was zero-padded, and a QRS cut by the
%       record's end started a cluster of its own. exclude_incomplete=false
%       clusters every beat, as before; edge_signal gives the record on which
%       the flat runs are looked for (default x)
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    peaks {mustBeNumeric}
    opts.pre_ms (1,1) double = 60.0
    opts.post_ms (1,1) double = 80.0
    opts.corr_threshold (1,1) double = 0.9
    opts.amp_ratio (1,1) double = 2.0
    opts.max_lag_ms (1,1) double = 10.0
    opts.width_tol_ms {mustBeNumeric} = []
    opts.width_frac (1,1) double = 0.2
    opts.tie_beats (1,1) double = 1
    opts.premature_ratio (1,1) double = 0.9
    opts.tie_min_beats (1,1) double = 3
    opts.exclude_incomplete (1,1) logical = true
    opts.edge_signal {mustBeNumeric} = []
    opts.return_incomplete (1,1) logical = false %#ok<INUSA>
end
o = opts;

x = double(x); fs = double(fs);
if isvector(x), x = x(:).'; end
p0 = fix(double(peaks(:)).') - 1; % 0-based
nb = numel(p0);
if nb == 0
    labels = zeros(1, 0); lags = zeros(1, 0); corr = zeros(1, 0); incomplete = false(1, 0);
    return
end
if nb > 1 && ~all(diff(p0) > 0)
    error('beat_clustering_correlation:peaks', 'peaks must be increasing');
end
% Window and lag in samples
a = np_round(o.pre_ms * fs / 1000.0);
b = np_round(o.post_ms * fs / 1000.0);
L = np_round(o.max_lag_ms * fs / 1000.0);
w = a + b + 1;
segs = segments(x, p0, a + L, b + L); % padded for the lag search
% Incomplete beats: the padded window leaves the record without its constant edge runs (looked for on edge_signal,
% the record before any filtering, when given).
if isempty(o.edge_signal)
    [first, last] = valid_span(x);
else
    e = double(o.edge_signal);
    if isvector(e), e = e(:).'; end
    if size(e, 2) ~= size(x, 2)
        error('beat_clustering_correlation:edge_signal', 'edge_signal must have the number of samples of x');
    end
    [first, last] = valid_span(e);
end
incomplete = p0 - a - L < first | p0 + b + L > last;
if o.exclude_incomplete && any(incomplete)
    % The complete beats are clustered alone (the incomplete ones enter no typicality, template or tie rule; the
    % RR intervals of the tie rule stay those of all the R peaks).
    keep = find(~incomplete);
    labels = zeros(1, nb); lags = zeros(1, nb); corr = nan(1, nb);
    if ~isempty(keep)
        [labels(keep), lags(keep), corr(keep)] = cluster_beats(segs(:, :, keep), keep, p0, fs, a, b, L, o);
    end
    return
end
[labels, lags, corr] = cluster_beats(segs, 1 : nb, p0, fs, a, b, L, o);
end

function [labels, lags, corr] = cluster_beats(segs, beat, p0, fs, a, b, L, o)
% cluster_beats - Labels (1 = dominant), lags and correlations of the beats whose padded windows are segs
% (channels x samples x beats); beat gives the index of each of them in p0 (all the R peaks of the record, 0-based
% samples, for the RR intervals of the near-tie rule). The method is that of beat_clustering_correlation.
nb = size(segs, 3);
w = a + b + 1;
core = segs(:, L + 1 : L + w, :); % the zero-lag window inside the padding
nch = size(segs, 1);
% Typicality of a beat: its median correlation (at zero lag) with all beats; the visit starts from the most typical,
% so the first templates are typical beats (stable sort: equal values in beat order).
vecs = zeros(nb, nch * w);
for i = 1 : nb
    vecs(i, :) = vec(core(:, :, i));
end
norms = sqrt(sum(vecs.^2, 2));
norms(norms == 0) = 1.0; % a flat beat correlates 0, not 0/0
c = (vecs * vecs.') ./ (norms * norms.');
typical = median(c, 2);
[~, visit] = sort(-typical);

% QRS width (ms) of every beat, used by the width condition and the near-tie rule
widths = zeros(1, nb);
for i = 1 : nb
    widths(i) = qrs_width(core(:, :, i), fs, o.width_frac);
end
members = {};
templates = {};
labels = zeros(1, nb);
lags = zeros(1, nb);
corr = zeros(1, nb);
for i = visit(:).'
    % Best match over the clusters and the lags; a match counts only within the amplitude (norm) ratio.
    best_r = -inf; best_k = 0; best_lag = 0;
    for k = 1 : numel(templates)
        t = templates{k};
        for lag = -L : L
            v = vec(segs(:, L + lag + 1 : L + lag + w, i));
            [r, ratio] = corr_ratio(v, t);
            if r > best_r && 1.0 / o.amp_ratio <= ratio && ratio <= o.amp_ratio
                best_r = r; best_k = k; best_lag = lag;
            end
        end
    end
    % Optional width condition: a beat far from the median width of the cluster does not join it.
    if best_k > 0 && ~isempty(o.width_tol_ms) && ...
            abs(widths(i) - median(widths(members{best_k}))) > o.width_tol_ms
        best_r = -inf; best_k = 0; best_lag = 0;
    end
    if best_k > 0 && best_r >= o.corr_threshold
        % Join: the template becomes the sample-by-sample median of the members, each at its own lag.
        k = best_k;
        members{k}(end + 1) = i;
        labels(i) = k; lags(i) = best_lag; corr(i) = best_r;
        m = members{k};
        stk = zeros(numel(m), nch * w);
        for j = 1 : numel(m)
            stk(j, :) = vec(segs(:, L + lags(m(j)) + 1 : L + lags(m(j)) + w, m(j)));
        end
        templates{k} = median(stk, 1);
    else
        % No match: a new cluster with this beat as its template (lag 0, correlation 1).
        members{end + 1} = i; %#ok<AGROW>
        templates{end + 1} = vecs(i, :); %#ok<AGROW>
        labels(i) = numel(templates); lags(i) = 0; corr(i) = 1.0;
    end
end
% Renumber by size (equal sizes: the first created, i.e. of the more typical beat, first).
nk = numel(members);
sizes = cellfun(@numel, members);
[~, order] = sortrows([-sizes(:), (1 : nk).']);
order = order(:).';
if o.tie_beats ~= 0 && nk > 1 && numel(p0) > 2
    % Near ties (bigeminy): the supraventricular-looking cluster first (not premature, then narrow), as GE chooses
    % the primary beat type by its origin, not by its count. The rule needs more than two beats in the record.
    rr = diff(p0);
    med = median(rr);
    big = sizes(order(1));
    % Candidates: clusters of at least tie_min_beats beats within tie_beats of the largest.
    cand = order(sizes(order) >= max(o.tie_min_beats, big - fix(o.tie_beats)));
    if numel(cand) > 1
        % Prematurity: median ratio of the RR interval preceding each member to the median RR (the first beat has
        % none); then the median width, the size and the size order.
        keys = zeros(numel(cand), 4);
        for q = 1 : numel(cand)
            k = cand(q);
            m = beat(members{k});
            m = m(m > 1); % 1-based: beat 1 has no preceding RR
            ratios = rr(m - 1) / med;
            prem = ~isempty(ratios) && median(ratios) < o.premature_ratio;
            keys(q, :) = [prem, median(widths(members{k})), -sizes(k), find(order == k)];
        end
        [~, qbest] = sortrows(keys);
        first = cand(qbest(1));
        order = [first, order(order ~= first)];
    end
end
remap = zeros(1, nk);
remap(order) = 1 : nk;
labels = remap(labels);
end

function [first, last] = valid_span(x)
% valid_span - First and last sample (0-based) of the record without the runs at its two edges in which every lead
% is constant: first is the last sample of the leading run and last the first sample of the trailing run, so a
% record without flat edges gives (0, n - 1). NaN counts as a value (a run of NaN in a lead is constant). A record
% that is constant throughout gives (n - 1, 0), which holds no window.
n = size(x, 2);
if n < 2
    first = 0; last = n - 1;
    return
end
same = all(diff(x, 1, 2) == 0 | (isnan(x(:, 2 : end)) & isnan(x(:, 1 : end - 1))), 1); % sample k + 1 repeats k
change = find(~same);
if isempty(change)
    first = n - 1; last = 0;
    return
end
first = change(1) - 1;
last = change(end);
end

function segs = segments(x, p0, a, b)
% segments - Windows [p - a, p + b] of every peak p (channels x (a + b + 1) x beats, 0-based p),
% NaN outside the record. A window wholly outside the record stays all NaN.
[nch, n] = size(x);
nb = numel(p0);
segs = nan(nch, a + b + 1, nb);
for i = 1 : nb
    p = p0(i);
    lo = max(0, p - a); hi = min(n, p + b + 1);
    if hi > lo
        segs(:, lo - (p - a) + 1 : hi - (p - a), i) = x(:, lo + 1 : hi);
    end
end
end

function v = vec(seg)
% vec - A window as one vector: each lead minus its mean, leads concatenated, NaN set to 0 (a lead row wholly
% NaN, or a window wholly outside the record, gives zeros).
s = seg - mean(seg, 2, 'omitnan');
s(isnan(s)) = 0;
v = reshape(s.', 1, []);
end

function [r, ratio] = corr_ratio(u, v)
% corr_ratio - Correlation coefficient of two zero-mean vectors and the ratio of their norms (0 and inf for a
% zero vector).
du = norm(u); dv = norm(v);
if du == 0 || dv == 0
    r = 0.0; ratio = inf; % a flat segment: no match (ratio outside any amp_ratio)
    return
end
r = (u * v.') / (du * dv);
ratio = du / dv;
end

function wd = qrs_width(seg, fs, frac)
% qrs_width - Span (ms) of the samples where the spatial velocity of a segment reaches frac of its maximum.
% The spatial velocity (norm over the leads of the first difference) is large on the QRS and small on the
% flat segments around it, so the span above a fraction of its peak approximates the QRS width.
seg(isnan(seg)) = 0;
v = sqrt(sum(diff(seg, 1, 2).^2, 1));
if isempty(v) || max(v) <= 0
    wd = 0.0;
    return
end
k = find(v >= frac * max(v));
wd = (k(end) - k(1)) * 1000.0 / fs;
end
