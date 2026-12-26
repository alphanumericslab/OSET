function [keep, corr, rel_rms] = beat_select_similar(x, positions, start, stop, opts)
% beat_select_similar - Selects the beats of a group whose segment matches the group's median segment.
%
%   The segment is a window around each beat's alignment sample, all leads
%   together; the selected beats are the ones averaged into a representative
%   beat, so that beats disturbed by spikes, baseline jumps or noise do not
%   distort it. Two manuals describe such a selection before averaging.
%   MEANS: "For the calculation of the averaged complex, only complexes are
%   selected that have not only similar QRS, but also similar ST-T. In this
%   way complexes that are disturbed by spikes or sudden baseline jumps are
%   discarded" (MEANS Physicians' Manual, p. 5); the ST-T window is then the
%   segment to match. Philips DXL: "The beats are matched to exclude
%   outliers, and are then aligned and averaged"; "all beats are compared
%   against each other, and only the beats that appear similar are used"
%   (Philips DXL Physician's Guide, Rev J, pp. 19, 166); the whole beat is
%   then the segment. Neither gives the similarity measure or its limit.
%
%   Method. Each lead of each segment is centered (minus its mean, so a
%   baseline offset does not count) and the leads are concatenated. The
%   reference is the sample-by-sample median segment of the group, robust to
%   the outlying beats being rejected. For each beat, the correlation
%   coefficient with the median segment measures the shape match, and the
%   ratio of the RMS of the difference to the RMS of the median segment
%   measures the amplitude mismatch; a beat is selected when the correlation
%   is at least min_corr and the ratio at most max_rel_rms. When fewer than
%   min_keep beats pass, the min_keep best-correlated beats are kept (of
%   equal correlations, the earlier beat).
%
% Syntax:
%   [keep, corr, rel_rms] = beat_select_similar(x, positions, start, stop)
%   [keep, corr, rel_rms] = beat_select_similar(..., Name=Value)
%
% Inputs:
%   x: ECG, channels x samples (a vector of either orientation is one channel), any unit
%   positions: 1-based alignment sample of every beat of the group
%   start, stop: The segment, in samples relative to the alignment sample (inclusive;
%       start may be negative), e.g. round(-0.1*fs) and round(0.4*fs) for the QRS and
%       ST-T. Python's argument "end"
%   Name-Value options:
%   min_corr: Smallest correlation coefficient with the median segment. Default 0.9
%   max_rel_rms: Largest RMS of (segment - median segment) / RMS of the median
%       segment (each lead minus its mean). Default 0.5
%   min_keep: At least this many beats are selected (the best-correlated). Default 1
%
% Outputs:
%   keep: 1 x beats logical, selected
%   corr: 1 x beats correlation of every beat with the median segment (NaN for a beat
%       whose segment leaves the record; such a beat is not selected unless needed for
%       min_keep)
%   rel_rms: 1 x beats RMS ratio of every beat (NaN as for corr)
%
% Notes:
%   The defaults (min_corr 0.9, max_rel_rms 0.5) are not given by either
%   manual and are parameters. With no beat whose segment lies inside the
%   record, the first min_keep beats (at least one) are kept, with NaN
%   measures.
%
% Example:
%   % Beats of the dominant cluster of a 12-lead ECG (12 x N, sampled at fs)
%   % whose QRS-ST-T segment (-100 ms to +400 ms) matches the median beat
%   [~, r] = peak_det_local_search(ecg(2, :), 1.2/fs);
%   labels = beat_clustering_correlation(ecg, fs, r);
%   rd = r(labels == 1);
%   keep = beat_select_similar(ecg, rd, round(-0.1*fs), round(0.4*fs));
%   beat = avg_beat_multilead(ecg, rd(keep), round(0.3*fs), round(0.5*fs));
%
% References:
%   - Welch Allyn. MEANS ECG Physicians' Manual for Welch Allyn CP Series
%     Electrocardiographs, DIR 80011564 Ver F (2016), p. 5.
%   - Philips. DXL ECG Algorithm Physician's Guide, PN 453564106411
%     Revision J (2025), pp. 19, 166.
%   - Kligfield, P., et al. (2007). Recommendations for the standardization
%     and interpretation of the electrocardiogram, Part I. Circulation,
%     115(10), 1306-1324. doi:10.1161/CIRCULATIONAHA.106.180200 ("selected,
%     accurately aligned complexes", p. 5).
%   Page numbers are PDF page indices.
%
% Revision History:
%   2026: First release (Python, ecg-diagnosis project, R90); MATLAB port
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumeric}
    positions {mustBeNumeric}
    start (1,1) double
    stop (1,1) double
    opts.min_corr (1,1) double = 0.9
    opts.max_rel_rms (1,1) double = 0.5
    opts.min_keep (1,1) double = 1
end
min_corr = opts.min_corr;
max_rel_rms = opts.max_rel_rms;
min_keep = opts.min_keep;
x = double(x);
if isvector(x), x = x(:).'; end
p0 = fix(double(positions(:)).') - 1; % 0-based
n = size(x, 2);
a = fix(double(start)); b = fix(double(stop));
nb = numel(p0);
corr = nan(1, nb);
rel_rms = nan(1, nb);
if nb == 0
    keep = false(1, 0);
    return
end
% Only beats whose segment lies wholly inside the record are compared
inside = (p0 + a >= 0) & (p0 + b < n);
% No beat can be compared: the first min_keep beats are kept (at least one), with NaN measures
if ~any(inside)
    keep = false(1, nb);
    keep(1 : min(nb, max(1, fix(min_keep)))) = true;
    return
end
idx = find(inside);
segs = zeros(size(x, 1), b - a + 1, numel(idx));
for j = 1 : numel(idx)
    segs(:, :, j) = x(:, p0(idx(j)) + a + 1 : p0(idx(j)) + b + 1);
end
% Each lead of each segment minus its mean, so a baseline offset does not count; the reference is the
% sample-by-sample median segment.
segs = segs - mean(segs, 2);
med = median(segs, 3);
mv = reshape(med.', 1, []);
mn = norm(mv);
% Correlation with the median segment (0 when either is flat) and RMS of the difference relative to it (inf when
% the median segment is flat).
for j = 1 : numel(idx)
    i = idx(j);
    v = reshape(segs(:, :, j).', 1, []);
    vn = norm(v);
    if vn > 0 && mn > 0
        corr(i) = (v * mv.') / (vn * mn);
    else
        corr(i) = 0.0;
    end
    if mn > 0
        rel_rms(i) = norm(v - mv) / mn;
    else
        rel_rms(i) = inf;
    end
end
% Selected: correlation at least min_corr and relative RMS at most max_rel_rms (NaN: not compared)
c0 = corr; c0(isnan(c0)) = -inf;
r0 = rel_rms; r0(isnan(r0)) = inf;
keep = inside & (c0 >= min_corr) & (r0 <= max_rel_rms);
% Too few selected: the min_keep best-correlated beats are selected as well (at least one beat)
need = max(1, fix(min_keep));
if sum(keep) < need
    [~, order] = sort(-c0); % stable sort: a tie goes to the earlier beat
    keep(order(1 : min(need, nb))) = true;
end
end
