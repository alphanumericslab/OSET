function [residual, mask, windows] = qrst_cancel_template(x, fs, positions, opts)
% qrst_cancel_template - QRS-T cancellation of a multilead ECG by cluster template subtraction.
%
%   Cancels the QRS-T complexes of a multilead ECG by subtracting the average beat of
%   each beat's shape cluster (average beat subtraction), leaving the atrial activity
%   (P waves, flutter or fibrillatory waves) in the residual.
%
%   For every shape cluster the median beat of its members is computed over a window
%   that starts guard_ms before the cluster's median QRS onset (so that the P wave of a
%   conducted beat is not part of the template) and ends t_margin_ms after its median T
%   offset. The template minus the straight line joining its first and last samples is
%   scaled per lead by least squares (factor limited to scale_range) and subtracted from
%   every member beat with a raised-cosine taper of taper_ms at both ends (the QRS part
%   at the beat's alignment, the T part, after the QRS offset + mask_post_ms, at the lag
%   of its best multilead correlation within t_lag_ms, since the QT interval follows the
%   RR interval); each beat's window is cut short so that it never reaches into the next
%   beat's QRS complex or the next beat's P onset, when one is given. The QRS interval of
%   every beat (QRS onset - guard_ms to QRS offset + mask_post_ms, extended over the
%   junction of the two parts), where the residual is not reliable, is returned as a mask.
%
%   Sample indices are 1-based; durations are in ms and are converted to samples at fs
%   (Hz). Missing points are NaN. A cluster without a member window inside the record is
%   left uncanceled, as is a beat whose window is shorter than 4 samples; an uncanceled
%   beat is masked too (its QRS interval), since its whole QRS-T is still in the residual.
%
% Syntax:
%   [residual, mask, windows] = qrst_cancel_template(x, fs, positions)
%   [residual, mask, windows] = qrst_cancel_template(x, fs, positions, Name=Value)
%
% Inputs:
%   x: ECG, channels x samples (a vector is one channel, in either orientation).
%   fs: sampling frequency (Hz).
%   positions: 1-based alignment sample (R peak) of every beat, increasing (any
%       orientation).
%   Name-Value options (defaults in brackets):
%     'labels': shape cluster of every beat [one cluster].
%     'qrs_onsets', 'qrs_offsets', 't_offsets': per beat 1-based sample index, NaN when
%         not delineated [all NaN]. The cluster's median offsets from the alignment
%         sample define its template window; missing values fall back to
%         default_qrs_ms (before, after the R peak) and default_t_end_ms.
%     'next_p_onsets': per beat, the 1-based P onset of the following beat (NaN: none);
%         the window of the beat ends before it [all NaN].
%     'guard_ms': template start before the QRS onset, and mask start (ms) [10].
%     't_margin_ms': template end after the T offset (ms) [20].
%     'taper_ms': raised-cosine taper at both ends of each subtracted part (ms) [15].
%     'mask_post_ms': mask end after the QRS offset (and junction of the QRS and T
%         parts) (ms) [20].
%     'scale_range': limits of the per-lead least-squares scale factor of the template
%         (unitless) [[0.7 1.3]].
%     'default_qrs_ms': QRS onset before / offset after the R peak when not given (ms)
%         [[50 60]].
%     'default_t_end_ms': T offset after the R peak when not given (ms) [400].
%     't_lag_ms': lag range of the T part (best multilead correlation with the beat)
%         (ms, either way); 0: one lag for the whole window [40].
%
% Outputs:
%   residual: channels x samples, the ECG with the QRS-T complexes subtracted.
%   mask: 1 x samples logical, samples where the residual is not reliable (the QRS
%       intervals of all beats, canceled or not).
%   windows: beats x 2, per beat the [first last] 1-based sample of the subtracted
%       window (inclusive; [p, p - 1], an empty range, for a beat not canceled).
%
% References:
%   Slocum J, Sahakian A, Swiryn S. Diagnosis of atrial fibrillation from surface
%   electrocardiograms based on computer-detected atrial activity. J Electrocardiol
%   1992;25(1):1-8, doi:10.1016/0022-0736(92)90123-H (average beat subtraction).
%   Bollmann A, Husser D, Mainardi L, et al. Analysis of surface electrocardiograms in
%   atrial fibrillation: techniques, research, and clinical applications. Europace
%   2006;8(11):911-926. doi:10.1093/europace/eul113 (review of QRST cancellation).
%   The window margins, the scaling limits, the T lag and the taper are chosen here,
%   not taken from a published source (parameters).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project); re-synced to the reviewed Python version
%   2026 (v5.1.0): A beat that is not canceled (its cluster has no member window inside the
%       record, or its own window is shorter than 4 samples) is masked over its QRS interval
%       (it was left out of the mask although its QRS-T is still in the residual)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    positions {mustBeNumeric}
    opts.labels = []
    opts.qrs_onsets {mustBeNumeric} = []
    opts.qrs_offsets {mustBeNumeric} = []
    opts.t_offsets {mustBeNumeric} = []
    opts.next_p_onsets {mustBeNumeric} = []
    opts.guard_ms (1,1) double = 10.0
    opts.t_margin_ms (1,1) double = 20.0
    opts.taper_ms (1,1) double = 15.0
    opts.mask_post_ms (1,1) double = 20.0
    opts.scale_range (1,2) double = [0.7 1.3]
    opts.default_qrs_ms (1,2) double = [50.0 60.0]
    opts.default_t_end_ms (1,1) double = 400.0
    opts.t_lag_ms (1,1) double = 40.0
end
o = opts;
MIN_WINDOW_SAMPLES = 4; % count: a window (or a T part) shorter than this is not canceled

x = double(x);
if isvector(x)
    x = x(:).';
end
n = size(x, 2);
pos = fix(double(positions(:).') - 1) + 1;          % fractional positions truncated toward the record start
nb = numel(pos);
residual = x;
mask = false(1, n);
windows = [pos(:), pos(:) - 1];
% No beats: nothing to cancel.
if nb == 0
    windows = zeros(0, 2);
    return
end
if isempty(o.labels)
    lab = zeros(1, nb);
else
    lab = fix(double(o.labels(:).'));
end
% Durations in ms to samples.
ms = @(v) np_round(v*fs/1000);
% Per-beat points, NaN where not given.
on = per_beat(o.qrs_onsets, nb);
off = per_beat(o.qrs_offsets, nb);
toff = per_beat(o.t_offsets, nb);
nxp = per_beat(o.next_p_onsets, nb);
g = ms(o.guard_ms);
Lt = ms(o.t_lag_ms);
tw = ms(o.taper_ms);
for k = unique(lab)
    mem = find(lab == k);
    % The cluster's median QRS onset, QRS offset and T offset relative to the R peak (samples), else the defaults.
    d_on = nan_median(on(mem) - pos(mem), -ms(o.default_qrs_ms(1)));
    d_off = nan_median(off(mem) - pos(mem), ms(o.default_qrs_ms(2)));
    d_t = nan_median(toff(mem) - pos(mem), ms(o.default_t_end_ms));
    % Template window [a, b) from the R peak: guard_ms before the QRS onset to t_margin_ms after the T offset, and
    % at least guard_ms past the QRS offset.
    a = np_round(d_on) - g;
    b = max(np_round(d_t) + ms(o.t_margin_ms), np_round(d_off) + g + 1); % b exclusive: d_off + g kept
    ok = pos(mem) + a >= 1 & pos(mem) + b - 1 <= n;
    pm = pos(mem(ok));
    if isempty(pm)
        % No template: the cluster is left uncanceled; its beats are masked (the QRS is still in the residual).
        for j = mem
            [mon, moff] = qrs_interval(pos(j), on(j), off(j), d_on, d_off, g, ms(o.mask_post_ms));
            mask(max(mon, 1) : min(moff, n + 1) - 1) = true;
        end
        continue
    end
    segs = zeros(size(x, 1), b - a, numel(pm));
    for i = 1 : numel(pm)
        segs(:, :, i) = x(:, pm(i) + a : pm(i) + b - 1);
    end
    % The template is the sample-wise median beat of the members whose window lies within the record: the median
    % rejects the atrial waves and noise that differ from beat to beat and keeps the repeating QRS-T.
    tpl = median(segs, 3);
    jj = np_round(d_off) + ms(o.mask_post_ms);      % junction of the QRS and T parts, from the R peak
    for j = mem
        pj = pos(j);
        s = pj + a;                         % 1-based sample of the template's first column
        e = pj + b;                         % exclusive end
        % The window stops at the next beat's template start and before the next beat's P onset.
        if j < nb
            e = min(e, pos(j + 1) + a);
            if isfinite(nxp(j))
                e = min(e, fix(nxp(j) - 1));    % exclusive end: the last sample canceled is two before the P onset
            end
        end
        lo = max(s, 1); hi = min(e, n + 1);
        % Mask from the beat's own QRS onset - guard_ms to its QRS offset + mask_post_ms (cluster medians when
        % missing), whether or not the beat is canceled.
        [mon, moff] = qrs_interval(pj, on(j), off(j), d_on, d_off, g, ms(o.mask_post_ms));
        if hi - lo < MIN_WINDOW_SAMPLES
            mask(max(mon, 1) : min(moff, n + 1) - 1) = true; % too short a window: not canceled, masked
            continue
        end
        windows(j, :) = [lo, hi - 1];
        J = pj + jj;
        % One part when the T lag is off or the junction lies within a taper of the window ends.
        if Lt <= 0 || J + tw >= hi || J - tw <= lo
            residual = subtract_template_window(residual, x, tpl, s, lo, hi, o.scale_range, tw, [], MIN_WINDOW_SAMPLES);
        else
            % QRS part at the beat's alignment, up to the junction plus one taper length.
            residual = subtract_template_window(residual, x, tpl, s, lo, J + tw, o.scale_range, tw, [], MIN_WINDOW_SAMPLES);
            % T part at the lag of best multilead correlation with the beat within t_lag_ms.
            tT = tpl(:, J - s + 1 : end);
            best = -inf; bl = 0;
            for lag = -Lt : Lt
                t0 = J + lag; t1 = min(J + lag + size(tT, 2), hi);
                if t0 < max(lo, 1) || t1 - t0 < MIN_WINDOW_SAMPLES
                    continue
                end
                v = ncc(tT(:, 1 : t1 - t0), x(:, t0 : t1 - 1));
                if v > best
                    best = v; bl = lag;
                end
            end
            % Subtracted from the residual left by the QRS part.
            t0 = J + bl;
            t1 = min(t0 + size(tT, 2), hi);
            if t1 - t0 >= MIN_WINDOW_SAMPLES && t0 >= 1 % a start before the record is skipped
                residual = subtract_template_window(residual, x, tT, t0, t0, t1, o.scale_range, tw, residual, MIN_WINDOW_SAMPLES);
            end
            % The mask covers the junction of the two parts.
            moff = max(moff, J + abs(bl) + tw);
        end
        mask(max(mon, 1) : min(moff, n + 1) - 1) = true;
    end
end
end

function [mon, moff] = qrs_interval(pj, on_j, off_j, d_on, d_off, g, post)
% qrs_interval - [mon, moff) of one beat: its own QRS onset - guard to its QRS offset + post (samples; the cluster
% medians d_on, d_off from the R peak pj when the beat's own point is missing).
if isfinite(on_j)
    mon = pj + np_round(on_j - pj) - g;
else
    mon = pj + np_round(d_on) - g;
end
if isfinite(off_j)
    moff = pj + np_round(off_j - pj) + post;
else
    moff = pj + np_round(d_off) + post;
end
end

function v = per_beat(u, nb)
% per_beat - Per-beat values as a row, NaN when not given.
if isempty(u)
    v = nan(1, nb);
else
    v = double(u(:).');
end
end

function m = nan_median(d, default)
% nan_median - Median of the non-NaN values when any value is finite, else the default (a cluster without the
% point in any beat falls back to the default offset).
if any(isfinite(d))
    m = median(d(~isnan(d)));
else
    m = default;
end
end
