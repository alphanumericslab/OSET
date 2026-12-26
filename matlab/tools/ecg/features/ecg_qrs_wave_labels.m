function w = ecg_qrs_wave_labels(ecg, fs, onset, offset, opts)
% ecg_qrs_wave_labels - Split a QRS complex (or a P or T wave) into labeled deflections (Q, R, S, R', ...).
%
%   Splits the QRS complex (or a P or T wave) of one ECG lead into its
%   deflections by the crossings of a reference level, labels them Q, R, S,
%   R', S', ... (or P, P', ...; T, T', ...), and returns each wave's onset,
%   peak, offset, amplitude, area and duration together with the pattern
%   (e.g. "qRs") and the polarity code of the complex.
%
%   An absent complex (absent=true) has no wave and polarity code 0; a NaN onset, offset or
%   level (not delineated) gives no wave and code NaN.
%
%   How the split works:
%   1. The signal minus the level is cut at every crossing of zero between onset and offset;
%      each piece is a deflection with a sign (+1 above, -1 below, 0 for a stretch on the
%      level).
%   2. A deflection counts when its peak is at least min_amp from the level, it lasts at
%      least min_dur_ms and its area is at least min_area (all default 0: every deflection
%      counts). Which smallest deflection counts differs between manuals, so the caller sets
%      these.
%   3. Neighboring deflections of one sign separated only by pieces that do not count are
%      one wave (a notched R is one R).
%   4. join=true adds a piece that does not count to the wave before it (leading pieces to
%      the first wave), so the waves tile the complex; join=false keeps each wave's own
%      crossings.
%   5. terminal_return=a (QRS only): in a complex of more than one wave, the last wave
%      counts only when its peak stands at least a beyond the J level (the mean of signal
%      minus level over the j_level_ms after the offset). A last "wave" that does not turn
%      back is the signal rising (or falling) into a deviated J point and ST segment that the
%      QRS window ends on, not a wave; with join=true it joins the wave before it.
%   6. Naming (QRS): the first positive wave is R, a negative wave before it Q, after it S;
%      later waves R', S', R'', S''. A complex without a positive wave is one negative
%      wave, named qs_as ("QS", "Q" or "S"): the negative lobes of a notched QS are one wave
%      by rule 3 (a notch that does not count as a positive wave does not split it), so such
%      a complex has no S'.
%   R and R', S and S', P and P' are distinct waves and are never merged. Primes are the
%   character U+2032 (char(8242)).
%
%   Polarity code: 0 no component, +1 only positive, -1 only negative, +2 both signs with
%   the first positive, -2 both signs with the first negative.
%
%   Differs from qrs_wave_segments (kept apart on purpose; with its defaults and ref = its
%   level, both give the same names and amplitudes on typical beats): here the
%   reference level is given (any level or line), the signal is read as a straight line
%   between samples so onsets and offsets are the exact crossings of the level and a wave's
%   duration runs from crossing to crossing; there the level is the mean around the QRS
%   onset, the signal may be smoothed, a piece whose extreme lies on the window edge is
%   dropped, a wave's duration is the time it stays at least min_amp_uV from the level, and
%   primes are written with an apostrophe (R') instead of U+2032.
%
%   Signal, level and amplitudes share one amplitude unit; onsets, peaks and offsets are
%   1-based fractional sample indexes, durations ms and areas amplitude unit x ms.
%
% Syntax:
%   w = ecg_qrs_wave_labels(ecg, fs, onset, offset)
%   w = ecg_qrs_wave_labels(ecg, fs, onset, offset, kind=..., ref=..., min_amp=..., ...
%       min_dur_ms=..., min_area=..., join=..., qs_as=..., zero_tol=..., ...
%       terminal_return=..., j_level_ms=..., name=..., absent=..., small_below=...)
%
% Inputs:
%   ecg: One lead (a vector of any orientation; any amplitude unit), e.g. an average beat.
%   fs: Sampling frequency (Hz).
%   onset, offset: Sample indexes (1-based, may be fractional; NaN or [] = not delineated)
%     of the complex.
%   Name-Value options:
%   kind: 'qrs' (default; Q, R, S, R', ...) or 'wave' (a P or T wave: name, name', ...).
%   ref: Reference level whose crossings delimit the waves: [] (zero, default), a constant,
%     or the line [v0, t0, slope] of ecg_reference_level(kind="line").
%   min_amp: Smallest peak (amplitude unit, against the level) of a deflection that counts.
%     Default 0.
%   min_dur_ms: Smallest duration (ms) of a deflection that counts. Default 0.
%   min_area: Smallest area (amplitude unit x ms) of a deflection that counts. Default 0.
%   join: Add pieces that do not count to the neighboring wave (true, default) or leave
%     them out.
%   qs_as: 'QS' (default), 'Q' or 'S': name of the single negative wave of a QRS without a
%     positive wave.
%   zero_tol: Samples within this distance (amplitude unit of ecg) of the level lie on it
%     (sign 0). Default 0.
%   terminal_return: Threshold a of rule 5 above (amplitude unit of ecg; QRS only); []
%     (default): off.
%   j_level_ms: ms after the offset whose mean is the J level of rule 5. Default 20: one
%       period of 50 Hz mains, so the mean cancels residual 50 Hz, and short enough to
%       stay in the early ST segment before its slope matters.
%   name: Letter of the components for kind "wave" ('P' default, or 'T').
%   absent: True when the complex or wave is absent (looked for, not there): no wave,
%     polarity code 0. Default false.
%   small_below: Waves whose |amplitude| is below this (amplitude unit of ecg) are written in lower case in
%     pattern (e.g. "qRs"); [] (default): all upper case.
%
% Outputs:
%   w: Struct with the fields names (1xK cell array of char, in time order), and per wave
%     the 1xK row vectors sign (+1 or -1), onset, peak, offset (1-based sample indexes),
%     amp (signed, against the level), area (signed, amplitude unit x ms) and dur (ms);
%     pattern (char: the names joined, e.g. "RSR'", or "qRs" with small_below) and
%     polarity_code (0, +-1, +-2). An absent complex (absent=true) gives no wave (empty
%     fields, code 0); a NaN onset, offset or level, or a window outside the signal or
%     reversed, gives empty fields and code NaN.
%   Errors: ecg_qrs_wave_labels:kind, :qs_as and :ref, with the messages of the Python
%   version.
%
% Example:
%   % QRS of an average beat (uV) delimited by its delineated onset and offset, against the
%   % isoelectric level; deflections under 20 uV or 10 ms do not count, under 100 uV are
%   % written in lower case
%   w = ecg_qrs_wave_labels(beat, fs, qrs_on, qrs_off, ref=iso_level, min_amp=20, ...
%       min_dur_ms=10, small_below=100);
%   w.pattern        % e.g. 'qRs'
%   w.amp            % signed amplitudes of q, R and s (uV)
%
% References:
%   ecg-diagnosis project (2026), the neutral measurement layer,
%   ecg_diagnosis/measure/waves.py (split_qrs, split_wave, Deflections) and
%   more_polarity_code.py (polarity_code).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026 (v5.1.0): Rule 6 of the help: a complex without a positive wave is one wave named
%       qs_as (the help described a "QS", "S'" naming of a notched QS that rule 3 never
%       produces); the unreachable naming branch removed, results unchanged
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    ecg {mustBeNumeric}
    fs (1,1) {mustBeNumeric}
    onset {mustBeNumeric}
    offset {mustBeNumeric}
    opts.kind (1,:) char = 'qrs'
    opts.ref {mustBeNumeric} = []
    opts.min_amp (1,1) {mustBeNumeric} = 0
    opts.min_dur_ms (1,1) {mustBeNumeric} = 0
    opts.min_area (1,1) {mustBeNumeric} = 0
    opts.join (1,1) logical = true
    opts.qs_as (1,:) char = 'QS'
    opts.zero_tol (1,1) {mustBeNumeric} = 0
    opts.terminal_return {mustBeNumeric} = []
    opts.j_level_ms (1,1) {mustBeNumeric} = 20
    opts.name (1,:) char = 'P'
    opts.absent (1,1) logical = false
    opts.small_below {mustBeNumeric} = []
end
if ~any(strcmp(opts.kind, {'qrs', 'wave'}))
    error('ecg_qrs_wave_labels:kind', 'kind must be ''qrs'' or ''wave''');
end
if ~any(strcmp(opts.qs_as, {'QS', 'Q', 'S'}))
    error('ecg_qrs_wave_labels:qs_as', 'qs_as must be ''QS'', ''Q'' or ''S''');
end
fs = double(fs);
prime = char(8242);
% An absent complex was looked for and is not there: no wave, polarity code 0.
if opts.absent
    w = result({}, zeros(0, 6), fs, 0, opts.small_below);
    return
end
x = double(ecg(:)).';
lvl = piecewise_level(opts.ref, 'ecg_qrs_wave_labels');
[ok, t0, t1] = piecewise_window(x, onset, offset);
% A missing bound or level, or an unusable window: not measured, polarity code NaN.
if isempty(lvl) || ~ok
    w = result({}, zeros(0, 6), fs, NaN, opts.small_below);
    return
end
parts = split(x, fs, t0, t1, lvl, opts.min_amp, opts.min_dur_ms, opts.min_area, opts.join, opts.zero_tol);
if strcmp(opts.kind, 'qrs')
    parts = drop_unreturned_tail(parts, x, fs, t1, lvl, opts.terminal_return, opts.j_level_ms, opts.join);
    names = name_qrs(parts, opts.qs_as, prime);
else
    names = cell(1, size(parts, 1));
    for i = 1 : size(parts, 1)
        names{i} = [opts.name, repmat(prime, 1, i - 1)];
    end
end
% Polarity code: the sign of the first wave, doubled when both signs are present; 0 without a wave.
if isempty(parts)
    polarity = 0;
else
    both = any(parts(:, 1) > 0) && any(parts(:, 1) < 0);
    polarity = parts(1, 1) * (1 + both);
end
w = result(names, parts, fs, polarity, opts.small_below);
end

function out = pieces(x, t0, t1, lvl, zero_tol)
% The stretches of constant sign of (signal - level) on [t0, t1]: rows [sign, onset, offset, peak, amp, area].
% Ties are broken by time order (the earlier knot), so that the result does not depend on the scan order or the
% platform.
% Signal minus level at the knots; a value within zero_tol of the level lies on it (sign 0).
pts = piecewise_breakpoints(t0, t1);
d = zeros(1, numel(pts));
for i = 1 : numel(pts)
    d(i) = piecewise_sample(x, pts(i)) - piecewise_level_at(lvl, pts(i));
end
d(abs(d) <= zero_tol) = 0;
sgn = (d > 0) - (d < 0);
% Steps (sign, start, end, value at start, value at end) between knots; a step whose ends have opposite signs
% is cut at its exact (linear) crossing of the level.
steps = zeros(0, 5);
for i = 1 : numel(pts) - 1
    ta = pts(i);
    tb = pts(i + 1);
    da = d(i);
    db = d(i + 1);
    if sgn(i) * sgn(i + 1) < 0
        xc = ta + (tb - ta) * da / (da - db);
        steps(end + 1, :) = [sgn(i), ta, xc, da, 0]; %#ok<AGROW>
        steps(end + 1, :) = [sgn(i + 1), xc, tb, 0, db]; %#ok<AGROW>
    else
        % A step that starts on the level takes the sign of its end.
        if sgn(i) ~= 0
            s = sgn(i);
        else
            s = sgn(i + 1);
        end
        steps(end + 1, :) = [s, ta, tb, da, db]; %#ok<AGROW>
    end
end
% Consecutive steps of one sign form one piece: areas (trapezoids, unit x samples) add up, the peak is the
% knot farthest from the level (the earlier one on a tie).
out = zeros(0, 6);
for i = 1 : size(steps, 1)
    s = steps(i, 1);
    ta = steps(i, 2);
    tb = steps(i, 3);
    da = steps(i, 4);
    db = steps(i, 5);
    a = (da + db) / 2 * (tb - ta);
    if abs(da) >= abs(db)
        pk_t = ta;
        pk_v = da;
    else
        pk_t = tb;
        pk_v = db;
    end
    if ~isempty(out) && out(end, 1) == s
        p = out(end, :);
        if abs(pk_v) > abs(p(5))
            out(end, :) = [s, p(2), tb, pk_t, pk_v, p(6) + a];
        else
            out(end, :) = [s, p(2), tb, p(4), p(5), p(6) + a];
        end
    else
        out(end + 1, :) = [s, ta, tb, pk_t, pk_v, a]; %#ok<AGROW>
    end
end
end

function parts = split(x, fs, t0, t1, lvl, min_amp, min_dur_ms, min_area, join, zero_tol)
% Unnamed waves, rows [sign, onset, peak, offset, amp, area in unit x ms] on [t0, t1].
k = 1000 / fs; % ms per sample
groups = zeros(0, 6); % each row: [sign, onset, offset, peak, amp, area]
pending_start = []; % onset of the pieces that do not count, seen before the first wave
pc = pieces(x, t0, t1, lvl, zero_tol);
for i = 1 : size(pc, 1)
    sg = pc(i, 1);
    onset = pc(i, 2);
    offset = pc(i, 3);
    peak = pc(i, 4);
    amp = pc(i, 5);
    area = pc(i, 6);
    % A piece counts when it is off the level, meets the three minima and has a nonzero peak (so that with all
    % minima 0 a piece without any excursion is still not a wave).
    counts = sg ~= 0 && abs(amp) >= min_amp && (offset - onset) * k >= min_dur_ms ...
        && abs(area) * k >= min_area && abs(amp) > 0;
    % A piece that does not count is no wave: with join it extends the wave before it; before the first wave
    % its onset is kept for the first wave.
    if ~counts
        if ~isempty(groups) && join
            groups(end, 3) = offset;
        elseif isempty(groups) && isempty(pending_start)
            pending_start = onset;
        end
        continue
    end
    % Same sign as the previous wave, with only pieces that do not count between: one wave (a notched R is one R).
    if ~isempty(groups) && groups(end, 1) == sg
        groups(end, 3) = offset;
        groups(end, 6) = groups(end, 6) + area;
        if abs(amp) > abs(groups(end, 5))
            groups(end, 4) = peak;
            groups(end, 5) = amp;
        end
    else
        % With join, the first wave starts at the first leading piece, so the waves tile the complex.
        if join && isempty(groups) && ~isempty(pending_start)
            start = pending_start;
        else
            start = onset;
        end
        groups(end + 1, :) = [sg, start, offset, peak, amp, area]; %#ok<AGROW>
    end
end
% Reorder to [sign, onset, peak, offset, amp, area], area in unit x ms.
parts = [groups(:, 1), groups(:, 2), groups(:, 4), groups(:, 3), groups(:, 5), groups(:, 6) * k];
end

function j = j_level(x, fs, t1, lvl, j_level_ms)
% Mean of (signal - level) at t1 and the whole-sample steps after it up to j_level_ms (the J level of rule 5),
% over the samples that lie inside the record; [] when none does.
n = max(1, round(j_level_ms * fs / 1000)); % samples in j_level_ms (round half away from zero), at least one
total = 0;
count = 0;
for i = 0 : n
    if piecewise_inside(x, t1 + i)
        total = total + (piecewise_sample(x, t1 + i) - piecewise_level_at(lvl, t1 + i));
        count = count + 1;
    end
end
if count == 0
    j = [];
else
    j = total / count;
end
end

function parts = drop_unreturned_tail(parts, x, fs, t1, lvl, terminal_return, j_level_ms, join)
% Rule 5 of the help on the unnamed waves of split: drop a last wave that does not turn back.
% Off, or a single wave: nothing to drop.
if isempty(terminal_return) || size(parts, 1) < 2
    return
end
j = j_level(x, fs, t1, lvl, j_level_ms);
last = parts(end, :);
% The last wave is kept when its peak stands at least terminal_return beyond the J level on its own side
% (sign x (amp - J)), or when the J level cannot be read.
if isempty(j) || last(1) * (last(5) - j) >= terminal_return
    return
end
parts = parts(1 : end - 1, :);
% With join, the wave before it takes its offset, so the waves still tile the complex.
if join
    parts(end, 4) = last(4);
end
end

function names = name_qrs(parts, qs_as, prime)
% QRS names in time order (rule 6 of the help).
n = size(parts, 1);
names = cell(1, n);
% No positive wave: one negative wave (neighboring negative pieces are one wave, rule 3), named qs_as.
if ~any(parts(:, 1) > 0)
    names(:) = {qs_as};
    return
end
% The n-th positive wave is R with n - 1 primes; a negative wave before the first R is Q, after it S with as many
% primes as S waves before it.
r_seen = 0;
s_seen = 0;
for i = 1 : n
    if parts(i, 1) > 0
        names{i} = ['R', repmat(prime, 1, r_seen)];
        r_seen = r_seen + 1;
    elseif r_seen == 0
        names{i} = 'Q';
    else
        names{i} = ['S', repmat(prime, 1, s_seen)];
        s_seen = s_seen + 1;
    end
end
end

function w = result(names, parts, fs, polarity, small_below)
% The output struct: per-wave row vectors, the duration from onset to offset (ms), the pattern and the polarity code.
if isempty(names)
    names = cell(1, 0);
end
col = cell(1, 6);
for i = 1 : 6
    col{i} = reshape(parts(:, i), 1, []);
end
pattern = '';
for i = 1 : numel(names)
    if ~isempty(small_below) && abs(parts(i, 5)) < small_below
        pattern = [pattern, lower(names{i})]; %#ok<AGROW>
    else
        pattern = [pattern, names{i}]; %#ok<AGROW>
    end
end
w = struct('names', {names}, 'sign', col{1}, 'onset', col{2}, 'peak', col{3}, 'offset', col{4}, ...
    'amp', col{5}, 'area', col{6}, 'dur', (col{4} - col{2}) * 1000 / fs, 'pattern', pattern, ...
    'polarity_code', polarity);
end
