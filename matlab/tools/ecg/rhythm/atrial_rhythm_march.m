function out = atrial_rhythm_march(times, fs, n_samples, opts)
% atrial_rhythm_march - Regular atrial rhythm ('marching out' the P waves) through detected atrial events.
%
%   Finds the regular atrial rhythm that best explains a set of detected
%   atrial events, allowing P waves hidden in the QRS complexes, ST segments
%   and T waves, and ignoring spurious detections. 'The hidden P waves can be
%   found by measuring the regularity of the atrial rhythm (the P-P
%   interval)' (Emory report, p. 93); 'Measure the P-P interval. The P-P
%   interval is regular in all the blocks. If you measure the P-P interval,
%   you will be able to track the P waves' (Emory report, p. 94). The
%   function does with the detected events what the reader does with
%   calipers:
%   1. Candidate atrial cycles: every difference between two events divided
%      by k = 1 .. max_divisor, within pp_range_ms, rounded to an even number
%      of samples; a cycle that rounds to 0 samples (fs below about 3.3 Hz
%      with the default 300 ms) is dropped, as the march could not advance.
%   2. For every cycle T and every event taken as the anchor, march forward
%      and backward: the next P wave is expected one cycle after the previous
%      one (the previous hit, or the previous expected position when it was
%      missed, so that a slow drift of the rate is followed); the nearest
%      event beyond the previous position within the tolerance (tol_pct of
%      T, at least tol_min_ms) is a hit (so that every step advances, also
%      for a tolerance at or above the cycle), else the position is a miss,
%      excused when it lies in hidden
%      (where a P wave can be hidden) or within edge_ms of the ends of the
%      record (where the detector does not look).
%   3. Score = hits - excused_cost x excused misses - miss_cost x unexcused
%      misses - extra_cost x events off the rhythm (so that a rhythm at a
%      multiple of the true cycle, through every other P wave, does not win);
%      the best (cycle, anchor) wins.
%   4. Accepted when the hits number at least min_hits and min_hit_share of
%      the grid positions, the events on the rhythm at least min_event_share
%      of all events, the unexcused misses at most max_miss_share of the
%      positions (at least one allowed), and every cycle of consecutive hits
%      lies within the tolerance of their median (the constant rate of sinus
%      rhythm, 'varies by < 0.16sec or < 10%', Emory report, p. 60).
%
%   Typical use: the P onsets found by an atrial peak detector on the QRS-T
%   canceled residual of a 12-lead ECG, with hidden marking the QRS-T
%   samples; an accepted rhythm faster than the ventricles points to
%   non-conducted P waves (second-degree or complete AV block) and gives
%   the positions of the P waves that the detector could not see.
%
%   Event times and grid positions are 1-based samples at fs (Hz); durations
%   are in ms. Fewer than two events give no rhythm (not accepted, cycle
%   NaN). The search is exhaustive (every candidate cycle from every
%   anchor; the candidate cycles alone grow with the square of the number
%   of events), so it is meant for the tens of events of a standard 10 s
%   record.
%
% Syntax:
%   out = atrial_rhythm_march(times, fs, n_samples)
%   out = atrial_rhythm_march(times, fs, n_samples, Name=Value)
%
% Inputs:
%   times: 1-based samples of the detected atrial events (e.g. P onsets),
%       any order and orientation.
%   fs: Sampling frequency (Hz).
%   n_samples: Length of the record (samples).
%   Name-Value options (defaults in brackets):
%       hidden: Logical per sample, true where a P wave may be hidden and
%           not detected (QRS complexes, ST segments, T waves); n_samples
%           long (an error otherwise) [[]: none].
%       pp_range_ms: Range of the atrial cycle (ms; 200 to 30 per minute,
%           below the flutter band) [[300 2000]].
%       max_divisor: Event differences are divided by 1 .. this [3].
%       tol_pct, tol_min_ms: Tolerance of an expected position (% of the
%           cycle, at least tol_min_ms), and the largest deviation of a
%           cycle of consecutive hits from their median [10, 40].
%       edge_ms: Misses within this distance of the ends are excused [100].
%       excused_cost, miss_cost, extra_cost: Score cost of an excused miss,
%           an unexcused miss and an event off the rhythm [0.25, 2, 0.5].
%       min_hits, min_hit_share, min_event_share, max_miss_share:
%           Acceptance limits (see the description) [3, 0.5, 0.6, 0.15].
%
% Outputs:
%   out: Struct with fields
%       accepted: Logical.
%       cycle_ms: Median cycle of consecutive hits (ms), or NaN.
%       grid: Row vector of the grid positions (1-based samples).
%       event: Per grid position the index of the event that hits it in
%           the sorted times (1-based), NaN for a miss.
%       hidden: Per grid position true for an excused miss.
%       on_grid: Logical per sorted event: it hits the grid.
%       times: The sorted events (row vector).
%       hits, misses, excused: Counts.
%       score: Score of the best rhythm (-Inf when none).
%
% Example:
%   % 10 s at 500 Hz, P waves every 800 ms (75 per minute); two of them lie
%   % in a QRS-T complex and were not detected, and one spurious event
%   % (sample 2000) was detected between two P waves.
%   fs = 500; n = 5000;
%   p = 101 : 400 : 4901;
%   times = [setdiff(p, [1301 2901]), 2000];
%   hidden = false(1, n);
%   hidden([1251:1350, 2851:2950]) = true;
%   out = atrial_rhythm_march(times, fs, n, hidden=hidden);
%   % out.accepted is true and out.cycle_ms is 800; the grid puts the two
%   % hidden P waves at samples 1301 and 2901 (out.hidden), and the event
%   % at sample 2000 is off the rhythm (out.on_grid false for it).
%
% References:
%   M. Fatemi, An Overview of Electrocardiography: Devices, Features and
%   Diagnosis (Emory report, 2016), pp. 60, 93-94 (constant PP interval;
%   hidden P waves found from the regularity of the atrial rhythm).
%   Kusumoto FM, Schoenfeld MH, Barrett C, et al. 2018 ACC/AHA/HRS Guideline
%   on the Evaluation and Management of Patients With Bradycardia and Cardiac
%   Conduction Delay. Circulation 2019;140:e382-e482.
%   doi:10.1161/CIR.0000000000000628 (Table 3: second-degree blocks defined
%   on 'P waves with a constant rate').
%   No published source gives the cycle range, the tolerances, the costs or
%   the acceptance limits; they are parameters.
%   Page numbers are PDF page indices.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project, R90),
%       kept in sync with it
%   2026: hidden must have n_samples samples (an error; a shorter mask was
%       indexed out of range or clipped silently)
%   2026: Candidate cycles below 2 samples (a cycle rounded to 0 at a very
%       low fs) are dropped; the march never advanced with them and the
%       call hung; in MATLAB, no candidate cycle gives no rhythm (the cycle
%       loop ran once on an empty cycle and errored)
%   2026 (v5.1.0): A hit must lie beyond the previous position in the
%       marching direction: with a tolerance at or above the cycle
%       (tol_pct >= 100, or tol_min_ms at or above a candidate cycle) the
%       nearest event could be the one the step started from and the call
%       never returned; results unchanged where the tolerance is below the
%       cycle
%   2026 (v5.1.0): Help and comments only (code unchanged): references to
%       internal review records removed; the text states each change.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    times {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    n_samples (1,1) double
    opts.hidden = []
    opts.pp_range_ms (1,2) double = [300 2000]
    opts.max_divisor (1,1) double = 3
    opts.tol_pct (1,1) double = 10
    opts.tol_min_ms (1,1) double = 40
    opts.edge_ms (1,1) double = 100
    opts.excused_cost (1,1) double = 0.25
    opts.miss_cost (1,1) double = 2
    opts.extra_cost (1,1) double = 0.5
    opts.min_hits (1,1) double = 3
    opts.min_hit_share (1,1) double = 0.5
    opts.min_event_share (1,1) double = 0.6
    opts.max_miss_share (1,1) double = 0.15
end

% internally 0-based samples, as the Python reference
ts = sort(double(times(:)).');
t = ts - 1;
nt = numel(t);
n = fix(n_samples);
if isempty(opts.hidden)
    hid = [];
else
    hid = logical(opts.hidden(:).');
    if numel(hid) ~= n
        error('atrial_rhythm_march:hidden', 'hidden has %d samples, n_samples is %d', numel(hid), n);
    end
end
out = struct('accepted', false, 'cycle_ms', NaN, 'grid', zeros(1, 0), 'event', zeros(1, 0), ...
    'hidden', false(1, 0), 'on_grid', false(1, nt), 'times', ts, 'hits', 0, 'misses', 0, ...
    'excused', 0, 'score', -Inf);
% One event has no cycle.
if nt < 2
    return
end
% Step 1: candidate cycles (samples), every event difference divided by 1 .. max_divisor within the PP range,
% rounded to the nearest even number of samples. A cycle below 2 samples (0) is dropped: the march would not
% advance.
lo = opts.pp_range_ms(1)*fs/1000;
hi = opts.pp_range_ms(2)*fs/1000;
edge = np_round(opts.edge_ms*fs/1000);
cyc = zeros(1, 0); % a row, so that the loop over the cycles runs zero times when there is none
for i = 1 : nt
    for j = i + 1 : nt
        d = t(j) - t(i);
        for k = 1 : opts.max_divisor
            if lo <= d/k && d/k <= hi
                c = np_round(d/k/2)*2;
                if c >= 2
                    cyc(end + 1) = c; %#ok<AGROW>
                end
            end
        end
    end
end
cyc = unique(cyc); % sorted ascending
% Steps 2 and 3: march every candidate cycle from every anchor and score it. Distinct events on the grid are
% counted for the extra cost (an event may hit two positions). On a tie the first (shortest cycle, earliest anchor)
% is kept.
found = false;
for T = cyc
    tol = max(opts.tol_pct/100*T, opts.tol_min_ms*fs/1000);
    for a = 1 : nt
        [gpos, gev, gexc] = march(t, a, T, tol, n, hid, edge);
        isHit = gev >= 0;
        hits = sum(isHit);
        exc = sum(~isHit & gexc);
        mis = sum(~isHit & ~gexc);
        nhit = numel(unique(gev(isHit)));
        sc = hits - opts.excused_cost*exc - opts.miss_cost*mis - opts.extra_cost*(nt - nhit);
        if ~found || sc > best.sc + 1e-9 % better by more than rounding; a tie keeps the first
            found = true;
            best = struct('sc', sc, 'T', T, 'gpos', gpos, 'gev', gev, 'gexc', gexc, ...
                'hits', hits, 'exc', exc, 'mis', mis);
        end
    end
end
if ~found
    return
end
grid = best.gpos;
ev = best.gev; % 0-based, -1 for a miss
hd = ev < 0 & best.gexc;
on = false(1, nt);
on(ev(ev >= 0) + 1) = true; % -1: a miss; + 1: ev holds 0-based event numbers
% Step 4: the cycles between consecutive hits, their median (the nominal cycle when no two hits are consecutive),
% and whether each lies within the tolerance of that median.
both = ev(1 : end - 1) >= 0 & ev(2 : end) >= 0;
dg = diff(grid);
cons = dg(both);
if ~isempty(cons)
    mc = median(cons);
    cyc_ms = mc*1000/fs;
    tol_c = max(opts.tol_pct/100*mc, opts.tol_min_ms*fs/1000);
    var_ok = all(abs(cons - mc) <= tol_c);
else
    cyc_ms = best.T*1000/fs;
    var_ok = true;
end
% Acceptance limits; at least one unexcused miss is always allowed.
m = numel(grid);
acc = best.hits >= opts.min_hits && best.hits >= opts.min_hit_share*m && ...
    sum(on) >= opts.min_event_share*nt && best.mis <= max(1, opts.max_miss_share*m) && var_ok;
evm = ev + 1;
evm(ev < 0) = NaN;
out.accepted = acc;
out.cycle_ms = cyc_ms;
out.grid = grid + 1;
out.event = evm;
out.hidden = hd;
out.on_grid = on;
out.hits = best.hits;
out.misses = best.mis;
out.excused = best.exc;
out.score = best.sc;
end

function [pos, ev, exc] = march(t, anchor, T, tol, n, hidden, edge)
% march - The grid of one candidate rhythm: from the event t(anchor), step one cycle T forward, then backward, until
% the record ends (0-based samples 0 .. n - 1). At each expected position the nearest event within tol is a hit and
% the next step starts from it; otherwise the position is a miss and the next step starts from the expected
% position. A miss is excused when it falls in hidden or within edge samples of either end. Returns, sorted by
% position, the positions (0-based samples), the 0-based index of the event hit (-1 for a miss) and the excused
% flags.
pos = t(anchor); ev = anchor - 1; exc = false;
% Step one cycle at a time from the anchor, forward then backward, until the record ends.
for direction = [1 -1]
    prev = t(anchor);
    while true
        e = prev + direction*T;
        if e < 0 || e >= n
            break
        end
        d = abs(t - e);
        % Only an event beyond the previous position can be the next P wave: every step advances (with a
        % tolerance at or above the cycle the nearest event could be the one the step started from).
        d(direction*(t - prev) <= 0) = Inf;
        [dmin, j] = min(d);
        % A hit: the next step starts from the event itself, so a slow drift of the rate is followed.
        if dmin <= tol
            pos(end + 1) = t(j); ev(end + 1) = j - 1; exc(end + 1) = false; %#ok<AGROW>
            prev = t(j);
        else
            % A miss, excused where a P wave can be hidden or near the ends, where the detector does not look.
            k = np_round(e); % 0-based; may round to n: clipped for hidden
            x = (~isempty(hidden) && hidden(min(max(k, 0), n - 1) + 1)) || k < edge || k >= n - edge;
            pos(end + 1) = e; ev(end + 1) = -1; exc(end + 1) = x; %#ok<AGROW>
            prev = e;
        end
    end
end
[pos, order] = sort(pos); % stable, as Python's list.sort
ev = ev(order);
exc = exc(order);
end
