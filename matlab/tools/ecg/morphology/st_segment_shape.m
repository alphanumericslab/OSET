function res = st_segment_shape(x, fs, j_index, params, opts)
% st_segment_shape - Shape of the ST segment of one lead: slope, curvature, course after J, Brugada type.
%
%   Describes the ST segment of one lead of an average beat: slope, curvature (straight, concave
%   upward, concave downward), the course of the ST segment in the 100 ms after the J point
%   (ascending, horizontal, descending), and the right-precordial Brugada morphology (coved,
%   saddleback, other).
%     - slope: change of the level over the segment (J + skip_ms to the ST end); upsloping /
%       horizontal / downsloping by +-horizontal_uV (no document prints slope limits; the limit
%       is a choice of this implementation).
%     - curvature: the largest signed deviation of the (smoothed) segment from the chord between
%       its ends ('sagitta'); straight within +-straight_uV, concave upward when below the chord,
%       concave downward (convex, 'domed') above.
%     - after J: ST level change from the J point to J + after_j_ms: 'Horizontal ST segment after
%       J wave (ST-segment elevation <= 0.1 mV within 100 ms after J point ...)' (J-wave
%       syndromes consensus report, Antzelevitch et al. 2016, p. 13, after Tikkanen et al. 2011):
%       ascending when it rises more than after_j_rise_uV; descending when it falls more than
%       after_j_fall_uV (a choice of this implementation); horizontal otherwise.
%     - Brugada morphology (J-wave syndromes consensus report, p. 3): coved = J elevated by at
%       least coved_min_elev_uV (default []: the value of brugada_min_elev_uV, 50 uV) followed by
%       a descending, convex ST without a trough into a negative T (the segment from J to the T
%       peak bulges above its chord by more than coved_convex_uV: 'coved', 'domed'; 'convex
%       (rounded upward)', Fatemi 2016, p. 46). The label is the shape only: the report's type 3
%       is 'either a saddleback or coved appearance with an ST-segment elevation < 1 mm', so a
%       coved ST exists below 2 mm. The type 1 criterion ('coved ST-segment elevation >= 2 mm',
%       200 uV at J) is an amplitude test that the diagnostic rule applies on top of the shape,
%       against its own isoelectric level: test res.j_uV >= 200 (or the caller's ST-J
%       measurement) beside strcmp(res.brugada, 'coved'), or pass coved_min_elev_uV = 200 to
%       fold the test into the label (the 5.0.0 behavior). Saddleback (type 2) = J elevated by at least
%       brugada_min_elev_uV (type 2 'ST-segment elevation >= 0.5 mm', 50 uV), a trough (at least
%       monotone_tol_uV below the J level and below the T peak) that is itself elevated, at least
%       saddle_trough_min_uV above the level (the saddle-back's ST segment is an 'ST-segment
%       elevation': J-wave syndromes consensus report, p. 3, type 2 '>= 0.5 mm'; international
%       criteria for athletes, Drezner et al. 2017, p. 21, types 2 and 3), then a positive T
%       ('positive T wave in V2 and variable morphology V1', same page;
%       saddleback_needs_positive_t true, the default. false accepts any T: the trace must then
%       rise by at least monotone_tol_uV after the trough, the hump of the saddle, which with a
%       positive T is the T wave itself); other otherwise. The convexity and elevated-trough conditions keep the isoelectric ST
%       after a small terminal QRS notch of a normal V2 from being read as a saddle-back.
%   All levels are measured on the beat smoothed by a centered moving average (smooth_ms) and
%   referred to the given level (opts.level, typically the QRS-onset level; default 0). Typical use: on V1-V3 of the average beat
%   for the Brugada pattern, and on every lead for the ST slope and course in ischaemia and
%   early repolarization.
%
% Syntax:
%   res = st_segment_shape(x, fs, j_index)
%   res = st_segment_shape(x, fs, j_index, params)
%   res = st_segment_shape(..., st_end=st_end, t_peak=t_peak, level=level)
%
% Inputs:
%   x: one lead of an average beat (uV), vector of any orientation
%   fs: sampling frequency (Hz)
%   j_index: the J point (QRS offset), sample index (1-based)
%   params: struct of overrides of the defaults (optional; [] for none):
%       skip_ms (0): start of the segment after the J point (ms)
%       st_default_ms (80): ST end when no T onset is given: J + this, before the T peak (ms)
%       horizontal_uV (50): |level change over the segment| within this: horizontal (uV)
%       straight_uV (20): |sagitta| within this: straight (uV)
%       after_j_ms (100): J-wave consensus report p. 13 'within 100 ms after J point' (ms)
%       after_j_rise_uV (100): J-wave consensus report p. 13 '<= 0.1 mV' (uV)
%       after_j_fall_uV (50): fall that makes the course descending (uV; chosen)
%       brugada_min_elev_uV (50): J elevation of a saddle-back; J-wave consensus report p. 3,
%           type 2 'ST-segment elevation >= 0.5 mm' (uV)
%       coved_min_elev_uV ([]): J elevation of a coved ST (uV). [] (default): the value of
%           brugada_min_elev_uV (the shape only; J-wave consensus report p. 3, type 3 'saddleback
%           or coved appearance with an ST-segment elevation < 1 mm'). 200: the type 1 limit
%           ('coved ST-segment elevation >= 2 mm') folded into the label, the default of OSET 5.0.0
%       saddleback_needs_positive_t (true): a saddle-back needs a positive T (J-wave consensus
%           report p. 3, type 2 'positive T wave in V2'). false: any T; the trace must rise by at
%           least monotone_tol_uV after the trough
%       monotone_tol_uV (15): a rise smaller than this does not break 'descending' (uV)
%       coved_convex_uV (20): a coved ST bulges above the chord from J to the T peak by more
%           than this (uV; the straight_uV limit of the curvature); [] for no convexity test
%       saddle_trough_min_uV (50): the trough of a saddle-back lies at least this above the
%           level: its ST segment is elevated (uV); [] for > 0
%       smooth_ms (8): moving average before all measures (ms)
%       shape_min_samples (3): the shape measures need the endpoints of the segment this many
%           sample intervals apart
%   Name-Value options:
%   st_end: end of the ST segment (T onset), sample index (1-based); [] or NaN (default):
%       J + st_default_ms, but not past the T peak
%   t_peak: T peak, sample index (1-based); needed for the Brugada morphology; [] or NaN
%       (default) for none
%   level: reference level (uV; the QRS-onset level); default 0
%
% Outputs:
%   res: struct with the fixed fields
%       j_uV, end_uV, change_uV: levels against level and their difference (uV)
%       slope: 'upsloping' / 'horizontal' / 'downsloping'
%       sagitta_uV (uV) and curvature: 'straight' / 'concave_up' / 'concave_down'
%       after_j: 'ascending' / 'horizontal' / 'descending' ([] when the beat ends earlier)
%       brugada: 'coved' / 'saddleback' / 'other' ([] without a T peak; the shape only: Brugada
%           type 1 also needs j_uV >= 200 uV, which the caller tests)
%   end_uV, change_uV and sagitta_uV are NaN, and slope and curvature [], when the endpoints of
%   the segment are fewer than shape_min_samples sample intervals apart (the default of 3
%   requires 4 samples, both endpoints included).
%   Errors: st_segment_shape:nan, 'beat contains NaN', when any sample of x is NaN,
%   in the window or not (checked before the window);
%   st_segment_shape:j when the J point is missing.
%
% References:
%   C. Antzelevitch et al., J-Wave syndromes expert consensus conference report, J Arrhythm
%   2016;32:315-339, doi:10.1016/j.joa.2016.07.002 (pp. 3, 13).
%   J. T. Tikkanen et al., Early repolarization: electrocardiographic phenotypes associated with
%   favorable long-term outcome, Circulation 2011;123:2666-2673,
%   doi:10.1161/CIRCULATIONAHA.110.014068.
%   K. Thygesen et al., Fourth universal definition of myocardial infarction (2018), Eur Heart J
%   2019;40:237-269, doi:10.1093/eurheartj/ehy462 ('horizontal or downsloping ST-depression').
%   J. A. Drezner et al., International criteria for electrocardiographic interpretation in
%   athletes, Br J Sports Med 2017;51:704-731, doi:10.1136/bjsports-2016-097331 (p. 21).
%   M. Fatemi, An Overview of Electrocardiography: Devices, Features and Diagnosis, report
%   supervised by R. Sameni, 2016 (p. 46: the shapes of an elevated ST segment).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project); coved needs a convex ST and
%         saddle-back an elevated trough (before: any trough above 0 uV); a beat with a NaN sample
%         raises st_segment_shape:nan; fixed field set (NaN for a missing number)
%   2026: Python arguments in the MATLAB order: params is the 4th positional argument, st_end, t_peak and level
%         keyword-only (Python before: st_end, t_peak, level and params positional, in that order)
%   2026: coved_min_elev_uV (default 200 uV, Brugada type 1 'coved ST-segment elevation >= 2 mm'): a coved ST
%         needs this J elevation (before: brugada_min_elev_uV, the 50 uV type 2 floor); saddle-back unchanged
%   2026 (v5.1.0): coved_min_elev_uV defaults to [], the value of brugada_min_elev_uV (50 uV): 'coved' is the
%         shape, and the 2 mm of the type 1 criterion is the caller's amplitude test (5.0.0: 200 uV; pass 200
%         for it). New saddleback_needs_positive_t (default true, as before; false accepts a saddle-back with a
%         negative or flat T)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    j_index
    params = []
    opts.st_end = []
    opts.t_peak = []
    opts.level (1,1) double = 0.0
end
st_end = opts.st_end;
t_peak = opts.t_peak;
level = opts.level;
defaults = struct('skip_ms', 0.0, 'st_default_ms', 80.0, 'horizontal_uV', 50.0, 'straight_uV', 20.0, ...
    'after_j_ms', 100.0, 'after_j_rise_uV', 100.0, 'after_j_fall_uV', 50.0, ...
    'brugada_min_elev_uV', 50.0, 'coved_min_elev_uV', [], 'monotone_tol_uV', 15.0, 'coved_convex_uV', 20.0, ...
    'saddle_trough_min_uV', 50.0, 'saddleback_needs_positive_t', true, 'smooth_ms', 8.0, 'shape_min_samples', 3);
p = merge_params(defaults, params);
x = beat_array(x, 'st_segment_shape');
n = numel(x);
j = as_index(j_index, n);
tp = as_index(t_peak, n);
if isnan(j)
    error('st_segment_shape:j', 'st_segment_shape: the J point is required');
end
y = smooth_reflect(x, fs, p.smooth_ms) - level;
% Segment: J + skip_ms to the T onset; without a T onset, J + st_default_ms but not past the T
% peak.
a = min(j + n_of(p.skip_ms, fs), n); % clipped into the beat
e = as_index(st_end, n);
if isnan(e)
    e = j + n_of(p.st_default_ms, fs);
    if ~isnan(tp) && tp > j
        e = min(e, tp);
    end
end
e = min(e, n); % clipped into the beat
res = struct('j_uV', y(j), 'end_uV', NaN, 'change_uV', NaN, 'slope', [], 'sagitta_uV', NaN, ...
    'curvature', [], 'after_j', [], 'brugada', []);
% Slope and curvature: the end-to-end change, and the largest signed deviation from the chord (the
% sagitta; positive above the chord, where the segment bulges upward: 'concave_down').
if e - a >= p.shape_min_samples
    seg = y(a : e);
    dev = seg - np_linspace(seg(1), seg(end), numel(seg));
    [~, k] = max(abs(dev));
    sag = dev(k);
    ch = seg(end) - seg(1);
    res.end_uV = seg(end);
    res.change_uV = ch;
    res.sagitta_uV = sag;
    if abs(ch) <= p.horizontal_uV
        res.slope = 'horizontal';
    elseif ch > 0
        res.slope = 'upsloping';
    else
        res.slope = 'downsloping';
    end
    if abs(sag) <= p.straight_uV
        res.curvature = 'straight';
    elseif sag > 0
        res.curvature = 'concave_down';
    else
        res.curvature = 'concave_up';
    end
end
% Course after J: the level change from J to J + after_j_ms (rise limit printed, 0.1 mV; fall
% limit chosen).
k = j + n_of(p.after_j_ms, fs);
if k <= n % J + after_j_ms must lie inside the beat
    ch = y(k) - y(j);
    if ch > p.after_j_rise_uV
        res.after_j = 'ascending';
    elseif ch < -p.after_j_fall_uV
        res.after_j = 'descending';
    else
        res.after_j = 'horizontal';
    end
end
% Brugada morphology on the segment from J to the T peak (needs a T peak at least 3 samples after
% J: local extrema and a monotone test need four samples; J to T peak is physiologically 100 ms or
% more, so this excludes only degenerate input).
if ~isnan(tp) && tp > j + 2
    seg = y(j : tp);
    t_amp = y(tp);              % T-peak level: negative for coved, positive for saddle-back
    elevated = seg(1) >= p.brugada_min_elev_uV;          % type 2 floor (saddle-back)
    % Coved floor: by default that of the saddle-back (the shape only; the 2 mm of type 1 is the caller's test)
    cmin = p.coved_min_elev_uV;
    if isempty(cmin)
        cmin = p.brugada_min_elev_uV;
    end
    coved_elevated = seg(1) >= cmin;
    [~, minima] = local_extrema(seg);
    % Descending: the trace never rises more than monotone_tol_uV above its running minimum.
    run_min = cummin(seg);
    descending = all(seg - run_min <= p.monotone_tol_uV);
    % A coved ST is convex ('domed', rounded upward): the segment from J to the T peak bulges
    % above its chord by more than coved_convex_uV; a saddle-back's ST (its trough) is itself
    % elevated, at least saddle_trough_min_uV above the level ([]: no convexity test, and a
    % trough above 0 uV suffices).
    cv = p.coved_convex_uV;
    convex = isempty(cv) || max(seg - np_linspace(seg(1), seg(end), numel(seg))) > cv;
    trough_min = p.saddle_trough_min_uV;
    if isempty(trough_min)
        trough_min = 0.0;
    end
    if coved_elevated && t_amp < 0 && descending && convex
        res.brugada = 'coved';
    % Saddle-back: an elevated trough lying at least monotone_tol_uV below both the J level and
    % the positive T peak; with saddleback_needs_positive_t false, below the highest level after
    % the trough (any T).
    elseif elevated && ~isempty(minima) && min(seg(minima)) > trough_min && ...
            seg(1) > min(seg(minima)) + p.monotone_tol_uV && saddle_rise(seg, minima, t_amp, p)
        res.brugada = 'saddleback';
    else
        res.brugada = 'other';
    end
end
end

function tf = saddle_rise(seg, minima, t_amp, p)
% saddle_rise - The rise after the trough of a saddle-back: the positive T peak (the end of seg) lies more than
% monotone_tol_uV above the trough; with saddleback_needs_positive_t false, the highest level after the (first
% lowest) trough does, whatever the sign of the T peak.
[trough, i] = min(seg(minima));
if p.saddleback_needs_positive_t
    tf = t_amp > 0 && t_amp > trough + p.monotone_tol_uV;
else
    tf = max(seg(minima(i) : end)) > trough + p.monotone_tol_uV;
end
end
