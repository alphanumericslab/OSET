function res = terminal_qrs_notch_slur(x, fs, qrs_onset, qrs_offset, params)
% terminal_qrs_notch_slur - End-QRS notch (J wave) or slur on the downslope of the terminal R wave.
%
%   Finds an end-QRS notch (J wave) or slur on the terminal R downslope of one lead of an average
%   beat, with its Jo (start) and Jp (peak of the notch, or onset of the slur) points and
%   amplitudes, after the early-repolarization consensus. The terminal positive wave of the QRS
%   (the last R or R') is followed from its peak to QRS offset + search_after_ms (the J wave may
%   lie at or just beyond an automatic QRS offset):
%     - notch: a positive deflection inscribed on the downslope: a local minimum (Jo) followed by
%       a local maximum (Jp) with Jp - Jo >= notch_min_uV, the whole notch above the QRS-onset
%       level;
%     - slur: an abrupt change of the downslope above the level: a knee where the slope magnitude
%       falls below knee_ratio of the steepest downslope within knee_ms of a stretch at least
%       abrupt_frac as steep, followed by a slowly falling stretch (faster than
%       st_slope_uV_per_ms) of at least slur_min_ms and slur_min_fall_uV that flattens into the
%       ST segment while still above the level and keeps its slope (half-way along it the fall
%       is still shoulder_frac as fast as at the knee: a shoulder, not the steady deceleration of
%       a normal downslope). The slur lies entirely above the baseline: a downslope that returns
%       to the level is not a slur, and a normal J point is a knee followed directly by the ST
%       segment. Jp = Jo = the onset of the slur (the knee).
%   Only the lower part of the downslope is searched (levels at most max_level_frac of the R
%   peak): a notch high on the R wave is a QRS notch, not an end-QRS notch.
%
%   Macfarlane et al. (2015, cited by the J-wave syndromes consensus report, Antzelevitch et al.
%   2016, p. 2) define Jp as 'the peak of an end QRS notch and/or the onset of an end QRS slur'
%   and Jo as its start; the limits above are not printed there and are choices of this
%   implementation (parameters). The notch is looked for first; a lead with a notch is not
%   tested for a slur.
%
% Syntax:
%   res = terminal_qrs_notch_slur(x, fs, qrs_onset, qrs_offset)
%   res = terminal_qrs_notch_slur(x, fs, qrs_onset, qrs_offset, params)
%
% Inputs:
%   x: one lead of an average beat (uV), vector of any orientation
%   fs: sampling frequency (Hz)
%   qrs_onset, qrs_offset: sample indices (1-based) of QRS onset and offset
%   params: struct of overrides of the defaults (optional; [] for none):
%       search_after_ms (20): beyond QRS offset (ms; chosen)
%       notch_min_uV (20): Jp - Jo of a notch (uV; chosen)
%       knee_ratio (0.35): slur onset: slope magnitude below this fraction of the steepest
%       knee_ms (8): ... within this time after a steep stretch (abrupt; ms)
%       abrupt_frac (0.6): 'steep' = at least this fraction of the steepest downslope
%       shoulder_frac (0.6): slope half-way along the slur / slope at the knee
%       st_slope_uV_per_ms (2): the slur ends where the fall is slower than this (uV/ms)
%       slur_min_ms (8): shortest slur (ms)
%       slur_min_fall_uV (30): smallest fall along the slur (uV)
%       max_level_frac (0.5): search the lower half of the R downslope
%       min_r_uV (100): a terminal R smaller than this is not 'prominent' (uV)
%       wave_min_uV (20): smallest deflection that counts as a wave in the QRS split (uV)
%       smooth_ms (4): moving average before the search (ms)
%       slur_min_samples (3): the downslope needs this many samples for the slur test
%   All limits are choices of this implementation.
%
% Outputs:
%   res: struct with the fixed fields
%       kind: 'notch', 'slur' or 'none' ([] when the lead has no terminal R wave to examine)
%       jo, jp: sample indices (1-based; NaN when not found)
%       jo_uV, jp_uV: levels against the QRS onset (uV; 0 for 'none', NaN when kind is [])
%   The error terminal_qrs_notch_slur:nan, 'beat contains NaN', is raised when any sample of x is
%   NaN, in the window or not (checked before the window).
%
% References:
%   P. W. Macfarlane et al., The early repolarization pattern: a consensus paper, J Am Coll
%   Cardiol 2015;66:470-477, doi:10.1016/j.jacc.2015.05.033.
%   C. Antzelevitch et al., J-Wave syndromes expert consensus conference report, J Arrhythm
%   2016;32:315-339, doi:10.1016/j.joa.2016.07.002.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in step with the
%       reviewed Python version
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

defaults = struct('search_after_ms', 20.0, 'notch_min_uV', 20.0, 'knee_ratio', 0.35, 'knee_ms', 8.0, ...
    'abrupt_frac', 0.6, 'shoulder_frac', 0.6, 'st_slope_uV_per_ms', 2.0, 'slur_min_ms', 8.0, ...
    'slur_min_fall_uV', 30.0, 'max_level_frac', 0.5, 'min_r_uV', 100.0, 'wave_min_uV', 20.0, ...
    'smooth_ms', 4.0, 'slur_min_samples', 3);
if nargin < 5
    params = [];
end
p = merge_params(defaults, params);
x = beat_array(x, 'terminal_qrs_notch_slur'); % error when a sample is NaN
n = numel(x);
on = as_index(qrs_onset, n);
off = as_index(qrs_offset, n);
res = struct('kind', [], 'jo', NaN, 'jp', NaN, 'jo_uV', NaN, 'jp_uV', NaN);
if isnan(on) || isnan(off) || off <= on
    return
end
% Levels against the raw sample at QRS onset; the terminal R is the last positive wave of the QRS.
base = x(on);
y = smooth_reflect(x, fs, p.smooth_ms) - base;
waves = split_signed(y(on : off), on, p.wave_min_uV);
waves = waves([waves.sign] > 0);
% No positive wave: nothing to examine (kind []); a small terminal R: examined and found without
% notch or slur.
if isempty(waves) || waves(end).amp < p.min_r_uV
    if ~isempty(waves)
        res.kind = 'none';
        res.jo_uV = 0.0;
        res.jp_uV = 0.0;
    end
    return
end
pk = waves(end).peak;
r_amp = waves(end).amp;
% Search from the R peak to QRS offset + search_after_ms; only levels up to max_level_frac of the
% R peak count.
stop = min(off + n_of(p.search_after_ms, fs), n); % not past the beat's last sample
seg = y(pk : stop);
cap = p.max_level_frac*r_amp;
% Notch: the first local minimum (Jo) above the level followed by a local maximum (Jp) in the
% lower part of the downslope, at least notch_min_uV higher.
[maxima, minima] = local_extrema(seg);
for m = minima
    later = maxima(maxima > m);
    if isempty(later)
        continue
    end
    q = later(1);
    if seg(m) > 0 && seg(q) <= cap && seg(q) - seg(m) >= p.notch_min_uV
        res.kind = 'notch';
        res.jo = pk + m - 1;
        res.jp = pk + q - 1;
        res.jo_uV = seg(m);
        res.jp_uV = seg(q);
        return
    end
end
% Slur (tested only without a notch): a knee of the downslope above the level (the slope
% magnitude falls below knee_ratio x the steepest downslope) followed by a slowly falling
% stretch (slope magnitude above st_slope_uV_per_ms) that lasts >= slur_min_ms and falls
% >= slur_min_fall_uV before the trace flattens into the ST segment (Jt).
% Slope of the smoothed trace (central differences), sign-flipped so that the falling limb is
% positive.
g = -np_gradient(y);
d = g(pk : stop)*fs/1000.0; % uV per ms, positive while falling
L = numel(d);
if L >= p.slur_min_samples
    [steep, k_steep] = max(d);
    % Knee: the first sample after the steepest point where the fall slows below knee_ratio x
    % steepest; the search stops once the trace is within notch_min_uV of the level (no slur
    % near the baseline).
    knee = NaN;
    for k = k_steep + 1 : L
        if seg(k) <= p.notch_min_uV
            break
        end
        if d(k) < p.knee_ratio*steep
            knee = k;
            break
        end
    end
    if ~isnan(knee)
        % Abrupt: the downslope was still steep (>= abrupt_frac x steepest) within knee_ms before
        % the knee.
        k0 = max(knee - n_of(p.knee_ms, fs), 1);
        if max([0, d(k0 : knee - 1)]) < p.abrupt_frac*steep % 0 for an empty window
            knee = NaN;
        end
    end
    if ~isnan(knee) && seg(knee) <= cap
        % Jt: follow the falling stretch until the fall is slower than the ST slope or the level
        % is reached.
        jt = knee;
        while jt < L && d(jt) > p.st_slope_uV_per_ms && seg(jt) > 0
            jt = jt + 1;
        end
        % Duration and depth of the slowly falling stretch from the knee to Jt.
        dur = 1000.0*(jt - knee)/fs;
        fall = seg(knee) - seg(jt);
        ends_above = d(jt) <= p.st_slope_uV_per_ms && seg(jt) > 0; % Jt above the level
        % A shoulder, not a decay: half-way along the stretch the fall is still >= shoulder_frac
        % as fast as at the knee (a normal downslope decelerates steadily into the ST segment).
        shoulder = d(floor((knee + jt - 2)/2) + 1) >= p.shoulder_frac*d(knee); % 0-based (knee + jt) // 2
        % A slur: it flattens above the level, keeps its slope, and is long and deep enough.
        if ends_above && shoulder && dur >= p.slur_min_ms && fall >= p.slur_min_fall_uV
            res.kind = 'slur';
            res.jo = pk + knee - 1;
            res.jp = pk + knee - 1; % slur: Jo = Jp = the knee
            res.jo_uV = seg(knee);
            res.jp_uV = seg(knee);
            return
        end
    end
end
% A terminal R without notch or slur: kind 'none', Jo and Jp levels 0.
res.kind = 'none';
res.jo_uV = 0.0;
res.jp_uV = 0.0;
end
