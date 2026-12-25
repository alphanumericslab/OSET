function out = wave_notches(x, fs, start, stop, sign, level, params)
% wave_notches - Notches, slurs and plateau inside one deflection (wave) of an ECG beat.
%
%   A notch is a reversal of the slope inside the wave (a local minimum between two local maxima
%   of the rectified wave), a slur a marked flattening of a limb without reversal (a local
%   minimum of the slope magnitude on a monotone limb). The wave is rectified by its sign
%   (s*(x - level)), smoothed, and searched between start and stop:
%     - notch: two local maxima with a local minimum between them; depth = smaller maximum minus
%       the minimum; counts when the depth reaches notch_min_depth_uV and the minimum stays on
%       the wave's side of the level (else the two parts are separate waves);
%     - slur: on the rising limb (start to main peak) or the falling limb (main peak to stop), a
%       local minimum of the slope magnitude that is at most slur_slope_ratio times the largest
%       slope magnitude of that limb on both sides, with the slope keeping its sign (no
%       reversal), at a level between the slur_level_frac fractions of the main peak; ignored
%       within edge_ms of the wave's ends and of its main peak, where every wave flattens;
%     - plateau: the span from the first to the last sample of the rectified wave at or above
%       plateau_frac of its peak lasts at least plateau_ms (the span may enclose a notch dip; a
%       flat or plateau-topped wave: 'Strict definitions, which require monophasic notched or
%       plateau-topped R waves in leads I, aVL, V5, and V6', of LBBB, Hancock et al. 2009,
%       AHA/ACCF/HRS recommendations, part V, JACC page 995, section 'Left Bundle-Branch Block';
%       no plateau duration or level is given there). On PTB-XL (60 records each, seed 4101) the main R of I,
%       aVL, V5, V6 stays above 80 % of its peak for at most 22 ms (95th percentile) in NORM, LVH
%       and CRBBB records and for a median 37 ms in CLBBB records; 30 ms lies between them (a
%       choice of this implementation).
%   The literature describes notches and slurs qualitatively (no amplitude or slope limits are
%   printed), so every limit here is a parameter chosen by this implementation. Typical use: on
%   the QRS waves of qrs_wave_segments (notched or slurred R of bundle branch block, R'), on the
%   P wave (p_wave_notches) and on the T wave (t_wave_morphology, notches only).
%
% Syntax:
%   out = wave_notches(x, fs, start, stop, sign, level)
%   out = wave_notches(x, fs, start, stop, sign, level, params)
%
% Inputs:
%   x: one lead of an average beat (uV), vector of any orientation
%   fs: sampling frequency (Hz)
%   start, stop: first and last sample (1-based, inclusive) of the wave
%   sign: +1 for a positive wave, -1 for a negative wave (>= 0 counts as positive)
%   level: reference level (uV) the wave is measured against
%   params: struct of overrides of the defaults (optional; [] for none):
%       smooth_ms (6): moving average before the search (ms)
%       notch_min_depth_uV (25): smallest notch depth (uV)
%       slur_slope_ratio (0.35): slope dip at most this fraction of the limb's steepest slope
%       slur_level_frac ([0.1 0.9]): a slur lies between these fractions of the wave's peak
%       edge_ms (6): no slur within this distance of the wave ends and of its main peak (ms)
%       find_slurs (true): false: notches and plateau only
%       plateau_frac (0.8): a plateau: the wave stays >= this fraction of its peak ...
%       plateau_ms (30): ... for at least this long (ms; [] for no plateau search)
%       wave_min_samples (3): the wave must span at least this many samples
%       limb_min_samples (3): a limb needs this many samples beyond its two edges for the slur
%           test
%
% Outputs:
%   out: struct with the fixed fields
%       peak: index (1-based) of the main peak (NaN when the wave is too short)
%       peak_uV: its height (rectified, uV; NaN when the wave is too short)
%       notches: 1xK struct array with fields index (the minimum), depth_uV, peaks (1x2, the
%           two maxima), level_uV (signed, against the level), interval_ms (between the two
%           maxima)
%       slurs: 1xK struct array with fields index, limb ('up' or 'down'), level_uV (signed),
%           slope_ratio
%       plateau: [], or a struct with fields start, end, dur_ms of the stretch at or above
%           plateau_frac of the peak when it lasts at least plateau_ms
%   The error wave_notches:nan, 'beat contains NaN', is raised when any sample of x is NaN,
%   in the window or not (checked before the window).
%
% References:
%   B. Surawicz et al., AHA/ACCF/HRS Recommendations ... Part III: Intraventricular conduction
%   disturbances, Circulation 2009;119:e235-e240, doi:10.1161/CIRCULATIONAHA.108.191095 (page
%   e237, 'Complete LBBB', criterion 2: 'Broad notched or slurred R wave in leads I, aVL, V5,
%   and V6').
%   P. W. Macfarlane et al., The early repolarization pattern: a consensus paper, J Am Coll
%   Cardiol 2015;66:470-477, doi:10.1016/j.jacc.2015.05.033 (notch: a positive deflection
%   inscribed on the QRS slope; slur: an abrupt change in slope).
%   E. W. Hancock et al., AHA/ACCF/HRS Recommendations ... Part V: Electrocardiogram changes
%   associated with cardiac chamber hypertrophy, J Am Coll Cardiol 2009;53:992-1002,
%   doi:10.1016/j.jacc.2008.12.015 (page 995, 'Left Bundle-Branch Block': monophasic notched
%   or plateau-topped R waves of the strict LBBB definitions).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), with the plateau search; a
%         beat with a NaN sample raises wave_notches:nan; peak_uV is NaN (was 0) when the wave is
%         too short to measure
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

defaults = struct('smooth_ms', 6.0, 'notch_min_depth_uV', 25.0, 'slur_slope_ratio', 0.35, ...
    'slur_level_frac', [0.1 0.9], 'edge_ms', 6.0, 'find_slurs', true, 'plateau_frac', 0.8, ...
    'plateau_ms', 30.0, 'wave_min_samples', 3, 'limb_min_samples', 3);
if nargin < 7
    params = [];
end
p = merge_params(defaults, params);
x = beat_array(x, 'wave_notches');
n = numel(x);
a = as_index(start, n);
b = as_index(stop, n);
if sign >= 0
    s = 1.0;
else
    s = -1.0;
end
out = struct('peak', NaN, 'peak_uV', NaN, ...
    'notches', struct('index', {}, 'depth_uV', {}, 'peaks', {}, 'level_uV', {}, 'interval_ms', {}), ...
    'slurs', struct('index', {}, 'limb', {}, 'level_uV', {}, 'slope_ratio', {}), 'plateau', []);
if isnan(a) || isnan(b) || b - a < p.wave_min_samples
    return
end
% Smooth a padded stretch around the wave so that the moving average and the gradient at the
% wave's ends use real samples, not the reflected edges; then rectify by the sign so that the wave
% is positive.
pad = n_of(p.smooth_ms, fs) + 1; % covers the smoothing half-width, + 1 for the gradient
lo = max(a - pad, 1);
hi = min(b + pad, n); % b inclusive; clipped into the beat
y_all = s*(smooth_reflect(x(lo : hi), fs, p.smooth_ms) - level);
y = y_all(a - lo + 1 : b - lo + 1); % the wave itself, in indices of the padded stretch
[peak_uV, k_peak] = max(y);
out.peak = a + k_peak - 1;
out.peak_uV = peak_uV;
% A wave that never rises above the level on its own side has no notch, slur or plateau.
if peak_uV <= 0
    return
end
% Plateau: the span from the first to the last sample at or above plateau_frac of the peak.
if ~isempty(p.plateau_ms)
    k = find(y >= p.plateau_frac*peak_uV);
    dur = 1000.0*(k(end) - k(1) + 1)/fs; % samples, both ends counted
    if dur >= p.plateau_ms
        out.plateau = struct('start', a + k(1) - 1, 'end', a + k(end) - 1, 'dur_ms', dur);
    end
end
% Notches: each local minimum between two local maxima; it must stay on the wave's side of the
% level, else the two maxima are separate waves.
[maxima, minima] = local_extrema(y);
for m = minima
    left = maxima(maxima < m);
    right = maxima(maxima > m);
    if isempty(left) || isempty(right)
        continue
    end
    l = left(end);             % the nearest maximum on each side
    r = right(1);
    depth = min(y(l), y(r)) - y(m);
    if depth >= p.notch_min_depth_uV && y(m) > 0
        out.notches(end + 1) = struct('index', a + m - 1, 'depth_uV', depth, ...
            'peaks', [a + l - 1, a + r - 1], 'level_uV', s*y(m), 'interval_ms', 1000.0*(r - l)/fs); % signed level
    end
end
out.notches = reshape(out.notches, 1, []);
if ~p.find_slurs
    return
end
% Slurs: a dip of the slope magnitude on a monotone limb (rising limb before the main peak,
% falling limb after).
g = np_gradient(y_all);
d = g(a - lo + 1 : b - lo + 1)*fs/1000.0; % uV per ms
edge = n_of(p.edge_ms, fs);
f_lo = p.slur_level_frac(1);
f_hi = p.slur_level_frac(2);
L = numel(y);
limbs = {'up', 1, k_peak, 1.0; 'down', k_peak, L, -1.0};
for q = 1 : 2
    [limb, i0, i1, sgn] = limbs{q, :};
    if i1 - i0 < 2*edge + p.limb_min_samples
        continue
    end
    mag = sgn*d(i0 : i1); % positive while the limb is monotone
    [~, dips] = local_extrema(mag);
    for m = dips
        j = i0 + m - 1;
        if j - i0 < edge || i1 - j < edge || abs(j - k_peak) < edge
            continue
        end
        if mag(m) <= 0 % a reversal: a notch, not a slur
            continue
        end
        % The dip is compared with the steepest slope on each side of it within the limb; the
        % smaller one is used.
        ref = min(max([0, mag(1 : m - 1)]), max([0, mag(m + 1 : end)])); % 0 when the dip is at a limb end
        if ref <= 0
            continue
        end
        ratio = mag(m)/ref;
        frac = y(j)/peak_uV;
        if ratio <= p.slur_slope_ratio && f_lo <= frac && frac <= f_hi
            out.slurs(end + 1) = struct('index', a + j - 1, 'limb', limb, 'level_uV', s*y(j), ... % signed level
                'slope_ratio', ratio);
        end
    end
end
out.slurs = reshape(out.slurs, 1, []);
end
