function deg = ecg_axis_angle(a, b, opts)
% ecg_axis_angle - Operations on ECG axis angles (degrees): wrap into a 360-degree range, angular separation, signed difference and circular mean.
%
%   The electrical axis of a wave (P, QRS, T) is a direction in a plane, so its angle is
%   defined modulo 360 degrees and ordinary arithmetic on it is wrong near the wrap point.
%   This function gathers the four angle operations used when comparing or pooling axis
%   estimates:
%     - normalize: a is brought into the half-open range (low, low + 360] (or
%       [low, low + 360) with include_low = true) by a modulo-360 shift.
%     - separation: the smaller angle between the two directions, |a - b| modulo 360 folded
%       into 0 to 180 degrees.
%     - difference: the signed a - b, wrapped into the output range.
%     - circular_mean: the direction of the resultant of the unit vectors
%       [cos(a_k), sin(a_k)], so that 350 and 10 average to 0 and not to 180. NaN estimates
%       (no direction) are left out. When the resultant is (numerically) zero the estimates
%       cancel and the mean is NaN; with max_deviation_deg set, the mean is also NaN when
%       any estimate lies farther than that from it (the estimates do not agree on one
%       direction).
%
%   Angles are in degrees on the hexaxial convention of the frontal axis (lead I at 0, aVF
%   at +90, clockwise positive). A typical use is to pool the frontal QRS axis estimated
%   from several lead pairs, or to measure the QRS-T angle.
%
% Syntax:
%   deg = ecg_axis_angle(a)
%   deg = ecg_axis_angle(a, b, kind=..., low=..., include_low=..., max_deviation_deg=...)
%
% Inputs:
%   a: An angle in degrees; for kind "circular_mean" the estimates (a vector of any
%     orientation, NaN = no direction).
%   b: The second angle (kinds "separation" and "difference"); default [] (none).
%   Name-Value options:
%   kind: 'normalize' (default): a in the range; 'separation': the smaller angle between a
%     and b (0 to 180); 'difference': a - b in the range; 'circular_mean': the circular
%     mean of a in the range.
%   low: Lower end (deg) of the 360-degree output range. Default -180.
%   include_low: False (default): (low, low + 360]; true: [low, low + 360).
%   max_deviation_deg: Kind "circular_mean": an estimate farther than this from the mean
%     gives NaN ([], default: no check).
%
% Outputs:
%   deg: The angle in degrees; NaN when an input is missing, no estimate has a direction or
%     the estimates do not agree.
%
% Notes:
%   Errors: ecg_axis_angle:kind for an unknown kind, ecg_axis_angle:b when the kind needs b
%   and none is given, ecg_axis_angle:a when a is not one angle (kinds other than
%   "circular_mean").
%
% Example:
%   % Pool three frontal QRS axis estimates that straddle the -180/+180 wrap point
%   axis = ecg_axis_angle([170, -175, 180], kind='circular_mean', max_deviation_deg=30);
%   % QRS-T angle between a QRS axis of 60 deg and a T axis of -40 deg (100 deg)
%   qrs_t = ecg_axis_angle(60, -40, kind='separation');
%
% References:
%   ecg-diagnosis project (2026), the neutral measurement layer,
%   ecg_diagnosis/measure/axis.py (normalize, normalize_angle, angular_separation,
%   angle_difference) and more_anglemean.py (mean_angle).
%
% Revision History:
%   2026: First release (ecg-diagnosis project); MATLAB port of the Python version.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    a {mustBeNumeric}
    b {mustBeNumeric} = []
    opts.kind (1,:) char = 'normalize'
    opts.low (1,1) {mustBeNumeric} = -180
    opts.include_low (1,1) logical = false
    opts.max_deviation_deg {mustBeNumeric} = []
end
kinds = {'normalize', 'separation', 'difference', 'circular_mean'};
kind = opts.kind;
if ~any(strcmp(kind, kinds))
    error('ecg_axis_angle:kind', 'kind must be one of %s', strjoin(kinds, ', '));
end
low = double(opts.low);
if strcmp(kind, 'circular_mean')
    % NaN estimates have no direction and are left out; with none left there is no mean.
    used = double(a(:)).';
    used = used(~isnan(used));
    if isempty(used)
        deg = NaN;
        return
    end
    % Circular mean: the direction of the sum of the unit vectors of the estimates.
    x = 0;
    y = 0;
    for v = used
        x = x + cos(v * (pi / 180));
        y = y + sin(v * (pi / 180));
    end
    % A resultant of (almost) zero length means the estimates cancel and have no single direction. The tolerance
    % is 1e-9 per estimate, far above the rounding error (about 1e-16 per unit vector).
    if hypot(x, y) < 1e-9 * numel(used)
        deg = NaN;
        return
    end
    mean_deg = atan2(y, x) * (180 / pi);
    % The estimates agree on one direction only when none lies farther than max_deviation_deg from the mean.
    worst = -Inf;
    for v = used
        worst = max(worst, separation(v, mean_deg));
    end
    if ~isempty(opts.max_deviation_deg) && worst > opts.max_deviation_deg
        deg = NaN;
        return
    end
    deg = axis_normalize_angle(mean_deg, low, opts.include_low);
    return
end
% The pairwise kinds act on one angle (and one second angle).
if ~isscalar(a)
    error('ecg_axis_angle:a', 'a must be one angle for kind ''%s''', kind);
end
a = double(a);
if ~strcmp(kind, 'normalize') && isempty(b)
    error('ecg_axis_angle:b', 'kind ''%s'' needs the second angle b', kind);
end
if strcmp(kind, 'normalize')
    if isnan(a)
        deg = NaN;
    else
        deg = axis_normalize_angle(a, low, opts.include_low);
    end
    return
end
b = double(b);
if isnan(a) || isnan(b)
    deg = NaN;
    return
end
if strcmp(kind, 'separation')
    deg = separation(a, b);
    return
end
% Difference: a - b brought into the output range (signed).
deg = axis_normalize_angle(a - b, low, opts.include_low);
end

function d = separation(a, b)
% separation - The smaller angle (deg, 0 to 180) between the directions a and b (deg): the
%   absolute difference wrapped to [0, 360) and folded about 180.
d = mod(abs(a - b), 360);
if d > 180
    d = 360 - d;
end
end
