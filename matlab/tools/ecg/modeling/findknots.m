function k = findknots(x, nknots, varargin)
% findknots - Knots of an ECG segment for spline or polynomial fitting.
%
%   Greedy piecewise-linear approximation: the first and last samples are
%   the initial knots; at each step, the sample farthest from the polyline
%   through the current knots (the straight line joining the two knots of
%   its interval) becomes a new knot and splits that interval. The step is
%   repeated until nknots knots are found. The knots fall on the turning
%   points of the waveform (wave peaks, onsets and ends), which makes them
%   good breakpoints or initial values for spline, polynomial or
%   Gaussian-kernel fits of ECG waves (e.g. for QT-interval estimation).
%
%   The distance of a sample to the chord of its interval is either the
%   perpendicular (Euclidean) distance in the (sample index, amplitude)
%   plane or the vertical (value) distance. Within one interval both select
%   the same sample (the perpendicular distance is the vertical one divided
%   by sqrt(1 + m^2), m the chord slope); they differ in which interval is
%   split. The value distance (default) scales with x, so the knots do not
%   depend on the amplitude unit or on an added straight line. The
%   Euclidean distance mixes sample indexes with amplitude units: it gives
%   the same knots as the value distance when the slopes are small
%   (|m| << 1 per sample, e.g. an ECG in mV), but other knots for the same
%   ECG in uV.
%
% Syntax:
%   k = findknots(x, nknots)
%   k = findknots(x, nknots, dist)
%
% Inputs:
%   x: ECG segment (vector, any orientation), in any amplitude unit.
%   nknots: Number of knots, including the two end samples (integer >= 3).
%   dist (optional): Distance to the polyline, 'Value' (vertical distance,
%       default, also for []) or 'Euclidean' (perpendicular distance in the
%       (sample index, amplitude) plane, which depends on the amplitude
%       unit; the default before 2026).
%
% Outputs:
%   k: Knot positions, sorted 1-based sample indexes (column vector).
%
% Notes:
%   - Repeated knots are merged, so fewer than nknots knots are returned
%     when the segment is already exactly piecewise linear with fewer
%     breakpoints (e.g. a constant or a straight line).
%   - Any dist other than 'Euclidean' or 'Value' raises an error.
%
% Example:
%   % Five knots on a synthetic beat (P, QRS and T kernels, 500 Hz)
%   t = (0 : 399)' / 500;
%   x = gaus_val(t, [0.1 0.02 0.2 1 0.01 0.35 0.3 0.04 0.6]);
%   k = findknots(x, 5);
%   plot(t, x, t(k), x(k), 'o-');
%
% References:
%   D. Fattahi and R. Sameni, "Cramer-Rao lower bounds of model-based
%   electrocardiogram parameter estimation," IEEE Transactions on Signal
%   Processing, vol. 70, pp. 3181-3192, 2022, doi:10.1109/TSP.2022.3182113.
%
% Revision History:
%   2021: First release.
%   2022: Optional input nknots; unnecessary inputs (depth and threshold)
%       removed; adjacent knots (one sample apart) fixed; line slope formula
%       modified; value and Euclidean distances added.
%   2026: An unknown dist raises an explicit error (it failed with an
%       undefined-variable error)
%   2026: Default dist 'Value' (was 'Euclidean'): the vertical distance
%       does not depend on the amplitude unit, so the knots of x in mV and
%       in uV are the same; 'Euclidean' stays available.
%
% Authors:
%   Davood Fattahi, 2021-2022
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Distance to the chord: vertical (default, independent of the amplitude unit) or Euclidean
if isempty(varargin) || isempty(varargin{1})
    Ecd = false; Vald = true;
elseif strcmp(varargin{1}, 'Euclidean')
    Ecd = true; Vald = false;
elseif strcmp(varargin{1}, 'Value')
    Ecd = false; Vald = true;
else
    error('findknots: dist must be ''Euclidean'' or ''Value''.');
end

% Check for valid number of knots
if nknots < 3
    error('Number of knots should be greater than 2.');
end

% Each row of k is an interval [first last] between consecutive knots;
% the whole segment is the first interval
x = x(:)';
k = nan(nknots - 1, 2);
k(1, 1) = 1;
k(1, 2) = size(x(:), 1);

% Each step splits one interval, adding one knot
for j = 2 : nknots - 1
    M = nan(j - 1, 1);
    I = nan(j - 1, 1);
    tt = cell(1, j - 1);
    
    % Farthest sample from the chord in every current interval
    for i = 1 : j - 1
        tt{i} = k(i, 1) : k(i, 2);
        s = x(tt{i});
        
        if Ecd
            % Perpendicular distance to the line through the interval ends
            % (a one-sample interval gives 0/0 = NaN and is ignored by max)
            m = (s(end) - s(1)) / (tt{i}(end) - tt{i}(1));
            [M(i), I(i)] = max(abs((-m * tt{i} + s) + m * tt{i}(1) - s(1)) / sqrt(m^2 + 1));
        elseif Vald
            % Vertical distance to the linear interpolation of the interval ends
            line = s(1) + (0 : length(s) - 1) .* ((s(end) - s(1)) / (length(s) - 1));
            [M(i), I(i)] = max(abs(s - line)); % Value distance
        end
    end
    
    % Split the interval with the largest deviation at its farthest sample
    [~, II] = max(M);
    k(j, 1) = tt{II}(I(II));
    k(j, 2) = k(II, 2);
    k(II, 2) = tt{II}(I(II));
end

% Knots are the interval ends; shared ends and repeated knots are merged
k = unique(k(:));
