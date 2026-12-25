function [y, baseline] = baseline_knot_lines(x, knots, opts)
% baseline_knot_lines - Baseline removal by straight lines joining the signal levels at knots.
%   The level of the signal at each knot (for an ECG, the onset of every
%   QRS complex, where the signal is close to isoelectric) is joined to the
%   next by a straight line, and the signal is taken with respect to these
%   line segments. This piecewise-linear baseline follows the slow baseline
%   wander between beats without filtering, so it does not distort the
%   low-frequency content of the ST segment and T wave.
%
%   This is the baseline correction the MEANS manual prints: "Baseline shift
%   is corrected by simply connecting the onsets of successive QRS complexes
%   by straight lines and determining the signal amplitudes with respect to
%   these line segments" (MEANS Physicians' Manual, p. 4; Pediatric MEANS
%   Physicians' Manual, p. 6). The level at a knot is the mean of the signal
%   over a short window ending at the knot (window samples; MEANS determines
%   its zero level "in an interval preceding the onset of the QRS complex",
%   MEANS Physicians' Manual, p. 5, whose length is not printed, so the
%   window is a parameter). Before the first knot and after the last one the
%   first and the last segment are extended with their own slopes (a
%   constant level when there is a single knot). Knots are 1-based sample
%   indices.
%
% Syntax:
%   [y, baseline] = baseline_knot_lines(x, knots)
%   [y, baseline] = baseline_knot_lines(x, knots, Name=Value)
%
% Inputs:
%   x: Signal, channels x samples, or a vector (any orientation; any amplitude
%       unit).
%   knots: 1-based knot samples (e.g. the QRS onsets of successive beats),
%       any order; repeated knots count once and knots outside the signal
%       are ignored. A NaN or a non-integer knot is an error.
%   Name-Value options:
%   window: Number of samples, ending at the knot (inclusive), whose mean is
%       the level at the knot (cut at the start of the signal). Default 1
%       (the sample at the knot).
%
% Outputs:
%   y: Corrected signal x - baseline, channels x samples (a row vector for a
%       vector x; units of x). With no knot inside the signal, y = x.
%   baseline: The baseline that was removed, same size and units as y (zero when no
%       knot is inside the signal).
%
% Example:
%   % ECG lead (row vector, fs = 500 Hz) and its QRS onsets qrs_on (samples)
%   [ecg_bc, bl] = baseline_knot_lines(ecg, qrs_on, window=round(0.02*500));
%
% References:
%   Welch Allyn, MEANS ECG Physicians' Manual for Welch Allyn CP Series
%   Electrocardiographs, DIR 80011564 Ver F, 2016, Signal conditioning and
%   Pattern recognition, pp. 4-5.
%   Welch Allyn, Pediatric MEANS (PEDMEANS) ECG Physicians' Manual for Welch
%   Allyn CP Series Electrocardiographs, DIR 80012278 Ver D, 2016, pp. 6-7.
%
% Revision History:
%   2026: First release (MATLAB port of the Python version of the
%       ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumeric}
    knots {mustBeNumeric}
    opts.window (1,1) double = 1
end
window = opts.window;
x = double(x);
if isvector(x)
    x = x(:)';
end
[nch, n] = size(x);
% Knots must be whole sample indices: a NaN or a fraction raises an error.
kf = double(knots(:)');
if ~all(isfinite(kf)) || any(kf ~= round(kf))
    error('baseline_knot_lines:knots', 'knots must be integer sample indexes (no NaN, no fraction)');
end
% Sorted, unique knots inside the signal.
k = unique(kf);
k = k(k >= 1 & k <= n);
% No knot inside the signal: nothing is removed (a zero baseline).
if isempty(k)
    y = x;
    baseline = zeros(size(x));
    return
end
% Level at each knot: the mean of the window samples ending at it (cut at the signal's start).
w = max(1, fix(double(window)));
K = numel(k);
lev = zeros(nch, K);
for q = 1 : K
    lev(:, q) = mean(x(:, max(1, k(q) - w + 1) : k(q)), 2);
end
t = 1 : n;
baseline = zeros(nch, n);
for c = 1 : nch
    % A single knot: a constant level.
    if K == 1
        baseline(c, :) = lev(c, 1);
        continue
    end
    % Straight lines between successive knots; interpolation would hold the end levels flat, so the first and the
    % last segment are extended with their own slopes instead.
    bl = np_interp(t, k, lev(c, :));
    s0 = (lev(c, 2) - lev(c, 1)) / (k(2) - k(1));
    s1 = (lev(c, K) - lev(c, K - 1)) / (k(K) - k(K - 1));
    pre = t < k(1); post = t > k(K);
    bl(pre) = lev(c, 1) + s0 * (t(pre) - k(1));
    bl(post) = lev(c, K) + s1 * (t(post) - k(K));
    baseline(c, :) = bl;
end
y = x - baseline;
end
