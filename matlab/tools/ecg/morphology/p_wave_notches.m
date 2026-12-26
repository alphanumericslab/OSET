function res = p_wave_notches(x, fs, p_onset, p_offset, params)
% p_wave_notches - Notches of the P wave of one lead of an average beat and the largest notch interval.
%
%   The P wave is split into its positive and negative parts against the P-onset level and each
%   part is searched for notches (two peaks with a dip between them, wave_notches); the interval
%   between the two peaks of a notch is the notch interval ('widely notched P wave (40 ms or
%   more)', Hancock et al. 2009, AHA/ACCF/HRS recommendations, part V, p. 998).
%
%   Method. The beat is smoothed by a centered moving average (smooth_ms) and referred to the raw
%   sample at P onset. The P window is cut into one-signed parts (split_signed); parts whose peak
%   stays below part_min_uV are dropped, so a small dip across the level does not split a wave.
%   Each part is passed to wave_notches with slurs off: a notch is a local minimum between two
%   local maxima of the rectified part, at least notch_min_depth_uV below the smaller maximum and
%   still on the part's side of the level. The notch interval is the time between the two maxima.
%
%   A notched P wave arises because the right and left atrial peaks separate (Hancock et al.
%   2009, p. 998, left atrial abnormality); the interval between the two humps is reported so
%   that the caller can apply the 40 ms limit, typically in lead II. The part and depth limits
%   are not printed in the literature; they are choices of this implementation and parameters.
%
% Syntax:
%   res = p_wave_notches(x, fs, p_onset, p_offset)
%   res = p_wave_notches(x, fs, p_onset, p_offset, params)
%
% Inputs:
%   x: one lead of an average beat (uV), vector of any orientation
%   fs: sampling frequency (Hz)
%   p_onset, p_offset: sample indices (1-based) of the P wave
%   params: struct of overrides of the defaults (optional; [] for none):
%       part_min_uV (20): smallest P part that counts (uV)
%       notch_min_depth_uV (15): smallest notch depth (uV)
%       smooth_ms (8): moving average before the split and the notch search (ms)
%       p_min_samples (4): p_offset must lie at least this many samples after p_onset
%
% Outputs:
%   res: struct with the fixed fields
%       level: the P-onset level (uV)
%       parts: 1xK struct array with fields sign, start, end, peak (1-based sample indices),
%           amp_uV, notches (the notches of wave_notches)
%       positive_notch, any_notch: logical
%       max_interval_ms: the largest notch interval (ms; NaN without a notch)
%   Errors: p_wave_notches:nan, 'beat contains NaN', when any sample of x is NaN,
%   in the window or not (checked before the window);
%   p_wave_notches:window when the P wave is missing or shorter than p_min_samples.
%
% References:
%   E. W. Hancock et al., AHA/ACCF/HRS Recommendations for the standardization and interpretation
%   of the electrocardiogram, Part V: Electrocardiogram changes associated with cardiac chamber
%   hypertrophy, J Am Coll Cardiol 2009;53:992-1002, doi:10.1016/j.jacc.2008.12.015.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project); a beat with a NaN sample raises
%         p_wave_notches:nan; fixed field set (NaN for a missing number)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

defaults = struct('part_min_uV', 20.0, 'notch_min_depth_uV', 15.0, 'smooth_ms', 8.0, 'p_min_samples', 4);
if nargin < 5
    params = [];
end
p = merge_params(defaults, params);
x = beat_array(x, 'p_wave_notches');
n = numel(x);
a = as_index(p_onset, n);
b = as_index(p_offset, n);
if isnan(a) || isnan(b) || b - a < p.p_min_samples
    error('p_wave_notches:window', 'p_wave_notches: need p_onset < p_offset inside the beat');
end
% Reference level: the raw sample at P onset; split the smoothed P wave into its positive and
% negative parts.
base = x(a);
ys = smooth_reflect(x, fs, p.smooth_ms);
y = ys(a : b) - base; % P offset inclusive
w = split_signed(y, a, p.part_min_uV);
% Notches only (no slurs) in each part, measured against the same P-onset level and with the same
% smoothing; the notch intervals of all parts are pooled for the largest one.
parts = struct('sign', {}, 'start', {}, 'end', {}, 'peak', {}, 'amp_uV', {}, 'notches', {});
ints = [];
pos_notch = false;
any_notch = false;
for k = 1 : numel(w)
    nt = wave_notches(x, fs, w(k).start, w(k).end, w(k).sign, base, ...
        struct('notch_min_depth_uV', p.notch_min_depth_uV, 'find_slurs', false, 'smooth_ms', p.smooth_ms));
    parts(k) = struct('sign', w(k).sign, 'start', w(k).start, 'end', w(k).end, 'peak', w(k).peak, ...
        'amp_uV', w(k).amp, 'notches', nt.notches);
    ints = [ints, nt.notches.interval_ms]; %#ok<AGROW>
    if ~isempty(nt.notches)
        any_notch = true;
        pos_notch = pos_notch || w(k).sign > 0;
    end
end
parts = reshape(parts, 1, []);
if isempty(ints)
    mx = NaN;
else
    mx = max(ints);
end
res = struct('level', base, 'parts', parts, 'positive_notch', pos_notch, 'any_notch', any_notch, ...
    'max_interval_ms', mx);
end
