function features = bp_features(bp, fs, f_pulse, f_trend, valid_range)
% bp_features - Systolic, diastolic, mean and pulse pressure trends of a continuous blood pressure waveform.
%
%   The slow trend of the waveform (zero-phase lowpass at f_trend) is
%   removed, and the systolic peaks and diastolic troughs of the beats are
%   the maxima and minima of the result in a sliding window of one expected
%   pulse period (peak_det_simple). The beat values are interpolated between
%   the beats (cubic spline, held before the first and after the last beat),
%   the trend is added back and the two envelopes are smoothed with the same
%   lowpass filter, which gives the systolic and diastolic pressures as time
%   series of the length of the waveform. The mean arterial pressure is the
%   usual approximation from the two, MAP = SBP/3 + 2 DBP/3 (the diastole
%   lasts about two thirds of a beat at rest), not the time average of the
%   waveform, which is returned as avg; the pulse pressure is SBP - DBP.
%
% Syntax:
%   features = bp_features(bp, fs, f_pulse)
%   features = bp_features(bp, fs, f_pulse, f_trend, valid_range)
%
% Inputs:
%   bp: Continuous blood pressure waveform (arterial line or volume clamp),
%       a row or column vector, in mmHg (or any pressure unit: the outputs
%       are in the unit of bp), without NaN.
%   fs: Sampling frequency in Hz (any positive real value).
%   f_pulse: Expected pulse rate in Hz (e.g. 1.2 for 72 beats/min); it sets
%       the width of the window of the extremum search, so beats faster
%       than about twice this rate are missed.
%   f_trend (optional): Cut-off frequency in Hz of the trend and of the
%       smoothing of the envelopes, below f_pulse. Default 0.05 (variations
%       slower than 20 s), below the respiratory modulation of the
%       pressure. [] takes the default.
%   valid_range (optional): Acceptable range of the waveform [min max], in
%       the unit of bp. The samples outside it (line flushes,
%       disconnections) are not used in the estimation, and the time series
%       are NaN there (see Notes). Default []: no range.
%
% Outputs:
%   features: Structure with the fields
%       sbp, dbp, map, pp, avg (the lowpass trend): 1 x N row vectors of
%           the length of bp, in the unit of bp;
%       sbp_indexes, dbp_indexes: sample indexes (1-based) of the systolic
%           peaks and diastolic troughs (row vectors);
%       sbp_beats, dbp_beats: the pressure at these indexes (unit of bp).
%
% Requirements:
%   Signal Processing Toolbox (via lp_filter_zero_phase)
%
% Notes:
%   - The envelopes follow the changes slower than f_trend; the
%     beat-to-beat values are in sbp_beats and dbp_beats. The first and last
%     1/f_trend seconds are affected by the edges of the lowpass filter.
%   - With valid_range, the samples outside the range are replaced, before
%     any filter, by a straight line between their valid neighbors (held at
%     the ends of the record). An extremum on a replaced sample or next to
%     one, where the waveform is cut, is not a beat: it is neither in the
%     beat lists nor in the envelopes, which are straight lines between the
%     pressures of the last beat before and the first beat after the gap.
%     The lowpass trend follows the line through the gap, so avg is less
%     accurate within about 1/f_trend seconds of a long gap (by a fraction
%     of the pulse pressure). Only the range is checked: an artifact with
%     values inside the range (a damped waveform, a motion artifact, the
%     ramp of a flush) is not detected and affects the results around it.
%   - Errors (identifier bp_features:<tag>): bp is not a vector of at least
%     3 samples (input) or has NaN (nan), fs (fs), f_pulse (f_pulse),
%     f_trend (f_trend) or valid_range (valid_range) out of range, fewer
%     than two systolic peaks or diastolic troughs found within
%     valid_range (pulses).
%
% Example:
%   % A sinusoidal pressure between 80 and 120 mmHg at 72 beats/min
%   fs = 100; t = (0 : 1/fs : 120 - 1/fs);
%   f = bp_features(100 + 20*sin(2*pi*1.2*t), fs, 1.2);
%   [f.sbp(6001), f.dbp(6001), f.map(6001), f.pp(6001)]   % about 120, 80, 93.3, 40
%
% Revision History:
%   2024: First release (script that also wrote the features to a file)
%   2026 (v5.1.0): First version in OSET, in MATLAB and Python: the file
%       output is dropped; the envelopes are held at the first and last
%       beats (the spline diverged outside them); an extremum at the first
%       or last sample of the record, which is not a beat extremum, is not
%       used; the beat values are returned; the inputs are checked.
%   2026 (v5.1.1): The samples outside valid_range are excluded from the
%       filters, the beats and the envelopes (they were only masked in the
%       output).
%
% Authors:
%   Reza Sameni, 2024-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 4 || isempty(f_trend)
    f_trend = 0.05;
end
if nargin < 5
    valid_range = [];
end
if ~isnumeric(bp) || ~isvector(bp) || numel(bp) < 3
    error('bp_features:input', 'bp must be a vector of at least 3 samples');
end
bp = double(bp(:)');
if ~all(isfinite(bp))
    error('bp_features:nan', 'bp must not contain NaN or infinite samples');
end
if ~(isscalar(fs) && isfinite(fs) && fs > 0)
    error('bp_features:fs', 'fs must be a positive finite sampling frequency (Hz)');
end
if ~(isscalar(f_pulse) && f_pulse > 0 && f_pulse < fs/2)
    error('bp_features:f_pulse', 'f_pulse must be between 0 and fs/2 (Hz)');
end
if ~(isscalar(f_trend) && f_trend > 0 && f_trend < f_pulse)
    error('bp_features:f_trend', 'f_trend must be between 0 and f_pulse (Hz)');
end
if ~isempty(valid_range) && (numel(valid_range) ~= 2 || ~(valid_range(1) < valid_range(2)))
    error('bp_features:valid_range', 'valid_range must be [min, max] with min < max');
end

% Artifacts such as line flushes and transducer disconnections: bridged before the filters and
% the extremum search, which would spread them over the valid samples
n = 1 : numel(bp);
wave = bp;
bad = false(size(bp));
if ~isempty(valid_range)
    bad = bp < valid_range(1) | bp > valid_range(2);
    good = find(~bad);
    if numel(good) < 2
        error('bp_features:pulses', 'fewer than two pressure pulses were found; check f_pulse');
    end
    wave = interp1(good, bp(good), min(max(n, good(1)), good(end)));
end

% Slow pressure trend, removed so that the beat extrema are searched on a flat baseline
avg = lp_filter_zero_phase(wave, f_trend/fs);
detrended = wave - avg;

% Systolic (maxima) and diastolic (minima) envelopes, with the trend restored
[sbp, sbp_indexes] = envelope(bp, bad, detrended, avg, f_pulse/fs, f_trend/fs, 1);
[dbp, dbp_indexes] = envelope(bp, bad, detrended, avg, f_pulse/fs, f_trend/fs, 0);

% MAP weights the diastole twice, as it lasts about two thirds of the beat at rest
features = struct('sbp', sbp, 'dbp', dbp, 'map', sbp/3 + 2*dbp/3, 'pp', sbp - dbp, 'avg', avg);

% No measurement at the samples outside the valid range
names = fieldnames(features);
for k = 1 : numel(names)
    features.(names{k})(bad) = NaN;
end
features.sbp_indexes = sbp_indexes;
features.dbp_indexes = dbp_indexes;
features.sbp_beats = bp(sbp_indexes);
features.dbp_beats = bp(dbp_indexes);
end

function [env, idx] = envelope(bp, bad, detrended, avg, ff_pulse, ff_trend, flag)
% Smoothed envelope through the maxima (flag 1) or minima (flag 0) of the beats, without the samples bad
n = numel(detrended);

% One extremum per beat: of two equal samples of a flat top, the later is kept
[~, idx] = peak_det_simple(detrended, ff_pulse, flag, true);
idx = idx(:)';

% The waveform is cut at the ends of the record and of a gap: an extremum there is not of a beat
cut = bad | [true, bad(1 : end - 1)] | [bad(2 : end), true];
idx = idx(~cut(idx));
if numel(idx) < 2
    error('bp_features:pulses', 'fewer than two pressure pulses were found; check f_pulse');
end

% Hold the first and last beats: a spline diverges outside its knots
env = spline(idx, detrended(idx), min(max(1 : n, idx(1)), idx(end))) + avg;

% Between two beats separated by a gap, a straight line: a spline overshoots in a long gap
n_bad = cumsum(bad);
for k = find(diff(n_bad(idx)) > 0)
    span = idx(k) : idx(k + 1);
    env(span) = interp1(idx(k : k + 1), bp(idx(k : k + 1)), span);
end
env = lp_filter_zero_phase(env, ff_trend);
end
