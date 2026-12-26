function res = qrs_delta_wave(x, fs, qrs_onset, qrs_offset, params)
% qrs_delta_wave - Delta-wave (slurred initial QRS upstroke) test on one lead of an average beat.
%
%   The 'peak wave' is the first wave of the complex (from QRS onset) reaching min_peak_uV
%   (smaller initial deflections are skipped), its peak the 'peak level'. 'Start' is where its
%   upstroke reaches start_level_uV from the QRS-onset level (the last crossing of that level
%   before the peak). The upstroke is slurred (a delta wave) when the level at Start + t1_ms is
%   at most frac1 x peak level and the level at Start + t2_ms is at most frac2 x peak level, both
%   still before the peak: a steep upstroke passes those fractions earlier.
%
%   The quantities are those of the 'Delta Wave Test' figure of the GE Marquette 12SL Physician's
%   Guide (2056246-002C, p. 67): 'Start' at '20 uV', 'Start + 16 ms', 'Start + 28 ms', '1/8 Peak
%   Level', '1/4 Peak Level', one steep upstroke marked 'Test Failed' and one slurred upstroke
%   marked 'Test Passed'. The figure does not print the comparison; 'level at Start + 16 ms <= 1/8
%   peak and level at Start + 28 ms <= 1/4 peak' is this implementation's reading of the two drawn
%   examples. The literature (AHA/ACCF/HRS recommendations, part III, Surawicz et al. 2009; the
%   international criteria for athletes, Drezner et al. 2017) defines the delta wave only
%   qualitatively ('slurring of initial portion of the QRS complex') and prints no test.
%
%   Also returned: the polarity of the initial QRS forces over polarity_ms after QRS onset (+1,
%   -1, or 0 when the mean level stays within +-polarity_iso_uV), as used for accessory-pathway
%   localisation (Fitzpatrick et al. 1994; the window and the isoelectric band are choices of this
%   implementation), and the delta-wave amplitude, the signed level at Start + t2_ms (a choice of
%   this implementation: the end of the tested slur).
%
%   Typical use: on each lead of the average beat of a 12-lead ECG, from the earliest (global) QRS
%   onset, to screen for ventricular pre-excitation (Wolff-Parkinson-White pattern); the delta
%   amplitude in II and the polarities in II, III and aVF feed the localization rules of
%   Fitzpatrick et al. 1994 (see ecg_morphology_qrs_12lead).
%
% Syntax:
%   res = qrs_delta_wave(x, fs, qrs_onset, qrs_offset)
%   res = qrs_delta_wave(x, fs, qrs_onset, qrs_offset, params)
%
% Inputs:
%   x: one lead of an average beat (uV), vector of any orientation
%   fs: sampling frequency (Hz)
%   qrs_onset, qrs_offset: sample indices (1-based) of QRS onset and offset
%   params: struct of overrides of the defaults (optional; [] for none):
%       start_level_uV (20): GE 12SL guide p. 67 '20 uV' (uV)
%       t1_ms (16): GE 12SL guide p. 67 'Start + 16 ms' (ms)
%       frac1 (0.125): GE 12SL guide p. 67 '1/8 Peak Level'
%       t2_ms (28): GE 12SL guide p. 67 'Start + 28 ms' (ms)
%       frac2 (0.25): GE 12SL guide p. 67 '1/4 Peak Level'
%       min_peak_uV (160): a first wave smaller than this is not tested (8 x start level; chosen)
%       wave_min_uV (20): smallest deflection that counts as a wave (uV; chosen)
%       smooth_ms (4): moving average before the test (ms; chosen)
%       polarity_ms (20): initial window for the polarity (ms; chosen, after Fitzpatrick 1994)
%       polarity_iso_uV (20): isoelectric band of the polarity (uV; chosen)
%
% Outputs:
%   res: struct with the fixed fields
%       present: true (the criteria are met), false (the test ran and its criteria were unmet)
%           or [] (the test could not be applied: the QRS bounds are missing, no wave of the QRS
%           reaches min_peak_uV, no start crossing was found because the wave is already above
%           start_level_uV at the QRS onset, or the second test time, Start + t2, falls outside
%           the QRS or the beat)
%       start: index (1-based) of 'Start' (NaN when not found)
%       peak, peak_uV: the first wave's peak index (1-based) and signed level (uV; NaN when not
%           found)
%       level1_uV, level2_uV: rectified levels at Start + t1 and Start + t2 (uV; NaN when not
%           measured)
%       amp_uV: signed level at Start + t2 (uV; NaN when not measured)
%       polarity: +1, -1 or 0 (initial forces; NaN when not found)
%       sign: the first wave's sign (NaN when not found)
%   The error qrs_delta_wave:nan, 'beat contains NaN', is raised when any sample of x is NaN,
%   in the window or not (checked before the window).
%
% References:
%   GE Marquette 12SL ECG Analysis Program, Physician's Guide 2056246-002C (2019), p. 67,
%   'Delta Wave Test'.
%   B. Surawicz et al., AHA/ACCF/HRS Recommendations ... Part III: Intraventricular conduction
%   disturbances, Circulation 2009;119:e235-e240, doi:10.1161/CIRCULATIONAHA.108.191095.
%   A. P. Fitzpatrick, R. P. Gonzales, M. D. Lesh, G. W. Modin, R. J. Lee, M. M. Scheinman, New
%   algorithm for the localization of accessory atrioventricular connections using a baseline
%   electrocardiogram, J Am Coll Cardiol 1994;23:107-116, doi:10.1016/0735-1097(94)90508-8.
%   J. A. Drezner et al., International criteria for electrocardiographic interpretation in
%   athletes, Br J Sports Med 2017;51:704-731, doi:10.1136/bjsports-2016-097331.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project); a beat with a NaN sample raises
%         qrs_delta_wave:nan; fixed field set (NaN for a missing number or point)
%   2026 (v5.1.0): Help: the three values of present (met, unmet, test not applicable) and the cases
%       of the third are stated.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

defaults = struct('start_level_uV', 20.0, 't1_ms', 16.0, 'frac1', 0.125, 't2_ms', 28.0, ...
    'frac2', 0.25, 'min_peak_uV', 160.0, 'wave_min_uV', 20.0, 'smooth_ms', 4.0, ...
    'polarity_ms', 20.0, 'polarity_iso_uV', 20.0);
if nargin < 5
    params = [];
end
p = merge_params(defaults, params);
x = beat_array(x, 'qrs_delta_wave');
n = numel(x);
on = as_index(qrs_onset, n);
off = as_index(qrs_offset, n);
res = struct('present', [], 'start', NaN, 'peak', NaN, 'peak_uV', NaN, 'level1_uV', NaN, ...
    'level2_uV', NaN, 'amp_uV', NaN, 'polarity', NaN, 'sign', NaN);
if isnan(on) || isnan(off) || off <= on
    return
end
% Levels are taken against the raw sample at QRS onset, on the smoothed beat.
base = x(on);
y = smooth_reflect(x, fs, p.smooth_ms) - base;
% Polarity of the initial forces: the mean level over the first polarity_ms of the QRS (not past
% its offset).
k = n_of(p.polarity_ms, fs);
m = mean(y(on : min(on + k, off))); % the last sample is included
if abs(m) <= p.polarity_iso_uV
    res.polarity = 0;
elseif m > 0
    res.polarity = 1;
else
    res.polarity = -1;
end
% The peak wave: the first wave of the QRS that reaches min_peak_uV; smaller initial deflections
% are skipped.
waves = split_signed(y(on : off), on, p.wave_min_uV);
waves = waves(abs([waves.amp]) >= p.min_peak_uV);
if isempty(waves)
    return
end
w = waves(1);
s = w.sign;
res.sign = s;
res.peak = w.peak;
res.peak_uV = w.amp;
peak = abs(w.amp);
% Rectify by the wave's sign so that a negative peak wave is tested like a positive one.
r = s*y;
% 'Start': where the upstroke of the peak wave last reaches the start level before its peak.
below = find(r(on : w.peak) < p.start_level_uV);
if isempty(below)
    return % the wave is already above the start level at QRS onset
end
st = on + below(end); % first sample at or above the start level
% The two test instants, Start + t1_ms and Start + t2_ms (GE 12SL figure)
i1 = st + n_of(p.t1_ms, fs);
i2 = st + n_of(p.t2_ms, fs);
res.start = st;
% The test points must lie inside the QRS and the beat; otherwise the test cannot be applied
% (present []).
if i2 > off || i2 > n
    return
end
l1 = r(i1);
l2 = r(i2);
res.level1_uV = l1;
res.level2_uV = l2;
res.amp_uV = s*l2; % back to the signed level
% A level reached after the peak has been passed is not on the upstroke: the upstroke was steep.
res.present = i2 <= w.peak && l1 <= p.frac1*peak && l2 <= p.frac2*peak;
end
