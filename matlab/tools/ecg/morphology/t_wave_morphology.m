function res = t_wave_morphology(x, fs, t_start, t_peak, t_offset, params, opts)
% t_wave_morphology - Shape descriptors of the T wave of one lead of an average beat.
%
%   Peak amplitudes of the positive and negative parts of the T wave, and the
%   flat, upright, biphasic, symmetric and notched descriptors; with a U
%   wave, the T-U relation (merged, U taller than T).
%
%   Method. The beat is smoothed (centered moving average of smooth_ms) and
%   referred to the given level (the QRS-onset level). In the T window,
%   t_start to t_offset, the largest positive and negative levels are the
%   amplitudes of the two parts; the larger is the dominant part (ties:
%   positive). The descriptors are:
%     - flat: the peak T amplitude between -flat_uV and +flat_uV ('flat when
%       the peak T-wave amplitude is between 0.1 and -0.1 mV', Rautaharju et
%       al. 2009, AHA/ACCF/HRS recommendations, part IV, p. 4);
%     - upright: the positive part is the larger one and reaches
%       upright_min_uV (a choice of this implementation);
%     - biphasic: a positive and a negative part, each at least
%       biphasic_min_uV (100 uV: international criteria for athletes, Drezner
%       et al. 2017, p. 14, "biphasic T waves where the negative portion is
%       >= 1 mm in depth"; the same limit for the positive part is a choice of
%       this implementation);
%     - symmetric: the dominant part's widths at symmetry_level of its height,
%       before and after its peak, agree within symmetry_min_ratio (shorter /
%       longer; a choice of this implementation: the literature uses
%       'symmetrical' qualitatively, AHA/ACCF/HRS recommendations, part IV,
%       p. 4; fourth universal definition of myocardial infarction, p. 35);
%     - notched: a notch inside the dominant part (wave_notches, notches only,
%       no slurs);
%     - with u_peak: tu_merged when both T and U are positive and the trough
%       between their peaks stays above tu_merge_frac of the smaller of the
%       two (this implementation's reading of 'merged with the T wave',
%       AHA/ACCF/HRS recommendations, part IV, p. 5); u_taller when the U
%       amplitude exceeds the T amplitude ('its amplitude is greater than that
%       of the T wave', ibid., p. 5).
%
% Syntax:
%   res = t_wave_morphology(x, fs, t_start, t_peak, t_offset)
%   res = t_wave_morphology(x, fs, t_start, t_peak, t_offset, params)
%   res = t_wave_morphology(..., level=level, u_peak=u_peak)
%
% Inputs:
%   x: one lead of an average beat (uV), vector of any orientation
%   fs: sampling frequency (Hz)
%   t_start: start of the T search (T onset, or the J point), sample index (1-based)
%   t_peak: T peak, sample index (1-based), or [] / NaN; used only for the T-U relation (with
%       u_peak). The T window is t_start to t_offset; the T levels are measured over it, not at
%       t_peak.
%   t_offset: T offset, sample index (1-based)
%   params: struct of overrides of the defaults (optional; [] for none):
%       flat_uV (100): AHA/ACCF/HRS part IV p. 4 'between 0.1 and -0.1 mV' (uV)
%       upright_min_uV (100): chosen (uV)
%       biphasic_min_uV (100): athletes criteria p. 14 "negative portion is >= 1 mm", both parts
%           (uV; chosen)
%       symmetry_min_ratio (0.9): chosen (PTB-XL NORM: median 0.82, 75th percentile 0.90)
%       symmetry_level (0.5): the widths are measured at this fraction of the peak (chosen)
%       notch_min_depth_uV (20): chosen (uV)
%       tu_merge_frac (0.5): fraction of the smaller of T and U (chosen)
%       smooth_ms (8): moving average before all measures (ms)
%       t_min_samples (4): t_offset must lie at least this many samples after t_start
%   Name-Value options:
%   level: reference level (uV; the QRS-onset level); default 0
%   u_peak: U peak, sample index (1-based); [] or NaN (default) for none
%
% Outputs:
%   res: struct with the fixed fields
%       pos_uV, neg_uV: the largest positive and negative T levels (>= 0 and <= 0, uV)
%       amp_uV: the dominant one (signed, uV)
%       flat, upright, biphasic, notched: logical
%       sym_ratio: shorter / longer half width (NaN when a half width cannot be found)
%       symmetric: logical ([] when a half width cannot be found)
%       tu_merged, u_taller: logical ([] without u_peak, or without t_peak, or when the U peak
%           is not after the T peak)
%   Errors: t_wave_morphology:nan, 'beat contains NaN', when any sample of x is NaN,
%   in the window or not (checked before the window);
%   t_wave_morphology:window unless t_start + t_min_samples <= t_offset inside the beat.
%
% References:
%   P. M. Rautaharju, B. Surawicz, L. S. Gettes, et al., AHA/ACCF/HRS
%   recommendations for the standardization and interpretation of the
%   electrocardiogram, part IV: the ST segment, T and U waves, and the QT
%   interval, Circulation 2009;119:e241-e250,
%   doi:10.1161/CIRCULATIONAHA.108.191096.
%   J. A. Drezner et al., International criteria for electrocardiographic interpretation in
%   athletes, Br J Sports Med 2017;51:704-731, doi:10.1136/bjsports-2016-097331.
%   K. Thygesen et al., Fourth universal definition of myocardial infarction (2018), Eur Heart J
%   2019;40:237-269, doi:10.1093/eurheartj/ehy462 (page cited in the author accepted
%   manuscript).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%         sync with it
%   2026: Python arguments in the MATLAB order: params is the 6th positional argument, level and u_peak keyword-only
%         (Python before: level 6th and params 7th positional)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    t_start
    t_peak
    t_offset
    params = []
    opts.level (1,1) double = 0.0
    opts.u_peak = []
end
level = opts.level;
u_peak = opts.u_peak;
defaults = struct('flat_uV', 100.0, 'upright_min_uV', 100.0, 'biphasic_min_uV', 100.0, ...
    'symmetry_min_ratio', 0.9, 'symmetry_level', 0.5, 'notch_min_depth_uV', 20.0, ...
    'tu_merge_frac', 0.5, 'smooth_ms', 8.0, 't_min_samples', 4);
p = merge_params(defaults, params);
% A beat with NaN has no sign or level: refused before any measure.
x = beat_array(x, 't_wave_morphology');
n = numel(x);
% T window; it must hold at least t_min_samples samples for the shape tests.
a = as_index(t_start, n);
b = as_index(t_offset, n);
if isnan(a) || isnan(b) || b - a < p.t_min_samples
    error('t_wave_morphology:window', 't_wave_morphology: need t_start < t_offset inside the beat');
end
% Smoothed beat against the reference level.
y = smooth_reflect(x, fs, p.smooth_ms) - level;
seg = y(a : b);
% Largest positive and negative levels in the T window; the dominant part is the larger one (ties:
% positive).
pos = max(max(seg), 0.0); % 0 when the window has no part of that sign
neg = min(min(seg), 0.0);
if pos >= -neg
    amp = pos;
else
    amp = neg;
end
% Sign of the dominant part; it is rectified (s*seg) for the width and notch tests.
if amp >= 0
    s = 1;
else
    s = -1;
end
% Symmetry: half-amplitude widths of the rectified dominant part around its peak.
[~, k] = max(s*seg);
[up_w, down_w, ok_up, ok_down] = half_widths(s*seg, k, p.symmetry_level);
% The ratio needs both crossings and a non-zero width; otherwise symmetry is undecided.
if ok_up && ok_down && max(up_w, down_w) > 0
    sym_ratio = min(up_w, down_w)/max(up_w, down_w);
    symmetric = sym_ratio >= p.symmetry_min_ratio;
else
    sym_ratio = NaN;
    symmetric = [];
end
% Notches only (no slurs) in the dominant part, over the whole T window.
nt = wave_notches(x, fs, a, b, s, level, struct('notch_min_depth_uV', p.notch_min_depth_uV, ...
    'find_slurs', false, 'smooth_ms', p.smooth_ms));
% Amplitude descriptors (thresholds in the help); the T-U fields are filled below when measurable.
res = struct('pos_uV', pos, 'neg_uV', neg, 'amp_uV', amp, 'flat', abs(amp) < p.flat_uV, ...
    'upright', pos >= -neg && pos >= p.upright_min_uV, ...
    'biphasic', pos >= p.biphasic_min_uV && -neg >= p.biphasic_min_uV, ...
    'sym_ratio', sym_ratio, 'symmetric', symmetric, 'notched', ~isempty(nt.notches), ...
    'tu_merged', [], 'u_taller', []);
% T-U relation: only when the U peak lies after the T peak.
u = as_index(u_peak, n);
tp = as_index(t_peak, n);
if ~isnan(u) && ~isnan(tp) && u > tp + 1 % at least one sample between the peaks
    t_amp = y(tp);
    u_amp = y(u);
    % Trough between the peaks: the minimum for a positive U, the maximum for a negative U.
    if u_amp > 0
        trough = min(y(tp : u));
    else
        trough = max(y(tp : u));
    end
    % Merged: both waves positive and the trough stays at a sizeable fraction of the smaller one.
    smaller = min(abs(t_amp), abs(u_amp));
    res.tu_merged = u_amp > 0 && t_amp > 0 && trough >= p.tu_merge_frac*smaller;
    res.u_taller = abs(u_amp) > abs(t_amp);
end
end
