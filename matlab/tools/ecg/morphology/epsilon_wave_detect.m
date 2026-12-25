function res = epsilon_wave_detect(x, fs, qrs_offset, params, opts)
% epsilon_wave_detect - Epsilon wave between the QRS offset and the T onset, in one lead.
%
%   Epsilon wave: 'distinct low amplitude signal (small positive deflection or notch) between the
%   end of the QRS complex and onset of the T wave' (international criteria for ECG
%   interpretation in athletes, Drezner et al. 2017, p. 3; ESC 2022).
%
%   In the segment from the QRS offset to st_end (T onset; at most window_ms long) an epsilon
%   wave is a distinct deflection: a local maximum, away from the segment's ends by edge_ms,
%   followed by a reversal (a local minimum after it, so that a rise into the T wave does not
%   count), standing at least min_uV and at most max_uV (low amplitude) above the higher of the
%   minima on its two sides. The tallest such deflection of the smoothed segment is reported.
%   Smoothing (a short moving average, smooth_ms) removes sample-level noise ripples that would
%   otherwise create spurious extrema. The documents print no limits, and interobserver
%   variability is high (Drezner et al. 2017, p. 3), so all limits are choices of this
%   implementation and parameters.
%
% Syntax:
%   res = epsilon_wave_detect(x, fs, qrs_offset)
%   res = epsilon_wave_detect(x, fs, qrs_offset, params)
%   res = epsilon_wave_detect(..., st_end=st_end)
%
% Inputs:
%   x: one lead of an average beat (uV), vector of any orientation
%   fs: sampling frequency (Hz)
%   qrs_offset: QRS offset (sample index, 1-based); [] or NaN: not applicable (present [])
%   params: struct of overrides of the defaults (optional; [] for none):
%       window_ms (80): longest search segment after the QRS offset (ms)
%       min_uV (20): smallest height of the deflection (uV)
%       max_uV (300): largest height: the wave is of low amplitude (uV)
%       edge_ms (6): the maximum must lie this far from both ends of the segment (ms)
%       smooth_ms (4): moving average before the search (ms)
%       min_inner_samples (4): the segment needs this many samples beyond its two edges
%   Name-Value options:
%   st_end: T onset (sample index, 1-based); [] or NaN (default): QRS offset + window_ms
%
% Outputs:
%   res: struct, always with the fields
%       present: logical; [] when not applicable (no QRS offset, or the segment is too short)
%       index: sample of the deflection found (1-based), else NaN
%       height_uV: its height (uV), else NaN
%   The error epsilon_wave_detect:nan, 'beat contains NaN', is raised when any sample of x is NaN,
%   in the window or not (checked before the window).
%
% References:
%   J. A. Drezner et al., International criteria for electrocardiographic interpretation in
%   athletes, Br J Sports Med 2017;51:704-731, doi:10.1136/bjsports-2016-097331.
%   K. Zeppenfeld et al., 2022 ESC Guidelines for the management of patients with ventricular
%   arrhythmias and the prevention of sudden cardiac death, Eur Heart J 2022;43:3997-4126,
%   doi:10.1093/eurheartj/ehac262.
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

arguments
    x {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    qrs_offset
    params = []
    opts.st_end = []
end
st_end = opts.st_end;
defaults = struct('window_ms', 80.0, 'min_uV', 20.0, 'max_uV', 300.0, 'edge_ms', 6.0, ...
    'smooth_ms', 4.0, 'min_inner_samples', 4);
p = merge_params(defaults, params);
x = beat_array(x, 'epsilon_wave_detect'); % error when a sample is NaN
n = numel(x);
res = struct('present', [], 'index', NaN, 'height_uV', NaN);
a = as_index(qrs_offset, n);
if isnan(a)
    return
end
% Search segment: QRS offset to the earliest of offset + window_ms, the T onset and the end of the
% beat.
e = a + n_of(p.window_ms, fs);
s_end = as_index(st_end, n);
if ~isnan(s_end)
    e = min(e, s_end);
end
e = min(e, n);
edge = n_of(p.edge_ms, fs);
% Too short to hold a maximum away from both edges: not applicable rather than absent.
if e - a < 2*edge + p.min_inner_samples
    return
end
% Smooth the whole beat (reflected edges), then keep the segment; local extrema of the segment
% are the candidate deflections and reversals.
ys = smooth_reflect(x, fs, p.smooth_ms);
seg = ys(a : e); % e inclusive
L = numel(seg);
[maxima, minima] = local_extrema(seg);
best_m = NaN;
best_h = NaN;
for m = maxima
    % A maximum at the segment's edges is the end of the QRS or the start of the T wave, not a
    % separate wave.
    if m - 1 < edge || L - m < edge
        continue
    end
    after = minima(minima > m);
    if isempty(after)
        continue % no reversal after it: the rise into the T wave, not a wave
    end
    % Height above the higher of the two flanking minima (the segment start when no minimum
    % precedes it).
    before = minima(minima < m);
    if ~isempty(before)
        low_before = seg(before(end));
    else
        low_before = min(seg(1 : m - 1));
    end
    h = seg(m) - max(low_before, seg(after(1)));
    % Keep the tallest deflection within the low-amplitude band.
    if h >= p.min_uV && h <= p.max_uV && (isnan(best_m) || h > best_h)
        best_m = m;
        best_h = h;
    end
end
res.present = ~isnan(best_m);
if res.present
    res.index = a + best_m - 1; % segment index back to the beat
    res.height_uV = best_h;
end
end
