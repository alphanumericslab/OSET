function out = rhythm_regularity(r_peaks, atrial_peaks, fs)
% rhythm_regularity - Rate and regularity of the atrial and ventricular rhythms of an ECG record.
%
%   Rates, mean, sample SD, coefficient of variation and range of the PP and
%   RR intervals, and the atrial events per RR interval.
%
%   No threshold is applied: whether a rhythm is regular is the caller's
%   decision. The range (longest minus shortest interval, ms) and the range in
%   percent of the mean interval are the measures of a 'constant' or
%   'regular' rate that a diagnostic criterion reads against its own
%   tolerance; both are NaN with fewer than two intervals (one interval shows
%   no variation). Both rates are 60000 / the mean interval of the intervals
%   given (no minimum number of intervals: that is a policy of the caller).
%
%   The atrial events are the P peaks, or the f / F wave peaks in
%   fibrillation or flutter. Event times are sample indexes (1-based) at the
%   sampling frequency fs (Hz); intervals are in ms, rates in beats per
%   minute. An input that is NaN (not available: Python None) makes every
%   quantity that needs it NaN; [] is an empty list of events.
%
%   See also: rr_interval_series, hr_from_peaks
%
% Syntax:
%   out = rhythm_regularity(r_peaks, atrial_peaks, fs)
%
% Inputs:
%   r_peaks: Samples (1-based) of the R peaks, any orientation; NaN: not
%       available.
%   atrial_peaks: Samples (1-based) of the atrial events (P peaks, or f / F
%       wave peaks), any orientation; NaN: not available.
%   fs: Sampling frequency (Hz).
%
% Outputs:
%   out: Struct with fixed fields: pp, pp_mean, pp_sd, pp_cv, pp_range,
%       pp_range_pct, rr, rr_mean, rr_sd, rr_cv, rr_range, rr_range_pct (the
%       intervals as row vectors (ms), their mean and sample SD (ms, n - 1),
%       CV, range (ms) and range in percent of the mean); atrial_rate,
%       ventricular_rate (bpm); atrial_per_rr (row: atrial events after the
%       previous R peak and up to this one, per RR interval),
%       atrial_per_rr_mean, atrial_per_rr_mode (the smaller on ties);
%       atrial_count, ventricular_count. NaN for a number that is not defined
%       (an input that is not available, fewer than two intervals for an SD
%       or a range).
%
% References:
%   ecg-diagnosis project (2026), the neutral measurement layer,
%   ecg_diagnosis/measure/rhythm.py (rate_and_regularity).
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    r_peaks {mustBeNumeric}
    atrial_peaks {mustBeNumeric}
    fs
end

fs = check_fs(fs, 'rhythm_regularity');
r_na = not_available(r_peaks);
a_na = not_available(atrial_peaks);
out = struct();
% PP and RR intervals and their summaries; all NaN for an input that is not available.
tags = {'pp', 'rr'};
peaks = {atrial_peaks, r_peaks};
na = [a_na, r_na];
for m = 1 : 2
    tag = tags{m};
    if na(m)
        vals = zeros(1, 0);
        [mean_v, sd, cv, rng, rng_pct] = deal(NaN);
    else
        pairs = intervals(fs, vec(peaks{m}), [], 'rhythm_regularity');
        vals = pairs(:, 2).';
        [mean_v, sd, cv, rng, rng_pct] = interval_summary(vals);
    end
    out.(tag) = vals;
    out.([tag '_mean']) = mean_v;
    out.([tag '_sd']) = sd;
    out.([tag '_cv']) = cv;
    out.([tag '_range']) = rng;
    out.([tag '_range_pct']) = rng_pct;
end
% Rates from the mean intervals.
out.atrial_rate = rate(out.pp_mean);
out.ventricular_rate = rate(out.rr_mean);
% Atrial events per RR interval: those after the previous R peak and up to this one (needs both inputs).
if a_na || r_na
    per = zeros(1, 0);
else
    pairs = p_per_rr(vec(atrial_peaks), vec(r_peaks));
    per = pairs(:, 2).';
end
out.atrial_per_rr = per;
if ~isempty(per)
    out.atrial_per_rr_mean = sum(per)/numel(per);
    out.atrial_per_rr_mode = mode_smallest(per);
else
    out.atrial_per_rr_mean = NaN;
    out.atrial_per_rr_mode = NaN;
end
if a_na
    out.atrial_count = NaN;
else
    out.atrial_count = numel(atrial_peaks);
end
if r_na
    out.ventricular_count = NaN;
else
    out.ventricular_count = numel(r_peaks);
end
end

function tf = not_available(x)
% A scalar NaN stands for Python None (not available).
tf = isscalar(x) && isnan(x);
end
