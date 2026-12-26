function dl = ecg_delineate_per_beat_median(avg, fs, r_index, ecg, positions, params, opts)
% ecg_delineate_per_beat_median - Fiducial points of an average beat replaced, wave
%   by wave, by the medians of the points of its beats delineated one by one.
%
%   Every beat whose window (the average beat's time axis, as many samples as the
%   average beat, with the alignment sample at r_index) lies in the record is
%   delineated on its own by ecg_delineate_avg_beat. Wave by wave (P: onset, peak,
%   end; QRS: onset, end; T: onset, peak, end; U), the points of the average beat
%   become the medians over the beats that have the whole wave, when these are at
%   least half of the beats; otherwise the average beat's wave stands (a QRS that a
%   few noisy beats cannot bound keeps its average-beat bounds; a wave the average
%   beat lacks stays absent unless most beats show it). A merged wave out of order
%   with its neighbors returns to the average beat's values. The extremes over the
%   leads (earliest onset, latest end) are rebuilt from the merged lead points.
%   Compared with the points of the average beat, no averaging artifact enters, but
%   each beat carries its own noise; Li et al. (2026) likewise take the median of
%   per-beat estimates. The half-of-the-beats rule is an OSET design choice (not
%   taken from the reference).
%
% Syntax:
%   dl = ecg_delineate_per_beat_median(avg, fs, r_index, ecg, positions)
%   dl = ecg_delineate_per_beat_median(avg, fs, r_index, ecg, positions, params)
%   dl = ecg_delineate_per_beat_median(..., Name=Value)
%
% Inputs:
%   avg: Average beats, leads x samples (uV), one common time axis (a vector is one
%       lead, either orientation)
%   fs: Sampling frequency (Hz)
%   r_index: Alignment sample (R peak) of the average beats (1-based, average-beat
%       axis)
%   ecg: Filtered leads, leads x samples (uV), the signal the average beat was built
%       from (a vector is one lead)
%   positions: Alignment samples (1-based, record axis) of the beats of the average
%       beat (R peak plus template lag); every beat is cut to the samples
%       q - r_index + 1 ... q - r_index + size(avg, 2). Any orientation; non-integer
%       values are truncated toward zero on the 0-based sample scale (as in the
%       Python version)
%   params (optional): Struct of overrides of the ecg_delineate_avg_beat defaults
%       (the same as for the average beat); [] for none
%   Name-Value options:
%   rr_ms: Median RR interval of the beats (ms), passed to ecg_delineate_avg_beat;
%       [] (default) for none
%   sv_leads: Leads of the multilead (global) curves (1-based), passed to
%       ecg_delineate_avg_beat; [] (default) for all
%   next_ms: Time from the R peak to the next beat (ms), passed to
%       ecg_delineate_avg_beat; [] (default) for rr_ms
%   avg_delineation: The output of ecg_delineate_avg_beat on avg with the same
%       arguments (not modified); [] (default): computed here
%
% Outputs:
%   dl: A copy of the average beat's delineation (global_points, global_extremes,
%       leads, curves; see ecg_delineate_avg_beat) whose points (1-based samples of
%       the average-beat axis; in global_points and the lead structs [] = absent, a
%       field left out = not delineated; in global_extremes NaN = no lead has the
%       point) are the per-beat medians, plus n_beats: the number of beats
%       delineated. A beat whose own delineation raises is not among them, and
%       counts as a beat without the waves in the half-of-the-beats rule.
%       per_beat_points holds the points of every beat before the merge (struct):
%       names (1 x 11 cell array of the point names p_onset, p_peak, p_offset,
%       qrs_onset, qrs_offset, t_onset, t_peak, t_offset, u_onset, u_peak,
%       u_offset: the last axis of the arrays), beats (1 x k, the index in positions
%       (1-based) of each delineated beat: the rows), global_points (k x 11: each
%       beat's global points) and leads (k x leads x 11: each beat's points per
%       lead), both in 1-based samples of the average-beat axis (subtract 1 and
%       divide by fs for seconds), NaN = the beat does not have the point (absent or
%       not delineated; the U columns of global_points are NaN: there is no global U
%       wave), n_failed (count of the beats whose delineation raised; they have no
%       row) and average (struct global_points, global_extremes, leads (cell array of
%       structs): the average beat's own points before the merge, [] = absent, a
%       field left out = not delineated). The merge described above applied to
%       per_beat_points gives the merged points of dl
%
% References:
%   Li Q, Barnett K, Xue J, et al. Fusion-based QT interval estimation for enhanced
%   long QT detection on a South African population using mobile ECG. Physiol Meas
%   2026;47:025011. doi:10.1088/1361-6579/ae3fe4
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026 (v5.1.0): a beat whose delineation raises counts as a beat without the
%       waves in the half-of-the-beats rule (it was left out of the count)
%   2026 (v5.1.0): the output per_beat_points: the points of every beat before the
%       merge (no other output changes)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    avg {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    r_index (1,1) double
    ecg {mustBeNumeric}
    positions {mustBeNumeric}
    params = []
    opts.rr_ms = []
    opts.sv_leads = []
    opts.next_ms = []
    opts.avg_delineation = []
end
a = double(avg);
if isvector(a), a = a(:).'; end
x = double(ecg);
if isvector(x), x = x(:).'; end
if isempty(params), params = struct(); end
% The average beat's own points are the fallback of every wave.
dl = opts.avg_delineation;
if isempty(dl)
    dl = ecg_delineate_avg_beat(a, fs, r_index, opts.rr_ms, params, sv_leads=opts.sv_leads, ...
        next_ms=opts.next_ms);
end
if isstruct(dl.leads), dl.leads = num2cell(dl.leads(:).'); end    % a struct array of leads is read as a cell
% The extremes in the chain's convention ([] for no lead), back to NaN at the end.
dl.global_extremes = nan_to_empty(dl.global_extremes);
% Each beat delineated alone on the average beat's axis, then the wave-by-wave medians.
% Positions as a sample row, whatever the orientation. Non-integer positions (and r_index) are truncated toward
% zero on the 0-based samples, so that MATLAB and Python cut the same beat windows.
pos = fix(double(positions(:).') - 1) + 1;
[outs, fails, idx] = delineate_12lead_per_beat_outs(x, fs, pos, size(a, 2), fix(r_index - 1) + 1, opts.rr_ms, ...
    opts.next_ms, params, opts.sv_leads);
% A beat whose delineation raised is a beat without the waves in the half-of-the-beats rule.
beat_points = delineate_12lead_per_beat_points(dl, outs, numel(fails), idx);   % before the merge changes dl
dl = delineate_12lead_merge_beat_points(dl, outs, numel(fails));
f = fieldnames(dl.global_extremes);
for i = 1 : numel(f)
    if isempty(dl.global_extremes.(f{i})), dl.global_extremes.(f{i}) = NaN; end   % no lead has the point
end
dl.n_beats = numel(outs);
dl.per_beat_points = beat_points;
end

function s = nan_to_empty(s)
% nan_to_empty - Scalar NaN fields of the struct s replaced by [], the "absent"
%   convention of the per-beat merge (delineate_12lead_merge_beat_points).
f = fieldnames(s);
for i = 1 : numel(f)
    if ~isempty(s.(f{i})) && isnan(s.(f{i})), s.(f{i}) = []; end
end
end
