function pts = delineate_12lead_per_beat_points(dl, outs, n_failed, beats)
% delineate_12lead_per_beat_points - The points of the beats before they are merged, as
%   arrays (the input of delineate_12lead_merge_beat_points).
%
% Syntax:
%   pts = delineate_12lead_per_beat_points(dl, outs, n_failed, beats)
%
% Inputs:
%   dl: The average beat's delineation before the merge (fields global_points,
%       global_extremes, leads), point structs with [] for an absent wave
%   outs: 1 x k cell array of the beats' delineations (fields global_points, leads)
%   n_failed: Number of beats whose delineation raised (count)
%   beats: 1 x k indices (1-based) of the beats of outs in the caller's list of beats
%
% Outputs:
%   pts: Struct:
%       names: 1 x 11 cell array of the point names, the last axis of the arrays
%           (the P, QRS, T and U points)
%       beats: The input beats (the rows of the arrays)
%       global_points: k x 11, each beat's global points (1-based samples of the
%           average-beat axis; NaN = the beat does not have the point: absent or not
%           delineated; the U columns are NaN, there is no global U wave)
%       leads: k x leads x 11, each beat's points per lead (same units and NaN
%           meaning)
%       n_failed: The input n_failed (these beats have no row)
%       average: Struct (global_points, global_extremes: structs; leads: cell array
%           of structs) of the average beat's own points before the merge ([] =
%           absent, a field left out = not delineated): the points a wave keeps when
%           fewer than half of the beats have it, or when the merged wave is out of
%           order
%
% Revision History:
%   2026 (v5.1.0): First version (with per_beat_points of the Python version)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

names = {'p_onset', 'p_peak', 'p_offset', 'qrs_onset', 'qrs_offset', 't_onset', 't_peak', 't_offset', ...
    'u_onset', 'u_peak', 'u_offset'};
nb = numel(outs);
nl = numel(dl.leads);
glob = NaN(nb, numel(names));
leads = NaN(nb, nl, numel(names));
for i = 1 : nb
    glob(i, :) = row(outs{i}.global_points, names);
    for lead = 1 : nl
        leads(i, lead, :) = row(outs{i}.leads{lead}, names);
    end
end
pts = struct();
pts.names = names;
pts.beats = reshape(beats, 1, []);
pts.global_points = glob;
pts.leads = leads;
pts.n_failed = n_failed;
pts.average = struct('global_points', dl.global_points, 'global_extremes', dl.global_extremes);
pts.average.leads = reshape(dl.leads, 1, []);
end

function v = row(p, names)
% row - The points names of the point struct p as a row (NaN where p has none).
v = NaN(1, numel(names));
for k = 1 : numel(names)
    e = delineate_12lead_get(p, names{k});
    if ~isempty(e), v(k) = e; end
end
end
