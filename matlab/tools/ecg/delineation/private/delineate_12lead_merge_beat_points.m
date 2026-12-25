function dl = delineate_12lead_merge_beat_points(dl, outs)
% delineate_12lead_merge_beat_points - The points of an average beat's delineation
%   replaced by the medians over its beats' own points.
%
%   Wave by wave, globally and per lead, a point becomes the median over the beats
%   that have the whole wave, when these are at least half of the beats; otherwise
%   the wave keeps the average beat's points (a wave found in a minority of beats is
%   not taken from them). Half is the majority rule and the median's 50 % breakdown
%   point: when most beats lack the whole wave, a median over the others would come
%   from a minority. The median of independent per-beat estimates removes the
%   beat-to-beat noise that delineating one beat carries, and avoids the smearing of
%   an averaged beat (Li et al. 2026). A merged wave that would break the order of
%   the points (P before QRS before T before U) keeps the average beat's points. The
%   extremes over the leads are rebuilt from the merged lead points.
%
% Syntax:
%   dl = delineate_12lead_merge_beat_points(dl, outs)
%
% Inputs:
%   dl: The average beat's delineation (fields global_points, global_extremes,
%       leads), point structs with [] for an absent wave
%   outs: Cell array of the beats' delineations (fields global_points, leads)
%
% Outputs:
%   dl: dl with the merged points (a P or T extreme that no lead has is [])
%
% References:
%   Li Q, Barnett K, Xue J, et al. Fusion-based QT interval estimation for enhanced
%   long QT detection on a South African population using mobile ECG. Physiol Meas
%   2026;47:025011. doi:10.1088/1361-6579/ae3fe4
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if isempty(outs)
    return
end
% Global points from the beats' global points; each lead from the beats' points in that lead.
dl.global_points = merge(dl.global_points, cellfun(@(o) o.global_points, outs, 'UniformOutput', false));
for i = 1 : numel(dl.leads)
    dl.leads{i} = merge(dl.leads{i}, cellfun(@(o) o.leads{i}, outs, 'UniformOutput', false));
end
% Earliest onset and latest end over the leads. A P or T wave no lead has is cleared (P and T waves can be truly
% absent, and a stale extreme would be a guessed point); the QRS extremes are kept (every beat has a QRS: a beat is
% an R peak).
ext = dl.global_extremes;
keys = {'qrs_onset', 'qrs_offset', 'p_onset', 'p_offset', 't_offset'};
fns = {@min, @max, @min, @max, @max};
for q = 1 : numel(keys)
    k = keys{q};
    v = [];
    for i = 1 : numel(dl.leads)
        e = delineate_12lead_get(dl.leads{i}, k);
        if ~isempty(e), v(end + 1) = e; end %#ok<AGROW>
    end
    if ~isempty(v)
        ext.(k) = fns{q}(v);
    elseif isfield(ext, k) && ~any(strcmp(k, {'qrs_onset', 'qrs_offset'}))
        ext.(k) = [];
    end
end
dl.global_extremes = ext;
end

function target = merge(target, got)
% merge - Wave by wave, the points of the point struct target replaced by their
%   medians over the beats' point structs got that have the whole wave, when
%   these are at least half of the beats; a merged wave out of order is
%   reverted to target's points. The medians are rounded half to even on the
%   0-based sample, as Python's round, for parity.
waves = {{'p_onset', 'p_peak', 'p_offset'}, {'qrs_onset', 'qrs_offset'}, {'t_onset', 't_peak', 't_offset'}, ...
    {'u_onset', 'u_peak', 'u_offset'}};
for w = 1 : numel(waves)
    names = waves{w}(isfield(target, waves{w}));
    if isempty(names)
        continue
    end
    have = got(cellfun(@(g) all(cellfun(@(k) ~isempty(delineate_12lead_get(g, k)), names)), got));
    if numel(have) * 2 >= numel(got)     % at least half of the beats have the whole wave
        old = target;
        for i = 1 : numel(names)
            k = names{i};
            m = median(cellfun(@(g) g.(k), have));
            target.(k) = np_round(m - 1) + 1;    % half to even on the 0-based sample (Python round)
        end
        if ~ordered(target)
            target = old;
        end
    end
end
end

function ok = ordered(pt)
% ordered - True when the points of each wave and its neighbours are in time order.
seq = {{'p_onset', 'p_peak', 'p_offset', 'qrs_onset'}, {'qrs_onset', 'qrs_offset'}, ...
    {'qrs_offset', 't_onset', 't_peak', 't_offset'}, {'t_offset', 'u_onset', 'u_peak', 'u_offset'}};
ok = true;
for s = 1 : numel(seq)
    v = cellfun(@(k) delineate_12lead_get(pt, k), seq{s}, 'UniformOutput', false);
    if all(~cellfun(@isempty, v)) && any(diff([v{:}]) < 0)
        ok = false;
        return
    end
end
end
