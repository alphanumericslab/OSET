function out = morph12_p_leads(v)
% morph12_p_leads - The leads whose P wave can be judged on the average beat (port of _p_leads of ecg_morphology_p_12lead).
%
%   Every lead with an average beat and P points: either both P points are
%   numbers with offset after onset (absent false), or both are [], i.e. the
%   delineator found no P wave in that lead (absent true; onset and offset
%   NaN). Leads not delineated (no P fields) or with an inconsistent P (one
%   point only, offset not after onset) are left out.
%
% Syntax:
%   out = morph12_p_leads(v)
%
% Inputs:
%   v: A view of the delineation (detections_12lead_view)
%
% Outputs:
%   out: 1 x n struct array in the order of v.leads, fields lead (char), beat
%       (1 x samples, the lead's average beat, uV), onset, offset (1-based
%       samples of the average beat; NaN for an absent P wave) and absent
%       (logical)
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

out = reshape(struct('lead', {}, 'beat', {}, 'onset', {}, 'offset', {}, 'absent', {}), 1, 0);
if isempty(v.avg)
    return
end
for i = 1 : numel(v.leads)
    % A lead without the P fields was not delineated for P: left out.
    pts = v.avg_points{i};
    if ~isstruct(pts) || ~isfield(pts, 'p_onset') || ~isfield(pts, 'p_offset')
        continue
    end
    [on, on_ok] = detections_12lead_number(pts, 'p_onset');
    [off, off_ok] = detections_12lead_number(pts, 'p_offset');
    x = double(v.avg(i, :));
    % Both points empty: the delineator found no P wave (absent); both numbers in order: a P
    % wave to judge; anything else is inconsistent and left out.
    if isempty(pts.p_onset) && isempty(pts.p_offset)
        out(end + 1) = struct('lead', v.leads{i}, 'beat', x, 'onset', NaN, 'offset', NaN, 'absent', true); %#ok<AGROW>
    elseif on_ok && off_ok && off > on
        out(end + 1) = struct('lead', v.leads{i}, 'beat', x, 'onset', on, 'offset', off, 'absent', false); %#ok<AGROW>
    end
end
end
