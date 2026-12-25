function cl = detections_12lead_rr_clusters(vals, gap)
% detections_12lead_rr_clusters - Single-linkage clustering of 1-D values (e.g. RR intervals) split at gaps above a limit.
%
%   Internal helper of the 12-lead detectors (MATLAB port of
%   oset.ecg._detections_12lead.rr_clusters); not part of the public API.
%
%   The values are sorted and a new cluster starts wherever two consecutive
%   sorted values differ by more than gap (same unit as the values). This is
%   single-linkage clustering in one dimension: two values share a cluster
%   when a chain of values with steps of at most gap joins them. On RR
%   intervals it separates, e.g., the short coupling intervals of premature
%   beats from the long compensatory pauses. NaN values sort last and join the
%   last cluster.
%
% Syntax:
%   cl = detections_12lead_rr_clusters(vals, gap)
%
% Inputs:
%   vals: Values (vector, any orientation, e.g. RR intervals in ms)
%   gap: Largest gap within a cluster (unit of vals)
%
% Outputs:
%   cl: 1 x k cell array of 1 x m rows, the clusters' values in increasing
%       order; {} (1 x 0) for no values
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

vs = sort(reshape(double(vals), 1, []));
cl = cell(1, 0);
if isempty(vs)
    return
end
% A new cluster after every gap wider than gap (a NaN difference is never a gap).
brk = find(diff(vs) > gap);
first = [1, brk + 1];
last = [brk, numel(vs)];
cl = cell(1, numel(first));
for i = 1 : numel(first)
    cl{i} = vs(first(i) : last(i));
end
end
