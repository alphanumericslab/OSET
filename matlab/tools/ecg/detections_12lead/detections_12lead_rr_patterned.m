function tf = detections_12lead_rr_patterned(rr, gap_ms, max_clusters, min_rr, min_share, share)
% detections_12lead_rr_patterned - Tests RR intervals for a repeating ('regularly irregular') pattern such as bigeminy.
%
%   Internal helper of the 12-lead detectors (MATLAB port of
%   oset.ecg._detections_12lead.rr_patterned); not part of the public API.
%
%   Ventricular ectopy at a fixed coupling (bigeminy, trigeminy) makes the
%   rhythm irregular, but regularly so: the RR intervals take a few distinct
%   values that alternate in a fixed order, unlike the random irregularity of
%   atrial fibrillation. The test:
%   1. the RR intervals are clustered (detections_12lead_rr_clusters, split
%      at gaps above gap_ms); there must be 2 .. max_clusters clusters (one
%      cluster is a regular rhythm, many are an irregular one), each holding
%      at least min_share of the intervals;
%   2. each interval is labelled by its cluster, and the label sequence must
%      repeat with a period of 2 (bigeminy) or 3 (trigeminy) beats at share of
%      the positions or more (label(i + period) == label(i)).
%   At least min_rr intervals are needed.
%
% Syntax:
%   tf = detections_12lead_rr_patterned(rr, gap_ms, max_clusters, min_rr, min_share, share)
%
% Inputs:
%   rr: RR intervals (ms), in time order (vector, any orientation)
%   gap_ms: Gap between sorted RR intervals that splits two clusters (ms)
%   max_clusters: Most clusters of a pattern (count)
%   min_rr: Fewest RR intervals (count)
%   min_share: Smallest share of the intervals in each cluster (unitless)
%   share: Smallest share of the positions where the cluster label repeats
%       after the period (unitless)
%
% Outputs:
%   tf: True for a repeating RR pattern (false with too few intervals or not
%       2 .. max_clusters clusters)
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Two or more well-populated RR clusters are needed (one cluster is a regular rhythm, many are irregular).
rr = reshape(double(rr), 1, []);
cl = detections_12lead_rr_clusters(rr, gap_ms);
tf = false;
if ~(1 < numel(cl) && numel(cl) <= max_clusters) || numel(rr) < min_rr
    return
end
if min(cellfun(@numel, cl)) < min_share * numel(rr)
    return
end
% Label each interval by its cluster (the upper edges split the sorted values), then test the label sequence for
% a period of 2 or 3 beats.
edges = cellfun(@(c) c(end), cl(1 : end - 1));
lab = sum(edges(:) < rr, 1);                     % numpy searchsorted(edges, rr, side='left')
lab(isnan(rr)) = numel(edges);                   % numpy sorts NaN after every edge
for period = [2, 3]                              % bigeminy and trigeminy
    if numel(lab) > period && mean(lab(period + 1 : end) == lab(1 : end - period)) >= share
        tf = true;
        return
    end
end
end
