function tf = rhythm12_chaotic(labels, corr, rr, hr, p)
% rhythm12_chaotic - Chaotic ventricular activity (ventricular fibrillation) for rhythm_analysis_12lead.
%
%   'A chaotic rhythm with undulations that are irregular in timing and
%   morphology, without discrete QRS complexes' (ESC 2022); 'Chaotic and
%   irregular deflections of varying amplitude and contour', 'Heart Rate >
%   100 BPM' (Emory). The deflections the beat detector took for beats are
%   irregular in morphology (no shape cluster holds chaotic_dominant_share of
%   them and their median correlation with their cluster template is below
%   chaotic_min_corr) and in timing (RR range above rr_irregular_tol_ms), at
%   a rate above tachy_bpm. False with fewer than chaotic_min_beats
%   deflections or fewer than two RR intervals. Port of
%   rhythm_analysis_12lead._chaotic of the Python version.
%
% Syntax:
%   tf = rhythm12_chaotic(labels, corr, rr, hr, p)
%
% Inputs:
%   labels: Shape cluster of every beat (vector)
%   corr: Correlation of every beat with its cluster template (vector)
%   rr: RR intervals (ms, vector)
%   hr: Heart rate (bpm)
%   p: Struct of the options (chaotic_min_beats, chaotic_dominant_share,
%       chaotic_min_corr, rr_irregular_tol_ms, tachy_bpm)
%
% Outputs:
%   tf: Logical scalar, true for chaotic ventricular activity
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

tf = false;
% Too few deflections or intervals to judge their irregularity.
if numel(labels) < p.chaotic_min_beats || numel(rr) < 2
    return
end
% Morphology: share of the largest shape cluster; timing: RR range; rate: above tachycardia.
u = unique(labels);
biggest = max(arrayfun(@(k) sum(labels == k), u)) / numel(labels);
tf = biggest < p.chaotic_dominant_share && median(corr) < p.chaotic_min_corr && ...
    max(rr) - min(rr) > p.rr_irregular_tol_ms && hr > p.tachy_bpm;
end
