function [outs, fails] = delineate_12lead_per_beat_outs(x, fs, pos, width, center, rr, rr_next, delineator, sv)
% delineate_12lead_per_beat_outs - Delineate every beat alone, on the average beat's axis.
%
%   Used by ecg_delineate_per_beat_median and the per-beat median mode of
%   ecg_delineate_12lead: the points of the single beats are then merged by
%   medians (delineate_12lead_merge_beat_points),
%   which removes the beat-to-beat noise without the smearing of an averaged
%   beat. Each beat is cut with the average beat's window and alignment, so its points
%   are on the same axis as the average beat's, and delineated by
%   ecg_delineate_avg_beat. Beats whose window leaves the record are skipped. A beat
%   whose delineation raises has no points (it counts as a beat without the waves);
%   its reason is kept in fails.
%
% Syntax:
%   [outs, fails] = delineate_12lead_per_beat_outs(x, fs, pos, width, center, rr, rr_next, delineator, sv)
%
% Inputs:
%   x: Filtered leads, leads x samples (uV)
%   fs: Sampling frequency (Hz)
%   pos: Alignment samples of the beats (1-based, record axis)
%   width: Number of samples of the average beat
%   center: Alignment sample of the average beat (1-based, average-beat axis)
%   rr, rr_next: Median RR and following RR (ms), or [] (passed to
%       ecg_delineate_avg_beat as rr_ms and next_ms)
%   delineator: Struct of overrides of the ecg_delineate_avg_beat defaults
%   sv: Leads of the global curves (1-based), or []
%
% Outputs:
%   outs: 1 x k cell array of the delineations (ecg_delineate_avg_beat outputs) of
%       the beats delineated, in the order of pos
%   fails: 1 x f cell array of the error texts of the beats whose delineation
%       raised ('<identifier>: <message>', at most 200 characters)
%
% Notes:
%   The Python version (per_beat_outs) returns a dict {beat index: output};
%   this port returns the outputs of the delineated beats only, in the order
%   of pos.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

[~, c] = delineate_12lead_defaults(); % c.error_text_chars caps the failure texts
n = size(x, 2);
outs = {}; fails = {};
for j = 1 : numel(pos)
    a = fix(pos(j)) - fix(center) + 1;   % first sample of the beat's window (1-based)
    % A beat whose window leaves the record cannot be cut on the average beat's axis.
    if a < 1 || a - 1 + width > n
        continue
    end
    try
        outs{end + 1} = ecg_delineate_avg_beat(x(:, a : a + width - 1), fs, center, delineator, ...
            rr_ms=rr, sv_leads=sv, next_ms=rr_next); %#ok<AGROW>
    catch err
        % A beat that cannot be delineated counts as not having the points;
        % its reason is kept (truncated) for the diagnostics.
        t = sprintf('%s: %s', err.identifier, err.message);
        fails{end + 1} = t(1 : min(end, c.error_text_chars)); %#ok<AGROW>
    end
end
end
