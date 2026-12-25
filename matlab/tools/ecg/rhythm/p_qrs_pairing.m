function out = p_qrs_pairing(p_times, qrs_times, fs, min_pr_ms, max_pr_ms)
% p_qrs_pairing - Relation of the P waves to the QRS complexes: P waves per RR interval and P-to-QRS pairing.
%
%   The P waves per RR interval, and every QRS paired with the latest unused
%   P wave that precedes it by a PR from min_pr_ms to max_pr_ms.
%
%   The QRS complexes are taken in time order; each takes the latest P wave
%   not yet used whose PR lies in the range (the P wave that conducts a QRS
%   is the last one before it that can still reach the ventricles). A P wave
%   goes with at most one QRS. The pairing is the basis of the AV relation:
%   in 1:1 conduction every beat has its P wave and no P wave is left over;
%   in second-degree or complete AV block P waves remain unpaired or the PR
%   varies from beat to beat. Both PR limits are required: what PR can be conduction is the
%   caller's choice (e.g. a diagnostic criterion's), not this function's.
%   The P waves per RR interval count every P wave in (previous QRS time,
%   this QRS time].
%
%   Times are sample indexes (1-based) at the sampling frequency fs (Hz); PR
%   intervals are in ms; a beat without a P wave has NaN in p_of_beat.
%
%   Counts are one-liners on the output, e.g. the unpaired P waves
%   numel(out.unpaired_p), the paired beats nnz(~isnan(out.p_of_beat)).
%
%   See also: av_conduction_pattern (the AV conduction pattern of a record,
%     with its thresholds)
%
% Syntax:
%   out = p_qrs_pairing(p_times, qrs_times, fs, min_pr_ms, max_pr_ms)
%
% Inputs:
%   p_times: Samples (1-based) of all P waves (conducted or not), increasing,
%       any orientation.
%   qrs_times: Samples (1-based) of the QRS complexes (onsets or R peaks, as
%       the caller chooses; the PR limits are in the same sense), increasing,
%       any orientation.
%   fs: Sampling frequency (Hz).
%   min_pr_ms, max_pr_ms: The PR range (ms) of a P wave that goes with a QRS.
%
% Outputs:
%   out: Struct with fixed fields (row vectors; indexes 1-based):
%       p_per_rr, p_per_rr_beat: for every beat after the first, the P waves
%           after the previous QRS time and up to this one, and the beat index.
%       p_of_beat: per QRS the index of its P wave, NaN when it has none.
%       pr, pr_beat: PR (ms) of the paired beats, and their indexes.
%       unpaired_p: P waves that go with no QRS.
%       beats_without_p: beats without a P wave.
%
% Example:
%   % Sinus rhythm at 75 per minute (fs = 1000 Hz), PR 160 ms:
%   out = p_qrs_pairing([100 900 1700], [260 1060 1860], 1000, 120, 200);
%   % out.p_of_beat = [1 2 3], out.pr = [160 160 160], out.p_per_rr = [1 1],
%   % out.unpaired_p and out.beats_without_p are empty.
%
% References:
%   ecg-diagnosis project (2026), the neutral measurement layer,
%   ecg_diagnosis/measure/rhythm.py (p_per_rr, pair_p_to_qrs).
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
    p_times {mustBeNumeric}
    qrs_times {mustBeNumeric}
    fs
    min_pr_ms (1,1) double
    max_pr_ms (1,1) double
end

MS_PER_S = 1000.0; % ms per s
fs = check_fs(fs, 'p_qrs_pairing');
p = vec(p_times);
q = vec(qrs_times);
% P waves in every RR interval, the RR interval belonging to the beat that ends it.
[per, per_beat] = series_of(p_per_rr(p, q));
% Greedy pairing in QRS order: the latest unused P wave with a PR in [min_pr_ms, max_pr_ms]; it is then used. The
% P wave that conducts a QRS is the last one before it that can reach the ventricles; greedy in time order gives
% each P wave to at most one QRS.
used = false(1, numel(p));
p_of_beat = nan(1, numel(q));
pairs = zeros(0, 2);
for i = 1 : numel(q)
    best = 0;
    for j = 1 : numel(p)
        pr = (q(i) - p(j))*MS_PER_S/fs;
        if ~used(j) && min_pr_ms <= pr && pr <= max_pr_ms
            best = j; % P times ascend, so the last match is the latest P
            best_pr = pr;
        end
    end
    if best > 0
        p_of_beat(i) = best;
        used(best) = true;
        pairs(end + 1, :) = [i, best_pr]; %#ok<AGROW>
    end
end
% Indexes are 1-based: p_of_beat holds P-wave indexes (NaN marks a beat without one).
[pr, pr_beat] = series_of(pairs);
idx_p = 1 : numel(p);
idx_q = 1 : numel(q);
out = struct('p_per_rr', per, 'p_per_rr_beat', per_beat, 'p_of_beat', p_of_beat, 'pr', pr, ...
    'pr_beat', pr_beat, 'unpaired_p', idx_p(~used), 'beats_without_p', idx_q(isnan(p_of_beat)));
end
