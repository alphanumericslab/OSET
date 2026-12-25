function [points, corr] = ecg_beat_points_template(x, fs, positions, template, center, template_points, opts)
% ecg_beat_points_template - Fiducial points of every beat of a record by template
%   matching to a delineated template beat (multilead).
%
%   The beats of one shape cluster share the template (their median beat) whose points
%   were delineated on the template itself. For each beat and each wave (P, QRS, T),
%   the multilead segment of the template around the wave (from the wave's first point
%   - margin_ms to its last point + margin_ms) is matched to the beat by the
%   normalised cross-correlation over a lag range; the wave's points in the beat are
%   the template's points shifted by the lag of the largest correlation. The QRS lag
%   range is small (the beats are aligned on their R peaks); the P lag range is narrow
%   too (the PR interval of conducted beats changes little from beat to beat; a wide
%   range lets the match follow a P wave that is not locked to the QRS, as in AV
%   dissociation, and fakes a constant PR); the T lag range follows the QT change with
%   the RR. The best correlation of every wave is returned, so a caller can judge the
%   match (e.g. a P wave that is matched poorly is no evidence of a conducted P wave).
%   A wave whose best correlation is below min_corr is not delineated in that beat
%   (its fields are left out), and so is a wave for which no lag fits in the record,
%   whatever min_corr (even -Inf); a wave absent from the template ([]) is absent ([])
%   in every beat of the cluster. The varying field set is deliberate: a left-out
%   field is "not delineated", [] is "absent". All sample indexes are 1-based.
%
% Syntax:
%   [points, corr] = ecg_beat_points_template(x, fs, positions, template, center, template_points)
%   [points, corr] = ecg_beat_points_template(..., Name=Value)
%
% Inputs:
%   x: ECG, channels x samples (a vector is one channel, either orientation; any
%       amplitude unit: the match is a normalised correlation): the signal the
%       template was built from
%   fs: Sampling frequency (Hz)
%   positions: Alignment sample of every beat (1-based; the sample that corresponds
%       to center)
%   template: Template beat, channels x samples (units of x)
%   center: Alignment sample of the template (1-based)
%   template_points: Struct {name: 1-based index on the template, or [] (absent)}
%       with any subset of the fields p_onset, p_peak, p_offset, qrs_onset,
%       qrs_offset, t_onset, t_peak, t_offset (a NaN value is also read as absent)
%   Name-Value options:
%   lag_ms: Struct of lag ranges per wave (ms), any subset of the fields p, qrs, t
%       (default p = 20, qrs = 10, t = 50); [] for the defaults
%   margin_ms: The matched segment extends this far beyond the wave's onset and
%       offset (ms; default 20)
%   min_corr: Minimum normalised cross-correlation (unitless) to accept a match
%       (default 0.6)
%
% Outputs:
%   points: 1 x beats cell array; cell k is a struct {name: 1-based sample index in
%       the record, or [] (absent)}; the fields of waves not matched are left out
%   corr: 1 x beats cell array; cell k is a struct {wave (p, qrs, t): best
%       correlation} (-Inf when no lag fits in the record); waves absent from the
%       template are left out
%
% Notes:
%   The normalised cross-correlation (private ncc) removes each lead's mean over the
%   segment and correlates all leads jointly, so it is insensitive to baseline offset
%   and gain but weighs the leads with the larger deflections more. Ties keep the
%   first (most negative) lag.
%
% References:
%   Template matching of a delineated representative beat; the lag ranges and the
%   minimum correlation are parameters. See also Laguna P, Jane R, Caminal P.
%   Automatic detection of wave boundaries in multilead ECG signals: validation with
%   the CSE database. Comput Biomed Res 1994;27(1):45-60. doi:10.1006/cbmr.1994.1006
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project); kept in sync
%       with the reviewed Python version (a wave for which no lag fits in the record is
%       not matched, whatever min_corr)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    positions {mustBeNumeric}
    template {mustBeNumeric}
    center (1,1) double
    template_points struct
    opts.lag_ms = []
    opts.margin_ms (1,1) double = 20.0
    opts.min_corr (1,1) double = 0.6
end
lag_ms = opts.lag_ms;
margin_ms = opts.margin_ms;
min_corr = opts.min_corr;

x = double(x);
if isvector(x), x = x(:).'; end
tpl = double(template);
if isvector(tpl), tpl = tpl(:).'; end
n = size(x, 2);
% Lag ranges (ms): narrow for the R-aligned QRS and the PR-locked P wave, wider for the T wave, whose timing
% follows the QT change with the RR.
lags = struct('p', 20.0, 'qrs', 10.0, 't', 50.0);
if isstruct(lag_ms)
    fn = fieldnames(lag_ms);
    for i = 1 : numel(fn)
        lags.(fn{i}) = lag_ms.(fn{i});
    end
end
ms = @(v) np_round(v * fs / 1000.0);     % ms -> samples
m = ms(margin_ms);
% the points of each wave; a wave is matched as one multilead segment spanning its points
waves = {'p', {'p_onset', 'p_peak', 'p_offset'}; ...
    'qrs', {'qrs_onset', 'qrs_offset'}; ...
    't', {'t_onset', 't_peak', 't_offset'}};
positions = double(positions(:).');
points = cell(1, numel(positions));
corr = cell(1, numel(positions));
for ib = 1 : numel(positions)
    pts = struct();
    cc = struct();
    % template sample t corresponds to record sample t + off at lag 0
    off = positions(ib) - center;
    for iw = 1 : size(waves, 1)
        w = waves{iw, 1};
        names = waves{iw, 2};
        given = names(isfield(template_points, names));
        % A wave not delineated on the template is not delineated in the beats either.
        if isempty(given)
            continue
        end
        % A wave absent from the template is absent in every beat of the cluster.
        absent = cellfun(@(k) isempty(template_points.(k)) || any(isnan(template_points.(k))), given);
        if any(absent)
            for i = 1 : numel(given)
                pts.(given{i}) = [];
            end
            continue
        end
        tv = cellfun(@(k) double(template_points.(k)), given);
        % The template's segment: the wave's points plus the margin, inside the template.
        a = max(1, min(tv) - m);
        b = min(size(tpl, 2), max(tv) + m);
        seg = tpl(:, a : b);
        % Best lag by normalised cross-correlation; lags that put the segment outside the record are skipped.
        L = ms(lags.(w));
        best = -Inf;
        bl = 0;
        evaluated = false;
        for lag = -L : L
            lo = a + off + lag;
            hi = b + off + lag;
            if lo < 1 || hi > n
                continue
            end
            evaluated = true;
            c = ncc(seg, x(:, lo : hi));
            if c > best
                best = c;
                bl = lag;
            end
        end
        cc.(w) = best;
        if ~evaluated || best < min_corr      % no lag fits in the record: not matched, whatever min_corr
            continue
        end
        % The template's points shifted by the best lag; kept only when all of them lie in the record.
        vals = tv + off + bl;
        if all(vals >= 1 & vals <= n)
            for i = 1 : numel(given)
                pts.(given{i}) = vals(i);
            end
        end
    end
    points{ib} = pts;
    corr{ib} = cc;
end
end
