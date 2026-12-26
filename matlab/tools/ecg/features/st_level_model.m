function st = st_level_model(x, fs, qrs_onset, j, opts)
% st_level_model - ST level of one lead of an average beat read from a model
%   fitted on the ST segment, against a reference level fitted on the PR
%   segment.
%
%   The usual reading takes one sample at J + 60 or 80 ms and subtracts the
%   level before the QRS onset; one sample carries the beat's residual noise.
%   Here the ST segment (J point to T onset) is fitted by least squares with
%   a straight line ('line') or a quadratic ('quad', for an ST segment
%   curving into the T wave) and the fit is read at J + at_ms; the reference
%   is the mean of the ref_ms before the QRS onset ('mean'), or a straight
%   line fitted on the PR segment (P end to QRS onset) read at the QRS onset
%   ('pr_line': straight-line baselines between isoelectric points, as in
%   the MEANS Physicians' Manual, p. 4). 'sample' keeps the one-sample
%   reading. Where a segment is too short for its fit (the PR segment under
%   3 samples, the ST segment under order + 3 samples) the reading falls
%   back to the sample (or the mean). Sample indices are 1-based; the level
%   is in the unit of the input.
%
% Syntax:
%   st = st_level_model(x, fs, qrs_onset, j)
%   st = st_level_model(x, fs, qrs_onset, j, Name=Value)
%
% Inputs:
%   x: One lead of the average beat, vector (any orientation).
%   fs: Sampling frequency (Hz).
%   qrs_onset, j: 1-based sample indices of the QRS onset and of the J
%       point ([] or NaN: no reading). A QRS onset outside the beat gives
%       no reading either.
%   Name-Value options:
%   t_onset, p_offset: 1-based sample indices of the T onset (end of the
%       'line' / 'quad' fit) and of the P end (start of the 'pr_line'
%       reference); [] or NaN: none (default). With a P end outside the
%       beat the reference is the mean; with a J point outside the beat
%       the reading is the sample.
%   at_ms: The reading point after J (ms). Default 80.
%   model: 'sample' (default: one sample), 'line' or 'quad' (a straight
%       line or a quadratic fitted on the ST segment).
%   reference: 'mean' (default: the mean over ref_ms before the QRS onset)
%       or 'pr_line' (a line fitted on the PR segment read at the QRS
%       onset).
%   ref_ms: Window of the 'mean' reference before the QRS onset (ms).
%       Default 10.
%
% Outputs:
%   st: ST level in the unit of x; NaN when J + at_ms or the QRS onset is
%       outside the beat or a point is missing.
%
% References:
%   Welch Allyn, MEANS ECG Physicians' Manual for Welch Allyn CP Series
%   Electrocardiographs, DIR 80011564 Ver F, 2016 (the Modular ECG Analysis
%   System, Erasmus University Rotterdam), p. 4: straight-line baselines
%   between isoelectric points.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: A reading point before the beat's first sample gives NaN (it
%       raised an index error)
%   2026 (v5.1.0): A QRS onset outside the beat gives NaN (past the last
%       sample it gave a partial mean or an index error); a P end or a J
%       point outside the beat falls back to the mean reference or the
%       sample (index error); same rules as the Python version
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    qrs_onset
    j
    opts.t_onset = []
    opts.p_offset = []
    opts.at_ms (1,1) double = 80.0
    opts.model {mustBeTextScalar} = 'sample'
    opts.reference {mustBeTextScalar} = 'mean'
    opts.ref_ms (1,1) double = 10.0
end
t_onset = opts.t_onset;
p_offset = opts.p_offset;
at_ms = opts.at_ms;
model = char(opts.model);
reference = char(opts.reference);
ref_ms = opts.ref_ms;
st = NaN;
x = double(x(:)');
n = numel(x);
% No QRS onset or J point: no reading.
if is_missing(qrs_onset) || is_missing(j)
    return
end
% The reading point J + at_ms (ms to a whole number of samples, numpy rounding) must lie inside the beat.
j = fix(double(j));
at = j + np_round(at_ms * fs / 1000.0);
if at < 1 || at > n % outside the beat (before its first sample or past its last)
    return
end
% Reference: the mean over ref_ms ending at the QRS onset (inclusive); with 'pr_line', the line fitted on the PR
% segment read at the QRS onset, when the segment has at least 3 samples.
on = fix(double(qrs_onset));
if on < 1 || on > n % a QRS onset outside the beat has no reference level
    return
end
ref = mean(x(max(1, on - np_round(ref_ms * fs / 1000.0)) : min(on, n)));
% (a P end before the beat's first sample: the mean reference stands)
if strcmp(reference, 'pr_line') && ~is_missing(p_offset) && fix(double(p_offset)) >= 1 && on - fix(double(p_offset)) >= 2
    ref = fit_at(x, fix(double(p_offset)), on, 1, on);
end
% ST reading: the sample at J + at_ms, or the line or quadratic fitted on the ST segment read there.
val = x(at);
if any(strcmp(model, {'line', 'quad'}))
    if strcmp(model, 'line'), order = 1; else, order = 2; end
    % The ST segment runs from J to the T onset; without a T onset, to the reading point.
    if ~is_missing(t_onset)
        b = fix(double(t_onset));
    else
        b = at;
    end
    b = max(b, at); % the fit covers the reading point
    % Too short an ST segment for the fit: the sample stands; the fit's end is clipped to the beat.
    % (so does it for a J point outside the beat)
    if j >= 1 && j <= n && b - j >= order + 2 && min(b, n) - j >= order
        val = fit_at(x, j, min(b, n), order, at);
    end
end
st = val - ref;
end

function tf = is_missing(v)
% True when a sample index is not given: [] or NaN (None in the Python version).
tf = isempty(v) || isnan(v);
end
