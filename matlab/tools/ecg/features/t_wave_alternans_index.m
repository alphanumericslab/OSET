function [amplitude, share, n_beats] = t_wave_alternans_index(x, fs, qrs_onsets, t_onsets, t_offsets, opts)
% t_wave_alternans_index - Beat-to-beat (ABAB) alternation of the T-wave amplitude in consecutive beats of a multilead ECG.
%
%   T-wave alternans (TWA) is a beat-to-beat alternation of the ST-T
%   amplitude (ABAB pattern), a marker of electrical instability. This
%   function gives a simple time-domain estimate per lead:
%   1. Beat selection: a beat enters when its QRS onset, T onset and T
%      offset are delineated (finite, T offset after T onset) and it is
%      flagged usable. The longest stretch of consecutive entering beats is
%      used (the first one on a tie), since the even/odd comparison needs an
%      unbroken ABAB sequence.
%   2. T amplitude: for every beat of the stretch and every lead, the mean
%      of the signal over the T window (T onset to T offset, inclusive)
%      minus the mean over the ref_ms before the beat's QRS onset (the
%      isoelectric PR segment as reference level).
%   3. Alternans amplitude: half the absolute difference between the mean T
%      amplitude of the odd- and of the even-numbered beats of the stretch
%      (for an ideal ABAB pattern, half the A-B difference).
%   4. Alternation share: the fraction of successive amplitude differences
%      whose sign alternates (1 for a perfect ABAB pattern, about 2/3 for
%      independent random fluctuations).
%   The returned values are per lead; the decision (amplitude and share
%   limits) is the caller's. A beat of the stretch whose T window has no
%   sample in the record makes the amplitude NaN; in the share, its
%   differences count as not alternating.
%
% Syntax:
%   [amplitude, share, n_beats] = t_wave_alternans_index(x, fs, qrs_onsets, t_onsets, t_offsets)
%   [amplitude, share, n_beats] = t_wave_alternans_index(..., Name=Value)
%
% Inputs:
%   x: ECG, channels x samples (a vector is one channel), any unit.
%   fs: Sampling frequency (Hz).
%   qrs_onsets, t_onsets, t_offsets: Per-beat 1-based sample indices (NaN
%     when not delineated); a beat enters only when all three are finite and
%     the T offset is after the T onset. Indices are truncated (fix); the T
%     window is clipped to the record.
%   Name-Value options:
%   usable: Logical per beat, the beats that may enter (e.g. dominant, not
%     noisy); NaN (or [] in a cell array) is read as false. Default [] (all).
%   ref_ms: Reference window before the QRS onset (ms). Default 20.
%   min_beats: Fewest consecutive usable beats. Default 6.
%
% Outputs:
%   amplitude: Channels x 1 alternans amplitude (unit of x); NaN when the
%     stretch has fewer than min_beats beats.
%   share: Channels x 1 share of alternating successive differences (0-1);
%     NaN likewise, or when the stretch has fewer than 3 beats.
%   n_beats: Number of beats of the stretch used.
%
% Example:
%   % TWA of a 12-lead ECG (leads x samples, uV) at 500 Hz with per-beat fiducials
%   [amp, share, nb] = t_wave_alternans_index(ecg, 500, qrs_on, t_on, t_off, min_beats=16);
%   suspect = (amp > 20) & (share > 0.8);   % illustrative limits, set by the caller
%
% References:
%   R.L. Verrier, T. Klingenheben, M. Malik, et al., Microvolt T-wave
%   alternans: physiological basis, methods of measurement, and clinical
%   utility - consensus guideline by International Society for Holter and
%   Noninvasive Electrocardiology, J Am Coll Cardiol 2011;58(13):1309-1324,
%   doi:10.1016/j.jacc.2011.06.029: alternans as the ABAB beat-to-beat change
%   of the T-wave amplitude (time-domain estimate, even/odd beats). The T
%   window and the reference level are this function's own choices; the
%   guideline does not prescribe them.
%
% Revision History:
%   2026: First release (ecg-diagnosis project); MATLAB port of the Python version
%   2026: A negative T onset is clipped at the first sample; a T window with no
%       sample in the record gives NaN for that beat; a NaN in usable is read as false
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    x {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    qrs_onsets {mustBeNumeric}
    t_onsets {mustBeNumeric}
    t_offsets {mustBeNumeric}
    opts.usable = []
    opts.ref_ms (1,1) double = 20.0
    opts.min_beats (1,1) double = 6
end
usable = opts.usable;
ref_ms = opts.ref_ms;
min_beats = opts.min_beats;
x = double(x);
if isvector(x)
    x = x(:).';
end
[nch, n] = size(x);
qo = double(qrs_onsets(:)).';
to = double(t_onsets(:)).';
tf = double(t_offsets(:)).';
nb = numel(qo);
% A beat enters only with all three fiducials and a T window of positive length.
ok = isfinite(qo) & isfinite(to) & isfinite(tf) & (tf > to);
if ~isempty(usable)
    ok = ok & usable_mask(usable);
end
% Longest stretch of consecutive usable beats: the even/odd comparison needs an unbroken ABAB sequence.
best = 0; cur = 0; start = 1; bstart = 1;
for i = 1 : nb
    if ok(i)
        if cur == 0
            start = i;
        end
        cur = cur + 1;
        if cur > best
            best = cur;
            bstart = start;
        end
    else
        cur = 0;
    end
end
n_beats = best;
amplitude = NaN(nch, 1);
share = NaN(nch, 1);
% Too short a stretch: no estimate (NaN).
if best < min_beats
    return
end
% Reference window: the ref_ms (at least one sample) before the QRS onset, clipped at the start of the record.
k = max(1, np_round(ref_ms * fs / 1000));
A = zeros(nch, best);
for m = 1 : best
    i = bstart + m - 1;
    a = max(fix(to(i)), 1); b = min(fix(tf(i)), n); q = fix(qo(i)); % T window clipped into the record
    % A QRS onset at sample 1 still has one reference sample (sample 1).
    ref = slice_mean(x, max(q - k, 1), max(q - 1, 1), n);
    if b < a % the T window has no sample in the record
        A(:, m) = NaN;
        continue
    end
    % T amplitude: mean over the T window (ends included) above the reference level.
    A(:, m) = mean(x(:, a : b), 2) - ref;
end
% Alternans amplitude: half the difference between the mean T amplitudes of the odd- and the even-numbered beats.
amplitude = 0.5 * abs(mean(A(:, 1 : 2 : end), 2) - mean(A(:, 2 : 2 : end), 2));
% Alternation share: fraction of successive amplitude differences that change sign (ABAB); a zero difference
% does not count as a change, nor does a NaN one. With fewer than 3 beats there is no pair of differences (NaN).
d = diff(A, 1, 2);
alt = sign(d(:, 2 : end)) .* sign(d(:, 1 : end - 1)) < 0;
if size(alt, 2) > 0
    share = mean(alt, 2);
else
    share = NaN(nch, 1);
end
end

function m = slice_mean(x, lo, hi, n)
% slice_mean - Row means of x(:, lo:hi), clipped to the record (NaN when empty, as numpy).
lo = max(lo, 1);
hi = min(hi, n);
if hi < lo
    m = NaN(size(x, 1), 1);
else
    m = mean(x(:, lo : hi), 2);
end
end

function ok = usable_mask(usable)
% usable_mask - The usable flags as a logical row; NaN (or an empty cell element, Python None) is read as false.
if iscell(usable)
    ok = cellfun(@(u) ~isempty(u) && ~any(isnan(double(u))) && logical(u), usable(:).');
else
    u = double(usable(:).');
    ok = ~isnan(u) & u ~= 0;
end
end
