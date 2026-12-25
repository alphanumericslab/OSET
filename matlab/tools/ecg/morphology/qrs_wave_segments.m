function res = qrs_wave_segments(x, fs, qrs_onset, qrs_offset, params)
% qrs_wave_segments - Split the QRS complex of an average beat into its waves (Q, R, S, R', S', ... or QS).
%
%   The QRS complex is split into its deflections (waves) against the
%   QRS-onset level, which are labelled Q, R, S, R', S', ... for the shape
%   detections of tools/ecg/morphology.
%
%   Method. The beat (optionally smoothed by a centred moving average) minus
%   the reference level is cut into runs of one sign between crossings of the
%   level. A run is a wave when its peak reaches min_amp_uV; neighbouring
%   runs of the same sign separated only by smaller pieces are one wave (a
%   notched R is one R), and with drop_edge a run whose extreme lies on the
%   first or last sample of the window is the onset or J level, not a wave.
%   The first positive wave is R, a negative wave before it Q, after it S;
%   later waves R', S', R'', ... (Kligfield et al. 2007). A complex whose only
%   wave is negative is labelled QS; several negative waves without a
%   positive one are each labelled Q. Amplitudes are signed (negative for Q,
%   S).
%
%   A terminal wave must turn back (terminal_return): the last wave of a
%   complex with more than one wave counts only when its peak lies at least
%   min_amp_uV beyond the J level (the mean from the QRS offset over
%   j_level_ms, the samples off to off + j_level_ms inclusive); otherwise it
%   is the J point of a deviated ST segment that the QRS window ends on
%   (without this test, an S wave rising into the elevated ST segment of
%   V1-V3 in left bundle branch block was labelled R' on PTB-XL). The test
%   and its limits are choices of this implementation.
%
%   This split serves the shape detections only; the amplitudes and
%   durations reported to the diagnosis are computed by the feature
%   extraction from the delivered points.
%
% Syntax:
%   res = qrs_wave_segments(x, fs, qrs_onset, qrs_offset)
%   res = qrs_wave_segments(x, fs, qrs_onset, qrs_offset, params)
%
% Inputs:
%   x: one lead of an average beat (uV), vector of any orientation
%   fs: sampling frequency (Hz)
%   qrs_onset, qrs_offset: sample indices (1-based) of QRS onset and offset in x
%   params: struct of overrides of the defaults (optional; [] for none), 6 options:
%       min_amp_uV (20): smallest wave (uV)
%       smooth_ms (0): moving average before the split (ms; 0: none)
%       level_half_ms (0): reference level: mean over +-level_half_ms around the QRS onset (ms)
%       drop_edge (true): a piece whose extreme lies on the first or last sample of the window
%           is the onset or J level, not a wave
%       terminal_return (true): the last of several waves must stand min_amp_uV beyond the J
%           level
%       j_level_ms (20): the J level: the mean from the QRS offset over this many ms, inclusive
%           (one 50 Hz period: the mean cancels residual mains; still in the early ST
%           segment)
%
% Outputs:
%   res: struct with fields
%       level: the reference level (uV; x at QRS onset, or its mean over
%           +-level_half_ms)
%       waves: 1xK struct array (empty when no deflection reaches min_amp_uV) with fields sign
%           (+1/-1), start, end, peak (1-based sample indices in x), name ('Q', 'R', 'S', "R'",
%           ..., 'QS'), amp_uV (signed against the level) and dur_ms (the time the wave stays at
%           least min_amp_uV from the level: a flat stretch next to the wave is not part of its
%           width)
%   Errors: qrs_wave_segments:nan, 'beat contains NaN', when any sample of x is NaN,
%   in the window or not (checked before the window);
%   qrs_wave_segments:window unless qrs_onset < qrs_offset inside the beat.
%
% References:
%   P. Kligfield et al., Recommendations for the standardization and interpretation of the
%   electrocardiogram, Part I, Circulation 2007;115:1306-1324,
%   doi:10.1161/CIRCULATIONAHA.106.180200 (wave labelling Q, R, S, R', S').
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%         sync with it
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

defaults = struct('min_amp_uV', 20.0, 'smooth_ms', 0.0, 'level_half_ms', 0.0, 'drop_edge', true, ...
    'terminal_return', true, 'j_level_ms', 20.0);
if nargin < 5
    params = [];
end
p = merge_params(defaults, params);
% A beat with NaN has no sign or level: refused before any measure.
x = beat_array(x, 'qrs_wave_segments');
n = numel(x);
on = as_index(qrs_onset, n);
off = as_index(qrs_offset, n);
if isnan(on) || isnan(off) || off <= on
    error('qrs_wave_segments:window', 'qrs_wave_segments: need qrs_onset < qrs_offset inside the beat');
end
% Reference level at QRS onset; split the QRS window into one-signed deflections against it.
base = level_at(x, on, fs, p.level_half_ms);
ys = smooth_reflect(x, fs, p.smooth_ms);
y = ys(on : off) - base;
w = split_signed(y, on, p.min_amp_uV, p.drop_edge);
% Terminal return: drop the last wave when its peak does not stand min_amp_uV beyond the J level
% (it is the deviated ST segment the window ends on, not a wave). A single wave is always kept.
if p.terminal_return && numel(w) > 1
    % J level: mean of the (smoothed) trace from the offset over j_level_ms; at least one sample after the
    % offset enters it.
    k = max(1, np_round(p.j_level_ms*fs/1000.0));
    j_level = mean(ys(off : min(n, off + k))) - base;
    if w(end).sign*(w(end).amp - j_level) < p.min_amp_uV % distance beyond the J level on the wave's side
        w = w(1 : end - 1);
    end
end
% Labels: the k-th positive wave is R with k-1 primes; a negative wave is Q before the first R,
% else S with the primes of the R it follows.
waves = struct('sign', {}, 'start', {}, 'end', {}, 'peak', {}, 'name', {}, 'amp_uV', {}, 'dur_ms', {});
n_pos = 0;
seen_r = false;
for q = 1 : numel(w)
    if w(q).sign > 0
        name = ['R', repmat('''', 1, n_pos)];
        n_pos = n_pos + 1;
        seen_r = true;
    elseif seen_r
        name = ['S', repmat('''', 1, n_pos - 1)];
    else
        name = 'Q';
    end
    % Duration: the time the rectified wave stays at least min_amp_uV from the level (flat
    % stretches excluded).
    seg = w(q).sign*y(w(q).start - on + 1 : w(q).end - on + 1); % beat indices to window indices, end inclusive
    kk = find(seg >= p.min_amp_uV);
    if isempty(kk)
        dur = 0;
    else
        dur = kk(end) - kk(1) + 1; % samples, both ends counted
    end
    waves(q) = struct('sign', w(q).sign, 'start', w(q).start, 'end', w(q).end, 'peak', w(q).peak, ...
        'name', name, 'amp_uV', w(q).amp, 'dur_ms', 1000.0*dur/fs);
end
waves = reshape(waves, 1, []);
% A single negative wave with no R is a QS complex.
if numel(waves) == 1 && waves(1).sign < 0
    waves(1).name = 'QS';
end
res = struct('level', base, 'waves', waves);
end
