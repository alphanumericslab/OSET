function [corr, energy_ratio, n] = wave_synchrony_index(x, positions, template, center, onset, offset)
% wave_synchrony_index - How well a wave of an average beat is time-locked to the beats it was averaged from.
%
%   Typical question: is the P wave of a median beat a real P wave conducted
%   with every QRS, or the residue of fibrillatory or dissociated atrial
%   activity that the averaging did not fully cancel? For the segment
%   [onset, offset] of the average beat (multilead, each lead minus its
%   segment mean), the same segment is cut from every beat at its alignment
%   sample (no lag search, no margin), and two indices are returned:
%   - the median over the beats of the multilead correlation coefficient of
%     the beat's segment with the average segment;
%   - the ratio of the average segment's energy to the mean energy of the
%     beats' segments.
%   A wave locked to the alignment sample is the same in every beat, so it
%   survives the averaging and both indices are close to 1. Activity not
%   locked to it averages out: the average segment is small and uncorrelated
%   with each beat's segment, while each beat's segment is not small. Under
%   a signal-plus-independent-noise model with signal-to-noise ratio SNR per
%   beat, the energy ratio tends to about SNR/(1 + SNR) for many beats. On
%   PTB-XL, P waves of sinus rhythm gave correlations of 0.76-0.97 and the P
%   segments of atrial fibrillation 0.0-0.34.
%
% Syntax:
%   [corr, energy_ratio, n] = wave_synchrony_index(x, positions, template, center, onset, offset)
%
% Inputs:
%   x: ECG, channels x samples, the signal the average beat was built from, any unit (a
%       vector of either orientation is one channel)
%   positions: 1-based alignment sample of every beat (corresponds to center)
%   template: Channels x samples average beat (same unit as x)
%   center: 1-based alignment sample of the average beat
%   onset, offset: 1-based samples of the wave's segment on the average beat (inclusive)
%
% Outputs:
%   corr: Median correlation coefficient of the beats' segments with the average segment
%       (NaN when no beat has the segment inside the record)
%   energy_ratio: Energy of the average segment divided by the mean energy of the beats'
%       segments (unitless; NaN when no beat is used or the beats' segments are flat)
%   n: Number of beats used (those whose segment lies inside the record)
%
% Example:
%   % Is the P wave of the median beat locked to the QRS? (12-lead ECG, 12 x N,
%   % sampled at fs; P segment p_on ... p_off on the median beat, 1-based)
%   [~, r] = peak_det_local_search(ecg(2, :), 1.2/fs);
%   pre = round(0.3*fs);
%   beat = avg_beat_multilead(ecg, r, pre, round(0.5*fs));
%   [c, er, n] = wave_synchrony_index(ecg, r, beat, pre + 1, p_on, p_off);
%
% References:
%   No printed source defines the index (it applies time-locked averaging);
%   compare the GE description of "asynchronous P wave activity" for which no
%   P onset is defined:
%   - GE Healthcare. Marquette 12SL ECG Analysis Program, Physician's Guide,
%     2056246-002C (12SL v23, Rev C, 2019), p. 196 (PDF page index).
%
% Revision History:
%   2026: First release (Python, ecg-diagnosis project, R90), with the
%       PTB-XL check of the P-wave correlations; MATLAB port
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

x = double(x);
if isvector(x), x = x(:).'; end
tpl = double(template);
if isvector(tpl), tpl = tpl(:).'; end
onset = fix(double(onset)); offset = fix(double(offset)); center = fix(double(center));
% The segment relative to the alignment sample, and the average segment minus its mean per lead
a = onset - center; b = offset - center;
t = tpl(:, onset : offset); % offset inclusive
t = t - mean(t, 2);
et = sum(t(:) .* t(:));
p0 = fix(double(positions(:)).') - 1; % 0-based
cors = zeros(1, 0); ens = zeros(1, 0);
% Same segment of every beat at its alignment sample (no lag search); beats whose segment leaves the record are
% skipped. A flat segment correlates 0.
for p = p0
    if p + a < 0 || p + b >= size(x, 2)
        continue
    end
    s = x(:, p + a + 1 : p + b + 1);
    s = s - mean(s, 2);
    es = sum(s(:) .* s(:));
    ens(end + 1) = es; %#ok<AGROW>
    if es > 0 && et > 0
        cors(end + 1) = sum(s(:) .* t(:)) / sqrt(es * et); %#ok<AGROW>
    else
        cors(end + 1) = 0.0; %#ok<AGROW>
    end
end
n = numel(cors);
if n == 0
    corr = NaN; energy_ratio = NaN;
    return
end
% Median correlation over the beats; energy of the average over the mean energy of the beats
corr = median(cors);
if mean(ens) > 0
    energy_ratio = et / mean(ens);
else
    energy_ratio = NaN;
end
end
