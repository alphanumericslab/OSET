function out = split_signed(y, start, min_amp, drop_edge)
% split_signed - Split y (signal minus reference level) into deflections of one sign.
%
%   Pieces between zero crossings whose peak |y| is below min_amp do not count; neighboring
%   pieces of the same sign separated only by such pieces form one deflection (a small dip of
%   the other sign does not split a wave). The peak of a merged deflection is the largest |y| of
%   its pieces, and it spans from the first piece's start to the last piece's end. Used to split
%   a QRS segment (into its waves) or a P wave (into its positive and negative parts) after
%   subtraction of its onset level. With drop_edge, a piece whose extreme lies on the first or
%   last sample (it does not turn back inside the segment: a level, not a wave) does not count.
%   A sample within 1e-9 uV of the level is on the level (sign 0): its sign would be that of the
%   round-off of the level (a numerical tolerance, far above the round-off of a smoothed level in
%   uV and far below any amplitude threshold).
%
% Syntax:
%   out = split_signed(y, start, min_amp, drop_edge)
%
% Inputs:
%   y: segment of the signal minus its reference level (uV)
%   start: index (1-based) of the segment's first sample in the full signal; the returned
%       indices are offset by it
%   min_amp: smallest peak |y| of a piece that counts (uV)
%   drop_edge: drop pieces whose extreme is on the segment's first or last sample; default false
%
% Outputs:
%   out: 1xK struct array, one element per deflection in time order, with fields sign (+1/-1),
%       start, end (inclusive), peak (1-based indices in the full signal) and amp (signed y at
%       the peak, uV); 0x0 for an empty segment
%   The error split_signed:nan, 'beat contains NaN', is raised when a sample of y is NaN.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in step with the
%       reviewed Python version
%   2026 (v5.1.0): A sample within 1e-9 uV of the level is on the level (its sign was that of the
%       round-off, differently in MATLAB and Python)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 4 || isempty(drop_edge)
    drop_edge = false;
end
out = struct('sign', {}, 'start', {}, 'end', {}, 'peak', {}, 'amp', {});
y = double(y(:)).';
L = numel(y);
if L == 0
    return
end
% A NaN sample would break the sign runs silently; the beat is rejected instead.
if any(isnan(y))
    error('split_signed:nan', 'beat contains NaN');
end
% Runs of constant sign: each run ends where the sign changes (or at the end of the segment).
% Each run is kept when it is neither zero, nor below min_amp, nor (with drop_edge) peaking on an
% edge sample, and merged with the previous kept run of the same sign (the small runs between
% them were dropped).
s = sign(y);
s(abs(y) <= 1e-9) = 0; % on the level up to round-off (ZERO_TOL_UV of the Python version)
off = start - 1;
i0 = 1;
for i = 2 : L + 1
    if i == L + 1 || s(i) ~= s(i0)
        seg = y(i0 : i - 1);
        [~, k] = max(abs(seg));
        pk = i0 + k - 1;
        amp = seg(k);
        if s(i0) ~= 0 && abs(amp) >= min_amp && ~(drop_edge && (pk == 1 || pk == L))
            if ~isempty(out) && out(end).sign == s(i0)
                out(end).end = i - 1 + off; % end inclusive: the run stops before i
                if abs(amp) > abs(out(end).amp)
                    out(end).peak = pk + off;
                    out(end).amp = amp;
                end
            else
                out(end + 1) = struct('sign', s(i0), 'start', i0 + off, 'end', i - 1 + off, ... % end inclusive
                    'peak', pk + off, 'amp', amp); %#ok<AGROW>
            end
        end
        i0 = i;
    end
end
out = reshape(out, 1, []);
end
