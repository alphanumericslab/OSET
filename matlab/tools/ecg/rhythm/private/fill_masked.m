function out = fill_masked(r, mask)
% fill_masked - Linear interpolation of every channel across the masked samples.
%
%   Private helper of atrial_peak_detect (_fill_masked of the Python
%   version). The QRS intervals of the QRS-T cancelled residual are masked
%   because the cancellation leaves large, unreliable remnants there; they
%   are bridged by straight lines between the neighbouring unmasked samples
%   before the band-pass filter, so that the remnants do not ring through
%   the zero-phase filter into the atrial activity around them.
%
% Syntax:
%   out = fill_masked(r, mask)
%
% Inputs:
%   r: channels x samples.
%   mask: logical row (1 x samples), true for the samples to interpolate
%       across.
%
% Outputs:
%   out: r with the masked samples linearly interpolated from the unmasked
%        ones (the first or last unmasked value held before or after them);
%        r itself without masked samples; all zeros when fewer than 2 samples
%        are unmasked.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project, R90),
%       kept in sync with it
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if ~any(mask)
    out = r;
    return
end
good = ~mask;
% Fewer than two unmasked samples: nothing to interpolate from, the residual is taken as empty.
if sum(good) < 2
    out = zeros(size(r));
    return
end
out = r;
idx = 0 : size(r, 2) - 1;
for c = 1 : size(r, 1)
    out(c, mask) = np_interp(idx(mask), idx(good), r(c, good));
end
end
