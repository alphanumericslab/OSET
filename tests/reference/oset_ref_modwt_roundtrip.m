function y = oset_ref_modwt_roundtrip(x, level, keep_from, keep_to, wname)
% oset_ref_modwt_roundtrip - Parity helper: MODWT, keep detail levels
%   keep_from..keep_to, inverse MODWT with wname (as in peak_det_likelihood).
%
%   Reza Sameni, 2026
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET

wt = modwt(x, level);
wtrec = zeros(size(wt));
wtrec(keep_from : keep_to, :) = wt(keep_from : keep_to, :);
y = imodwt(wtrec, wname);
end
