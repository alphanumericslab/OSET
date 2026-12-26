function v = ncc(a, b)
% ncc - Normalized multilead correlation of two channels x samples segments, each channel's mean removed; -1 when either segment is flat.
%
%   Pearson correlation of the two segments taken as one vector over all
%   channels, each channel centered first: a lead's offset does not count, and
%   leads with larger deflections weigh more. Shared by atrial_peak_detect
%   (P template matching) and qrst_cancel_template (T template alignment);
%   _ncc of the Python versions.
%
% Syntax:
%   v = ncc(a, b)
%
% Inputs:
%   a, b: channels x samples, same size.
%
% Outputs:
%   v: sum of the products of the per-channel mean-removed segments over the product
%      of their Frobenius norms; -1 when either segment is constant.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project, R90)
%   2026: Re-synced to the reviewed Python version (fixes, help text and comments)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

a = a - mean(a, 2);
b = b - mean(b, 2);
da = sqrt(sum(a(:).*a(:)));
db = sqrt(sum(b(:).*b(:)));
if da == 0 || db == 0
    v = -1; % a flat segment: the lowest correlation
    return
end
v = sum(a(:).*b(:))/(da*db);
end
