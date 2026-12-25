function w = taper(n, m)
% taper - Window of n samples with raised-cosine ramps of m samples (at most floor(n/2)) at both ends.
%
%   Used by qrst_cancel_template, through subtract_template_window (_taper of
%   the Python version), to fade the subtracted template in and out, so that
%   the cancellation leaves no step at the window edges. The ramps are sampled at mid-sample points, so that
%   no sample of the ramp is exactly 0 or 1.
%
% Syntax:
%   w = taper(n, m)
%
% Inputs:
%   n: window length (samples).
%   m: ramp length (samples), limited to floor(n/2).
%
% Outputs:
%   w: 1 x n window.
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

w = ones(1, n);
m = fix(min(m, floor(n/2))); % the two tapers do not overlap
if m > 0
    r = 0.5 - 0.5*cos(pi*((0 : m - 1) + 0.5)/m); % mid-sample points: strictly between 0 and 1
    w(1 : m) = r;
    w(n - m + 1 : n) = fliplr(r);
end
end
