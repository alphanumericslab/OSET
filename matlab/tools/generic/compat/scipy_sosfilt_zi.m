function zi = scipy_sosfilt_zi(sos)
% scipy_sosfilt_zi - Steady-state initial conditions of a second-order-section cascade (scipy.signal.sosfilt_zi).
%
%   The states of the sections of a cascade for which a unit step input
%   gives a constant output, computed as scipy.signal.sosfilt_zi does: the
%   lfilter_zi of each section, scaled by the DC gain of the sections
%   before it. Scale it by x(1) to start the cascade on the signal x (as
%   scipy's sosfiltfilt).
%
%   MATLAB only: it exists so that MATLAB ports of Python code match their
%   numpy/scipy reference exactly (Python calls scipy directly).
%
% Syntax:
%   zi = scipy_sosfilt_zi(sos)
%
% Inputs:
%   sos: Second-order sections, n_sections x 6 ([b0 b1 b2 a0 a1 a2] per row).
%
% Outputs:
%   zi: Initial states, n_sections x 2 (row s is the zi of section s, as
%       scipy; transpose it for MATLAB's filter).
%
% Example:
%   sos = scipy_butter_sos(4, [0.5 40], 'bandpass', 500);
%   zi = scipy_sosfilt_zi(sos);
%
% References:
%   scipy.signal.sosfilt_zi: https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.sosfilt_zi.html
%   Gustafsson F. Determining the initial states in forward-backward
%   filtering. IEEE Trans Signal Process. 1996;44(4):988-992, doi:10.1109/78.492552.
%
% Revision History:
%   2026: Shared numpy/scipy compatibility helper for the MATLAB ports
%       (ecg-diagnosis project).
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if ~isnumeric(sos) || ~ismatrix(sos) || size(sos, 2) ~= 6 || isempty(sos)
    error('scipy_sosfilt_zi:sos', 'sos must be shape (n_sections, 6)');
end
sos = double(sos);
ns = size(sos, 1);
zi = zeros(ns, 2);
scale = 1.0;
% Section s sees a step of height equal to the DC gain of the sections
% before it, so its steady state is scaled by that gain.
for s = 1 : ns
    b = sos(s, 1 : 3);
    a = sos(s, 4 : 6);
    zi(s, :) = scale * scipy_lfilter_zi(b, a).';
    scale = scale * (sum3(b) / sum3(a));
end
end

function v = sum3(c)
% sum3 - Sum of three coefficients in numpy's order, (c1 + c2) + c3 (the
% DC gain of a section is sum(b) / sum(a)).
v = (c(1) + c(2)) + c(3);
end
