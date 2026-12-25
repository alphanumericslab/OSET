function g = kernel(t, s, shape)
% kernel - Unit-amplitude half-wave kernel g(t; s), 1 at t = 0, of half_gaussian_bounds and model_curve.
%
%   Each side of an ECG wave is modelled by a half kernel scaled to the wave's
%   amplitude; the two shapes give a smooth infinite-support model or a
%   compact-support one whose end is reached at a finite time.
%
%   'hann': the raised cosine (1 + cos(pi t / s)) / 2 for |t| < s and 0
%   beyond (finite support: it reaches its level at |t| = s); otherwise the
%   Gaussian exp(-t^2 / (2 s^2)). t (samples from the centre) and s (width
%   or support, samples) broadcast against each other, so a grid of widths
%   is evaluated at once.
%
% Syntax:
%   g = kernel(t, s, shape)
%
% Inputs:
%   t: Time from the centre (samples), any array.
%   s: Width or support (samples), an array broadcast against t.
%   shape: 'gauss' or 'hann' (any value other than 'hann' gives the Gaussian).
%
% Outputs:
%   g: The kernel, of the broadcast size of t and s.
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project), kept in
%       sync with the reviewed Python version (_wave_kernel._kernel).
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% The clip keeps the cosine's argument in [-pi, pi]; the samples beyond the support are set to 0 by the mask.
if strcmp(shape, 'hann')
    in = abs(t) < s;
    g = 0.5 * (1.0 + cos(pi * min(max(t ./ s, -1.0), 1.0)));
    g(~in) = 0.0;
else
    g = exp(-0.5 * (t ./ s).^2); % the Gaussian exp(-t^2 / (2 s^2)) by design
end
end
