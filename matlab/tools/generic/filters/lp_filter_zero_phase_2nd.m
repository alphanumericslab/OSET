function y = lp_filter_zero_phase_2nd(x, fc)
% lp_filter_zero_phase_2nd - Fourth-order zero-phase Butterworth lowpass filter (a second-order section applied forward and backward).
%   A second-order Butterworth lowpass IIR section is designed analytically
%   by the bilinear transform with frequency pre-warping, and applied
%   forward and backward (filtfilt): the phase cancels and the magnitude
%   response is squared, so the effective filter is a fourth-order
%   zero-phase lowpass. The cut-off is set so that the forward-backward
%   filter, not the single pass, is at -3 dB (gain 1/sqrt(2)) at fc, as in
%   lp_filter_zero_phase, of which this is the second-order counterpart
%   with twice the roll-off. Being zero-phase, it does not shift the waves
%   of a biosignal (e.g. ECG waves stay aligned with the input), which
%   makes it suited to offline smoothing before delineation or feature
%   extraction.
%
% Syntax:
%   y = lp_filter_zero_phase_2nd(x, fc)
%
% Inputs:
%   x: Input data, channels x samples (a vector of any orientation is
%       filtered along its length). Any amplitude unit.
%   fc: -3 dB cut-off frequency of the zero-phase (forward-backward)
%       filter, normalized by the sampling frequency, 0 < fc < 0.5 (as in
%       lp_filter_zero_phase); for example fc = 40/500 for 40 Hz at
%       fs = 500 Hz. A value outside (0, 0.5) is an error.
%
% Outputs:
%   y: Filtered data, same size as x, with zero phase and a fourth-order
%       roll-off (-80 dB/decade, -24 dB/octave). Units of x.
%
% Requirements:
%   Signal Processing Toolbox (filtfilt)
%
% Method:
%   The analog second-order Butterworth lowpass prototype is
%
%       H_a(s) = Omega_c^2 / (s^2 + sqrt(2)*Omega_c*s + Omega_c^2),
%       |H_a(j*Omega)|^2 = 1 / (1 + (Omega/Omega_c)^4).
%
%   The bilinear transform s = (1 - z^-1)/(1 + z^-1) maps the digital
%   frequency fc to the analog (pre-warped) frequency tan(pi*fc). filtfilt
%   squares the magnitude response, so the single pass must have
%   |H|^2 = 1/sqrt(2) (-1.5 dB) at fc for the forward-backward filter to be
%   at -3 dB there; solving 1/(1 + (tan(pi*fc)/Omega_c)^4) = 1/sqrt(2):
%
%       Omega_c = tan(pi*fc) / (sqrt(2) - 1)^(1/4)
%
%   With W = Omega_c and a0 = 1 + sqrt(2)*W + W^2, the transform gives
%
%       b = (W^2/a0) * [1, 2, 1]
%       a = [1, 2*(W^2 - 1)/a0, (1 - sqrt(2)*W + W^2)/a0]
%
%   with a double zero at z = -1 (Nyquist), as expected for a lowpass
%   filter designed by the bilinear transform, and unit gain at DC.
%
% Example:
%   % 40 Hz zero-phase lowpass of an ECG sampled at fs = 500 Hz
%   y = lp_filter_zero_phase_2nd(ecg, 40/500);
%
% References:
%   S. K. Mitra, Digital Signal Processing: A Computer-Based Approach, 4th
%   ed., McGraw-Hill, 2010.
%   J. G. Proakis and D. G. Manolakis, Digital Signal Processing:
%   Principles, Algorithms, and Applications, 4th ed., Prentice Hall, 2006.
%
%   See also: lp_filter_zero_phase, filtfilt, butter
%
% Revision History:
%   2026: First release, extension of lp_filter_zero_phase()
%   2026: Cut-off corrected: Omega_c = 2*tan(pi*fc) was used in coefficient
%       formulas that need tan(pi*fc), which put the -3 dB point near 2*fc.
%       The zero-phase filter is now at -3 dB at fc, as lp_filter_zero_phase;
%       0 < fc < 0.5 required.
%   2026 (v5.1.0): The error for fc outside (0, 0.5) has an identifier
%       (lp_filter_zero_phase_2nd:fc).
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if fc <= 0 || fc >= 0.5
    error('lp_filter_zero_phase_2nd:fc', 'fc must be in the open interval (0, 0.5).');
end

% Pre-warped analog cut-off, scaled so that the forward-backward filter
% (the single pass squared) is at -3 dB at fc (the single pass at -1.5 dB)
Wc  = tan(pi * fc) / (sqrt(2) - 1)^(1/4);
Wc2 = Wc^2;

% Bilinear transform of H_a(s) = Wc^2 / (s^2 + sqrt(2)*Wc*s + Wc^2), with
% the coefficients normalized by a0 (see Method)
a0 = 1 + sqrt(2)*Wc + Wc2;

b  = (Wc2 / a0) * [1, 2, 1];       % double zero at z = -1 (Nyquist)
a  = [1, ...
      2*(Wc2 - 1) / a0, ...         % a1 = -2*Re(p) for the pole pair p, conj(p)
      (1 - sqrt(2)*Wc + Wc2) / a0]; % a2 = |p|^2

% Forward-backward filtering along the samples: zero phase, squared
% magnitude (fourth-order roll-off)
y = filtfilt(b, a, x')';
