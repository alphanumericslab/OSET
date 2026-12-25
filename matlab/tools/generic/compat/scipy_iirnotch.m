function [b, a] = scipy_iirnotch(w0, Q, fs)
% scipy_iirnotch - Second-order IIR notch filter design (scipy.signal.iirnotch).
%
%   Designs the second-order notch of scipy.signal.iirnotch at w0 with
%   quality factor Q (the -3 dB bandwidth is w0 / Q), with scipy's
%   arithmetic: beta = tan(pi * bw / 2) (bw = (2 w0 / fs) / Q), gain =
%   1 / (1 + beta), b = gain * [1, -2 cos(w0'), 1] and a = [1, -2 gain
%   cos(w0'), 2 gain - 1], w0' = pi * 2 w0 / fs. MATLAB's iirnotch (DSP
%   System Toolbox) takes other arguments.
%
%   MATLAB only: it exists so that MATLAB ports of Python code match their
%   numpy/scipy reference exactly (Python calls scipy directly).
%
% Syntax:
%   [b, a] = scipy_iirnotch(w0, Q, fs)
%
% Inputs:
%   w0: Frequency to remove (Hz, 0 < w0 < fs / 2).
%   Q: Quality factor (dimensionless).
%   fs: Sampling frequency (Hz, any positive float; required: no default,
%       unlike scipy's fs = 2, normalized frequencies; give fs = 2 for w0
%       normalized to the Nyquist frequency).
%
% Outputs:
%   b, a: Numerator and denominator coefficients (1 x 3 rows).
%
% Example:
%   % 50 Hz powerline notch for an ECG sampled at 500 Hz (bandwidth 50/30 Hz)
%   [b, a] = scipy_iirnotch(50, 30, 500);
%
% References:
%   scipy.signal.iirnotch: https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.iirnotch.html
%   Orfanidis SJ. Introduction to Signal Processing. Prentice-Hall; 1996 (the
%   design cited by scipy.signal.iirnotch).
%
% Revision History:
%   2026: Shared numpy/scipy compatibility helper for the MATLAB ports
%       (ecg-diagnosis project).
%   2026: fs is required (it defaulted to 2.0, scipy's normalized
%       frequencies); every caller passes fs in Hz.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3 || isempty(fs)
    error('scipy_iirnotch:fs', 'fs (the sampling frequency, in Hz) is required');
end
if ~isscalar(w0) || ~isscalar(Q) || ~isscalar(fs) || ~isnumeric(w0) || ~isnumeric(Q) || ~isnumeric(fs) || ~(fs > 0)
    error('scipy_iirnotch:input', 'w0, Q and fs must be numeric scalars (fs > 0)');
end
% Normalize to the Nyquist frequency, then to radians per sample.
w0 = 2 * double(w0) / double(fs);
if w0 > 1.0 || w0 < 0.0
    error('scipy_iirnotch:w0', 'w0 should be such that 0 < w0 < 1');
end
bw = w0 / double(Q);
bw = bw * pi;
w0 = w0 * pi;
% Bilinear-transform design: zeros on the unit circle at +-w0, poles
% inside it at radius sqrt(2 gain - 1), close to the zeros for a narrow
% band (small beta), which sets the -3 dB bandwidth.
beta = tan(bw / 2.0);
gain = 1.0 / (1.0 + beta);
b = gain * [1.0, -2.0 * cos(w0), 1.0];
a = [1.0, -2.0 * gain * cos(w0), (2.0 * gain - 1.0)];
end
