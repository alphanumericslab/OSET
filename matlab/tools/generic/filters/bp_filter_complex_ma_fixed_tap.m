function y = bp_filter_complex_ma_fixed_tap(x, w0, N)
% bp_filter_complex_ma_fixed_tap - Complex bandpass filter by an N-tap moving average and complex frequency shifts.
%   The signal is shifted by -w0 in frequency (multiplication by
%   exp(-j*2*pi*w0*n)), so that its band around +w0 moves to baseband,
%   averaged over N samples (a lowpass filter with the response
%   sin(pi*f*N)/(N*sin(pi*f)), zeros at multiples of 1/N and a -3 dB
%   half-width of about 0.44/N), and shifted back by +w0. The result is a
%   one-sided (complex) bandpass signal that keeps the band around +w0 and
%   attenuates the mirror band around -w0 by the moving-average sidelobes
%   (fully when 2*w0 is a multiple of 1/N). For a sinusoid of amplitude A
%   at w0, abs(y) = A/2: 2*abs(y) is the amplitude envelope and angle(y)
%   the phase of the component at w0 (e.g. of the power-line interference),
%   and real(y) is the real bandpass signal at half its amplitude. The
%   moving average is causal, so the output is delayed by (N - 1)/2
%   samples.
%
% Syntax:
%   y = bp_filter_complex_ma_fixed_tap(x, w0, N)
%
% Inputs:
%   x: Input data, vector or matrix (channels x samples). A vector in any
%       orientation is one channel, and the output has the orientation of
%       the input. Any amplitude unit.
%   w0: Center frequency, normalized by the sampling frequency (w0*fs Hz).
%   N: Number of moving average taps (a larger N gives a narrower band).
%
% Outputs:
%   y: Filtered data, complex, same size as x. Units of x.
%
% Example:
%   % Envelope of the 50 Hz power-line component of an ECG at fs = 1000 Hz,
%   % averaged over 10 periods
%   env = 2*abs(bp_filter_complex_ma_fixed_tap(ecg, 50/1000, 200));
%
% Revision History:
%   2008: First release
%   2023: Renamed from deprecated version BPFilterComplex()
%   2026 (v5.1.0): A column vector is one channel, processed along its
%       length and returned as a column (it was read as one-sample channels).
%
% Authors:
%   Reza Sameni, 2008-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% A vector in any orientation is one channel: a column is processed along its length and returned
% as a column
col_in = iscolumn(x) && ~isscalar(x);
if col_in, x = x.'; end

L1 = size(x, 1);
L2 = size(x, 2);

% Shift the band around +w0 to baseband
z = x .* (ones(L1, 1) * exp(-1j * 2 * pi * w0 * (0:L2-1)));

% N-tap moving average (lowpass) of the complex baseband signal; the
% conjugate transposes cancel, since the taps are real
u = filter(ones(1, N), N, z')';

% Shift the band back to w0
y = u .* (ones(L1, 1) * exp(1j * 2 * pi * w0 * (0:L2-1)));
if col_in, y = y.'; end
