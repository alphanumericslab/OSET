function y = bp_filter_complex_equiripple(x, fc, bw, factor)
% bp_filter_complex_equiripple - Bandpass filtering by an equiripple FIR lowpass prototype and complex frequency shifts.
%   A linear-phase equiripple (Parks-McClellan) lowpass FIR filter h of
%   half-bandwidth bw/2 is designed once. The signal is shifted by -fc
%   (multiplication by exp(-j*2*pi*fc*n)), so that its band around +fc
%   moves to baseband, lowpass filtered by h and shifted back; the same is
%   done with +fc for the mirror band around -fc. The real part of the sum
%   of the two paths is the bandpass-filtered signal, with unit passband
%   gain at fc. The center frequency is changed without redesigning the
%   filter, which makes it convenient for narrow bands at an arbitrary
%   frequency (e.g. a band around a physiological rhythm).
%
%   The prototype is designed by firpmord/firpm (unit sampling frequency)
%   with the passband edge factor*bw/2, the stopband edge bw/(2*factor),
%   a passband deviation of 0.001 and a stopband deviation of 0.1 (about
%   -20 dB). The filtering is causal (filter), so the output is delayed by
%   the group delay of h, (length(h) - 1)/2 samples.
%
% Syntax:
%   y = bp_filter_complex_equiripple(x, fc, bw, factor)
%
% Inputs:
%   x: Input data, channels x samples (a row vector for a single channel). Any amplitude unit.
%   fc: Center frequency, normalized by the sampling frequency (fc*fs Hz).
%   bw: Bandwidth, normalized by the sampling frequency.
%   factor: Sharpness of the filter transition, 0 < factor < 1: the
%       transition band runs from factor*bw/2 to bw/(2*factor) around the
%       center; values close to 1 give a sharp transition and a long filter.
%
% Outputs:
%   y: Filtered data (channels x samples), real. Units of x.
%
% Requirements:
%   Signal Processing Toolbox (firpmord, firpm)
%
% Example:
%   % 8 to 12 Hz (alpha band) of an EEG channel sampled at fs = 250 Hz
%   y = bp_filter_complex_equiripple(eeg, 10/250, 4/250, 0.8);
%
% Revision History:
%   2014: First release
%   2023: Renamed from deprecated version BPFilter6()
%
% Authors:
%   Reza Sameni, 2014-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

M = size(x, 1);
N = size(x, 2);
n = 0 : N-1;

% Equiripple lowpass prototype of half-bandwidth bw/2 (unit sampling
% frequency): passband deviation 0.001, stopband deviation 0.1
[nn, fo, mo, w] = firpmord([factor*bw/2 bw/2/factor], [1 0], [0.001 0.1], 1);
h = firpm(nn, fo, mo, w);

% Complex exponentials that shift the spectrum by -fc (w) and +fc (v)
w = exp(-1j*2*pi*fc*n);
v = exp(1j*2*pi*fc*n);

% Band around +fc: shift to baseband, lowpass, shift back. The conjugate
% transposes cancel, since h is real.
x1 = x .* repmat(w, M, 1);
y1 = filter(h, 1, x1')';
z1 = y1 .* repmat(v, M, 1);

% Mirror band around -fc, the same way
x2 = x .* repmat(v, M, 1);
y2 = filter(h, 1, x2')';
z2 = y2 .* repmat(w, M, 1);

% The two one-sided bands add up to the real bandpass signal (unit gain at
% fc); real() removes the rounding residue of the imaginary part
y = real(z1 + z2);
