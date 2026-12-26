function y = bp_filter_complex_equiripple(x, fc, bw, factor, passband_dev, stopband_dev)
% bp_filter_complex_equiripple - Bandpass filtering by an equiripple FIR lowpass prototype and complex frequency shifts.
%   A linear-phase equiripple (Parks-McClellan) lowpass FIR filter h of
%   half-bandwidth bw/2 is designed once. The signal is shifted by -fc
%   (multiplication by exp(-j*2*pi*fc*n)), so that its band around +fc
%   moves to baseband, lowpass filtered by h and shifted back; the same is
%   done with +fc for the mirror band around -fc. The real part of the sum
%   of the two paths is the bandpass-filtered signal. Its gain at fc is 1
%   within the deviations of the prototype: the path centered at -fc sees
%   a component at fc at the distance 2*fc, in the stopband of h, and its
%   residue (at most stopband_dev) adds to the passband path. With the
%   default stopband_dev = 0.1 the gain at fc is between about 0.99 and
%   1.06, depending on fc; a smaller stopband_dev (e.g. 0.001: within 1 %)
%   gives a gain closer to 1 with a longer filter. The center frequency is
%   changed without redesigning the
%   filter, which makes it convenient for narrow bands at an arbitrary
%   frequency (e.g. a band around a physiological rhythm).
%
%   The prototype is designed by firpmord/firpm (unit sampling frequency)
%   with the passband edge factor*bw/2, the stopband edge bw/(2*factor),
%   a passband deviation passband_dev (default 0.001) and a stopband
%   deviation stopband_dev (default 0.1, about -20 dB), both as amplitude
%   ratios. The filtering is causal (filter), so the output is delayed by
%   the group delay of h, (length(h) - 1)/2 samples.
%
% Syntax:
%   y = bp_filter_complex_equiripple(x, fc, bw, factor)
%   y = bp_filter_complex_equiripple(x, fc, bw, factor, passband_dev, stopband_dev)
%
% Inputs:
%   x: Input data, vector or matrix (channels x samples). A vector in any
%       orientation is one channel, and the output has the orientation of
%       the input. Any amplitude unit.
%   fc: Center frequency, normalized by the sampling frequency (fc*fs Hz).
%   bw: Bandwidth, normalized by the sampling frequency.
%   factor: Sharpness of the filter transition, 0 < factor < 1: the
%       transition band runs from factor*bw/2 to bw/(2*factor) around the
%       center; values close to 1 give a sharp transition and a long filter.
%   passband_dev: Maximum deviation of the prototype gain from 1 in its
%       passband (amplitude ratio, > 0; [] or omitted for the default
%       0.001).
%   stopband_dev: Maximum gain of the prototype in its stopband (amplitude
%       ratio, > 0; [] or omitted for the default 0.1, i.e. -20 dB). It
%       bounds the leakage outside the band and the error of the gain at fc.
%
% Outputs:
%   y: Filtered data, real, same size as x. Units of x.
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
%   2026 (v5.1.0): A column vector is one channel, processed along its
%       length and returned as a column (it was read as one-sample channels).
%   2026 (v5.1.0): The passband and stopband deviations of the prototype are
%       optional inputs (passband_dev, stopband_dev; defaults 0.001 and 0.1, the
%       former fixed values). Help: the gain at fc is 1 within the stopband
%       deviation (about 0.99 to 1.06 with the default), not exactly 1.
%
% Authors:
%   Reza Sameni, 2014-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% A vector in any orientation is one channel: a column is processed along its length and returned
% as a column
col_in = iscolumn(x) && ~isscalar(x);
if col_in, x = x.'; end

M = size(x, 1);
N = size(x, 2);
n = 0 : N-1;

% Equiripple lowpass prototype of half-bandwidth bw/2 (unit sampling
% frequency): passband deviation 0.001, stopband deviation 0.1
if nargin < 5 || isempty(passband_dev), passband_dev = 0.001; end
if nargin < 6 || isempty(stopband_dev), stopband_dev = 0.1; end % -20 dB
if ~(isscalar(passband_dev) && passband_dev > 0 && isscalar(stopband_dev) && stopband_dev > 0)
    error('bp_filter_complex_equiripple:dev', 'passband_dev and stopband_dev must be positive scalars');
end
[nn, fo, mo, w] = firpmord([factor*bw/2 bw/2/factor], [1 0], [passband_dev stopband_dev], 1);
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
if col_in, y = y.'; end
