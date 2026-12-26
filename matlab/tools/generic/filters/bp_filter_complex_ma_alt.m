function y = bp_filter_complex_ma_alt(x,fc,bw,order)
% bp_filter_complex_ma_alt - Bandpass filter using multi-stage moving average filter with
%   frequency shift (an alternative implementation for bp_filter_complex_ma)
%
%   The band around fc is shifted to DC by multiplying the signal with
%   exp(-j 2 pi fc n), lowpass filtered by a cascade of 'order' moving
%   averages (MA) of length L = round(2/bw), and shifted back with
%   exp(+j 2 pi fc n). The same is done for the mirror band around -fc, and
%   the two branches are added, which gives a real signal. The whole chain is
%   a linear time-invariant real FIR bandpass filter with impulse response
%       g(k) = 2 h(k) cos(2 pi fc k),
%   where h is the cascaded-MA impulse response (h0 = ones(1,L)/L convolved
%   with itself order-1 times). Its frequency response is H(f - fc) + H(f + fc),
%   with H the cascaded-MA lowpass response: one at fc and zero at the first
%   nulls fc +/- 1/L, about fc +/- bw/2, up to the leakage H(2*fc) of the
%   mirror band, so bw is the null-to-null bandwidth. Higher orders lower the
%   sidelobes (sinc^order response) and narrow the -3 dB bandwidth (the nulls
%   stay at fc +/- 1/L). Unlike bp_filter_complex_ma, which alternates forward and
%   backward passes, all the MA stages run forward here (causal filter), so
%   the magnitude response is the same but the output is delayed by
%   order*(L-1)/2 samples.
%
% Syntax:
%   y = bp_filter_complex_ma_alt(x,fc,bw,order)
%
% Inputs:
%   x: Input data, vector or matrix (channels x samples). A vector in any
%       orientation is one channel, and the output has the orientation of
%       the input. Any amplitude unit.
%   fc: normalized center frequency (center frequency in Hz / fs)
%   bw: normalized bandwidth (bandwidth in Hz / fs)
%   order: MA filter order (number of cascaded MA stages, >= 1)
%
% Outputs:
%   y: Filtered data, same size as x. Units of x.
%
% Notes:
%   - fc and bw are the center frequency and bandwidth of the bandpass filter
%       normalized by the sampling frequency
%   - The filter is causal with a linear phase: group delay order*(L-1)/2
%       samples. The first order*(L-1) samples are the filter transient
%       (zero initial conditions).
%   - For fc < bw/2 (or fc > 1/2 - bw/2) the two mirror bands overlap and the
%       gain near DC (or Nyquist) exceeds one (two at fc = 0).
%
% Revision History:
%   2010: First release
%   2023: Speedup and renamed from deprecated version BPFilter4()
%   2026 (v5.1.0): A column vector is one channel, processed along its
%       length and returned as a column (it was read as one-sample channels and
%       gave wrong values).
%
% Authors:
%   Reza Sameni, 2010-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% A vector in any orientation is one channel: a column is processed along its length and returned
% as a column
col_in = iscolumn(x) && ~isscalar(x);
if col_in, x = x.'; end

% General parameters
M = size(x,1); % Number of channels
N = size(x,2); % Number of samples
L = round(2/bw); % Length of the moving average filter (first null at 1/L ~ bw/2)

% The MA filter impulse response
h0 = ones(1,L)/L;
h = h0;
for i = 1:order-1
    h = conv(h0, h); % Cascade multiple moving average filters
end

% The exponentials used for frequency shifting
n = 0 : N-1; % Sample indices
w = exp(-1j*2*pi*fc*n);
v = exp(1j*2*pi*fc*n);

% Positive-frequency branch: shift fc down to DC, lowpass, shift back up
x1 = x .* w(ones(M,1),:);
y1 = filter(h, 1, x1, [], 2);
z1 = y1 .* v(ones(M,1),:);

% Negative-frequency (mirror) branch: shift -fc up to DC, lowpass, shift back down
x2 = x .* v(ones(M,1),:);
y2 = filter(h, 1, x2, [], 2);
z2 = y2 .* w(ones(M,1),:);

% The two branches are complex conjugates for real x; their sum is real (real() drops rounding)
y = real(z1 + z2);
if col_in, y = y.'; end
