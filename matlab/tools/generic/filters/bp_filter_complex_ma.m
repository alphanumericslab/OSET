function y = bp_filter_complex_ma(x, fc, bw, order)
% bp_filter_complex_ma - Zero-phase bandpass filter from cascaded moving averages applied to frequency-shifted signals.
%
%   A moving-average (MA) filter of length L = round(2/bw) is a lowpass
%   filter whose first spectral zero is at 1/L, about bw/2 (normalized
%   frequency). The bandpass filter is obtained by complex frequency
%   shifting: the input is multiplied by exp(-j*2*pi*fc*n), which moves the
%   band around +fc to DC, lowpass filtered with the MA cascade and shifted
%   back by exp(+j*2*pi*fc*n); the band around -fc is processed in the same
%   way with the opposite shifts. The sum of the two branches is real for a
%   real input (the branches are complex conjugates), and the result is a
%   bandpass filter centered at fc with unit gain at fc and nulls at about
%   fc +/- bw/2.
%
%   The MA filter is applied 'order' times, reversing the signal between
%   stages, so the stages alternate forward and backward in time: the phase
%   of each forward stage is canceled by the next backward stage
%   (zero-phase for even orders), and every stage sharpens the band edges
%   and lowers the sidelobes (the magnitude response is that of one MA
%   stage raised to the power 'order'). MA stages are cheap and always stable
%   (FIR), which makes the filter convenient for long multichannel
%   recordings such as EEG or EMG.
%
% Syntax:
%   y = bp_filter_complex_ma(x, fc, bw, order)
%
% Inputs:
%   x: Input data, vector or matrix (channels x samples). A vector in any
%       orientation is one channel, and the output has the orientation of
%       the input. Any amplitude unit.
%   fc: Center frequency of the bandpass filter, normalized by the sampling
%       frequency (between 0 and 0.5).
%   bw: Null-to-null bandwidth of the bandpass filter, normalized by the
%       sampling frequency (between 0 and 1); the MA length is L = round(2/bw).
%   order: Number of MA stages (positive integer).
%
% Outputs:
%   y: Filtered data, same size as x. Units of x.
%
% Notes:
%   - The filter runs forward and backward stages alternately: it has zero
%     phase for even orders and the phase lag of a single MA stage, (L-1)/2
%     samples, for odd orders.
%   - For fc < bw/2 the bands around +fc and -fc overlap and the gain near
%     DC exceeds 1 (up to 2 at fc = 0).
%   - The filter edges are not padded: the first and last samples contain
%     the transients of the MA stages (about L samples each).
%   - See the alternative implementation bp_filter_complex_ma_alt.
%
% Example:
%   % Alpha-band EEG component centered at 10 Hz, with nulls at about 8 and
%   % 12 Hz (sampling frequency fs)
%   y = bp_filter_complex_ma(eeg, 10/fs, 4/fs, 4);
%
% Revision History:
%   2010: First release.
%   2023: Speedup and renamed from deprecated version BPFilter5().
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
M = size(x, 1);     % Number of channels
N = size(x, 2);     % Number of samples

% Lowpass MA prototype: first spectral zero at 1/L, about bw/2
L = round(2 / bw);  % Length of the moving average filter
h = ones(1, L) / L; % Coefficients of the moving average filter

% Complex exponentials that shift the band around +fc (w) or -fc (v) to DC and back
n = 0 : N-1;          % Time index
w = exp(-1j * 2 * pi * fc * n); % shift by -fc
v = exp(1j * 2 * pi * fc * n);  % shift by +fc

% Band around +fc: shift to DC, lowpass, shift back
x1 = x .* repmat(w, M, 1);

y1 = x1;
for k = 1 : order
    y1 = filter(h, 1, y1, [], 2); % one MA stage
    y1 = y1(:, end:-1:1); % time reversal: the next stage runs backward
end
if mod(order, 2) == 1
    y1 = y1(:, end:-1:1); % restore the time direction after an odd number of reversals
end
z1 = y1 .* repmat(v, M, 1); % shift back to +fc

% Band around -fc: the same with the opposite shifts
x2 = x .* repmat(v, M, 1);

y2 = x2;
for k = 1 : order
    y2 = filter(h, 1, y2, [], 2);
    y2 = y2(:, end:-1:1);
end
if mod(order, 2) == 1
    y2 = y2(:, end:-1:1);
end

z2 = y2 .* repmat(w, M, 1); % shift back to -fc

y = real(z1 + z2); % the two branches are conjugate for a real x: their sum is real
if col_in, y = y.'; end
