function y = bp_filter_dft_windowed(x, fc, bw, wname)
% bp_filter_dft_windowed - Zero-phase bandpass filtering by a windowed DFT mask.
%   The N-point DFT of each channel is computed, the bins k (frequency k/N
%   of the sampling frequency) between floor((fc - bw/2)*N) and
%   ceil((fc + bw/2)*N), limited to DC ... Nyquist (0 <= k <= floor(N/2)),
%   are weighted by a window of the same length (the magnitude response
%   over the band is the window shape: @rectwin gives a flat band with sharp
%   edges and more time-domain ringing, tapered windows give a smooth band
%   with less ringing), the same weights are applied
%   to their negative-frequency mirrors N - k (so that the output is real),
%   all other bins are set to zero, and the inverse DFT is taken. The
%   filter is non-causal and has zero phase; as any DFT-domain filter it is
%   circular, so the two ends of the record interact (detrend or taper the
%   record if its ends differ much). A band clipped at DC or Nyquist gets a
%   window of the remaining length.
%
% Syntax:
%   y = bp_filter_dft_windowed(x, fc, bw, wname)
%
% Inputs:
%   x: Input data, vector or matrix (channels x samples). A vector in any
%       orientation is one channel, and the output has the orientation of
%       the input. Any amplitude unit.
%   fc: Center frequency, normalized by the sampling frequency.
%   bw: Bandwidth, normalized by the sampling frequency.
%   wname: Window, as accepted by MATLAB's window function: a function
%       handle (e.g. @hamming, @hann, @blackman, @rectwin).
%
% Outputs:
%   y: Filtered data, real, same size as x. Units of x.
%
% Requirements:
%   Signal Processing Toolbox (window)
%
% Example:
%   % 8 to 12 Hz (alpha band) of an EEG channel sampled at fs = 250 Hz,
%   % with a Hann-shaped band
%   y = bp_filter_dft_windowed(eeg, 10/250, 4/250, @hann);
%
% Revision History:
%   2010: First release
%   2023: Debugged and renamed from deprecated version BPFilter3()
%   2026: Bin k (frequency k/N) is indexed as k + 1 (it was used as a
%       1-based index: the band was one bin low) and mirrored to N - k + 1
%       only for 1 <= k < N/2 (a band reaching DC indexed N + 1 and errored,
%       and a Nyquist bin was windowed twice); bins kept from DC to Nyquist
%   2026 (v5.1.0): A column vector is one channel, processed along its
%       length and returned as a column, as in Python (it stopped with an error
%       on incompatible sizes).
%
% Authors:
%   Reza Sameni, 2010-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% A vector in any orientation is one channel: a column is processed along its length and returned
% as a column
col_in = iscolumn(x) && ~isscalar(x);
if col_in, x = x.'; end

N = size(x, 2); % number of samples (DFT length)

S = fft(x, N, 2);

k = floor((fc - bw / 2) * N):ceil((fc + bw / 2) * N); % DFT bin numbers (frequency k/N) of the band
k = k(k >= 0 & k <= floor(N / 2)); % keep the bins from DC to Nyquist

% Window over the bins of the band (the shape of the passband)
w = window(wname, length(k));
w = w(:)';

% Masked DFT: windowed band bins, their negative-frequency mirrors, zeros elsewhere
S1 = zeros(size(S));
S1(:, k + 1) = repmat(w, size(S, 1), 1) .* S(:, k + 1); % bin k is at index k + 1 (1-based)
mirror = k >= 1 & 2 * k ~= N; % bins with a distinct negative-frequency bin N - k (not DC or Nyquist)
S1(:, N - k(mirror) + 1) = repmat(w(mirror), size(S, 1), 1) .* S(:, N - k(mirror) + 1); % same weights, negative frequencies

y = real(ifft(S1, N, 2)); % real() removes the rounding residue of the symmetric spectrum
if col_in, y = y.'; end
