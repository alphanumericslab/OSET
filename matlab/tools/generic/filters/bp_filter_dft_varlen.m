function y = bp_filter_dft_varlen(x, fl, fu, N)
% bp_filter_dft_varlen - Bandpass filter using discrete Fourier transform (DFT) filtering with variable DFT points.
%
%   Ideal (brick-wall) bandpass filtering in the frequency domain: each
%   channel is zero-padded to N samples, its N-point DFT is computed, the
%   bins outside the band [fl, fu] (and their negative-frequency mirrors)
%   are set to zero, and the inverse DFT is cropped to the signal length.
%   Bin k (frequency k/N) is kept for floor(fl*N) <= k < ceil(fu*N). A
%   larger N gives a finer frequency grid for the band edges and pushes the
%   circular wrap-around of the filter's (non-causal, sinc-like) impulse
%   response into the padded part. As for any brick-wall filter, sharp band
%   edges cause ringing (Gibbs) around sharp transients of the signal. Same
%   method as bp_filter_dft, which uses N = signal length.
%
% Syntax:
%   y = bp_filter_dft_varlen(x, fl, fu, N)
%
% Inputs:
%   x: Input data, vector or matrix (channels x samples). A vector in any
%       orientation is one channel, and the output has the orientation of
%       the input. Any amplitude unit.
%   fl: Normalized lower frequency (lower cut-off in Hz / fs). A negative fl
%       is taken as 0 (the band starts at DC).
%   fu: Normalized upper frequency (upper cut-off in Hz / fs).
%   N: Number of DFT points, at least the signal length size(x, 2). The
%       signal is zero-padded to N samples, filtered, and the first
%       size(x, 2) samples are returned. N smaller than the signal length is
%       an error (the DFT of a truncated record cannot filter the whole
%       signal).
%
% Outputs:
%   y: Filtered data, same size as x. Units of x.
%
% Notes:
%   - fl and fu are the lower and upper frequency ranges of the bandpass filter
%     normalized by the sampling frequency.
%   - The filter does not perform any windowing on the data.
%   - fu <= 0 returns zeros (same size as x).
%
% Revision History:
%   2008: First release
%   2023: Debugged and renamed from deprecated version BPFilter2()
%   2026: The spectrum is inverted at N points and the result cropped to the
%       signal length (the inverse DFT at the signal length truncated or
%       zero-padded the spectrum, so the output was not a filtered x); N
%       smaller than the signal length is an error
%   2026: fu <= 0 returns zeros of the size of x (was a 1 x T row whatever
%       the number of channels).
%   2026 (v5.1.0): A column vector is one channel, processed along its
%       length and returned as a column (it was read as one-sample channels and
%       gave wrong values).
%   2026 (v5.1.0): Python fixed to take a negative fl as 0, as here (its
%       output was all zeros); stated in the help, results unchanged here.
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

T = size(x, 2); % Signal length
if N < T
    error('bp_filter_dft_varlen:N', 'N (%d) must be at least the signal length (%d): the DFT of a truncated record cannot filter the whole signal', N, T);
end

S = fft(x, N, 2); % Spectrum of the signal zero-padded to N samples

% Zero the bins below fl: k = 0, ..., k_cut_low - 1 and their negative-frequency mirrors
k_cut_low = max(floor(fl * N), 0); % a negative fl is taken as 0 (no bin below DC)
S(:, [1 : k_cut_low, (N - k_cut_low + 2) : N]) = 0;

% Zero the bins from fu upwards: k = k_cut_high, ..., N - k_cut_high (through Nyquist)
k_cut_high = ceil(fu * N);
if k_cut_high > 0
    S(:, k_cut_high + 1 : N - k_cut_high + 1) = 0;
else
    S(:) = 0; % empty passband: all-zero output, same size as x
end

y = real(ifft(S, N, 2)); % Filtered zero-padded signal
y = y(:, 1 : T); % Cropped to the signal length
if col_in, y = y.'; end
