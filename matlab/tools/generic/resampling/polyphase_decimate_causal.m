function [in_sig_decimated, final_cond] = polyphase_decimate_causal(in_sig, dec_filter_h, dec_rate, varargin)
% polyphase_decimate_causal - Causal polyphase FIR decimator with continuous block boundaries.
%
%   Filters a signal block with a causal FIR anti-aliasing filter h of
%   length L and keeps every M-th output sample, without computing the
%   discarded samples: h is split into its M polyphase branches
%   e_m = h(m+1 : M : L), m = 0, ..., M-1, each branch filters the input
%   subsequence that feeds it at the low rate, and the branch outputs are
%   summed (the decimator noble identity). This costs about L/M
%   multiplications per input sample instead of L. The last L-1 input samples
%   are returned as the state of the filter, so that a long recording
%   streamed block by block (e.g. real-time ECG acquisition) is decimated
%   exactly as if it were processed in one piece, under the two conditions
%   stated below.
%
% Syntax:
%   [in_sig_decimated, final_cond] = polyphase_decimate_causal(in_sig, dec_filter_h, dec_rate)
%   [in_sig_decimated, final_cond] = polyphase_decimate_causal(in_sig, dec_filter_h, dec_rate, init_cond)
%
% Inputs:
%   in_sig: Input signal block (vector, any orientation).
%   dec_filter_h: FIR decimation (lowpass) filter impulse response (vector of
%       length L), e.g. with a cutoff below fs / (2 M).
%   dec_rate: Decimation factor M (positive integer).
%   init_cond (optional): The previous block's last L-1 input samples
%       (final_cond of the previous call). Default: zeros (a filter at rest).
%
% Outputs:
%   in_sig_decimated: Decimated output block (row vector of
%       ceil(length(in_sig) / M) samples).
%   final_cond: The last L-1 samples of the buffer [init_cond, in_sig], to
%       be used as init_cond of the next block (row vector).
%
% Method:
%   On the buffer x = [init_cond, in_sig] (1-based), the output samples are
%       y(n) = sum_{k=1..L} h(k) * x(L + (n-1)*M - k + 1),  n = 1, 2, ...
%   i.e. the full-rate causal convolution of the input with h, whose first
%   output aligns with the first sample of in_sig, kept at every M-th
%   sample. Each polyphase branch e_m is applied by a 'valid' convolution to
%   the input samples x(start_m + 1 + M j), j = 0, 1, ..., and the M branch
%   outputs add up to y. To match one-pass decimation when a signal is
%   processed in blocks, use block lengths divisible by dec_rate (every
%   block then starts on the decimation grid) and pass the final_cond of
%   each block as the init_cond of the next block: the concatenated outputs
%   then equal those of the whole signal.
%
% Notes:
%   - With a zero initial state, the output equals
%     filter(h, 1, in_sig) kept at samples 1, 1 + M, 1 + 2M, ...
%   - An empty filter returns empty outputs; dec_rate must be a positive
%     integer and init_cond, when given, must have L-1 samples (errors
%     otherwise).
%
% Example:
%   % Decimate a 1 kHz ECG by 4 in blocks of 400 samples
%   h = fir1(64, 0.8 / 4);  % anti-aliasing lowpass, L = 65
%   zi = [];
%   y = [];
%   for k = 1 : 400 : length(ecg) - 399
%       [yk, zi] = polyphase_decimate_causal(ecg(k : k + 399), h, 4, zi);
%       y = [y, yk]; %#ok<AGROW>
%   end
%
% References:
%   Vaidyanathan, P. P. (1993). Multirate Systems and Filter Banks.
%       Prentice Hall.
%   Crochiere, R. E., & Rabiner, L. R. (1983). Multirate Digital Signal
%       Processing. Prentice Hall.
%
% Revision History:
%   2025: First release (Python)
%   2026: MATLAB version
%   2026 (v5.1.0): Help: the two conditions of block-wise processing that
%       matches one-pass decimation are stated together.
%
% Authors:
%   Reza Sameni, 2025-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

x_in = in_sig(:)';
h = dec_filter_h(:)';
M = dec_rate;
if M <= 0 || M ~= round(M)
    error('dec_rate must be a positive integer');
end
L = length(h);
if L == 0
    in_sig_decimated = zeros(1, 0);
    final_cond = zeros(1, 0);
    return
end
mem = L - 1; % filter memory: samples carried from one block to the next
if nargin > 3 && ~isempty(varargin{1})
    z = varargin{1}(:)';
    if length(z) ~= mem
        error('init_cond must have length length(dec_filter_h)-1');
    end
else
    z = zeros(1, mem);
end

% Buffer: the carried state followed by the new block
x = [z, x_in];
N = length(x);
final_cond = x(N - mem + 1 : N);
% Number of full-length output positions L-1, L-1+M, ... (0-based) inside the buffer
num_out = floor((N - L) / M) + 1;
if num_out <= 0
    in_sig_decimated = zeros(1, 0);
    return
end

% Sum of the polyphase branches: branch m uses the taps h(m+1), h(m+1+M), ... and the input
% samples M apart that they multiply, so it runs entirely at the low rate
in_sig_decimated = zeros(1, num_out);
for m = 0 : min(M, L) - 1
    e = h(m + 1 : M : end); % polyphase branch m
    K = length(e);
    start = L - 1 - m - (K - 1) * M; % first (0-based) input sample feeding branch m
    v = x(start + 1 + M * (0 : num_out + K - 2)); % low-rate input of branch m
    in_sig_decimated = in_sig_decimated + conv(v, e, 'valid');
end
