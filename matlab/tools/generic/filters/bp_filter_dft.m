function y = bp_filter_dft(x, fl, fu)
% bp_filter_dft - Bandpass filter by zeroing the DFT bins outside a frequency band.
%
%   Computes the DFT of each channel over the whole record, sets to zero the
%   bins outside the band [fl, fu] (and their mirror negative-frequency
%   bins, so the output stays real) and returns the inverse DFT. With N
%   samples the kept bins are k = floor(fl*N), ..., ceil(fu*N) - 1 and their
%   mirrors N - k. This is an ideal (brick-wall) filter on the DFT grid: it
%   has zero phase and no transition band, but since no window is applied it
%   assumes the record is periodic, so the discontinuity between the last and
%   first samples and any strong out-of-band component near the band edges
%   leak as ringing (Gibbs oscillations) over the whole record. It suits
%   offline filtering of records whose band of interest is well separated
%   from the rejected components.
%
% Syntax:
%   y = bp_filter_dft(x, fl, fu)
%
% Inputs:
%   x: Input data, vector or matrix (channels x samples). Any amplitude unit.
%   fl: Lower cut-off frequency, normalized by the sampling frequency
%       (fl <= fu, at most 0.5; fl = 0 keeps DC).
%   fu: Upper cut-off frequency, normalized by the sampling frequency
%       (at most 0.5).
%
% Outputs:
%   y: Filtered data, same size as x (channels x samples). Units of x.
%
% Notes:
%   - The band is half-open on the DFT grid: the bin at fl*N is kept and the
%     bin at fu*N is removed when these are integers (fl = fu gives a zero
%     output when fl*N is an integer, and keeps the single bin floor(fl*N)
%     otherwise).
%   - fu <= 0 returns zeros (same size as x).
%   - The filter does not perform any windowing on the data.
%
% Example:
%   % 0.5-40 Hz ECG band at the sampling frequency fs
%   y = bp_filter_dft(ecg, 0.5/fs, 40/fs);
%
% Revision History:
%   2008: First release.
%   2023: Debugged and renamed from deprecated version BPFilter.
%   2026: fu <= 0 returns zeros of the size of x (was a 1 x N row whatever
%       the number of channels).
%
% Authors:
%   Reza Sameni, 2008-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if fl > 0.5
    error('fl may not exceed 0.5');
end
if fu > 0.5
    error('fu may not exceed 0.5');
end
if fl > fu
    error('fl may not exceed fu');
end

% Spectrum of each channel over the whole record
N = size(x, 2);
S = fft(x, N, 2);

% Remove the bins below fl: k = 0, ..., k_cut_low - 1 and their negative-frequency mirrors
k_cut_low = floor(fl * N);
S(:, [1 : k_cut_low, (N - k_cut_low + 2) : N]) = 0;

% Remove the bins from fu up to Nyquist and their mirrors (k = k_cut_high, ..., N - k_cut_high)
k_cut_high = ceil(fu * N);
if k_cut_high > 0
    S(:, k_cut_high + 1 : N - k_cut_high + 1) = 0;
else
    S(:) = 0; % empty band: all-zero output, same size as x
end

y = real(ifft(S, N, 2)); % real part removes the round-off imaginary residue
