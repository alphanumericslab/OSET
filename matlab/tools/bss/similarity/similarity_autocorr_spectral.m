function similarity = similarity_autocorr_spectral(x1, x2, mode, lag_fraction, nfft)
% similarity_autocorr_spectral - Similarity of the channels of two signals, from their autocorrelations or their spectra.
%
%   Neither the autocorrelation function nor the magnitude spectrum of a
%   channel depends on its sign, scale or delay. Comparing them therefore
%   matches the components of two source separation runs, whose order, sign
%   and scale are arbitrary, and which may come from different segments of a
%   recording:
%     - 'xcorr': the correlation coefficient of the two normalized
%       autocorrelation functions, over the lags up to lag_fraction of the
%       signal length;
%     - 'spectral': the cosine of the angle between the two magnitude
%       spectra, estimated by the Blackman-Tukey method (DFT of the
%       autocorrelation, tapered by a Hamming window).
%
% Syntax:
%   similarity = similarity_autocorr_spectral(x1, x2)
%   similarity = similarity_autocorr_spectral(x1, x2, mode, lag_fraction, nfft)
%
% Inputs:
%   x1, x2: Multichannel signals (N1 x T1 and N2 x T2 samples; any units).
%       A vector (row or column) is one channel. The mean of each channel is
%       removed. In the 'xcorr' mode the longer signal is cut to the length
%       of the other; in the 'spectral' mode the lengths may differ.
%   mode (optional): Compared feature, 'xcorr' (default) or 'spectral'
%       (case-insensitive).
%   lag_fraction (optional): Largest lag, as a fraction of the signal length
%       (unitless, in (0, 1)): the lags -L..L with L = floor(lag_fraction T)
%       are used. Longer lags are averages of few products. Default 0.5.
%   nfft (optional): DFT length of the 'spectral' mode (samples). The
%       autocorrelation is cut to its nfft central lags when it is longer
%       (L <= (nfft - 1) / 2). Default 256.
%
% Outputs:
%   similarity: Similarities (N1 x N2; unitless), at most 1: in [-1, 1] for
%       'xcorr' and in [0, 1] for 'spectral'. NaN in the row or column of a
%       constant channel.
%
% Notes:
%   - The autocorrelation is the biased estimate (sum of the lagged
%     products, divided by the energy of the channel: 1 at lag zero),
%     computed by the DFT. In the 'spectral' mode the frequency resolution
%     is fs / (2 L + 1), fs being the sampling frequency: the two signals
%     must be sampled at the same frequency in both modes.
%   - Errors: 'similarity_autocorr_spectral:mode',
%     'similarity_autocorr_spectral:lag_fraction',
%     'similarity_autocorr_spectral:nfft' (not a positive integer),
%     'similarity_autocorr_spectral:length' (fewer than two samples).
%   - The Python similarity_autocorr_spectral gives the same results.
%
% Example:
%   sim = similarity_autocorr_spectral(y1, y2);
%   sim = similarity_autocorr_spectral(y1, y2, 'spectral', 0.5, 512);
%
% Revision History:
%   2026 (v5.1.0): First version.
%
% Authors:
%   Reza Sameni, 2023-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3 || isempty(mode), mode = 'xcorr'; end
if nargin < 4 || isempty(lag_fraction), lag_fraction = 0.5; end
if nargin < 5 || isempty(nfft), nfft = 256; end
mode = lower(char(mode));
if ~any(strcmp(mode, {'xcorr', 'spectral'}))
    error('similarity_autocorr_spectral:mode', 'mode must be ''xcorr'' or ''spectral''.');
end
if ~(lag_fraction > 0 && lag_fraction < 1)
    error('similarity_autocorr_spectral:lag_fraction', 'lag_fraction must be in (0, 1).');
end
if ~(isnumeric(nfft) && isscalar(nfft) && isreal(nfft) && nfft == round(nfft) && nfft >= 1)
    error('similarity_autocorr_spectral:nfft', 'nfft must be a positive integer.');
end
nfft = double(nfft);
x1 = double(x1);
x2 = double(x2);
if isvector(x1), x1 = x1(:)'; end % a vector is one channel
if isvector(x2), x2 = x2(:)'; end
if strcmp(mode, 'xcorr')
    % The autocorrelations are compared lag by lag: same number of lags
    n = min(size(x1, 2), size(x2, 2));
    x1 = x1(:, 1 : n);
    x2 = x2(:, 1 : n);
end
if min(size(x1, 2), size(x2, 2)) < 2
    error('similarity_autocorr_spectral:length', 'The signals must have at least two samples.');
end
similarity = features(x1, mode, lag_fraction, nfft) * features(x2, mode, lag_fraction, nfft)';
end

function r = features(x, mode, lag_fraction, nfft)
n = size(x, 2);
x = x - mean(x, 2);

% Long lags are averages of few products, and are left out
lag = floor(lag_fraction * n);
if strcmp(mode, 'spectral')
    lag = min(lag, floor((nfft - 1) / 2));
end

% Autocorrelation by the DFT (zero-padded to 2 n: no circular overlap), lags -lag..lag
acf = real(ifft(abs(fft(x, 2 * n, 2)) .^ 2, [], 2));
r = [acf(:, 2 * n - lag + 1 : 2 * n), acf(:, 1 : lag + 1)];

% Divided by the energy (1 at lag zero): no scale, sign or delay left
r = r ./ acf(:, 1);
if strcmp(mode, 'xcorr')
    r = r - mean(r, 2);
else
    % Blackman-Tukey spectrum: DFT of the tapered autocorrelation
    m = size(r, 2);
    if m > 1
        taper = 0.54 - 0.46 * cos(2 * pi * (0 : m - 1) / (m - 1));
    else
        taper = 1;
    end
    r = abs(fft(r .* taper, nfft, 2));
end

% Unit-norm rows, so that the matrix product gives the correlation coefficients
r = r ./ sqrt(sum(r .^ 2, 2));
end
