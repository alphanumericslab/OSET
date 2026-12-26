function n = colored_noise_gen(sd, Len, fs, beta)
% colored_noise_gen - Generate Gaussian noise with a 1/f^beta power spectrum.
%
%   Colored noise is obtained by shaping white Gaussian noise in the
%   frequency domain. The DFT of a white noise sequence is divided by
%   f^(beta/2) at every nonzero frequency f, so that the power spectral
%   density of the result is proportional to 1/f^beta (beta = 0: white,
%   beta = 1: pink or flicker noise, beta = 2: brown or random-walk-like
%   noise); the DC bin is left unchanged. The complex DFT is divided by the
%   real, positive f^(beta/2), so that each bin keeps the random (uniform)
%   phase of the white noise and the Hermitian symmetry of a real signal:
%   the result is a stationary Gaussian process with power spectrum
%   proportional to 1/f^beta (Timmer and Koenig, 1995). The inverse DFT
%   gives the time-domain realization; a central segment of the requested
%   length is kept, so the output is not forced to be periodic, and it is
%   normalized to zero mean and standard deviation sd. Such noises model
%   the low-frequency background activity and drifts of biosignal
%   recordings.
%
% Syntax:
%   n = colored_noise_gen(sd, Len, fs, beta)
%
% Inputs:
%   sd: Standard deviation of the generated noise, in the units of the
%       output (e.g. mV).
%   Len: Noise vector length (samples).
%   fs: Sampling frequency (Hz). It has no effect on the output: it only
%       scales the frequency axis, i.e. the spectrum by a constant, which the
%       final normalization to sd removes.
%   beta: Spectral exponent: the noise power spectrum is proportional to
%       1/f^beta. beta = 0 corresponds to white noise.
%
% Outputs:
%   n: Len x 1 colored noise vector in the units of sd, with zero mean and
%      sample standard deviation sd.
%
% Notes:
%   - The DFT length is about 1.1 Len, rounded up to the next multiple of 4
%     strictly above it; the excess samples are discarded at both ends.
%   - The random numbers come from randn: set rng beforehand for a
%     reproducible realization.
%   - The realizations are stationary: over an ensemble, the mean is zero
%     and the variance is the same at every sample (before the final
%     per-realization normalization). Up to 2026 the shaped DFT was computed
%     as sqrt(DFT^2 / f^beta), which folded each bin's phase into
%     (-pi/2, pi/2] and gave a non-stationary process (ensemble mean peaking
%     at both ends, about 0.4 sd for beta = 1 and 1.1 sd for beta = 2).
%
% Example:
%   % 10 s of pink noise (beta = 1) at 500 Hz, standard deviation 0.05 mV
%   fs = 500;
%   n = colored_noise_gen(0.05, 10 * fs, fs, 1);
%
% References:
%   Sameni, R., Clifford, G. D., Jutten, C., & Shamsollahi, M. B. (2007).
%   Multichannel ECG and noise modeling: application to maternal and fetal
%   ECG signals. EURASIP Journal on Advances in Signal Processing, 2007(1), doi:10.1155/2007/43407.
%   Timmer, J., & Koenig, M. (1995). On generating power law noise.
%   Astronomy and Astrophysics, 300, 707-710.
%
% Revision History:
%   2006: First release
%   2023: Documented and renamed from deprecated version ColoredNoise
%   2026: The complex DFT is divided by f^(beta/2) (was sqrt(DFT^2 / f^beta),
%       which folded the phases and made the noise non-stationary): a
%       stationary Gaussian 1/f^beta process; seeded outputs change
%
% Authors:
%   Reza Sameni, 2006-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% DFT length: 10% longer than the output (the excess is cut at both ends), rounded up to a
% multiple of 4
len = Len + ceil(Len / 10);
len = len + (4 - mod(len, 4));

halflen = ceil(len / 2);

% Generate white noise
s = sd * randn(len, 1);

% DFT of the white noise (complex: the random phases are kept)
S = fft(s, len);

% Frequency vector
f = (0:len-1)' * fs / len;

% Divide the positive- and (mirrored) negative-frequency bins by the real f^(beta/2), leaving
% DC intact, so that the amplitude spectrum falls as f^(-beta/2) and the power spectrum as
% f^(-beta); the phases and the Hermitian symmetry are unchanged
S(2:halflen+1) = S(2:halflen+1) ./ f(2:halflen+1).^(beta/2);
S(halflen+2:len) = S(halflen+2:len) ./ f(halflen:-1:2).^(beta/2);

% Back to the time domain (the shaped spectrum is Hermitian; real part kept against round-off)
n = real(ifft(S, len, 1));

% Keep Len samples centered in the realization
n = n(halflen - ceil(Len / 2):halflen + floor(Len / 2) - 1);

% Zero mean and standard deviation sd (removes the effect of fs and of the DFT scaling)
n = sd * (n - mean(n)) / std(n);
n = n(:);
