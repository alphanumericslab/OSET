function y = bandlimited_noise_gen(num_samples, fs, f_low, f_high, order, transient_cycles)
% bandlimited_noise_gen - Generate band-limited Gaussian noise of unit variance.
%
%   White Gaussian noise is band-pass filtered by a zero-phase Butterworth
%   filter (butterworth_filter_zero_phase), the filter transients at both
%   ends are discarded, and the result is normalized to zero mean and unit
%   standard deviation. Such a noise is a test signal with a known spectral
%   support for spectral, coherence, delay and modal analyses, for example
%   the low-frequency (0.04-0.15 Hz) and high-frequency (0.15-0.4 Hz)
%   components of a heart rate series.
%
% Syntax:
%   y = bandlimited_noise_gen(num_samples, fs, f_low, f_high)
%   y = bandlimited_noise_gen(num_samples, fs, f_low, f_high, order, transient_cycles)
%
% Inputs:
%   num_samples: Number of samples (at least 2).
%   fs: Sampling frequency (Hz).
%   f_low, f_high: Lower and upper -3 dB edges of the band (Hz),
%       0 < f_low < f_high < fs/2.
%   order (optional): Order of the Butterworth band-pass filter, applied
%       forward and backward (the magnitude response is squared: -6 dB at
%       the edges). Default 2.
%   transient_cycles (optional): Length of the segment discarded at each
%       end, in periods of f_low (unitless): the noise is generated with
%       ceil(transient_cycles fs / f_low) more samples on each side, which
%       absorb the transients of the filter. Default 3.
%
% Outputs:
%   y: Noise (num_samples x 1 column vector, as colored_noise_gen;
%       unitless), with zero mean and unit sample standard deviation (N-1
%       normalization): multiply by the wanted standard deviation, in the
%       wanted units.
%
% Notes:
%   - The random numbers come from randn: call rng beforehand for a
%     reproducible realization. The Python bandlimited_noise_gen gives the
%     same output from the same normal draws (NumPy's stream itself differs
%     from MATLAB's randn).
%   - Errors: 'bandlimited_noise_gen:num_samples' (not an integer of at
%     least 2), 'bandlimited_noise_gen:band' (the band is not inside
%     (0, fs/2)).
%
% Example:
%   % One minute of noise in the 5-10 Hz band, sampled at 100 Hz
%   rng(0);
%   y = bandlimited_noise_gen(6000, 100, 5, 10);
%
% Revision History:
%   2026 (v5.1.0): First version.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 5 || isempty(order)
    order = 2;
end
if nargin < 6 || isempty(transient_cycles)
    transient_cycles = 3;
end
if ~(isnumeric(num_samples) && isscalar(num_samples) && isreal(num_samples) && num_samples == round(num_samples) ...
        && num_samples >= 2)
    error('bandlimited_noise_gen:num_samples', 'num_samples must be an integer of at least 2.');
end
if ~(0 < f_low && f_low < f_high && f_high < fs / 2)
    error('bandlimited_noise_gen:band', 'The band must satisfy 0 < f_low < f_high < fs/2.');
end
num_samples = double(num_samples);

% Extra samples at both ends, where the zero-phase filter has not settled
pad = ceil(transient_cycles * fs / f_low);

% White noise, shaped by the band-pass filter
w = randn(num_samples + 2 * pad, 1);
y = butterworth_filter_zero_phase(w, fs, [f_low, f_high], btype='bandpass', order=order);
y = y(pad + 1 : pad + num_samples);

% Zero mean and unit standard deviation of this realization
y = (y(:) - mean(y)) / std(y);
end
