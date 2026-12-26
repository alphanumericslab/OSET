function ind = sqi_fetal_band_energy(x, fs)
% sqi_fetal_band_energy - Signal quality index: percentage of the channel energy in the fetal ECG
%   frequency band.
%
%   Each channel is filtered by a fixed FIR bandpass filter of the fetal ECG
%   band (190 taps, designed from Coiflet wavelet decomposition bands; file
%   data/sqi_fetal_band_filter.mat) and the index is the percentage of the
%   channel variance found in the filter output. In multichannel abdominal
%   recordings, channels with a higher index are more likely to carry the
%   fetal ECG. The filter was designed for a sampling rate of 1000 Hz: its
%   -3 dB passband is 8.6 to 61.4 Hz (peak gain 1.07 at 57 Hz). Every
%   channel is therefore first resampled from fs to 1000 Hz, so that the
%   band is the same in Hz at any fs: resample(x, p, q) of the Signal
%   Processing Toolbox with [p, q] = rat(1000/fs) (its default Kaiser
%   windowed anti-aliasing filter, n = 10, beta = 5; the Python version
%   implements the same filter, so both give the same index). At
%   fs = 1000 Hz no resampling is done. The former behavior (the filter
%   applied at the rate of x, so that its band in Hz scaled by fs/1000) is
%   that of fs = 1000 for any x.
%
% Syntax:
%   ind = sqi_fetal_band_energy(x, fs)
%
% Inputs:
%   x: Multichannel signal (channels x samples), any amplitude unit (the
%       index is a ratio).
%   fs: Sampling frequency of x (Hz; required, positive). x is resampled
%       to 1000 Hz, the design rate of the filter, unless fs = 1000.
%
% Outputs:
%   ind: Index of each channel (channels x 1, percent).
%
% Requirements:
%   Signal Processing Toolbox, optional (resample): only when fs is not 1000 Hz
%
% Revision History:
%   2008: First release
%   2026: Renamed from ChannelIndex1 (snake_case); ChannelIndex1 remains as a
%       deprecated wrapper (it accepts and ignores the former ranking mode).
%       The filter is shipped with the function (it was loaded from
%       FiltCoefs.mat on the path); removed the unused ranking mode argument.
%   2026: Design sampling rate of the filter documented as 1 kHz (inferred from
%       its legacy use at fs = 1000 Hz); the filter record stores fs = 1000.
%   2026: Required sampling frequency fs (2nd input, Hz): x is resampled to
%       1000 Hz, the design rate of the filter, before filtering (it was
%       filtered at its own rate, without fs); fs = 1000 gives the former
%       index. ChannelIndex1 passes fs = 1000.
%   2026 (v5.1.0): Requirements section added (resample, Signal Processing Toolbox, is
%       called when fs is not 1000 Hz; the help said nothing).
%
% Authors:
%   Reza Sameni, 2008-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 2 || isempty(fs)
    error('sqi_fetal_band_energy:fs', 'fs (the sampling frequency of x, in Hz) is required');
end
if ~(isnumeric(fs) && isscalar(fs) && isreal(fs) && isfinite(fs) && fs > 0)
    error('sqi_fetal_band_energy:fs', 'fs must be a positive finite scalar (Hz)');
end
% The design sampling rate of the fixed fetal-band FIR filter (Hz)
FILTER_FS = 1000;
if fs ~= FILTER_FS
    % Rational resampling ratio p/q, so fs need not be an integer
    [p, q] = rat(FILTER_FS/fs);
end
% The fixed fetal-band FIR filter shipped with the function
coefs = load(fullfile(fileparts(mfilename('fullpath')), 'data', 'sqi_fetal_band_filter.mat'), 'data');
L1 = size(x, 1);
ind = zeros(L1, 1);
% Share of each channel's variance that passes the fetal-band filter
for i = 1 : L1
    xi = double(x(i, :));
    if fs ~= FILTER_FS
        xi = resample(xi, p, q); % to the design rate of the filter
    end
    y = filter(coefs.data, 1, xi);
    ind(i) = 100 * var(y) / var(xi);
end
end
