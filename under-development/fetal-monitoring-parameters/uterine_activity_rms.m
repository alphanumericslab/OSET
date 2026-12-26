function [ua, rms, explained, time] = uterine_activity_rms(x, fs, f_mains, band, notch_q, wlen_s, fs_out)
% uterine_activity_rms - Uterine activity index from multichannel abdominal recordings, by sliding RMS and principal component analysis.
%
%   During a contraction the electrical activity of the uterine muscle (the
%   electrohysterogram, EHG) and of the abdominal muscles raises the power
%   of the abdominal electrodes. Each channel is limited to band (zero-phase
%   second-order highpass and lowpass, lp_filter_zero_phase), notch filtered
%   at the mains frequency, and reduced to its root mean square (RMS) in a
%   centered sliding window of wlen_s seconds, sampled at fs_out. The
%   contractions are common to the channels and the electrode gains are not,
%   so the RMS series are standardized and their first principal component
%   is returned as the uterine activity.
%
%   Under development (not part of the OSET API): the method is implemented
%   and checked on synthetic signals, but it is not validated against a
%   reference of the uterine activity; see the README of this folder.
%
% Syntax:
%   [ua, rms, explained, time] = uterine_activity_rms(x, fs, f_mains)
%   [ua, rms, explained, time] = uterine_activity_rms(x, fs, f_mains, band, notch_q, wlen_s, fs_out)
%
% Inputs:
%   x: Abdominal signals, channels x samples, at least two channels (any
%       amplitude unit), without NaN. With the default band they must be
%       free of the maternal ECG, whose QRS complexes are in the band
%       (cancel it first, for example with deflation_pica_den_wden).
%   fs: Sampling frequency in Hz (any positive real value).
%   f_mains: Power-line frequency in Hz (50 or 60), removed by a notch
%       filter when it is inside the band; [] or NaN: no notch filter.
%   band (optional): Pass band [low high] in Hz, with high < fs/2. Default
%       [15 80], the band of the muscle activity above the ECG T waves and
%       the motion artifacts, for recordings sampled at 200 Hz or more. For
%       electrohysterograms recorded at a low rate use the EHG band itself,
%       for example [0.3 3].
%   notch_q (optional): Quality factor of the notch (center frequency over
%       bandwidth). Default 15.
%   wlen_s (optional): RMS window in s. Default 10, short relative to a
%       contraction (about 1 min).
%   fs_out (optional): Sampling frequency of the outputs in Hz, at most fs.
%       Default 5. [] takes the default of any optional input.
%
% Outputs:
%   ua: Uterine activity, a 1 x M row vector (no unit; zero mean),
%       increasing with the RMS of the channels.
%   rms: RMS series of each channel, channels x M (unit of x).
%   explained: Fraction of the variance of the standardized RMS series
%       explained by ua (0 to 1).
%   time: Time of the output samples in s (1 x M), from the first input
%       sample.
%
% Notes:
%   - Output sample k (from 0) is taken at the input sample nearest to
%     k fs/fs_out. At both ends of the record the RMS is that of the
%     available part of the window. ua is an index of activity without a
%     physical unit: it is not a pressure, and its scale depends on the
%     record.
%   - Errors (identifier uterine_activity_rms:<tag>): x is not a matrix of
%     at least two channels (input) or has NaN (nan), fs (fs), band (band),
%     fs_out (fs_out), wlen_s (wlen_s) or f_mains (f_mains) out of range,
%     fewer than two channels with a varying RMS (channels).
%
% Example:
%   % An 8-channel abdominal recording at 1 kHz, after maternal ECG cancellation, 60 Hz mains
%   [ua, rms, explained, time] = uterine_activity_rms(x, 1000, 60);
%   plot(time, ua); xlabel('time (s)'); ylabel('uterine activity (no unit)');
%
% References:
%   Jezewski J, Horoba K, Matonia A, Wrobel J. Quantitative analysis of
%       contraction patterns in electrical activity signal of pregnant
%       uterus as an alternative to mechanical approach. Physiological
%       Measurement, 2005; 26(5): 753-767, doi:10.1088/0967-3334/26/5/014
%       (RMS of the electrohysterogram as a contraction signal).
%
% Revision History:
%   2026 (v5.1.0): First version, in MATLAB and Python, under development: the
%       cancellation of the maternal ECG is left to the caller; the mains
%       frequency is an input (no notch filter when it is not given); any
%       ratio of the input and output sampling frequencies is accepted (the
%       input rate had to be a multiple of the output rate); the RMS window
%       shrinks at the ends of the record; the RMS series of the channels
%       and the explained variance are returned.
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 4 || isempty(band), band = [15 80]; end
if nargin < 5 || isempty(notch_q), notch_q = 15; end
if nargin < 6 || isempty(wlen_s), wlen_s = 10; end
if nargin < 7 || isempty(fs_out), fs_out = 5; end
if ~isnumeric(x) || ~ismatrix(x) || size(x, 1) < 2
    error('uterine_activity_rms:input', 'x must be a matrix (channels x samples) of at least two channels');
end
x = double(x);
if ~all(isfinite(x(:)))
    error('uterine_activity_rms:nan', 'x must not contain NaN or infinite samples');
end
if ~(isscalar(fs) && isfinite(fs) && fs > 0)
    error('uterine_activity_rms:fs', 'fs must be a positive finite sampling frequency (Hz)');
end
if numel(band) ~= 2 || ~(0 < band(1) && band(1) < band(2) && band(2) < fs/2)
    error('uterine_activity_rms:band', 'band must be [low, high] with 0 < low < high < fs/2 (Hz)');
end
if ~(isscalar(fs_out) && fs_out > 0 && fs_out <= fs)
    error('uterine_activity_rms:fs_out', 'fs_out must be positive and at most fs (Hz)');
end
wlen = floor(wlen_s*fs + 0.5);
if ~(wlen >= 1 && wlen <= size(x, 2))
    error('uterine_activity_rms:wlen_s', 'wlen_s must be at least one sample and at most the record length (s)');
end
if ~isempty(f_mains) && isscalar(f_mains) && isnan(f_mains)
    f_mains = [];
end
if ~isempty(f_mains) && ~(isscalar(f_mains) && f_mains > 0 && f_mains < fs/2)
    error('uterine_activity_rms:f_mains', 'f_mains must be between 0 and fs/2 (Hz)');
end

% Highpass then lowpass: keeps the band of the uterine and abdominal muscle activity
y = x - lp_filter_zero_phase(x, band(1)/fs);
y = lp_filter_zero_phase(y, band(2)/fs);

% Mains interference inside the band would add a constant power to every window
if ~isempty(f_mains) && band(1) < f_mains && f_mains < band(2)
    y = notch_filter_iir(y, fs, f_mains, 'q', notch_q);
end

% Mean power in a centered window, over the available samples only at both ends
power = movmean(y.^2, wlen, 2);

% Output sample k at the input sample nearest to k*fs/fs_out
num_out = floor((size(x, 2) - 1)*fs_out/fs + 1e-9) + 1;
pick = floor((0 : num_out - 1)*fs/fs_out + 0.5) + 1;
rms = sqrt(max(power(:, pick), 0));  % clip rounding errors
time = (pick - 1)/fs;

% Standardize the channels: the contractions are shared, the electrode gains are not
if num_out > 1
    sd = std(rms, 0, 2);
else
    sd = zeros(size(rms, 1), 1);
end
used = sd > 0;
if nnz(used) < 2
    error('uterine_activity_rms:channels', 'at least two channels with a varying activity are required');
end
z = (rms(used, :) - mean(rms(used, :), 2))./sd(used);

% First principal component of the RMS series, the activity common to the channels
[~, s, v] = svd(z, 'econ');
s = diag(s);
ua = v(:, 1)'*s(1);
if ua*mean(z, 1)' < 0  % the sign of a principal component is arbitrary
    ua = -ua;
end
explained = s(1)^2/sum(s.^2);
end
