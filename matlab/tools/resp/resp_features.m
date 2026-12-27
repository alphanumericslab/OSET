function features = resp_features(rsp, fs, spike_threshold, f_resp, f_trend, f_smooth, spike_wlen_s, k_sigma, num_rounds, min_height)
% resp_features - Breath detection and breath-to-breath period of a respiration signal.
%
%   For a respiration signal of a belt, of the airflow, of the thoracic
%   impedance or derived from another signal (see resp_est_ecg). Narrow
%   spikes are replaced by the local median (outlier_filter_median) and the
%   signal is smoothed (lowpass at f_smooth); the slow trend (lowpass at
%   f_trend) is removed; the remaining large excursions (motion artifacts)
%   are softly saturated at k_sigma standard deviations (saturation_tanh).
%   The breaths are the maxima of the result in a sliding window of one
%   expected respiratory period, which is updated from the median breath
%   interval at each round (peak_det_local_search); only the maxima higher
%   than min_height standard deviations above the mean are kept.
%
% Syntax:
%   features = resp_features(rsp, fs, spike_threshold)
%   features = resp_features(rsp, fs, spike_threshold, f_resp, f_trend, f_smooth, spike_wlen_s, k_sigma, num_rounds, min_height)
%
% Inputs:
%   rsp: Respiration signal, a row or column vector (any unit), increasing
%       with inspiration, without NaN (the all-NaN output of resp_est_ecg
%       for an ECG without modulation is an error).
%   fs: Sampling frequency in Hz (any positive real value).
%   spike_threshold: Deviation from the local median above which a sample
%       is replaced, in the unit of rsp.
%   f_resp (optional): Initial respiratory rate in Hz. Default 0.25 (15
%       breaths/min, a resting adult).
%   f_trend (optional): Cut-off frequency of the trend in Hz, below f_resp.
%       Default 0.05.
%   f_smooth (optional): Cut-off frequency of the smoothing in Hz, above
%       f_resp and below fs/2. Default: the smaller of 5 and 0.4 fs (5 from
%       fs = 12.5 Hz on; 4 at the 10 Hz of resp_est_ecg).
%   spike_wlen_s (optional): Window of the median filter in s, about twice
%       the width of the spikes. Default 0.016; the window has an odd
%       number of samples, at least 3.
%   k_sigma (optional): Saturation level in standard deviations of the
%       detrended signal. Default 6.
%   num_rounds (optional): Rounds of the breath detection, 1 to 3. Default
%       2.
%   min_height (optional): Minimum height of a breath, in standard
%       deviations of the detrended signal above its mean. Default 0: the
%       maxima below the mean are rejected. A sinusoidal respiration has
%       its maxima at 1.4; a value such as 0.3 also rejects the ripple of a
%       pause. [] takes the default of any optional input.
%
% Outputs:
%   features: Structure with the fields
%       breath_indexes: sample indexes (1-based) of the breaths (end of
%           inspiration), a row vector;
%       period: breath-to-breath interval in s, one per breath (the
%           interval that ends at the breath; the first repeats the second);
%       rate: 60/period, in breaths/min;
%       refined (spikes replaced), smoothed, detrended (trend removed and
%           saturated): 1 x N row vectors of the length of rsp, in the unit
%           of rsp;
%       normalized: detrended with zero mean and unit variance (1 x N).
%
% Requirements:
%   Signal Processing Toolbox (via lp_filter_zero_phase, outlier_filter_median)
%
% Notes:
%   - Errors (identifier resp_features:<tag>): rsp is not a vector of at
%     least 3 samples (input), has NaN (nan) or is constant (constant), fs
%     (fs), the frequencies (frequencies) or num_rounds (num_rounds) out of
%     range, fewer than two breaths found (breaths).
%
% Example:
%   % 18 breaths/min on a drift
%   fs = 100; t = (0 : 1/fs : 120 - 1/fs);
%   f = resp_features(sin(2*pi*0.3*t) + 0.02*t, fs, 1.0);
%   median(f.rate)   % about 18 breaths/min
%
% Revision History:
%   2024: First release (script that also wrote the features to a file)
%   2026 (v5.1.0): First version in OSET, in MATLAB and Python: the file
%       output is dropped; the spike threshold, the filter frequencies, the
%       saturation level and the number of detection rounds are inputs;
%       only the maxima above a minimum height (default: the mean) are
%       breaths; one period per breath is returned.
%   2026 (v5.1.1): The default f_smooth follows the sampling frequency (it
%       was 5 Hz, an error at the 10 Hz of resp_est_ecg).
%
% Authors:
%   Reza Sameni, 2024-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 4 || isempty(f_resp), f_resp = 0.25; end
if nargin < 5 || isempty(f_trend), f_trend = 0.05; end
if nargin < 6, f_smooth = []; end  % default below, from fs
if nargin < 7 || isempty(spike_wlen_s), spike_wlen_s = 0.016; end
if nargin < 8 || isempty(k_sigma), k_sigma = 6.0; end
if nargin < 9 || isempty(num_rounds), num_rounds = 2; end
if nargin < 10 || isempty(min_height), min_height = 0; end
if ~isnumeric(rsp) || ~isvector(rsp) || numel(rsp) < 3
    error('resp_features:input', 'rsp must be a vector of at least 3 samples');
end
rsp = double(rsp(:)');
if ~all(isfinite(rsp))
    error('resp_features:nan', 'rsp must not contain NaN or infinite samples');
end
if ~(isscalar(fs) && isfinite(fs) && fs > 0)
    error('resp_features:fs', 'fs must be a positive finite sampling frequency (Hz)');
end
if isempty(f_smooth)
    f_smooth = min(5.0, 0.4*fs);  % below the Nyquist frequency at any sampling rate
end
if ~(0 < f_trend && f_trend < f_resp && f_resp < f_smooth && f_smooth < fs/2)
    error('resp_features:frequencies', '0 < f_trend < f_resp < f_smooth < fs/2 is required (Hz)');
end
if ~(isscalar(num_rounds) && any(num_rounds == [1 2 3]))
    error('resp_features:num_rounds', 'num_rounds must be 1, 2 or 3');
end
wlen = max(3, 2*floor(spike_wlen_s*fs/2) + 1);  % odd, at least 3 samples

% Remove the spikes before any linear filter, which would spread them
[refined, smoothed] = outlier_filter_median(rsp, wlen, spike_threshold, f_smooth/fs);

% Baseline drift (posture, belt tension) below the respiratory band
detrended = smoothed - lp_filter_zero_phase(smoothed, f_trend/fs);

% Limit the motion artifacts, which would dominate the variance and the peak search
detrended = saturation_tanh(detrended - mean(detrended), k_sigma, 'ksigma');
sd = std(detrended, 1);
if sd == 0
    error('resp_features:constant', 'rsp is constant');
end
normalized = (detrended - mean(detrended))/sd;

% One maximum per expected respiratory period, with the period updated from the data
[~, breaths] = peak_det_local_search(normalized, f_resp/fs, 1, num_rounds);
breaths = breaths(:)';

% A window always has a maximum, also in a pause: keep the maxima of sufficient height
breaths = breaths(normalized(breaths) > min_height);
if numel(breaths) < 2
    error('resp_features:breaths', 'fewer than two breaths were found; check f_resp and min_height');
end

% Breath-to-breath intervals in seconds, assigned to the later breath of each pair
period = diff(breaths)/fs;
period = [period(1), period];
features = struct('breath_indexes', breaths, 'period', period, 'rate', 60./period, ...
    'refined', refined, 'smoothed', smoothed, 'detrended', detrended, 'normalized', normalized);
end
