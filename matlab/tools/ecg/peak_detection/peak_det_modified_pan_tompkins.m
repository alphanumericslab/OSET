function [peaks, peak_indexes, width] = peak_det_modified_pan_tompkins(data, fs, varargin)
% peak_det_modified_pan_tompkins - R-peak detection by a modified Pan-Tompkins energy envelope with a fixed threshold.
%
%   Follows the processing chain of Pan and Tompkins (1985), with
%   moving-average filters whose lengths scale with fs and a simpler,
%   non-adaptive decision stage:
%
%   1. Baseline removal: the output of a zero-phase low-pass filter with a
%      0.05 Hz cut-off is subtracted from the signal.
%   2. Low-pass: two cascaded moving averages of L1 = round(fs/fp2) samples
%      (first spectral zero at fp2), lag-compensated by L1 - 1 samples.
%   3. High-pass: the signal minus its moving average of L2 = round(fs/fp1)
%      samples (the average has its first zero at fp1), which removes the
%      slow P and T waves and keeps the QRS band.
%   4. Derivative, squaring and a moving average of L3 = round(fs*wlen)
%      samples (the QRS width scale) give an energy envelope, shifted by
%      round(L3/2) - 1 samples to compensate the group delay.
%   5. The envelope is tanh-saturated at ksigma standard deviations
%      (saturation_tanh), so that a few artefacts do not dominate its
%      maximum, and thresholded at th times its maximum. Each run of samples
%      above the threshold (an envelope bump) is one candidate beat; its
%      R-peak is the maximum (or minimum) of the input data within the bump.
%   6. With the refractory rules on (default), the beat-to-beat rules of the
%      original detector are applied: a candidate less than lockout_s after
%      the last accepted beat is dropped (refractory period), and one less
%      than t_window_s after it whose maximal slope (absolute derivative of
%      the band-passed signal over its envelope bump) is under half that of
%      the last accepted beat is taken for a T-wave and dropped.
%
%   Unlike the original algorithm, the threshold is fixed for the whole
%   record (no adaptive signal and noise levels, no search-back); see
%   peak_det_pan_tompkins for the published decision rules.
%
% Syntax:
%   [peaks, peak_indexes, width] = peak_det_modified_pan_tompkins(data, fs)
%   [peaks, peak_indexes, width] = peak_det_modified_pan_tompkins(data, fs, wlen, fp1, fp2, th, ksigma, flag, refractory)
%
% Inputs:
%   data: ECG signal, vector (row or column) of length N (any amplitude unit:
%       the thresholds are relative).
%   fs: sampling frequency in Hz.
%   wlen (optional): moving average window of the energy envelope, in
%       seconds. Default (or []): 0.150.
%   fp1 (optional): high-pass corner in Hz (first zero of the subtracted
%       moving average). Default (or []): 10.
%   fp2 (optional): low-pass corner in Hz (first zero of the moving
%       averages). Default (or []): 33.3.
%   th (optional): detection threshold, a fraction (unitless) of the maximum
%       of the saturated envelope. Default (or []): 0.2.
%   ksigma (optional): envelope saturation level, in standard deviations of
%       the envelope. Default (or []): 12.
%   flag (optional): 1 to detect positive peaks, 0 for negative peaks.
%       Default (or []): positive if abs(max(data)) > abs(min(data)),
%       negative otherwise.
%   refractory (optional): beat-to-beat rules of the original Pan-Tompkins
%       detector, on by default ([] or true: the published values
%       [0.200, 0.360]); a pair [lockout_s, t_window_s] sets them (s); false
%       turns them off (every envelope bump above the threshold is a beat,
%       the behaviour before 2026). With the rules on, large T-waves (e.g.
%       200-400 ms after the R-peak) are not detected as beats.
%
% Outputs:
%   peaks: binary impulse train of the detected R-peaks, 1 x N row vector.
%   peak_indexes: sample indexes (1-based) of the R-peaks, column vector.
%   width: rise-to-fall width of each R-peak's envelope bump, in samples,
%       column vector.
%
% Requirements:
%   Signal Processing Toolbox (via lp_filter_zero_phase)
%
% Notes:
%   - A single global threshold assumes a roughly stationary QRS amplitude;
%     on long records with amplitude changes, process segments separately.
%   - The R-peak is searched in the input data (not the filtered signal),
%     so it is the sample of extreme amplitude of the ECG within each bump.
%
% Example:
%   % R-peaks of a single-lead ECG sampled at 360 Hz, default settings
%   [peaks, idx] = peak_det_modified_pan_tompkins(ecg, 360);
%   plot(ecg); hold on; plot(idx, ecg(idx), 'ro');
%
% References:
%   Pan J, Tompkins WJ. A real-time QRS detection algorithm. IEEE Trans
%   Biomed Eng. 1985;32(3):230-236. doi:10.1109/TBME.1985.325532
%
% Revision History:
%   2006: First release
%   2023: Added ksigma saturation feature, removed a bug in baseline
%       wander remover filter and renamed from deprecated version
%       PeakDetection2
%   2026: Refractory period and T-wave rejection of the original Pan-Tompkins
%       detector (refractory), on by default: large T waves were detected as
%       beats (LUDB lead I: false detections 168 -> 78 of 1832 beats, none
%       missed). refractory = false gives the previous results
%
% Authors:
%   Reza Sameni, 2008-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Set default values for optional arguments
if nargin > 2 && ~isempty(varargin{1})
    wlen = varargin{1};
else
    wlen = 0.150; % moving average window length 150ms
end

if nargin > 3 && ~isempty(varargin{2})
    fp1 = varargin{2};
else
    fp1 = 10; % the subtracted moving average has its first zero at 10 Hz
end

if nargin > 4 && ~isempty(varargin{3})
    fp2 = varargin{3};
else
    fp2 = 33.3; % first zero of the LP moving averages at 33.3 Hz
end

if nargin > 5 && ~isempty(varargin{4})
    th = varargin{4};
else
    th = 0.2;
end

if nargin > 6 && ~isempty(varargin{5})
    ksigma = varargin{5};
else
    ksigma = 12;
end

if nargin > 7 && ~isempty(varargin{6})
    flag = varargin{6};
else
    flag = abs(max(data)) > abs(min(data));
end

if nargin > 8 && ~isempty(varargin{7})
    rules = refractory_rules(varargin{7});
else
    rules = refractory_rules(true); % the default: the rules of the original detector
end

N = length(data);
data = data(:)';

L1 = round(fs / fp2); 
L2 = round(fs / fp1); 

% Baseline removal: subtract the zero-phase 0.05 Hz low-pass component
x0 = data - lp_filter_zero_phase(data, 0.05 / fs);

% LP filter: two cascaded recursive moving averages of L1 samples
x = filter([1, zeros(1, L1 - 1), -1], [L1, -L1], x0);
x = filter([1, zeros(1, L1 - 1), -1], [L1, -L1], x);
x = [x(L1:end), zeros(1, L1 - 1) + x(end)]; % Lag compensation

% HP filter: y = x minus its moving average of L2 samples (recursive form)
y = filter([L2 - 1, -L2, zeros(1, L2 - 2), 1], [L2, -L2], x);

% Differentiation
z = diff([y(1) y]);

% Squaring
w = z .^ 2;

% Moving average of the squared derivative: the energy envelope
L3 = round(fs * wlen);
v = filter([1, zeros(1, L3 - 1), -1], [L3, -L3], w);
v = [v(round(L3 / 2):end), zeros(1, round(L3 / 2) - 1) + v(end)]; % Group-delay lag compensation

v_sat = saturation_tanh(v, ksigma); % Saturate peaks

p = v_sat > (th * max(v_sat)); % Potential peaks

% Edge detection: each run of above-threshold samples is one candidate beat
rising = find(diff([0, p]) == 1);      % Rising edges
falling = find(diff([p, 0]) == -1);    % Falling edges

% Pair the edges (p is padded with zeros, so they normally pair already)
if length(rising) == length(falling) - 1
    rising = [1, rising];
elseif length(rising) == length(falling) + 1
    falling = [falling, N];
end

% R-peak of each candidate: extremum of the input data within its bump
peak_indexes = zeros(length(rising), 1);
width = zeros(length(rising), 1);

if flag
    for i = 1:length(rising)
        [~, mx] = max(data(rising(i) : falling(i)));
        peak_indexes(i) = mx - 1 + rising(i);
        width(i) = falling(i) - rising(i);
    end
else
    for i = 1:length(rising)
        [~, mn] = min(data(rising(i) : falling(i)));
        peak_indexes(i) = mn - 1 + rising(i);
        width(i) = falling(i) - rising(i);
    end
end

% Beat-to-beat rules of Pan and Tompkins (1985): refractory period and
% T-wave rejection by the maximal slope of the band-passed signal
if ~isempty(rules) && ~isempty(peak_indexes)
    lockout = rules(1) * fs; % samples
    t_window = rules(2) * fs; % samples
    slope = zeros(length(rising), 1);
    for i = 1:length(rising)
        slope(i) = max(abs(z(rising(i) : falling(i))));
    end
    keep = 1;
    for i = 2:length(peak_indexes)
        dt = peak_indexes(i) - peak_indexes(keep(end));
        if dt < lockout
            continue % refractory period after the last beat
        end
        if dt < t_window && slope(i) < 0.5 * slope(keep(end))
            continue % T wave: slower than the beat before it (Pan and Tompkins 1985)
        end
        keep(end + 1) = i; %#ok<AGROW>
    end
    peak_indexes = peak_indexes(keep);
    width = width(keep);
end

peaks = zeros(1, N);
peaks(peak_indexes) = 1;
end

function rules = refractory_rules(refractory)
% refractory_rules - [lockout_s, t_window_s] of the refractory option.
%   true gives the published values [0.200, 0.360] s, false gives [] (rules
%   off); a numeric pair of finite non-negative values is used as given, and
%   anything else is an error.
if islogical(refractory) && isscalar(refractory)
    if refractory
        rules = [0.200, 0.360]; % s: Pan and Tompkins 1985
    else
        rules = [];
    end
    return
end
if ~isnumeric(refractory) || numel(refractory) ~= 2 || any(~isfinite(refractory)) || any(refractory < 0)
    error('peak_det_modified_pan_tompkins:refractory', ...
        'refractory must be [], false, true or [lockout_s, t_window_s] with finite values >= 0');
end
rules = double(refractory(:)');
end
