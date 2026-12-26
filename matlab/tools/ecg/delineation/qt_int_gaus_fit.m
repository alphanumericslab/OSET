function qt_int = qt_int_gaus_fit(ecg, fs, soi_method, varargin)
% qt_int_gaus_fit - QT interval of every beat by fitting Gaussian kernels to the Q and T waves, with
%   fixed, RR-based or knot-based segments of interest.
%
%   The ECG of each beat is modeled, on a short segment around the Q wave
%   and on one around the T wave, by one Gaussian kernel each,
%   a exp(-(t - c)^2 / (2 b^2)), fitted by qt_params_gaus_fit_cl (nonlinear
%   least squares, i.e. maximum likelihood under white Gaussian noise, with
%   an automatic initialization and the analytic gradient) after referring
%   the Q segment to the isoelectric level before it and the T segment to
%   the ST level. The wave boundaries are read from the fitted kernels:
%   Q onset = c_Q - betaQ b_Q and T offset = c_T + betaT b_T; the QT interval
%   is their difference. With the default beta = 3 the boundary is where the
%   Gaussian has fallen to exp(-4.5), about 1.1% of its peak.
%
%   The segments of interest (the Q and T segments of each beat) are chosen
%   by soi_method:
%
%   'fixed': the same windows for every beat, relative to its R peak:
%       Q: [-80, -20] ms, T: [100, 500] ms. They suit adult resting heart
%       rates; at fast rates the T window (up to 500 ms after the R peak)
%       may reach the next P wave.
%
%   'rr': per-beat windows set from the RR intervals around each beat
%       (ecg_waves_soi_rr), so they follow the heart rate:
%       Q: [R - 0.1 RR, R - 0.025 RR], T: [R + 0.15 RR, R + 0.6 RR], the
%       preceding RR setting the Q segment and the following RR the T
%       segment.
%
%   'knots': per-beat windows around the knots of the ECG (ecg_waves_soi_k):
%       the Q segment runs from the Q onset (the Q peak, a knot of
%       [R - 0.4 RR, R], minus 0.05 RR) to the Q offset, and the T segment
%       from T peak - 0.2 RR to T peak + 0.25 RR (the T peak a knot of
%       [R + 0.1 RR, R + 0.6 RR]).
%
% Syntax:
%   qt_int = qt_int_gaus_fit(ecg, fs, soi_method)
%   qt_int = qt_int_gaus_fit(ecg, fs, soi_method, rpeaks)
%   qt_int = qt_int_gaus_fit(ecg, fs, soi_method, rpeaks, betaQ, betaT)
%
% Inputs:
%   ecg: Single-channel ECG (vector, any orientation; any amplitude unit).
%   fs: Sampling frequency (Hz).
%   soi_method: Segments of interest of the Q and T kernels: 'fixed', 'rr'
%       or 'knots' (see above). Required.
%   rpeaks (optional): R-peak sample indexes (1-based), or a binary vector of the ECG
%       length with ones at the R-peaks, or a scalar: the average heart rate
%       (Hz) of the internal R-peak detector (peak_det_amp_threshold).
%       Default: R-peaks detected with a heart rate of 70/60 Hz.
%   betaQ, betaT (optional): Wave boundary factors of the Q and T waves (wave
%       onset/offset = kernel center -/+ beta * kernel width; dimensionless).
%       Default: 3.
%
%   Any of rpeaks, betaQ and betaT can be empty ([]) to use its default.
%
% Outputs:
%   qt_int: QT interval of every beat (s), 1 x N (NaN for the beats whose
%       segments fall outside the record).
%
% Requirements:
%   Optimization Toolbox (via gaus_fit)
%
% Notes:
%   The Gaussian fits are unbounded (automatic initialization of
%   qt_params_gaus_fit_cl; kept as in the original):
%   a fitted width can be negative (about one beat-lead in three on QTDB and
%   LUDB), which swaps the onset and offset of that wave and shortens the
%   QT, and the QTs are not range-checked: they can be negative or longer
%   than 0.7 s. Callers should screen them (e.g. keep 0.2 to 0.6 s, as
%   qt_estimator_sum_of_gaussians does with shortest_qt and widest_qt).
%   MATLAB and Python can converge to different solutions of an unbounded
%   fit. See the notes of qt_params_gaus_fit_cl.
%
%   An unknown soi_method raises the error qt_int_gaus_fit:soi_method.
%
% Example:
%   % Per-beat QT (s) of lead II of a 12-lead ECG sampled at 500 Hz, R peaks
%   % detected internally, RR-based segments, and the median QT in ms
%   qt = qt_int_gaus_fit(ecg(2, :), 500, 'rr');
%   qt_median_ms = 1000 * median(qt, 'omitnan');
%
% References:
%   Fattahi, Davood, and Reza Sameni. "Cramér-Rao Lower Bounds of
%   Model-Based Electrocardiogram Parameter Estimation." IEEE Transactions
%   on Signal Processing 70 (2022): 3181-3192, doi:10.1109/TSP.2022.3182113.
%
% Revision History:
%   2021: First release (qtIntGausFit_v1, qtIntGausFit_v2, qtIntGausFit_v3)
%   2026: Renamed qt_int_gaus_fit_v1/v2/v3 (snake_case). Row or column ECG
%       accepted; a scalar rpeaks (heart rate) is passed to the R-peak
%       detector (v2 and v3 used it as an R-peak index).
%   2026: Help: the unbounded automatic Gaussian fits are documented
%       (negative widths swap the wave boundaries; the QTs are not
%       range-checked); kept unbounded
%   2026: Merges the former qt_int_gaus_fit_v1, qt_int_gaus_fit_v2 and
%       qt_int_gaus_fit_v3, which differed only in the segments of interest,
%       into one function with the required soi_method 'fixed' (v1), 'rr'
%       (v2) or 'knots' (v3); same outputs. qtIntGausFit_v1/v2/v3 remain as
%       deprecated wrappers.
%   2026 (v5.1.0): with 'rr' and 'knots', a single detected R-peak gives one QT
%       (it was read as a heart rate and the detector was run again) and no
%       detected R-peak gives an empty output
%
% Authors:
%   Davood Fattahi, 2021
%   Reza Sameni, 2026: update and Python port
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 3 || ~((ischar(soi_method) && isrow(soi_method)) || (isstring(soi_method) && isscalar(soi_method))) ...
        || ~any(strcmp(soi_method, {'fixed', 'rr', 'knots'}))
    error('qt_int_gaus_fit:soi_method', 'soi_method must be ''fixed'', ''rr'' or ''knots''');
end
soi_method = char(soi_method);
% Optional inputs; an empty one keeps its default (betaQ, betaT: 3, set in qt_params_gaus_fit_cl).
rpeaks = [];
beta = struct('q', [], 't', []);
if nargin >= 4
    rpeaks = varargin{1};
end
if nargin >= 5
    beta.q = varargin{2};
end
if nargin >= 6
    beta.t = varargin{3};
end
% One channel as a row vector (channels x samples), as the fitting engine expects
ecg = ecg(:)';
if strcmp(soi_method, 'fixed')
    % Segments of interest (s, relative to the R peak) of the Q and T kernels; the R peaks
    % (given, binary or detected) are handled by qt_params_gaus_fit_cl
    soi.q = [-.080, -.020];
    soi.t = [.1, .5];
else
    % R peaks: detected when not given, the scalar form being the expected heart rate (Hz) of the detector.
    if isempty(rpeaks) || isscalar(rpeaks)
        hr = 70/60;
        if isscalar(rpeaks), hr = rpeaks; end
        [~, rpeaks] = peak_det_amp_threshold(ecg, hr/fs, .6, 2, 'MEDIAN');
    end
    % A binary mask of the ECG's length becomes sample indexes.
    if length(rpeaks) == length(ecg)
        rpeaks = find(rpeaks);
    end
    % Per-beat segments of interest of the Q and T waves (columns 1 and 3: start and end samples,
    % relative to the R peak), converted to seconds.
    if strcmp(soi_method, 'rr')
        [~, Q, ~, ~, T] = ecg_waves_soi_rr(ecg, rpeaks, true);
    else
        [~, Q, ~, ~, T] = ecg_waves_soi_k(ecg, rpeaks, true);
    end
    soi.q = Q(:, [1, 3]) / fs;
    soi.t = T(:, [1, 3]) / fs;
end
% One Gaussian per wave and beat (analytic gradient); the QT interval is the fifth output.
options = struct('SpecifyObjectiveGradient', true);
if strcmp(soi_method, 'fixed')
    [~, ~, ~, ~, qt_int] = qt_params_gaus_fit_cl(ecg, fs, rpeaks, [], soi, [], [], beta, options);
else
    % 'rr' and 'knots': the R-peaks are indexes here whatever their number (one R-peak is not a heart rate).
    [~, ~, ~, ~, qt_int] = qt_params_gaus_fit_engine(true, ecg, fs, {rpeaks, [], soi, [], [], beta, options}, true);
end
end
