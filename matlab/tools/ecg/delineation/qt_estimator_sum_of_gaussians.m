function fiducials = qt_estimator_sum_of_gaussians(ecg, fs, varargin)
% qt_estimator_sum_of_gaussians - Estimates Q-T interval and related parameters using ECG data.
%
%   QT intervals and Q/T wave boundaries of every beat of a multichannel
%   ECG, from Gaussian models of the Q and T segments (Fattahi and Sameni
%   2022). Each channel is processed on its own:
%     1. Baseline removal: a median filter of w1 seconds followed by a
%        moving average of w2 seconds estimates the baseline wander, which
%        is subtracted.
%     2. R-peaks: peak_det_amp_threshold at the expected heart rate f_hr.
%     3. Maximum likelihood (ML): one Gaussian kernel per segment is fitted
%        by least squares to the level-corrected Q and T segments of every
%        beat (qt_params_gaus_fit_cl); the wave boundaries are the kernel
%        center -/+ beta widths and QT = T offset - Q onset.
%     4. Bayesian (BYS, optional): the ML parameters over the beats give a
%        Gaussian prior (mean and covariance), and the noise variance is
%        var(ecg) / 10^(snr/10); every beat is refitted by maximum a
%        posteriori estimation on the same segments of interest (soi
%        returned by the ML step).
%     5. Outliers: QT estimates outside [shortest_qt, widest_qt], Q
%        boundaries earlier than earliest_q_onset before the R-peak and T
%        boundaries later than latest_t_offset after it are set to NaN.
%   The unbounded fits of noisy or atypical beats (biphasic or flat T
%   waves) are ill-posed; step 5 removes the estimates they produce out of
%   the physiological range.
%
% Syntax:
%   fiducials = qt_estimator_sum_of_gaussians(ecg, fs)
%   fiducials = qt_estimator_sum_of_gaussians(ecg, fs, params)
%
% Inputs:
%   ecg: Matrix of multichannel ECG data, where each row corresponds to a channel (any
%       amplitude unit; the fit and the thresholds do not depend on it).
%   fs: Sampling frequency of the ECG data (Hz).
%   params (optional): A structure containing parameter settings:
%       w1: Window length (s) of the median filter of the baseline removal. Default: 0.75
%       w2: Window length (s) of the moving average that follows it. Default: 0.9
%       f_hr: Expected heart rate (Hz) of the R-peak detector. Default: 1.2
%       amp_th: Amplitude threshold of the R-peak detector (unitless: fraction of
%           the median peak amplitude, th of peak_det_amp_threshold). Default: 0.6
%       polarity_detection_mode: Polarity detection mode of the R-peak detector
%           (peak_det_amp_threshold). Default: 2
%       initial_q: Q-wave segment of interest of the ML fit (s, relative to
%           the R-peak). Default: [-0.080; -0.020]
%       initial_t: T-wave segment of interest of the ML fit (s, relative to
%           the R-peak). Default: [0.1; 0.5]
%       BayesianEstimation: perform Bayesian estimation or not (true/false).
%           Saves processing load if only ML estimation is required.
%           Default: true
%       snr: Signal-to-noise ratio (dB) of the Bayesian noise variance. Default: 100
%       beta: Constant coefficient multiplied by the Q/T wave widths for
%           Q-T wave width determination. Default: 3. Can be a scalar such as
%           beta = 3 or a construct with beta.q = 2.1 and beta.t = 2.8
%       widest_qt: widest QT-interval. QT estimates beyond this threshold
%           are set to nan. Default: .6 seconds
%       shortest_qt: shortest QT-interval. QT estimates below this threshold
%           (including negative ones) are set to nan. Default: 0.2 seconds,
%           about the QT at 200 bpm of a heart at the short-QT-syndrome
%           threshold (QTc 330 ms, Gollob et al. 2011): 0.22 s by the
%           Framingham formula QT = QTc - 0.154 (1 - RR) (Sagie et al. 1992).
%       earliest_q_onset: earliest Q-wave onset (s before the R-peak, positive).
%           Q-wave onsets and offsets are both set to nan, if the Q onset
%           or offsets are estimated to be earlier. Default: 0.15 seconds
%       latest_t_offset: latest T-wave offset (s after the R-peak).
%           T-wave onsets and offsets are both set to nan, if the T onset
%           or offsets are estimated to be later. Default: 0.4 seconds
%       plot_results: Whether to plot results. Default: false
%       legacy: true reproduces the behavior before 2026: no lower QT limit
%           (shortest_qt is ignored). Default: false
%
% Outputs:
%   fiducials: A structure containing various fiducial points and intervals
%       estimated using both ML and Bayesian approaches. The fiducials
%       structure contains the following fields, cell arrays over the
%       channels of vectors over the detected R-peaks; the boundaries are in
%       seconds relative to each R-peak, NaN for removed outliers:
%       - R_peaks: Detected R peak positions for each channel (sample indexes, 1-based).
%       - QT_ML: QT intervals (s) estimated using the Maximum Likelihood approach for each channel.
%       - Q_onsets_ML: Q wave onset positions estimated using the Maximum Likelihood approach for each channel.
%       - Q_offsets_ML: Q wave offset positions estimated using the Maximum Likelihood approach for each channel.
%       - T_onsets_ML: T wave onset positions estimated using the Maximum Likelihood approach for each channel.
%       - T_offsets_ML: T wave offset positions estimated using the Maximum Likelihood approach for each channel.
%       - QT_BYS: QT intervals (s) estimated using the Bayesian approach for each channel.
%       - Q_onsets_BYS: Q wave onset positions estimated using the Bayesian approach for each channel.
%       - Q_offsets_BYS: Q wave offset positions estimated using the Bayesian approach for each channel.
%       - T_onsets_BYS: T wave onset positions estimated using the Bayesian approach for each channel.
%       - T_offsets_BYS: T wave offset positions estimated using the Bayesian approach for each channel.
%
% Requirements:
%   Optimization Toolbox (via gaus_fit)
%
% Notes:
%   The fits of steps 3 and 4 are unbounded (automatic initialization of
%   qt_params_gaus_fit_cl; kept as in the original):
%   a fitted width can be negative (about one beat-lead in three on QTDB and
%   LUDB), which swaps the onset and offset of that wave and shortens the
%   QT. Step 5 removes the QTs outside [shortest_qt, widest_qt] but not the
%   swapped boundaries. MATLAB and Python can converge to different
%   solutions of an unbounded fit. See the notes of qt_params_gaus_fit_cl.
%
% Example:
%   % QT intervals (ML) of a 12-lead ECG (leads x samples, fs in Hz)
%   fid = qt_estimator_sum_of_gaussians(ecg, fs, struct('BayesianEstimation', false));
%   qt_ms_lead2 = 1000 * fid.QT_ML{2};
%
% References:
%   Fattahi, Davood, and Reza Sameni. "Cramér-Rao Lower Bounds of
%   Model-Based Electrocardiogram Parameter Estimation." IEEE Transactions on
%   Signal Processing 70 (2022): 3181-3192. doi:10.1109/TSP.2022.3182113
%
%   Gollob, Michael H., Calum J. Redpath, and Jason D. Roberts. "The short
%   QT syndrome: proposed diagnostic criteria." Journal of the American
%   College of Cardiology 57.7 (2011): 802-812, doi:10.1016/j.jacc.2010.09.048.
%
%   Sagie, Alexander, et al. "An improved method for adjusting the QT
%   interval for heart rate (the Framingham Heart Study)." The American
%   Journal of Cardiology 70.7 (1992): 797-801, doi:10.1016/0002-9149(92)90562-D.
%
% Revision History:
%   2023: First release
%   2026: Outliers are cleaned in every channel (only channel 1 was);
%       widest_qt is also applied to QT_BYS (only QT_ML was cleaned);
%       plot_results fixed (it tested a graphics handle that could be
%       undefined); the unused ecgWavesSoI_RR/ecgWavesSoI_k segment
%       estimates removed (no change in the outputs)
%   2026: New parameter shortest_qt (0.2 s): shorter QT estimates, including
%       negative ones, are set to nan (there was no lower limit). New
%       parameter legacy (default false) keeps the previous behavior.
%   2026: Help: the unbounded automatic Gaussian fits are documented
%       (negative widths swap the wave boundaries, which step 5 does not
%       remove); kept unbounded
%   2026 (v5.1.0): a channel with one detected R-peak gives one value per
%       output (the R-peak was read as a heart rate and the detector was run
%       again); a channel without R-peaks gives empty outputs without a
%       second detection; with fewer than two beats with an ML fit there is
%       no prior, and the Bayesian outputs are NaN (it stopped with an error)
%
% Authors:
%   Davood Fattahi and Reza Sameni, 2023
%   Reza Sameni, 2026: update
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Handle optional input arguments
if nargin > 2 && ~isempty(varargin{1})
    params = varargin{1};
else
    params = struct;
end

% Default parameter values
if isfield(params, 'w1')
    w1 = params.w1;
else
    w1 = 0.75; % window length (s) of the median filter of the baseline removal
end

if isfield(params, 'w2')
    w2 = params.w2;
else
    w2 = 0.9; % window length (s) of the moving average that follows the median filter
end

if isfield(params, 'f_hr')
    f_hr = params.f_hr;
else
    f_hr = 1.2;
end

if isfield(params, 'amp_th')
    amp_th = params.amp_th;
else
    amp_th = 0.6;
end

if isfield(params, 'polarity_detection_mode')
    polarity_detection_mode = params.polarity_detection_mode;
else
    polarity_detection_mode = 2;
end

if isfield(params, 'initial_q')
    soi_initial.q = params.initial_q;
else
    soi_initial.q = [-0.080; -0.020];
end

if isfield(params, 'initial_t')
    soi_initial.t = params.initial_t;
else
    soi_initial.t = [0.1; 0.5];
end

if isfield(params, 'BayesianEstimation')
    BayesianEstimation = params.BayesianEstimation;
else
    BayesianEstimation = true;
end

if isfield(params, 'snr')
    snr = params.snr;
else
    snr = 100;
end

if isfield(params, 'beta')
    beta = params.beta;
else
    beta = 3;
end

if ~isstruct(beta)
    Beta = beta;
    beta = struct;
    beta.q = Beta;
    beta.t = Beta;
end

if isfield(params, 'plot_results')
    plot_results = params.plot_results;
else
    plot_results = false;
end

if isfield(params, 'widest_qt')
    widest_qt = params.widest_qt;
else
    widest_qt = .6;
end

if isfield(params, 'shortest_qt')
    shortest_qt = params.shortest_qt;
else
    shortest_qt = 0.2; % s, see the help (Gollob et al. 2011; Sagie et al. 1992)
end

if isfield(params, 'legacy')
    legacy = params.legacy;
else
    legacy = false;
end
if legacy
    shortest_qt = -inf; % before 2026: no lower QT limit
end

if isfield(params, 'earliest_q_onset')
    earliest_q_onset = params.earliest_q_onset;
else
    earliest_q_onset = .150;
end

if isfield(params, 'latest_t_offset')
    latest_t_offset = params.latest_t_offset;
else
    latest_t_offset = .400;
end


% Number of channels
num_ch = size(ecg, 1);

% Signal length
len = size(ecg, 2);

% Initialize fiducials structure
fiducials.R_peaks = cell(1, num_ch);
fiducials.QT_ML = cell(1, num_ch);
fiducials.Q_onsets_ML = cell(1, num_ch);
fiducials.Q_offsets_ML = cell(1, num_ch);
fiducials.T_onsets_ML = cell(1, num_ch);
fiducials.T_offsets_ML = cell(1, num_ch);
if BayesianEstimation
    fiducials.QT_BYS = cell(1, num_ch);
    fiducials.Q_onsets_BYS = cell(1, num_ch);
    fiducials.Q_offsets_BYS = cell(1, num_ch);
    fiducials.T_onsets_BYS = cell(1, num_ch);
    fiducials.T_offsets_BYS = cell(1, num_ch);
end

% Baseline removal: a median filter of w1 s, then a moving average of w2 s, subtracted
ecg = ecg - baseline_sliding_window(baseline_sliding_window(ecg, round(w1 * fs), 'md'), round(w2 * fs), 'mn');

for ch = 1 : num_ch
    % Peak detection using amplitude threshold
    [~, r_peak_indexes] = peak_det_amp_threshold(ecg(ch, :), f_hr / fs, amp_th, polarity_detection_mode, 'MEDIAN');
    fiducials.R_peaks{ch} = r_peak_indexes;

    % Extract Q and T wave segments of interest
    % Initial parameters and bounds
    p0 = [];
    lb = [];
    ub = [];

    % Optimization settings
    options = struct('SpecifyObjectiveGradient', true);

    % ML approach
    % (the level-corrected fits of qt_params_gaus_fit_cl, on the R-peaks detected here whatever their number)
    [mlGaussParams, ~, soi_ML, waveParams_ML, qtInt_ML] = qt_params_gaus_fit_engine(true, ecg(ch, :), fs, ...
        {r_peak_indexes, p0, soi_initial, lb, ub, beta, options}, true);

    % Store ML results in the fiducials structure
    fiducials.QT_ML{ch} = qtInt_ML;
    fiducials.Q_onsets_ML{ch} = mlGaussParams.q(3, :) - beta.q * mlGaussParams.q(2, :);
    fiducials.Q_offsets_ML{ch} = mlGaussParams.q(3, :) + beta.q * mlGaussParams.q(2, :);
    fiducials.T_onsets_ML{ch} = mlGaussParams.t(3, :) - beta.t * mlGaussParams.t(2, :);
    fiducials.T_offsets_ML{ch} = mlGaussParams.t(3, :) + beta.t * mlGaussParams.t(2, :);

    % Bayesian approach: Gaussian prior of the kernel parameters from the ML fits over the beats (the beats
    % whose fit failed are left out), noise variance from the presumed SNR
    varNoise = var(ecg(ch, :)) / 10.^(snr/10); % calculate noise variance from presumed or estimated SNR

    PrMu.q = mean(mlGaussParams.q(:, :), 2, "omitnan");
    PrCov.q = cov(mlGaussParams.q(:, :)', "omitrows");

    PrMu.t = mean(mlGaussParams.t(:, :), 2, "omitnan");
    PrCov.t = cov(mlGaussParams.t(:, :)', "omitrows");

    if BayesianEstimation
        if min(sum(~any(isnan(mlGaussParams.q(:, :)), 1)), sum(~any(isnan(mlGaussParams.t(:, :)), 1))) < 2
            % Fewer than two beats with an ML fit: the prior covariance is not defined, so there is no Bayesian fit.
            bysGaussParams = struct('q', nan(size(mlGaussParams.q)), 't', nan(size(mlGaussParams.t)));
            soi_BYS = soi_ML;
            waveParams_BYS = struct('q', nan(size(waveParams_ML.q)), 't', nan(size(waveParams_ML.t)));
            qtInt_BYS = nan(size(qtInt_ML));
        else
            [bysGaussParams, ~, soi_BYS, waveParams_BYS, qtInt_BYS] = qt_params_gaus_fit_engine(true, ecg(ch, :), fs, ...
                {r_peak_indexes, p0, soi_ML, lb, ub, beta, PrMu, PrCov, varNoise}, true);
        end

        % Store Bayesian results in the fiducials structure
        fiducials.QT_BYS{ch} = qtInt_BYS;
        fiducials.Q_onsets_BYS{ch} = bysGaussParams.q(3, :) - beta.q * bysGaussParams.q(2, :);
        fiducials.Q_offsets_BYS{ch} = bysGaussParams.q(3, :) + beta.q * bysGaussParams.q(2, :);
        fiducials.T_onsets_BYS{ch} = bysGaussParams.t(3, :) - beta.t * bysGaussParams.t(2, :);
        fiducials.T_offsets_BYS{ch} = bysGaussParams.t(3, :) + beta.t * bysGaussParams.t(2, :);
    end

    if plot_results
        time = (1 : size(ecg, 2))/fs; % time stamp

        % Plot the evaluated gaussians on the signal
        figure; p1 = plot(time, ecg(ch, :)); % plot the channel
        hold on

        p4 = [];
        for j = 1 : length(r_peak_indexes)
            tq = soi_ML.q(j, 1) : 1/fs : soi_ML.q(j, 2);
            tt = soi_ML.t(j, 1) : 1/fs : soi_ML.t(j, 2);
            p2 = plot(tq + r_peak_indexes(j)/fs, gaus_val(tq, mlGaussParams.q(:, j)), 'r-');
            p3 = plot(tt + r_peak_indexes(j)/fs, gaus_val(tt, mlGaussParams.t(:, j)), 'r-');
            q_onset_index = round(fs * waveParams_ML.q(1, j) + r_peak_indexes(j));
            t_offset_index = round(fs * waveParams_ML.t(2, j) + r_peak_indexes(j));
            if q_onset_index > 0 && q_onset_index <= len && t_offset_index > 0 && t_offset_index <= len
                p4 = plot(time([q_onset_index, t_offset_index]), ecg(ch, [q_onset_index, t_offset_index]), 'c*');
            end
        end
        if ~isempty(p4)
            legend([p1, p2, p3, p4], 'ecg', 'Q-segment model', 'T-segment model', 'q/t onset/offset')
        else
            legend([p1, p2, p3], 'ecg', 'Q-segment model', 'T-segment model')
        end
        title 'ML framework'

        if BayesianEstimation
            % Plot the evaluated gaussians on the signal
            figure; p1 = plot(time, ecg(ch, :)); % plot the channel
            hold on

            p4 = [];
            for j = 1 : length(r_peak_indexes)
                tq = soi_BYS.q(j, 1) : 1 / fs : soi_BYS.q(j, 2);
                tt = soi_BYS.t(j, 1) : 1 / fs : soi_BYS.t(j, 2);
                p2 = plot(tq + r_peak_indexes(j) / fs, gaus_val(tq, bysGaussParams.q(:, j)), 'r-');
                p3 = plot(tt + r_peak_indexes(j) / fs, gaus_val(tt, bysGaussParams.t(:, j)), 'r-');
                q_onset_index = round(fs * waveParams_BYS.q(1, j) + r_peak_indexes(j));
                t_offset_index = round(fs * waveParams_BYS.t(2, j) + r_peak_indexes(j));
                if q_onset_index > 0 && q_onset_index <= len && t_offset_index > 0 && t_offset_index <= len
                    p4 = plot(time([q_onset_index, t_offset_index]), ecg(ch, [q_onset_index, t_offset_index]), 'c*');
                end
            end
            if ~isempty(p4)
                legend([p1, p2, p3, p4], 'ecg', 'Q-segment model', 'T-segment model', 'q/t onset/offset')
            else
                legend([p1, p2, p3], 'ecg', 'Q-segment model', 'T-segment model')
            end
            title 'BYS framework'
        end
    end
end

fiducials = clean_estimates(fiducials, widest_qt, shortest_qt, earliest_q_onset, latest_t_offset); % replace outliers with nans
end

function fiducials = clean_estimates(fiducials, widest_qt, shortest_qt, earliest_q_onset, latest_t_offset)
% Replace the estimates outside their physiological range with NaN, in every channel: QT outside
% [shortest_qt, widest_qt]; both Q boundaries when either is earlier than earliest_q_onset before the R-peak;
% both T boundaries when either is later than latest_t_offset after it.
for ch = 1 : numel(fiducials.R_peaks)
    % Clean the QT interval
    if isfield(fiducials, 'QT_ML')
        for k = 1 : length(fiducials.QT_ML{ch})
            if fiducials.QT_ML{ch}(k) > widest_qt || fiducials.QT_ML{ch}(k) < shortest_qt
                fiducials.QT_ML{ch}(k) = nan;
            end
        end
    end

    if isfield(fiducials, 'QT_BYS')
        for k = 1 : length(fiducials.QT_BYS{ch})
            if fiducials.QT_BYS{ch}(k) > widest_qt || fiducials.QT_BYS{ch}(k) < shortest_qt
                fiducials.QT_BYS{ch}(k) = nan;
            end
        end
    end

    % Clean the Q onsets/offsets (ML approach)
    if isfield(fiducials, 'Q_onsets_ML') && isfield(fiducials, 'Q_offsets_ML')
        for k = 1 : length(fiducials.Q_onsets_ML{ch})
            if fiducials.Q_onsets_ML{ch}(k) < -earliest_q_onset || fiducials.Q_offsets_ML{ch}(k) < -earliest_q_onset
                fiducials.Q_onsets_ML{ch}(k) = nan;
                fiducials.Q_offsets_ML{ch}(k) = nan;
            end
        end
    end

    % Clean the T offsets/offsets (ML approach)
    if isfield(fiducials, 'T_onsets_ML') && isfield(fiducials, 'T_offsets_ML')
        for k = 1 : length(fiducials.T_offsets_ML{ch})
            if fiducials.T_onsets_ML{ch}(k) > latest_t_offset || fiducials.T_offsets_ML{ch}(k) > latest_t_offset
                fiducials.T_onsets_ML{ch}(k) = nan;
                fiducials.T_offsets_ML{ch}(k) = nan;
            end
        end
    end

    % Clean the Q onsets/offsets (Bayesian approach)
    if isfield(fiducials, 'Q_onsets_BYS') && isfield(fiducials, 'Q_offsets_BYS')
        for k = 1 : length(fiducials.Q_onsets_BYS{ch})
            if fiducials.Q_onsets_BYS{ch}(k) < -earliest_q_onset || fiducials.Q_offsets_BYS{ch}(k) < -earliest_q_onset
                fiducials.Q_onsets_BYS{ch}(k) = nan;
                fiducials.Q_offsets_BYS{ch}(k) = nan;
            end
        end
    end

    % Clean the T offsets/offsets (Bayesian approach)
    if isfield(fiducials, 'T_onsets_BYS') && isfield(fiducials, 'T_offsets_BYS')
        for k = 1 : length(fiducials.T_offsets_BYS{ch})
            if fiducials.T_onsets_BYS{ch}(k) > latest_t_offset || fiducials.T_offsets_BYS{ch}(k) > latest_t_offset
                fiducials.T_onsets_BYS{ch}(k) = nan;
                fiducials.T_offsets_BYS{ch}(k) = nan;
            end
        end
    end
end
end
