function [baseline, bl1, bl2, bl3] = baseline_filter(x_raw, baseline_removal_method, params)
% baseline_filter - Different approaches for baseline wander estimation using OSET functions.
%
%   Front end to the OSET baseline estimators, selected by name. Each method
%   returns a smooth estimate of the slow baseline (baseline wander) of every
%   channel; the corrected signal is x_raw - baseline. The methods are:
%     'BYPASS'          No baseline: all zeros.
%     'LP'              Zero-phase lowpass filter (lp_filter_zero_phase) with
%                       -3 dB cut-off params.fc (Hz) at sampling rate params.fs.
%     'MNMN'            Two cascaded moving averages of lengths wlen1 and wlen2
%                       (baseline_sliding_window_twice with 'mn').
%     'MDMN'            Moving median of length wlen1 (removes the sharp waves,
%                       e.g. QRS complexes) followed by a moving average of
%                       length wlen2 (smooths the median staircase).
%     'MDMDMDMN'        Average of three moving medians of lengths wlen1,
%                       wlen2, wlen3 applied in parallel to x_raw, then a moving
%                       average of length wlen4.
%     'MD->MD->MD->MN'  Three cascaded moving medians of lengths wlen1, wlen2,
%                       wlen3, then a moving average of length wlen4.
%     'TIKHONOV'        Smoothness-prior (Tikhonov-regularized) least-squares
%                       smoother of difference order DiffOrder and weight lambda
%                       (smoothness_prior_filter_tikhonov).
%   The sliding windows are centered and truncated at the borders (see
%   baseline_sliding_window); their lengths are in samples.
%
% Syntax:
%   [baseline, bl1, bl2, bl3] = baseline_filter(x_raw, baseline_removal_method, params)
%
% Inputs:
%   x_raw: Raw input signal (channels x samples; any amplitude unit). A vector in any
%       orientation is one channel, and the outputs have the orientation of
%       the input.
%   baseline_removal_method: Method for baseline removal (one of the names
%       above; any other name is an error).
%   params: Struct of the parameters of the selected method:
%       'LP': fc (cut-off, Hz), fs (sampling frequency, Hz);
%       'MNMN', 'MDMN': wlen1, wlen2 (samples);
%       'MDMDMDMN', 'MD->MD->MD->MN': wlen1, wlen2, wlen3, wlen4 (samples);
%       'TIKHONOV': DiffOrder (difference order), lambda (regularization
%       factor, dimensionless); 'BYPASS': unused.
%
% Outputs:
%   baseline: Estimated baseline wander signal (same size and units as x_raw).
%   bl1, bl2, bl3: Intermediate median stages ('MDMN': bl1 only;
%       'MDMDMDMN', 'MD->MD->MD->MN': all three; units of x_raw); [] for the
%       other methods.
%
% Requirements:
%   Signal Processing Toolbox, optional (via lp_filter_zero_phase): only for method 'LP'
%
% Example:
%   % ECG baseline (fs in Hz): 200 ms moving median, then 600 ms moving average
%   params = struct('wlen1', round(0.2*fs), 'wlen2', round(0.6*fs));
%   bl = baseline_filter(ecg, 'MDMN', params);
%   ecg_corrected = ecg - bl;
%
% Revision History:
%   2021: First release
%   2023: Renamed from deprecated version BaselineEstimator()
%   2026 (v5.1.0): A column vector is one channel with every method and the
%       outputs are columns (the sliding-window methods returned it unchanged).
%
% Authors:
%   Reza Sameni, 2020-2023
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

switch baseline_removal_method
    case 'BYPASS' % Bypass baseline wander (zero baseline).
        baseline = zeros(size(x_raw));
        bl1 = []; bl2 = []; bl3 = [];
    case 'LP' % Low-pass filter.
        baseline = lp_filter_zero_phase(x_raw, params.fc / params.fs);
        bl1 = []; bl2 = []; bl3 = [];
    case 'MNMN' % Two-stage moving average.
        baseline = baseline_sliding_window_twice(x_raw, params.wlen1, params.wlen2, 'mn');
        bl1 = []; bl2 = []; bl3 = [];
    case 'MDMN' % Two-stage moving median plus moving average.
        % The median removes the sharp waves; the moving average smooths its staircase output
        bl1 = baseline_sliding_window(x_raw, params.wlen1, 'md');
        bl2 = []; bl3 = [];
        baseline = baseline_sliding_window(bl1, params.wlen2, 'mn');
    case 'MDMDMDMN' % Three parallel median filters, averaged, followed by a moving average.
        bl1 = baseline_sliding_window(x_raw, params.wlen1, 'md');
        bl2 = baseline_sliding_window(x_raw, params.wlen2, 'md');
        bl3 = baseline_sliding_window(x_raw, params.wlen3, 'md');
        baseline = baseline_sliding_window((bl1 + bl2 + bl3) / 3, params.wlen4, 'mn');
    case 'MD->MD->MD->MN' % Three cascaded median filters followed by a moving average
        bl1 = baseline_sliding_window(x_raw, params.wlen1, 'md');
        bl2 = baseline_sliding_window(bl1, params.wlen2, 'md');
        bl3 = baseline_sliding_window(bl2, params.wlen3, 'md');
        baseline = baseline_sliding_window(bl3, params.wlen4, 'mn');
    case 'TIKHONOV' % Tikhonov regularization.
        baseline = smoothness_prior_filter_tikhonov(x_raw, params.DiffOrder, params.lambda);
        bl1 = []; bl2 = []; bl3 = [];
    otherwise
        error('Unknown baseline removal method');
end
