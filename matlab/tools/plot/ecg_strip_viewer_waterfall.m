function [x_denoised, baseline_reference, x_mains_cancelled, results] = ecg_strip_viewer_waterfall(x_raw, fs, f_mains, varargin)
% ecg_strip_viewer_waterfall - ECG preprocessing chain with a one-page overview: leads and baselines, best lead, heart rate, average beat and beat waterfall.
%
%   Runs a configurable preprocessing chain on a single or multilead ECG
%   and summarizes the result in one figure. The chain is:
%     1. Lead III (optional, two-lead input only): lead III = II - alpha*I
%        is appended, with alpha = 1, or the sign of the inner product of
%        leads I and II when correct_lead_I_polarity is set (a lead I
%        recorded with reversed polarity then still gives II - I).
%     2. Baseline wander: baseline_reference is estimated by baseline_filter
%        (default: three moving medians of w1, w2, w3 seconds averaged, then
%        a moving average of w4 seconds).
%     3. Mains (power-line) interference at f_mains (and optionally at
%        2*f_mains): bypass, a zero-phase second-order IIR notch
%        (notch_filter_iir, quality factor Q_factor), or a Kalman notch
%        smoother (notch_filter_kalman, or notch_filter_kalman_adaptive
%        whose model-error variance adapts to the innovations). Unless
%        given, the variances of the Kalman notches are the defaults of
%        notch_filter_kalman and notch_filter_kalman_adaptive (kf_tuning
%        'notch-defaults'), or follow the original 2006 rule, per lead
%        (kf_tuning 'legacy-2006': Q = kf_q_ratio*var(x) and R the
%        variance of the interference removed by the IIR notch; see
%        Notes).
%     4. Common-mode correction: x_mains_cancelled - baseline_reference, or
%        (apply_source_separation) a JADE-based correction: the leads, the
%        difference of leads 1 and 2 and the baselines are separated by
%        jade_r into bss_num_sources sources, the baseline of each source
%        (same baseline filter) is removed and the leads are rebuilt from
%        the corrected sources.
%     5. Denoising: bypass, Tikhonov smoothing
%        (smoothness_prior_filter_tikhonov), segment-wise smoothness priors
%        with an optimized factor per segment
%        (ecg_den_seg_wise_smoother_adaptive), wavelet shrinkage
%        (ecg_den_wavelet), or the time-domain Gaussian-process filter
%        (ecg_den_time_domain_gp, R-peaks from peak_det_local_search on
%        lead 1).
%     6. Beats: the R-peaks of every lead are detected with
%        peak_det_likelihood; the beats (beat_width_factor times the median
%        RR interval, odd) are stacked (event_stacker) and the beat SNR of
%        the lead is 10*log10 of the energy of its robust weighted average
%        beat (robust_weighted_average) repeated at every beat over the
%        energy of the residual beats (dB). The lead of highest SNR is the
%        best lead; its beats are averaged in time ('TIME': mean, median and
%        robust weighted averages of the stacked beats) or in the cardiac
%        phase domain ('PHASE': phase_calculator, phase_shifter and
%        avg_beat_calculator_phase_domain over phase_bins_factor times the
%        median RR interval bins).
%
%   Figure (1250 x 900 pixels, normalized positions): at the top, every
%   lead (raw) with its estimated baseline, stacked channel_offset apart
%   ('Lead k' labels), titled with the best lead and its SNR (subtitle:
%   the SNRs of all leads); below it, the denoised best lead with its
%   R-peaks (red circles), then the heart rate (60*fs/RR, BPM, plotted at
%   the second R-peak of each pair) on the same time axis; at the bottom
%   left, the average beats over all beats in grey ('TIME': robust median
%   and median beats against the time from the R-peak, in ms; 'PHASE':
%   the phase-domain median and mean beats against the cardiac phase, in
%   rad, over all samples of the best lead); at the bottom right, the
%   beat waterfall: the stacked beats of the best lead as a 3-D waterfall
%   (time from the R-peak in ms x beat number x amplitude, view azimuth 25
%   and elevation 30 degrees).
%
% Syntax:
%   [x_denoised, baseline_reference, x_mains_cancelled] = ecg_strip_viewer_waterfall(x_raw, fs, f_mains)
%   [x_denoised, baseline_reference, x_mains_cancelled, results] = ecg_strip_viewer_waterfall(x_raw, fs, f_mains, ttl, params)
%
% Inputs:
%   x_raw: ECG, leads x samples, in mV (a vector of either orientation for a
%       single lead; a matrix with more rows than columns is transposed). The
%       amplitude defaults below (channel_offset, seg_smoothness) assume mV.
%   fs: Sampling frequency (Hz).
%   f_mains: Mains (power-line) frequency (Hz), e.g. 50 or 60; it and
%       2*f_mains (with remove_2nd_mains_harmonic) must be below fs/2.
%       Unused (may be []) with mains_notch_method 'BYPASS'.
%   ttl (optional): Figure title and prefix of the default output file
%       names. Default: '' (no title).
%   params (optional): Struct of options; missing or empty fields take the
%       defaults (the values of the original function where it had them):
%     Output:
%       plot_results: 1 plots the figure, 0 only computes. Default: 1.
%       save_output_images: 1 saves the figure as <image_name>.png in the
%           current folder. Default: 0.
%       image_name: Default: [ttl, '_processed'].
%       save_output_files: 1 saves results (see Outputs) as JSON in
%           <file_out_name>.json in the current folder. Default: 0.
%       file_out_name: Default: [ttl, '_processed'].
%       plot_bss: 1 plots the source separation stages
%           (plot_multichannel_data, five figures). Default: 0.
%     Leads:
%       build_lead_III: 1 appends lead III = II - alpha*I to a two-lead
%           input (ignored otherwise). Default: 0.
%       correct_lead_I_polarity: 1 sets alpha to the sign of the inner
%           product of leads I and II (1 if zero). Default: 0.
%     Baseline (baseline_filter):
%       baseline_removal_method: 'MDMDMDMN' (default), 'MD->MD->MD->MN',
%           'MDMN', 'MNMN', 'TIKHONOV', 'LP' or 'BYPASS'.
%       w1, w2, w3, w4: Window lengths (s) of the median and moving average
%           stages (rounded to samples; 'MDMN' and 'MNMN' use w1 and w2).
%           Defaults: 0.29, 0.32, 0.35, 0.2.
%       bl_diff_order: Difference order of 'TIKHONOV'. Default: 2.
%       bl_lambda: Smoothness factor of 'TIKHONOV' (dimensionless).
%           Default: 4.8e3^bl_diff_order (the original rule).
%       bl_fc: Cut-off frequency of 'LP' (Hz). No default: required by 'LP'.
%     Mains:
%       mains_notch_method: 'IIRNOTCH' (default), 'KFNOTCH' (Kalman notch,
%           notch_filter_kalman), 'KFNOTCH2' (adaptive Kalman notch,
%           notch_filter_kalman_adaptive) or 'BYPASS'.
%       Q_factor: Quality factor of the IIR notch, f_mains over its -3 dB
%           bandwidth; with kf_tuning 'legacy-2006', also the IIR notch
%           whose removed component sets R of the Kalman notches.
%           Default: 40.
%       remove_2nd_mains_harmonic: 1 also removes 2*f_mains (same method).
%           Default: 0.
%       kf_tuning: Default variances of the Kalman notches (used for the
%           variances not given by kf_q, kf_r, kf2_qbar, kf2_r):
%           'notch-defaults' (default): the defaults of notch_filter_kalman
%           (per lead, Q = 1e-4*max(abs(lead))^2 and R = var(lead), mV^2;
%           fixed R) and notch_filter_kalman_adaptive (per lead,
%           R = var(lead) and Qbar = 1e-6*var(lead), mV^2);
%           'legacy-2006': the original rule of this function, per lead
%           Q = kf_q_ratio*var(lead) and R the variance of the interference
%           removed by the IIR notch for 'KFNOTCH' (kf_gamma 0.99), and
%           Qbar = kf2_qbar_gain*Q/R, R = 1 mV^2 (the former default of
%           notch_filter_kalman_adaptive, its defaults = 'legacy') and a
%           10-sample innovation window for 'KFNOTCH2' (a wide notch, see
%           Notes).
%       kf_q_ratio: Model-error variance of the Kalman notches relative to
%           the lead variance, Q = kf_q_ratio*var(lead), with kf_tuning
%           'legacy-2006'. Default: 0.01.
%       kf_q, kf_r: Model-error and observation variances of 'KFNOTCH'
%           (mV^2), the same for all leads. Default: [] (per lead, the
%           kf_tuning rule).
%       kf_gamma: Adaptation rate of R in 'KFNOTCH' (1: fixed R).
%           Default: [] (1, the notch_filter_kalman default, with
%           'notch-defaults'; 0.99, the original value, with
%           'legacy-2006').
%       kf_r_adapt_wlen: Window of the adaptation of R in 'KFNOTCH' (s;
%           used when kf_gamma < 1).
%           Default: 0.1 (ceil(fs/10) samples, as the legacy KFNotch).
%       kf2_qbar_gain: Gain of the nominal model-error variance of
%           'KFNOTCH2' with kf_tuning 'legacy-2006', Qbar =
%           kf2_qbar_gain*Q/R with Q and R the 'KFNOTCH' variances of the
%           lead (kf_q and kf_r, or the legacy rule). Default: 1000.
%       kf2_qbar: Nominal model-error variance of 'KFNOTCH2' (mV^2), the
%           same for all leads. Default: [] (per lead, the kf_tuning rule).
%       kf2_r: Observation variance of 'KFNOTCH2' (mV^2). Default: []
%           (per lead, var(lead), the default of notch_filter_kalman_adaptive,
%           with 'notch-defaults'; 1, the original, with 'legacy-2006').
%       kf2_q_adapt_wlen: Innovation window of the adaptation of Q in
%           'KFNOTCH2' (s), converted to ceil(kf2_q_adapt_wlen*fs) samples.
%           Default: [] (0.01 s with 'notch-defaults': the original 10
%           samples at its design rate of 1 kHz, the rate of the original
%           paired example, so the duration no longer depends on fs; 10
%           samples at any fs, the original window, with 'legacy-2006').
%           9.5/fs gives the original 10 samples with 'notch-defaults'.
%       kf_x0, kf_p0: Initial state and state covariance of the Kalman
%           notches (see notch_filter_kalman). Default: [] (their defaults).
%     Common mode:
%       apply_source_separation: 1 applies the JADE-based correction (needs
%           at least two leads). Default: 0. The legacy spelling
%           aply_source_separation is accepted.
%       bss_num_sources: Number of JADE sources. Default: 2.
%     Denoising:
%       denoising_method: 'BYPASS' (default), 'TIKHONOV',
%           'SEGMENTWISETIKHONOV', 'WAVELET' or 'GP_FILTER'.
%       DiffOrder: Difference order of 'TIKHONOV' and
%           'SEGMENTWISETIKHONOV'. Default: 2.
%       den_lambda: Smoothness factor of 'TIKHONOV' (dimensionless).
%           Default: [] (9.47^DiffOrder).
%       seg_smoothness: Smoothness factor of 'SEGMENTWISETIKHONOV' (its
%           meaning depends on seg_mode; in mode 6 a squared amplitude,
%           mV^2). Default: 0.8e-3.
%       seg_mode: Smoothness factor selection mode (0..7, see
%           ecg_den_seg_wise_smoother_adaptive). Default: 6.
%       seg_wlen: Segment length (s, rounded to samples). Default: 0.015.
%       seg_accuracy, seg_max_iterations, seg_forgetting_factor,
%           seg_lcurve_length: Bisection accuracy, maximum iterations,
%           forgetting factor and number of L-curve points. Defaults: 1e-8,
%           250, 1, 500.
%       wavelet_params: Struct of ecg_den_wavelet parameters for 'WAVELET'.
%           Default: struct('TPTR', {{'rigrsure'}}, 'SORH', {{'s'}}, 'SCAL',
%           {{'sln'}}, 'WLEVELS', 4, 'WNAME', {{'sym5'}}) (one
%           configuration, the original wden call).
%       gp_params: Struct of ecg_den_time_domain_gp parameters for
%           'GP_FILTER'. Default: struct('BEAT_AVG_METHOD', 'MEDIAN',
%           'NOISE_VAR_EST_METHOD', 'AVGLOWER', 'p', 0.5, 'avg_bins', 10,
%           'nvar_factor', 3, 'plotresults', 0).
%       gp_peak_hr: Expected heart rate of the R-peak search of 'GP_FILTER'
%           (Hz). Default: 1.
%       gp_peak_rounds: Rounds of that search (peak_det_local_search).
%           Default: 3.
%     Beats:
%       peak_det_params: Struct of peak_det_likelihood parameters.
%           Default: [] (its defaults).
%       beat_width_factor: Beat window over the median RR interval.
%           Default: 1.2.
%       beat_avg_method: 'TIME' (default) or 'PHASE'.
%       phase_bins_factor: Number of phase bins over the median RR interval
%           (samples), for 'PHASE'. Default: 0.95.
%       phase_shift: Phase shift of the cardiac phase (rad), for 'PHASE'.
%           Default: 0.
%     Figure:
%       channel_offset: Vertical distance between the leads of the top
%           panel (mV). Default: 2.
%
% Outputs:
%   x_denoised: Denoised ECG (leads x samples, mV).
%   baseline_reference: Estimated baseline wander (leads x samples, mV).
%   x_mains_cancelled: ECG after the mains notch (leads x samples, mV).
%   results: Struct of the intermediate results (also the saved JSON):
%       x_raw (the input, with lead III when built), baseline_reference,
%       x_mains_cancelled, x_common_mode_den (after the common-mode
%       correction), x_denoised, peaks_all_channels (R-peak impulse trains,
%       leads x samples), snr (beat SNR of each lead, dB; -Inf for a lead
%       without R-peaks), max_snr, max_snr_index (best lead), peaks and
%       peak_indexes (R-peaks of the best lead), lead_I_polarity (alpha),
%       beat_time (ms, from the R-peak), stacked_beats (beats x samples),
%       ECG_mean and ECG_median (plain mean and median of the stacked
%       beats), ECG_robust_mean, ECG_var_mn, ECG_robust_median, ECG_var_md
%       (robust weighted averages and variances; with 'PHASE', the
%       phase-domain mean and median beats and the squared standard
%       deviation of each bin), mean_phase (rad, the phase of each bin with
%       'PHASE'; empty with 'TIME').
%
% Requirements:
%   Signal Processing Toolbox (via peak_det_likelihood)
%   Wavelet Toolbox (via peak_det_likelihood): with the default filter_type of peak_det_likelihood
%
% Notes:
%   - The default variances of the Kalman notches (kf_tuning
%     'notch-defaults') are those of notch_filter_kalman and
%     notch_filter_kalman_adaptive. The original 2006 rule (kf_tuning
%     'legacy-2006') gives a wide notch that also removes part of the ECG:
%     Q is large (1% of the lead variance) and R, the variance of the
%     interference removed by the IIR notch, is small, whereas
%     notch_filter_kalman models R as the variance of the signal of
%     interest. On leads I, II and III of the PTB sample record
%     ecg_0008 (25 s, 0.25-80 Hz, 50 Hz mains), the RMS
%     change of the output against the input is 0.6-1.5% with the IIR
%     notch; 6.6-20% ('KFNOTCH') and 0.5-1.7% ('KFNOTCH2'; 0.4-7.7% with
%     the former notch_filter_kalman_adaptive defaults R = 1 mV^2 and
%     Qbar = 1e-4*max(abs(lead))^2) with 'notch-defaults'; 44-70%
%     ('KFNOTCH') and 99.9% ('KFNOTCH2') with 'legacy-2006'. Give kf_q and kf_r (or kf2_qbar and kf2_r) to set the
%     notch width directly.
%   - The initial state covariance of the Kalman notches defaults to that of
%     notch_filter_kalman and notch_filter_kalman_adaptive (1e4 times the
%     power of the lead, times the identity); the legacy KFNotch and KFNotch2
%     used 1000*Q and 2*Qbar. Only the first fraction of a second differs
%     (give kf_p0 for the legacy value).
%   - The segment-wise denoiser runs ecg_den_seg_wise_smoother_adaptive
%     with legacy = false; in mode 6 this differs from the legacy
%     ECGSmoothnessPriorsDenoiserBW only for an infinite first-round
%     factor.
%   - The GP filter uses the R-peaks of lead 1 for all leads.
%   - An error is raised when no R-peak is found on any lead, or with
%     'PHASE' when the best lead has fewer than two R-peaks.
%
% Example:
%   % Lead I of a 1 kHz record in mV, 50 Hz mains, default chain, figure only
%   [xd, bl, xm] = ecg_strip_viewer_waterfall(ecg(1, :), 1000, 50, 'Record 1');
%   % Two leads, lead III built, Kalman notch, wavelet denoising, phase averaging
%   params = struct('build_lead_III', 1, 'mains_notch_method', 'KFNOTCH', ...
%       'denoising_method', 'WAVELET', 'beat_avg_method', 'PHASE');
%   [xd, bl, xm, res] = ecg_strip_viewer_waterfall(ecg(1:2, :), 1000, 50, 'Record 1', params);
%
% Revision History:
%   2023: First release
%   2026: Rewritten on the current OSET functions (notch_filter_iir instead
%       of iirnotch/filtfilt, notch_filter_kalman instead of KFNotch,
%       notch_filter_kalman_adaptive instead of KFNotch2,
%       ecg_den_seg_wise_smoother_adaptive instead of
%       ECGSmoothnessPriorsDenoiserBW, jade_r instead of jadeR,
%       smoothness_prior_filter_tikhonov instead of TikhonovRegularization,
%       ecg_den_wavelet instead of wden, ecg_den_time_domain_gp instead of
%       ECGTimeDomainMAPFilter, phase_shifter instead of PhaseShifting,
%       avg_beat_calculator_phase_domain instead of MeanECGExtraction);
%       every parameter of the chain is an option. Fixes: w2, w3 and w4 were
%       read from w1; Q_factor was undefined in the harmonic and Kalman
%       paths; var(x_raw) was taken per sample across the leads in the
%       Kalman paths; the source separation called an undefined function,
%       read undefined plot_bss and x_den, and returned three rows for two
%       leads; 'PHASE' averaging left the plotted beats undefined; the
%       amplitude limits of the average beats clipped averages of one sign
%       (now 10% margins of the range); the default file names had the
%       typo '_porcessed'. The second harmonic is removed with any notch
%       method (it was IIR only); fourth output results
%   2026: The Kalman notches default to the variances of
%       notch_filter_kalman and notch_filter_kalman_adaptive (option
%       kf_tuning = 'notch-defaults'); the original 2006 rule, a much
%       wider notch, is kf_tuning = 'legacy-2006'
%   2026: 'KFNOTCH2' with 'notch-defaults': the innovation window of the
%       adaptation of Q defaults to 0.01 s, a duration (was 10 samples at
%       any fs; the same 10 samples at the 1 kHz design rate);
%       'legacy-2006' keeps the original 10 samples
%   2026: 'KFNOTCH2' with 'notch-defaults' follows the new scale-invariant
%       defaults of notch_filter_kalman_adaptive (R = var(lead),
%       Qbar = 1e-6*var(lead); were R = 1 mV^2, Qbar =
%       1e-4*max(abs(lead))^2); 'legacy-2006' passes defaults = 'legacy'
%       (R = 1 mV^2, unchanged)
%
% Authors:
%   Reza Sameni, 2006-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin > 3 && ~isempty(varargin{1})
    ttl = varargin{1};
else
    ttl = '';
end
if nargin > 4 && ~isempty(varargin{2})
    params_in = varargin{2};
else
    params_in = struct();
end
if isfield(params_in, 'aply_source_separation') && ~isfield(params_in, 'apply_source_separation')
    params_in.apply_source_separation = params_in.aply_source_separation; % legacy spelling
end

% Options (missing or empty fields take the defaults)
p = struct();
p.plot_results = opt(params_in, 'plot_results', 1);
p.save_output_images = opt(params_in, 'save_output_images', 0);
p.image_name = opt(params_in, 'image_name', [ttl, '_processed']);
p.save_output_files = opt(params_in, 'save_output_files', 0);
p.file_out_name = opt(params_in, 'file_out_name', [ttl, '_processed']);
p.plot_bss = opt(params_in, 'plot_bss', 0);
p.build_lead_III = opt(params_in, 'build_lead_III', 0);
p.correct_lead_I_polarity = opt(params_in, 'correct_lead_I_polarity', 0);
p.baseline_removal_method = opt(params_in, 'baseline_removal_method', 'MDMDMDMN');
p.w1 = opt(params_in, 'w1', 0.29); % s
p.w2 = opt(params_in, 'w2', 0.32); % s
p.w3 = opt(params_in, 'w3', 0.35); % s
p.w4 = opt(params_in, 'w4', 0.2); % s
p.bl_diff_order = opt(params_in, 'bl_diff_order', 2);
p.bl_lambda = opt(params_in, 'bl_lambda', (4.8e3)^p.bl_diff_order);
p.bl_fc = opt(params_in, 'bl_fc', []); % Hz
p.mains_notch_method = opt(params_in, 'mains_notch_method', 'IIRNOTCH');
p.Q_factor = opt(params_in, 'Q_factor', 40);
p.remove_2nd_mains_harmonic = opt(params_in, 'remove_2nd_mains_harmonic', 0);
p.kf_tuning = opt(params_in, 'kf_tuning', 'notch-defaults');
p.kf_q_ratio = opt(params_in, 'kf_q_ratio', 0.01);
p.kf_gamma = opt(params_in, 'kf_gamma', []); % [] -> 0.99 ('legacy-2006') or the notch_filter_kalman default (1)
p.kf_r_adapt_wlen = opt(params_in, 'kf_r_adapt_wlen', 0.1); % s
p.kf_q = opt(params_in, 'kf_q', []); % mV^2
p.kf_r = opt(params_in, 'kf_r', []); % mV^2
p.kf2_qbar_gain = opt(params_in, 'kf2_qbar_gain', 1000);
p.kf2_qbar = opt(params_in, 'kf2_qbar', []); % mV^2
p.kf2_r = opt(params_in, 'kf2_r', []); % mV^2
p.kf2_q_adapt_wlen = opt(params_in, 'kf2_q_adapt_wlen', []); % s
p.kf_x0 = opt(params_in, 'kf_x0', []);
p.kf_p0 = opt(params_in, 'kf_p0', []);
p.apply_source_separation = opt(params_in, 'apply_source_separation', 0);
p.bss_num_sources = opt(params_in, 'bss_num_sources', 2);
p.denoising_method = opt(params_in, 'denoising_method', 'BYPASS');
p.DiffOrder = opt(params_in, 'DiffOrder', 2);
p.den_lambda = opt(params_in, 'den_lambda', 9.47^p.DiffOrder);
p.seg_smoothness = opt(params_in, 'seg_smoothness', 0.8e-3); % mV^2 in mode 6
p.seg_mode = opt(params_in, 'seg_mode', 6);
p.seg_wlen = opt(params_in, 'seg_wlen', 15e-3); % s
p.seg_accuracy = opt(params_in, 'seg_accuracy', 1e-8);
p.seg_max_iterations = opt(params_in, 'seg_max_iterations', 250);
p.seg_forgetting_factor = opt(params_in, 'seg_forgetting_factor', 1);
p.seg_lcurve_length = opt(params_in, 'seg_lcurve_length', 500);
p.wavelet_params = opt(params_in, 'wavelet_params', struct('TPTR', {{'rigrsure'}}, 'SORH', {{'s'}}, ...
    'SCAL', {{'sln'}}, 'WLEVELS', 4, 'WNAME', {{'sym5'}}));
p.gp_params = opt(params_in, 'gp_params', struct('BEAT_AVG_METHOD', 'MEDIAN', ...
    'NOISE_VAR_EST_METHOD', 'AVGLOWER', 'p', 0.5, 'avg_bins', 10, 'nvar_factor', 3.0, 'plotresults', 0));
p.gp_peak_hr = opt(params_in, 'gp_peak_hr', 1.0); % Hz
p.gp_peak_rounds = opt(params_in, 'gp_peak_rounds', 3);
p.peak_det_params = opt(params_in, 'peak_det_params', []);
p.beat_width_factor = opt(params_in, 'beat_width_factor', 1.2);
p.beat_avg_method = opt(params_in, 'beat_avg_method', 'TIME');
p.phase_bins_factor = opt(params_in, 'phase_bins_factor', 0.95);
p.phase_shift = opt(params_in, 'phase_shift', 0); % rad
p.channel_offset = opt(params_in, 'channel_offset', 2.0); % mV

% Leads x samples (a single lead of either orientation, or more rows than columns, is transposed)
if size(x_raw, 2) < size(x_raw, 1)
    x_raw = x_raw';
end
x_raw = double(x_raw);

% 1. Lead III from leads I and II (two-lead input only)
alpha = 1;
if size(x_raw, 1) == 2 && p.build_lead_III
    if p.correct_lead_I_polarity % polarity of lead I relative to lead II
        alpha = sign(sum(x_raw(1, :) .* x_raw(2, :)));
        if alpha == 0
            alpha = 1;
        end
    end
    x_raw = cat(1, x_raw, x_raw(2, :) - alpha * x_raw(1, :));
end
[num_ch, sig_len] = size(x_raw);

% 2. Baseline wander
bl_params = struct('wlen1', round(p.w1 * fs), 'wlen2', round(p.w2 * fs), 'wlen3', round(p.w3 * fs), ...
    'wlen4', round(p.w4 * fs), 'DiffOrder', p.bl_diff_order, 'lambda', p.bl_lambda, 'fc', p.bl_fc, 'fs', fs);
if strcmp(p.baseline_removal_method, 'LP') && isempty(p.bl_fc)
    error('ecg_strip_viewer_waterfall:blFc', 'baseline_removal_method ''LP'' needs params.bl_fc (Hz)');
end
baseline_reference = baseline_filter(x_raw, p.baseline_removal_method, bl_params);

% 3. Mains interference at f_mains (and 2*f_mains)
if ~any(strcmp(p.kf_tuning, {'notch-defaults', 'legacy-2006'}))
    error('ecg_strip_viewer_waterfall:kfTuning', 'kf_tuning must be ''notch-defaults'' or ''legacy-2006''');
end
switch p.mains_notch_method
    case 'BYPASS'
        x_mains_cancelled = x_raw;
    case {'IIRNOTCH', 'KFNOTCH', 'KFNOTCH2'}
        f_notch = f_mains;
        if p.remove_2nd_mains_harmonic
            f_notch = [f_mains, 2 * f_mains];
        end
        if isempty(f_mains) || any(f_notch <= 0 | f_notch >= fs/2)
            error('ecg_strip_viewer_waterfall:fMains', 'the notch frequencies (%s Hz) must lie in (0, fs/2)', mat2str(f_notch));
        end
        x_mains_cancelled = x_raw;
        for f0 = f_notch
            x_mains_cancelled = mains_notch(x_mains_cancelled, fs, f0, p);
        end
    otherwise
        error('ecg_strip_viewer_waterfall:notch', 'Notch filter option undefined');
end

% 4. Common-mode correction: baseline removal, or JADE-based correction
if p.apply_source_separation
    if num_ch < 2
        error('ecg_strip_viewer_waterfall:bss', 'source separation needs at least two leads');
    end
    x_diff = x_mains_cancelled(1, :) - x_mains_cancelled(2, :);
    x_aug = [x_mains_cancelled ; x_diff ; baseline_reference];
    W = real(jade_r(x_aug, p.bss_num_sources));
    s = W * x_aug;
    baseline_s = baseline_filter(s, p.baseline_removal_method, bl_params);
    s_den = s - baseline_s;
    x_common_mode_den = real(pinv(W) * s_den);
    x_common_mode_den = x_common_mode_den(1 : num_ch, :); % the rows of the leads
    if p.plot_bss
        plot_multichannel_data(x_aug, size(x_aug, 1), 'b', fs, 'BSS stage signal xaug');
        plot_multichannel_data(s, size(s, 1), 'r', fs, 'BSS stage source signal s');
        plot_multichannel_data(baseline_s, size(baseline_s, 1), 'g', fs, 'BSS stage baselines');
        plot_multichannel_data(s_den, size(s_den, 1), 'm', fs, 'BSS stage baseline removed');
        plot_multichannel_data(x_common_mode_den, size(x_common_mode_den, 1), 'k', fs, 'BSS stage x-common-mode-den');
    end
else
    x_common_mode_den = x_mains_cancelled - baseline_reference;
end

% 5. Denoising
switch p.denoising_method
    case 'BYPASS'
        x_denoised = x_common_mode_den;
    case 'TIKHONOV'
        x_denoised = smoothness_prior_filter_tikhonov(x_common_mode_den, p.DiffOrder, p.den_lambda);
    case 'SEGMENTWISETIKHONOV'
        [~, x_denoised] = ecg_den_seg_wise_smoother_adaptive(x_common_mode_den, p.seg_smoothness, p.seg_mode, ...
            p.DiffOrder, round(p.seg_wlen * fs), p.seg_accuracy, p.seg_max_iterations, p.seg_forgetting_factor, ...
            p.seg_lcurve_length);
    case 'WAVELET'
        x_denoised = ecg_den_wavelet(x_common_mode_den, p.wavelet_params);
    case 'GP_FILTER'
        gp_peaks = peak_det_local_search(x_common_mode_den(1, :), p.gp_peak_hr / fs, [], p.gp_peak_rounds);
        x_denoised = ecg_den_time_domain_gp(x_common_mode_den, gp_peaks, p.gp_params);
    otherwise
        error('ecg_strip_viewer_waterfall:denoising', 'Denoising filter option undefined');
end

% 6. R-peaks and beat SNR of every lead
peaks_all_channels = zeros(num_ch, sig_len);
snr = -inf(1, num_ch);
for ch = 1 : num_ch
    [peaks_all_channels(ch, :), peak_indexes] = peak_det_likelihood(x_denoised(ch, :), fs, p.peak_det_params);
    if isempty(peak_indexes)
        continue
    end
    event_width = beat_width(peak_indexes, sig_len, p.beat_width_factor);
    stacked_beats = event_stacker(x_denoised(ch, :), peak_indexes, event_width);
    ECG_robust_mean = robust_weighted_average(stacked_beats);
    ECG_robust_mean_replicated = ones(numel(peak_indexes), 1) * ECG_robust_mean;
    noise = stacked_beats - ECG_robust_mean_replicated;
    snr(ch) = 10 * log10(sum(ECG_robust_mean_replicated(:).^2) / sum(noise(:).^2));
end
if all(~any(peaks_all_channels, 2))
    error('ecg_strip_viewer_waterfall:noBeats', 'no R-peak was detected on any lead');
end

% Best lead: the highest beat SNR
[max_snr, max_snr_index] = max(snr);
peaks = peaks_all_channels(max_snr_index, :);
peak_indexes = find(peaks);
num_beats = numel(peak_indexes);
event_width = beat_width(peak_indexes, sig_len, p.beat_width_factor);
stacked_beats = event_stacker(x_denoised(max_snr_index, :), peak_indexes, event_width);
ECG_mean = mean(stacked_beats, 1);
ECG_median = median(stacked_beats, 1);
mean_phase = [];
pphase = [];
switch p.beat_avg_method
    case 'TIME'
        [ECG_robust_mean, ECG_var_mn, ECG_robust_median, ECG_var_md] = robust_weighted_average(stacked_beats);
    case 'PHASE'
        if num_beats < 2
            error('ecg_strip_viewer_waterfall:phase', '''PHASE'' averaging needs at least two R-peaks on the best lead');
        end
        pphase = phase_shifter(phase_calculator(peaks), p.phase_shift);
        bins = round(p.phase_bins_factor * median(diff([1, peak_indexes, sig_len])));
        [ECG_robust_mean, ECG_std_phase, mean_phase, ECG_robust_median] = ...
            avg_beat_calculator_phase_domain(x_denoised(max_snr_index, :), pphase, bins, 0);
        ECG_var_mn = ECG_std_phase .^ 2;
        ECG_var_md = ECG_var_mn;
    otherwise
        error('ecg_strip_viewer_waterfall:beatAvg', 'Undefined beat averaging method');
end
% Time from the R-peak (ms; the R-peak is the centre sample of the odd window)
beat_time = 1000.0 * ((0 : event_width - 1) - (event_width - 1)/2) / fs;

results = struct('x_raw', x_raw, 'baseline_reference', baseline_reference, ...
    'x_mains_cancelled', x_mains_cancelled, 'x_common_mode_den', x_common_mode_den, ...
    'x_denoised', x_denoised, 'peaks_all_channels', peaks_all_channels, 'snr', snr, ...
    'max_snr', max_snr, 'max_snr_index', max_snr_index, 'peaks', peaks, ...
    'peak_indexes', peak_indexes, 'lead_I_polarity', alpha, 'beat_time', beat_time, ...
    'stacked_beats', stacked_beats, 'ECG_mean', ECG_mean, 'ECG_median', ECG_median, ...
    'ECG_robust_mean', ECG_robust_mean, 'ECG_var_mn', ECG_var_mn, ...
    'ECG_robust_median', ECG_robust_median, 'ECG_var_md', ECG_var_md, 'mean_phase', mean_phase);

if p.plot_results
    font_size = 14;
    t = (0 : sig_len - 1) / fs;
    figure('Position', [100, 100, 1250, 900], 'PaperUnits', 'points', 'PaperOrientation', 'landscape');

    % Leads and their baselines, stacked channel_offset apart
    subplot('Position', [0.05, 0.63, 0.92, 0.29]);
    label_index = round(0.95 * sig_len); % position of the lead labels
    for ch = 1 : num_ch
        offset = (ch - 1) * p.channel_offset;
        plot(t, x_raw(ch, :) - offset, 'linewidth', 1);
        hold on
        plot(t, baseline_reference(ch, :) - offset, 'linewidth', 2);
        text(t(label_index), baseline_reference(ch, label_index) - offset - 0.15 * p.channel_offset, ...
            ['Lead ', num2str(ch)], 'fontsize', font_size);
    end
    grid
    ylabel('Amplitude (mV)');
    set(gca, 'fontsize', font_size);
    hold off
    if num_ch > 1
        title([ttl, ', highest SNR lead: #', num2str(max_snr_index), ', SNR=', num2str(max_snr, 3), 'dB'], 'fontsize', font_size);
        if alpha < 0
            note = ', Note: Lead 1 inverted';
        else
            note = ' ';
        end
        subtitle(['Channel SNRs (dB)= ', mat2str(snr, 3), note], 'fontsize', font_size);
    else
        title([ttl, ', lead #', num2str(max_snr_index), ', SNR=', num2str(max_snr, 3), 'dB'], 'fontsize', font_size);
    end
    xlim([t(1), t(end)]);

    % Denoised best lead with its R-peaks
    subplot('Position', [0.05, 0.48, 0.92, 0.10]);
    plot(t, x_denoised(max_snr_index, :), 'linewidth', 1);
    hold on
    plot(t(peak_indexes), x_denoised(max_snr_index, peak_indexes), 'ro', 'linewidth', 1, 'markersize', 14);
    hold off
    title(['Highest SNR lead #', num2str(max_snr_index), ' and R-peaks'], 'fontsize', font_size)
    ylabel('Amplitude (mV)');
    set(gca, 'fontsize', font_size);
    set(gca, 'Xticklabel', [])
    grid
    xlim([t(1), t(end)]);

    % Heart rate (BPM) at the second R-peak of each pair
    subplot('Position', [0.05, 0.36, 0.92, 0.10]);
    hr = 60.0 * fs ./ diff(peak_indexes);
    plot(t(peak_indexes(2 : end)), hr, 'linewidth', 1);
    hold on
    plot(t(peak_indexes(2 : end)), hr, 'ro', 'linewidth', 1);
    hold off
    ylabel('HR (BPM)');
    xlabel('time (s)');
    set(gca, 'fontsize', font_size);
    grid
    xlim([t(1), t(end)]);

    % Average beats over all beats
    subplot('Position', [0.05, 0.05, 0.41, 0.27]);
    switch p.beat_avg_method
        case 'TIME'
            h1 = plot(beat_time, ECG_robust_median, 'linewidth', 3);
            hold on
            h2 = plot(beat_time, ECG_median, 'linewidth', 3);
            h0 = plot(beat_time, stacked_beats', 'color', 0.7 * ones(1, 3));
            legend([h1, h2, h0(1)], {'Robust Median Beat', 'Median Beat', 'All beats'}, 'Location', 'Best');
            xlabel('time (ms)');
            x_lim = beat_time([1, end]);
            avg = [ECG_robust_median, ECG_median];
        case 'PHASE'
            % All samples of the best lead against the phase, broken at the phase wraps
            x_ph = x_denoised(max_snr_index, :);
            ph = pphase;
            wraps = [abs(diff(pphase)) > pi, false];
            x_ph(wraps) = nan;
            ph(wraps) = nan;
            h1 = plot(mean_phase, ECG_robust_median, 'linewidth', 3);
            hold on
            h2 = plot(mean_phase, ECG_robust_mean, 'linewidth', 3);
            h0 = plot(ph, x_ph, 'color', 0.7 * ones(1, 3));
            legend([h1, h2, h0], {'Phase-domain Median Beat', 'Phase-domain Mean Beat', 'All beats'}, 'Location', 'Best');
            xlabel('phase (rad.)');
            x_lim = [-pi, pi];
            avg = [ECG_robust_median, ECG_robust_mean];
    end
    hold off
    grid
    chi = get(gca, 'Children');
    set(gca, 'Children', flipud(chi)); % the averages are drawn over the beats
    ylabel('Amplitude (mV)');
    set(gca, 'fontsize', font_size)
    set(gca, 'box', 'on')
    % Amplitude axis: range of the averages with 10% margins (eps guards a flat average)
    lo = min(avg);
    hi = max(avg);
    pad = 0.1 * max(hi - lo, eps(max(abs([lo, hi])) + 1));
    axis([x_lim, lo - pad, hi + pad]);

    % Beat waterfall of the best lead
    subplot('Position', [0.55, 0.05, 0.41, 0.27]);
    waterfall(ones(num_beats, 1) * beat_time, (1 : num_beats)' * ones(1, event_width), stacked_beats);
    xlabel('time (ms)')
    ylabel('beat index')
    zlabel('Amplitude (mV)')
    set(gca, 'fontsize', font_size + 2)
    view(25, 30);

    if p.save_output_images
        saveas(gcf, [p.image_name, '.png']);
    end
end

if p.save_output_files
    fid = fopen([p.file_out_name, '.json'], 'w');
    fprintf(fid, '%s', jsonencode(results));
    fclose(fid);
end
end

function v = opt(s, name, default)
% opt - Field name of s, or default when it is missing or empty.
if isfield(s, name) && ~isempty(s.(name))
    v = s.(name);
else
    v = default;
end
end

function w = beat_width(peak_indexes, sig_len, factor)
% beat_width - Beat window (samples): factor times the median RR interval
% (the signal ends count as events), made odd so that the R-peak is the
% centre sample.
w = round(factor * median(diff([1, peak_indexes, sig_len])));
if mod(w, 2) == 0
    w = w + 1;
end
end

function y = mains_notch(x, fs, f0, p)
% mains_notch - Removes the line at f0 (Hz) from every lead with the method
% p.mains_notch_method.
y_iir = notch_filter_iir(x, fs, f0, 'q', p.Q_factor);
legacy = strcmp(p.kf_tuning, 'legacy-2006');
switch p.mains_notch_method
    case 'IIRNOTCH'
        y = y_iir;
    case 'KFNOTCH'
        % kf_gamma []: 0.99 with 'legacy-2006', the notch_filter_kalman default (1, fixed R) otherwise
        gamma = p.kf_gamma;
        if isempty(gamma) && legacy
            gamma = 0.99;
        end
        y = zeros(size(x));
        for ch = 1 : size(x, 1)
            [Q, R] = kf_variances(x(ch, :), y_iir(ch, :), p, legacy);
            [~, y(ch, :)] = notch_filter_kalman(x(ch, :), f0, fs, p.kf_r_adapt_wlen, Q, R, gamma, p.kf_x0, p.kf_p0);
        end
    case 'KFNOTCH2'
        if ~isempty(p.kf2_q_adapt_wlen)
            q_wlen = p.kf2_q_adapt_wlen;
        elseif legacy
            q_wlen = 9.5 / fs; % the original 10 samples once converted by ceil(q_wlen*fs)
        else
            % The original 10 samples at the design rate (1 kHz) as a duration
            KF2_Q_ADAPT_WLEN_S = 0.01;
            q_wlen = KF2_Q_ADAPT_WLEN_S;
        end
        y = zeros(size(x));
        for ch = 1 : size(x, 1)
            if ~isempty(p.kf2_qbar)
                qbar = p.kf2_qbar;
            elseif legacy
                [Q, R] = kf_variances(x(ch, :), y_iir(ch, :), p, legacy);
                qbar = p.kf2_qbar_gain * Q / R;
            else
                qbar = []; % the notch_filter_kalman_adaptive default, 1e-6*var(x)
            end
            % 'legacy-2006': the legacy default R = 1 of notch_filter_kalman_adaptive (unless kf2_r)
            kf2_defaults = 'scale-invariant';
            if legacy
                kf2_defaults = 'legacy';
            end
            [~, y(ch, :)] = notch_filter_kalman_adaptive(x(ch, :), f0, fs, q_wlen, qbar, p.kf_x0, p.kf_p0, ...
                p.kf2_r, kf2_defaults);
        end
end
end

function [Q, R] = kf_variances(x, y_iir, p, legacy)
% kf_variances - Variances of the Kalman notch of one lead: the given kf_q
% and kf_r; otherwise, with 'legacy-2006', the original rule (Q a fraction
% of the lead variance, R the variance of the interference removed by the
% IIR notch), and with 'notch-defaults' [] (the defaults of
% notch_filter_kalman: Q = 1e-4*max(abs(x))^2, R = var(x)).
if ~isempty(p.kf_q)
    Q = p.kf_q;
elseif legacy
    Q = p.kf_q_ratio * var(x);
else
    Q = [];
end
if ~isempty(p.kf_r)
    R = p.kf_r;
elseif legacy
    R = var(x - y_iir);
else
    R = [];
end
end
