function [peaks, peak_indexes, peak_indexes_consensus, qrs_likelihood] = peak_det_likelihood(data, fs, varargin)
% peak_det_likelihood - Probabilistic R-peak detector with multi-criteria peak refinement and an R-peak likelihood.
%
%   Detects R-peaks on the power envelope of a QRS-enhanced ECG, refines the
%   candidates by a weighted vote of several morphology and rhythm criteria,
%   and returns an R-peak likelihood signal for scoring. The steps are:
%
%   1. Padding: the record is padded on both sides (zeros of 1 s by default,
%      or the given left_pad/right_pad, e.g. the neighboring samples of a
%      longer record) so that the filters and envelopes have no edge
%      transients inside the record.
%   2. QRS enhancement (filter_type): by default a maximal-overlap discrete
%      wavelet transform (MODWT) keeps only the detail levels
%      round(log2(fs/49)) to round(log2(fs/18)); detail level j spans
%      fs/2^(j+1) to fs/2^j, so the pass band is about 8 to 60 Hz (7.8 to
%      62.5 Hz at fs = 250, 500 or 1000 Hz; 11 to 45 Hz at 360 Hz), which keeps the
%      QRS and rejects the baseline, P and T waves. The residual (input
%      minus filtered signal, with its own baseline below f_baseline_cutoff
%      removed) serves as a noise reference.
%      Both are tanh-saturated at sat_k_sigma standard deviations so that a
%      few artifact spikes cannot dominate the envelopes.
%   3. Power envelope: the root mean square over the channels, smoothed by a
%      zero-phase moving average of power_env_wlen (25 ms) and, with
%      two_stage_env, the geometric mean with a second envelope of
%      power_env_wlen2 (75 ms), a compromise between the time resolution of
%      the short window and the smoothness of the long one.
%   4. Candidate peaks: the samples of the envelope above a level set from
%      its percentiles (the mean of the 95th percentile of the residual
%      envelope and the 85th percentile of the signal envelope, or the
%      latter if it is lower) that are also the envelope maximum within
%      +/- min_peak_distance (0.2 s). With ENHANCE_MATCHED_FILTER, each
%      channel is then filtered by its own robust average beat (a matched
%      filter), which sharpens the envelope for the refinement stage.
%   5. Refinement by vote (REFINE_PEAKS): each OMIT_* criterion below returns
%      the candidates it keeps; together with the unrefined candidates
%      (weight weight_base_method = 2) they form a weighted vote, and a peak
%      is kept when its weighted vote fraction reaches
%      CONSENSUS_WEIGHTS_THRESHOLD (0.5, a weighted majority), or its
%      weighted vote count reaches NUM_VOTES_TO_KEEP_PEAK.
%   6. Likelihood: each voter's peaks are convolved with a Gaussian of width
%      likelihood_sigma (10 ms) and span max_likelihood_span (0.1 s); the
%      weighted average over the voters is the R-peak likelihood (values in
%      0 to 1, the fraction of the weight that agrees on a peak).
%   7. Relocation (RETURN_SIGNAL_PEAKS): the envelope peaks are moved to the
%      closest ECG peak within +/- envelope_to_peak_search_wlen/2 (single
%      channel, with polarity PEAK_SIGN) or to the maximum of the multilead
%      power envelope (multichannel).
%
%   The refinement criteria (each votes with weight 1 unless stated; beat
%   windows are of the median RR width, centered on the candidates):
%     OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC: beats whose power the QRS filter
%         reduced the most (e.g. T waves or artifacts taken for R peaks).
%     OMIT_LOW_AMP_PEAKS_PRCTL_FRAC: envelope peaks below 0.3 times the 90th
%         percentile of the envelope peak amplitudes.
%     OMIT_LOW_POWER_BEATS: beats (QRS-band channel mean) whose standard
%         deviation is below 0.5 times the 90th percentile of the beat
%         standard deviations.
%     OMIT_NEG_CORRCOEF_BEATS: beats whose mean correlation coefficient with
%         the other beats (QRS-band channel mean) is negative.
%     OMIT_BEAT_STD_OUTLIER_BEATS, OMIT_LOW_CORRCOEF_BEATS: see the params
%         below.
%     OMIT_LOW_CORR_BEATS: beats whose median correlation (inner product) with
%         the other beats is below 0.3 times its 90th percentile.
%     OMIT_LOW_AMP_PEAKS_PRCTL_ABS: envelope peaks below the
%         peak_amps_hist_prctile-th percentile (25) of the envelope peaks.
%     OMIT_BEAT_HRV_INCR_BEATS (weight 3): beats are removed one at a time
%         as long as the removal reduces the standard deviation of the RR
%         intervals; the beat tested at each step is set by
%         HRV_INCR_CANDIDATE (by default the one whose removal maximizes the
%         beat SNR of the envelope).
%     OMIT_BEAT_SNR_REDUC_BEATS: beats are removed one at a time (the one
%         whose removal maximizes the beat SNR, robust average beat against
%         the residual, of the QRS-band channel mean) as long as the SNR
%         stays above that of all beats.
%     OMIT_HIGH_STD_AMP: envelope peaks farther than 4 standard deviations
%         from the mean envelope peak amplitude.
%
% Syntax:
%   [peaks, peak_indexes, peak_indexes_consensus, qrs_likelihood] = peak_det_likelihood(data, fs)
%   [peaks, peak_indexes, peak_indexes_consensus, qrs_likelihood] = peak_det_likelihood(data, fs, params)
%
% Inputs:
%   data: single or multichannel ECG, channels x samples (a single channel is
%       a 1 x N row; any amplitude unit: the levels are percentiles and
%       standard deviations of the signal). Records longer than 60 s give a warning and are better
%       processed by peak_det_likelihood_long_recs.
%   fs: sampling frequency in Hz.
%   params (optional): structure of algorithm parameters; missing or empty
%       fields take their defaults. Main fields:
%       verbose: display the default settings. Default: false.
%       PLOT_DIAGNOSTIC: plot the intermediate peak refinement steps.
%           Default: false.
%       PLOT_RESULTS: plot the detected peaks. Default: false.
%       left_pad_len, right_pad_len: lengths (samples) of the zero paddings.
%           Defaults: round(fs) (1 s).
%       left_pad, right_pad: signal paddings, channels x samples (e.g. the
%           end of the previous segment); they replace the zero paddings.
%       filter_type: preprocessing filter, 'WAVELET' (default), 'MDMN',
%           'MD3MN', 'BANDPASS_FILTER', 'GAUSSIAN_MATCHED_FILTER',
%           'MULT_MATCHED_FILTER_ENV' or 'BYPASS':
%           'WAVELET': MODWT detail levels wden_upper_level to
%               wden_lower_level (defaults round(log2(fs/min(49, fs/2))) and
%               round(log2(fs/18))) of wavelet wden_type ('sym4').
%           'MDMN': input minus a median (wlen_md = 0.075 s) then moving
%               average (wlen_mn = 0.05 s) baseline.
%           'MD3MN': input minus the moving average (wlen_mn = 0.01 s) of the
%               mean of three medians (wlen_md1/2/3 = 0.07, 0.08, 0.09 s).
%           'BANDPASS_FILTER': zero-phase band-pass, bp_lower_cutoff to
%               bp_upper_cutoff (defaults 8 and 40 Hz).
%           'GAUSSIAN_MATCHED_FILTER', 'MULT_MATCHED_FILTER_ENV': Gaussian
%               template of span gaus_match_filt_span (0.1 s) and width
%               gaus_match_filt_sigma (0.01 s; 0.005 s for the latter, which
%               combines the Gaussian and its derivative into an envelope).
%               These are low-pass smoothers applied before the baseline
%               removal: they keep the baseline and the T waves, so they are
%               not suited to raw ECG (use 'WAVELET' there).
%           'BYPASS': no filter (the residual is zero and saturates to zero).
%       f_baseline_cutoff: baseline cut-off of the residual (Hz). Default: 0.5.
%       saturate: tanh saturation of the filtered signal and the residual at
%           sat_k_sigma (default 8) standard deviations. Default: true.
%       power_env_wlen: first power envelope window (s). Default: 0.025.
%       two_stage_env: combine with a second envelope of power_env_wlen2
%           (default 0.075 s). Default: true.
%       p_residual_th, p_signal_th: percentiles of the residual and signal
%           envelopes that set the candidate level. Defaults: 95 and 85.
%       power_env_hist_peak_th: the candidate level itself (overrides the
%           two percentiles).
%       min_peak_distance: half width (s) of the window over which a candidate
%           must be the envelope maximum. Default: 0.2.
%       ENHANCE_MATCHED_FILTER: matched filter with the robust average beat
%           of each channel before the refinement. Default: true.
%       RETURN_SIGNAL_PEAKS: move the envelope peaks to the closest ECG peaks
%           (within envelope_to_peak_search_wlen = 0.1 s). Default: true.
%           Single channel: the signal peak with polarity PEAK_SIGN ('AUTO'
%           (default: the most frequent sign at the candidates),
%           'AUTO-BEAT-WISE' (the sign at each candidate), 'POS', 'NEG',
%           'ABS'). Multichannel: the peak of the multilead power envelope
%           (sum of the squared leads), a consensus R time that may differ
%           from the peak of any one lead, since each lead sees the heart from
%           a different angle; PEAK_SIGN does not apply. For the R peaks of
%           one lead, pass that lead alone.
%       MULTILEAD_MODE: multichannel input only (ignored for one channel).
%           'ENV' (default): the multilead power envelope described above.
%           'EIG': the first principal component of the leads, detected as a
%           single lead (PEAK_SIGN applies to it). 'EIG-ENV': the power
%           envelope of the first NUM_EIG_COMPONENTS (default 1) principal
%           components (PEAK_SIGN does not apply; with one component it equals
%           'EIG' with PEAK_SIGN 'ABS'). The principal axes are those of the
%           QRS-band signal (the output of filter_type, saturated as for
%           detection), so the first component carries the QRS energy rather
%           than baseline or T waves; the components are those axes applied to
%           the input leads, each signed so that its largest lead weight is
%           positive. One set of axes serves the whole record: on long records
%           peak_det_likelihood_long_recs computes them per segment.
%       REFINE_PEAKS: apply the refinement criteria (the OMIT_* flags, all
%           true by default, and their weight_OMIT_* votes, default 1, or 3
%           for OMIT_BEAT_HRV_INCR_BEATS). Default: true.
%       weight_base_method: vote weight of the unrefined candidates.
%           Default: 2.
%       HRV_INCR_CANDIDATE: the beat tested at each step of
%           OMIT_BEAT_HRV_INCR_BEATS (removed if the RR-interval standard
%           deviation without it is lower). 'SNR' (default): the beat whose
%           removal maximizes the beat SNR of the power envelope (robust average
%           beat against the residual), a morphology-driven choice. 'RR': the
%           beat whose removal minimizes the RR-interval standard deviation, so
%           an extra beat of normal morphology that disturbs the rhythm is
%           tested. Measured (2026, consensus peaks after
%           ecg_prefilter_diagnostic, 10 s windows, EC57 matching within
%           150 ms; all leads): MIT-BIH Arrhythmia (48 records, EC57 spans) F1
%           99.48 % ('SNR') against 99.36 % ('RR'; Se 99.54 -> 99.25 %, PPV
%           99.42 -> 99.48 %; 'RR' worse on 27 records, better on 10, signed-rank
%           p = 0.0025); NSTDB (12 records) F1 84.83 -> 85.10 % (6 better, 6
%           worse, p = 0.28); LUDB (200 records) F1 99.89 -> 99.84 %. The
%           default stays 'SNR'.
%       OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC: vote against the beats most
%           impacted by the preprocessing filter (e.g. T waves or artifacts
%           taken for R peaks). Both the input and the filtered signal (channel
%           means) are band-limited to impacted_beats_low_cutoff to
%           impacted_beats_high_cutoff and stacked in beat windows of the
%           median RR width centered on the peaks; a beat is most impacted when
%           the ratio of its pre- to post-filter power (variance) exceeds
%           pre_to_post_filter_power_ratio_th (default 3: the filter removed
%           more than two thirds of its power). The criterion keeps the beats
%           with a ratio of at most the threshold whose post-filter power
%           exceeds impacted_beats_power_prctile_frac times the
%           impacted_beats_power_prctile-th percentile of the post-filter beat
%           powers. Default: true.
%       impacted_beats_low_cutoff, impacted_beats_high_cutoff: band (Hz) of
%           OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC (the upper cut-off is capped
%           at fs/2). Defaults: 3 and 50.
%       pre_to_post_filter_power_ratio_th: pre/post filter beat power ratio
%           above which OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC votes against a
%           beat. Default: 3. With filter_type 'BANDPASS_FILTER', clean narrow
%           QRS beats can have a ratio above 3 (the 8-40 Hz band removes much
%           of their 3-50 Hz power), so band-pass users may need a higher
%           threshold.
%       impacted_beats_power_prctile, impacted_beats_power_prctile_frac: the
%           beats of OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC are kept only if
%           their post-filter power exceeds impacted_beats_power_prctile_frac
%           times the impacted_beats_power_prctile-th percentile of the
%           post-filter beat powers. Defaults: 90 and 0.25.
%       OMIT_BEAT_STD_OUTLIER_BEATS: vote against the beats whose mean
%           correlation coefficient with the other beats (power envelope)
%           deviates from its average over the beats by more than k_sigma = 3
%           standard deviations ('BEAT-STD'). Default: true, or the value of
%           OMIT_LOW_CORRCOEF_BEATS when only that flag is given (this vote
%           used to run under OMIT_LOW_CORRCOEF_BEATS, kept for backward
%           compatibility); its weight weight_OMIT_BEAT_STD_OUTLIER_BEATS
%           likewise defaults to weight_OMIT_LOW_CORRCOEF_BEATS when given,
%           else 1.
%       OMIT_LOW_CORRCOEF_BEATS: vote against the beats whose median
%           correlation coefficient with the other beats (QRS-band channel
%           mean) is below 0.3 times its 90th percentile ('CORRCOEF').
%           Default: true. Passing false alone switches off both this vote and
%           OMIT_BEAT_STD_OUTLIER_BEATS.
%       peak_amps_hist_prctile: percentile of OMIT_LOW_AMP_PEAKS_PRCTL_ABS.
%           Default: 25.
%       CONSENSUS_WEIGHTS_THRESHOLD: fraction (0 to 1) of the total vote
%           weight needed to keep a peak. Default: 0.5.
%       NUM_VOTES_TO_KEEP_PEAK: alternative to CONSENSUS_WEIGHTS_THRESHOLD:
%           the weighted sum of the votes needed to keep a peak (at most the
%           number of voters). If both are given, CONSENSUS_WEIGHTS_THRESHOLD
%           is used, with a warning.
%       likelihood_sigma, max_likelihood_span: width and maximum span (s) of
%           the Gaussian likelihood around each peak. Defaults: 0.01 and 0.1.
%       POST_EXT_LIKELIHOOD_BASED_IMPROVEMENT: after relocation, keep only
%           the consensus peaks that are local maxima (within
%           +/- min_peak_distance) of the likelihood weighted by the
%           normalized filtered signal amplitude and reach 0.4. Default: false.
%
% Outputs:
%   peaks: 1 x N impulse train with ones at peak_indexes.
%   peak_indexes: R-peak sample indexes (1-based) before the vote, relocated
%       to the signal peaks with RETURN_SIGNAL_PEAKS; row vector.
%   peak_indexes_consensus: R-peak sample indexes (1-based) kept by the
%       weighted vote, relocated likewise; row vector. These are the
%       recommended R-peaks; without refinement (REFINE_PEAKS false or fewer
%       than two candidates) they equal peak_indexes.
%   qrs_likelihood: 1 x N R-peak likelihood (unitless, 0 to 1, maxima at the
%       envelope R-peaks), for scoring and classification.
%
% Requirements:
%   Signal Processing Toolbox (filtfilt; via lp_filter_zero_phase)
%   Wavelet Toolbox (modwt, imodwt): with the default filter_type 'WAVELET'
%
% Notes:
%   - The thresholds are set once per record; on long records with changing
%     amplitude or noise use peak_det_likelihood_long_recs, which runs this
%     function segment by segment, padded with the neighboring samples.
%   - The vote needs at least two candidates; with fewer, no refinement is
%     done and peak_indexes_consensus equals peak_indexes.
%   - A record that is constant on every channel (e.g. all zeros) has no
%     peak: peaks and qrs_likelihood are all zero and the index outputs are
%     empty (1 x 0). A constant channel beside other channels does not
%     contribute.
%
% Example:
%   % R-peaks of a single-lead ECG sampled at 500 Hz (default settings)
%   [~, ~, r_peaks, lik] = peak_det_likelihood(ecg, 500);
%   t = (0 : length(ecg) - 1) / 500;
%   plot(t, ecg); hold on; plot(t(r_peaks), ecg(r_peaks), 'ro');
%
% Revision History:
%   2021: First release.
%   2023: Replaced deprecated function PeakDetectionProbabilistic.
%   2023: Expanded excess peak rejection functions.
%   2026: Non-default options that errored now run: saturate = false, the
%       OMIT_* flags given explicitly (their sub-parameters are set whenever
%       the criterion runs), peak_amps_hist_prctile, NUM_VOTES_TO_KEEP_PEAK,
%       left_pad_len/right_pad_len, power_env_wlen2, filter_type
%       'GAUSSIAN_MATCHED_FILTER' and 'MULT_MATCHED_FILTER_ENV' (output
%       cropped to the padded length) and 'BYPASS' with saturation. Defaults
%       unchanged.
%   2026: Multichannel input: the peak search ran over the interleaved
%       channels; multichannel peaks are now the peaks of the multilead power
%       envelope (single-channel results unchanged). New MULTILEAD_MODE 'EIG'
%       and 'EIG-ENV' (principal components of the QRS-band leads).
%   2026: OMIT_LOW_POWER_BEATS: the STD of zero-padded boundary beats is
%       rescaled by sqrt((event_width-1)/(num_non_zeros-1)).
%       OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC kept the most impacted beats (the
%       opposite of its name); it now omits them (the detected peaks were
%       unchanged on the test records; qrs_likelihood rises at the R peaks),
%       and its settings are params fields. The 'BEAT-STD' vote has its own
%       flag OMIT_BEAT_STD_OUTLIER_BEATS (it shared OMIT_LOW_CORRCOEF_BEATS
%       with the 'CORRCOEF' vote). Help rewritten.
%   2026: filter_type 'WAVELET': the analysis (modwt) now uses wden_type as
%       the synthesis (imodwt) does; it always used 'sym4' (default unchanged).
%   2026: New HRV_INCR_CANDIDATE ('SNR', default and unchanged, or 'RR'): the
%       beat tested by OMIT_BEAT_HRV_INCR_BEATS (help: measured effect).
%   2026 (v5.1.0): A record or segment that is constant on every channel
%       returns no peaks, and a constant channel of a multichannel record is
%       no longer turned into NaN by the matched-filter enhancement (both
%       errored with "Expected input signal to be finite."; a zero segment
%       stopped peak_det_likelihood_long_recs). PEAK_SIGN,
%       envelope_to_peak_search_wlen, weight_OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC
%       and weight_OMIT_LOW_AMP_PEAKS_PRCTL_FRAC given empty take their
%       defaults, as the help says (they errored).
%
% Authors:
%   Reza Sameni, 2009-2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

% Read the input parameters (missing or empty fields take their defaults)

if (size(data, 2) / fs) > 60.0
    warning(['The signal is ', num2str((size(data, 2) / fs), '%.1f'), 's long; consider using peak_det_likelihood_long_recs for this signal, which supports segment-wise R-peak detection.']);
end

% use default values when no parameters are set
if nargin > 2
    params = varargin{1};
else
    params = [];
end

if ~isfield(params, 'verbose') || isempty(params.verbose)
    params.verbose = false;
end
if params.verbose
    disp('Operating in verbose mode. Default settings will be displayed.')
end

if ~isfield(params, 'PLOT_DIAGNOSTIC') || isempty(params.PLOT_DIAGNOSTIC)
    params.PLOT_DIAGNOSTIC = false;
end
if params.PLOT_DIAGNOSTIC
    disp('Operating in diagnostic plot mode. All peak refinement figures will be plotted.')
end

sig_len = size(data, 2); % signal length

% A record that is constant on every channel (e.g. all zeros: a disconnected
% or blanked stretch) has no peak
if sig_len == 0 || all(max(data, [], 2) == min(data, [], 2))
    peaks = zeros(1, sig_len);
    peak_indexes = zeros(1, 0);
    peak_indexes_consensus = zeros(1, 0);
    qrs_likelihood = zeros(1, sig_len);
    return
end

% Left and right paddings: continuity with neighboring segments and no filter
% transients inside the record
if ~isfield(params, 'left_pad_len') || isempty(params.left_pad_len)
    left_pad_len = round(1.0*fs);
    if params.verbose, disp(['left_pad_len = ', num2str(left_pad_len)]), end
else
    left_pad_len = params.left_pad_len;
end

if ~isfield(params, 'right_pad_len') || isempty(params.right_pad_len)
    right_pad_len = round(1.0*fs);
    if params.verbose, disp(['right_pad_len = ', num2str(right_pad_len)]), end
else
    right_pad_len = params.right_pad_len;
end

if ~isfield(params, 'left_pad') || isempty(params.left_pad)
    left_pad = zeros(size(data, 1), left_pad_len);
else
    if size(data, 1) ~= size(params.left_pad, 1)
        error('size(data, 1) ~= size(params.left_pad, 1)');
    end
    left_pad = params.left_pad;
    left_pad_len = size(left_pad, 2);
end

if ~isfield(params, 'right_pad') || isempty(params.right_pad)
    if params.verbose, disp(['right_pad_len = ', num2str(right_pad_len)]), end
    right_pad = zeros(size(data, 1), right_pad_len);
else
    if size(data, 1) ~= size(params.right_pad, 1)
        error('size(data, 1) ~= size(params.left_pad, 1)');
    end
    right_pad = params.right_pad;
    % right_pad_len = size(right_pad, 2);
end

data_padded = [left_pad, data, right_pad];

% Multilead reduction to the principal components of the QRS-band leads
% (MULTILEAD_MODE 'EIG' or 'EIG-ENV')
if ~isfield(params, 'MULTILEAD_MODE') || isempty(params.MULTILEAD_MODE)
    params.MULTILEAD_MODE = 'ENV';
    if params.verbose, disp(['params.MULTILEAD_MODE = ', params.MULTILEAD_MODE]), end
end
if ~any(strcmp(params.MULTILEAD_MODE, {'ENV', 'EIG', 'EIG-ENV'}))
    error('peak_det_likelihood:MULTILEAD_MODE', 'params.MULTILEAD_MODE must be ''ENV'', ''EIG'' or ''EIG-ENV''');
end
if size(data, 1) > 1 && ~strcmp(params.MULTILEAD_MODE, 'ENV')
    if ~isfield(params, 'NUM_EIG_COMPONENTS') || isempty(params.NUM_EIG_COMPONENTS)
        params.NUM_EIG_COMPONENTS = 1;
        if params.verbose, disp(['params.NUM_EIG_COMPONENTS = ', num2str(params.NUM_EIG_COMPONENTS)]), end
    end
    num_comp = params.NUM_EIG_COMPONENTS;
    if ~isscalar(num_comp) || num_comp ~= round(num_comp) || num_comp < 1 || num_comp > size(data, 1)
        error('peak_det_likelihood:NUM_EIG_COMPONENTS', 'params.NUM_EIG_COMPONENTS must be an integer between 1 and the number of channels');
    end
    if strcmp(params.MULTILEAD_MODE, 'EIG') && num_comp ~= 1
        error('peak_det_likelihood:NUM_EIG_COMPONENTS', 'params.NUM_EIG_COMPONENTS applies to MULTILEAD_MODE ''EIG-ENV''; ''EIG'' uses the first component only');
    end
    [qrs_band, params] = preprocess_filter(data_padded, fs, sig_len, params);
    [V, params] = principal_axes(qrs_band(:, left_pad_len + 1 : left_pad_len + sig_len), params, num_comp);
    data = V' * data;
    left_pad = V' * left_pad;
    right_pad = V' * right_pad;
    data_padded = V' * data_padded;
    if strcmp(params.MULTILEAD_MODE, 'EIG-ENV')
        params.PEAK_SIGN = 'ABS'; % envelope of one component = its square: polarity-free
    end
end

% QRS enhancement: band-limit every channel to remove the baseline, P and T waves
[data_filtered_padded, params] = preprocess_filter(data_padded, fs, sig_len, params);

% Residual (out-of-band content without its baseline): a noise reference for the
% candidate level
data_residual_padded = data_padded - data_filtered_padded;
if ~isfield(params, 'f_baseline_cutoff') || isempty(params.f_baseline_cutoff)
    params.f_baseline_cutoff = 0.5;
    if params.verbose, disp(['params.f_baseline_cutoff = ', num2str(params.f_baseline_cutoff)]), end
end
data_residual_padded = data_residual_padded - lp_filter_zero_phase(data_residual_padded, params.f_baseline_cutoff/fs);

% Saturate the channels at sat_k_sigma times their STD, so that artifact spikes
% cannot dominate the envelopes
if ~isfield(params, 'saturate') || isempty(params.saturate)
    params.saturate = 1;
    if params.verbose, disp(['params.saturate = ', num2str(params.saturate)]), end
end
if isequal(params.saturate, 1)
    if ~isfield(params, 'sat_k_sigma') || isempty(params.sat_k_sigma)
        params.sat_k_sigma = 8.0;
        if params.verbose, disp(['params.sat_k_sigma = ', num2str(params.sat_k_sigma)]), end
    end
    data_filtered_padded = saturation_tanh(data_filtered_padded, params.sat_k_sigma, 'ksigma');
    data_residual_padded = saturation_tanh(data_residual_padded, params.sat_k_sigma, 'ksigma');
end

% Power envelope, stage 1: RMS over the channels, smoothed by a zero-phase
% moving average of power_env_wlen
if ~isfield(params, 'power_env_wlen') || isempty(params.power_env_wlen)
    params.power_env_wlen = 0.025;
    if params.verbose, disp(['params.power_env_wlen = ', num2str(params.power_env_wlen)]), end
end
% signal power
power_env_wlen = ceil(params.power_env_wlen * fs);
data_filtered = data_filtered_padded(:, left_pad_len + 1 : left_pad_len + sig_len);

% disp(length(data_filtered_padded))
% figure
% plot(sqrt(mean(data_filtered_padded.^2, 1)))
% grid

data_filtered_env1_padded = filtfilt(ones(power_env_wlen, 1), power_env_wlen, sqrt(mean(data_filtered_padded.^2, 1)));
data_filtered_env1 = data_filtered_env1_padded(left_pad_len + 1 : left_pad_len + sig_len);

% residual power
data_residual = data_residual_padded(:, left_pad_len + 1 : left_pad_len + sig_len);
data_residual_env1_padded = filtfilt(ones(power_env_wlen, 1), power_env_wlen, sqrt(mean(data_residual_padded.^2, 1)));
% data_residual_env1 = data_residual_env1_padded(left_pad_len + 1 : left_pad_len + sig_len);

% Power envelope, stage 2: geometric mean with a longer-window envelope
if ~isfield(params, 'two_stage_env') || isempty(params.two_stage_env)
    params.two_stage_env = true;
    if params.verbose, disp(['params.two_stage_env = ', num2str(params.two_stage_env)]), end
end
if isequal(params.two_stage_env, 1)
    if ~isfield(params, 'power_env_wlen2') || isempty(params.power_env_wlen2)
        params.power_env_wlen2 = 0.075;
        if params.verbose, disp(['   params.power_env_wlen2 = ', num2str(params.power_env_wlen2)]), end
    end
    % signal power
    power_env_wlen2 = ceil(params.power_env_wlen2 * fs);
    data_filtered_env2_padded = filtfilt(ones(power_env_wlen2, 1), power_env_wlen2, sqrt(mean(data_filtered_padded.^2, 1)));
    data_filtered_env2 = data_filtered_env2_padded(left_pad_len + 1 : left_pad_len + sig_len);
    % residual power
    data_residual_env2_padded = filtfilt(ones(power_env_wlen2, 1), power_env_wlen2, sqrt(mean(data_residual_padded.^2, 1)));
    % data_residual_env2 = data_residual_env2_padded(left_pad_len + 1 : left_pad_len + sig_len);
    % signal power combined (two stages)
    data_filtered_env_padded = sqrt(abs(data_filtered_env1_padded .* data_filtered_env2_padded));
    data_filtered_env = sqrt(abs(data_filtered_env1 .* data_filtered_env2));

    % residual power combined (two stages)
    data_residual_env_padded = sqrt(abs(data_residual_env1_padded .* data_residual_env2_padded));
    % data_residual_env = sqrt(abs(data_residual_env1 .* data_residual_env2));
    
    if params.PLOT_DIAGNOSTIC
        figure
        plot(data')
        hold on
        plot(data_filtered')
        plot(data_filtered_env1)
        plot(data_filtered_env2)
        plot(data_filtered_env)
        grid
        legend({'data', 'data_filtered', 'data_filtered_env1', 'data_filtered_env2', 'data_filtered_env'}, 'interpreter', 'none')
        set(gca, 'fontsize', 18)
        title('signal envelope estimates')
    end
else
    data_filtered_env = data_filtered_env1;
    data_filtered_env_padded = data_filtered_env1_padded;

    % data_residual_env = data_residual_env1;
    data_residual_env_padded = data_residual_env1_padded;
end

% Channel means of the input and of the QRS-band signal, used by the
% morphology-based refinement criteria
% data_filtered_mn_all_channels = mean(data_filtered, 1);
data_mn_all_channels_padded = mean(data_padded, 1);
data_filtered_mn_all_channels_padded = mean(data_filtered_padded, 1);

% Envelope bumps: the samples above a level set between the upper percentiles of
% the signal envelope and of the residual (noise) envelope
if ~isfield(params, 'power_env_hist_peak_th') || isempty(params.power_env_hist_peak_th)

    if ~isfield(params, 'p_residual_th') || isempty(params.p_residual_th)
        params.p_residual_th = 95.0;
    end
    p_residual = prctile(data_residual_env_padded, params.p_residual_th);

    if ~isfield(params, 'p_signal_th') || isempty(params.p_signal_th)
        params.p_signal_th = 85.0;
    end
    p_signal = prctile(data_filtered_env_padded, params.p_signal_th);
    if p_signal > p_residual
        params.power_env_hist_peak_th = (p_residual + p_signal)/2;
    else
        params.power_env_hist_peak_th  = p_signal;
    end
    if params.verbose, disp(['params.power_env_hist_peak_th = ', num2str(params.power_env_hist_peak_th)]), end
    if params.verbose, disp(['   params.p_residual_th = ', num2str(params.p_residual_th)]), end
    if params.verbose, disp(['   params.p_signal_th = ', num2str(params.p_signal_th)]), end
    if params.verbose, disp(['   p_residual = ', num2str(p_residual)]), end
    if params.verbose, disp(['   p_signal = ', num2str(p_signal)]), end
end
bumps_indexes_padded = refine_peaks_low_amp_peaks_prctile(data_filtered_env_padded, 1:length(data_filtered_env_padded), 'LEVEL', params.power_env_hist_peak_th, params.PLOT_DIAGNOSTIC);
% bumps_indexes_padded = refine_peaks_low_amp_peaks_prctile(data_filtered_env_padded, 1:length(data_filtered_env_padded), 'PRCTILE', params.power_env_hist_peak_th, params.PLOT_DIAGNOSTIC);
bumps_indexes = bumps_indexes_padded - left_pad_len;
bumps_indexes(bumps_indexes < 1) = [];
bumps_indexes(bumps_indexes > sig_len) = [];

% Candidate R-peaks: bump samples that are the envelope maximum within
% +/- min_peak_distance
if ~isfield(params, 'min_peak_distance') || isempty(params.min_peak_distance)
    params.min_peak_distance = 0.2;
    if params.verbose, disp(['params.min_peak_distance = ', num2str(params.min_peak_distance)]), end
end
rpeak_search_half_wlen = floor(fs * params.min_peak_distance);
env_pk_detect_mode = 'POS';
if params.verbose, disp(['env_pk_detect_mode = ', env_pk_detect_mode]), end
peak_indexes_padded = refine_peaks_too_close_low_amp(data_filtered_env_padded, bumps_indexes_padded, rpeak_search_half_wlen, env_pk_detect_mode, params.PLOT_DIAGNOSTIC);
peak_indexes = peak_indexes_padded - left_pad_len;
peak_indexes(peak_indexes < 1) = [];
peak_indexes(peak_indexes > sig_len) = [];

% % first or last samples are not selected as peaks
% if peak_indexes(1) == 1
%     peak_indexes = peak_indexes(2:end);
% end
%
% if peak_indexes(end) == sig_len
%     peak_indexes = peak_indexes(1:end - 1);
% end

% Matched filter with the robust average beat of each channel; the enhanced
% signal and envelope replace the filtered ones for the refinement
if ~isfield(params, 'ENHANCE_MATCHED_FILTER') || isempty(params.ENHANCE_MATCHED_FILTER)
    params.ENHANCE_MATCHED_FILTER = true;
    if params.verbose, disp(['params.ENHANCE_MATCHED_FILTER = ', num2str(params.ENHANCE_MATCHED_FILTER)]), end
end
if params.ENHANCE_MATCHED_FILTER
    [data_filtered_enhanced_padded, data_filtered_enhanced_env_padded] = signal_specific_matched_filter(data_filtered_padded, peak_indexes_padded);
    data_filtered_enhanced = data_filtered_enhanced_padded(:, left_pad_len + 1 : left_pad_len + sig_len);
    data_filtered_enhanced_env = data_filtered_enhanced_env_padded(:, left_pad_len + 1 : left_pad_len + sig_len);
    if params.PLOT_DIAGNOSTIC
        figure
        plot(data_filtered);
        hold on
        plot(data);
        plot(data_filtered_enhanced);
        plot(data_filtered_enhanced_env);
        grid
        title('matched filter-based signal and envelope enhancement')
    end
    data_filtered = data_filtered_enhanced;
    data_filtered_env = data_filtered_enhanced_env;
    data_filtered_padded = data_filtered_enhanced_padded;
    data_filtered_env_padded = data_filtered_enhanced_env_padded;
    data_mn_all_channels_padded = mean(data_padded, 1);
    data_filtered_mn_all_channels_padded = mean(data_filtered_padded, 1);
end

% Refinement by weighted vote: row 1 of peaks_all_method holds the unrefined
% candidates, every enabled criterion adds the row of the peaks it keeps
peaks_all_method = zeros(1, sig_len);
peaks_all_method(peak_indexes) = 1;
if ~isfield(params, 'weight_base_method') || isempty(params.weight_base_method)
    params.weight_base_method = 2.0;
    if params.verbose, disp(['params.weight_base_method = ', num2str(params.weight_base_method)]), end
end
consensus_weights = params.weight_base_method;
refinement_methods = {'PRE_REFINEMENT'};

if ~isfield(params, 'REFINE_PEAKS') || isempty(params.REFINE_PEAKS)
    params.REFINE_PEAKS = true;
    if params.verbose, disp(['params.REFINE_PEAKS = ', num2str(params.REFINE_PEAKS)]), end
end
if params.REFINE_PEAKS && length(peak_indexes) > 1

    % Beats whose power the QRS filter removed the most (T waves, artifacts)
    if ~isfield(params, 'OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC') || isempty(params.OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC)
        params.OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC = true;
        if params.verbose, disp(['params.OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC = ', num2str(params.OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC)]), end
    end
    if params.OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC
        if ~isfield(params, 'impacted_beats_low_cutoff') || isempty(params.impacted_beats_low_cutoff)
            params.impacted_beats_low_cutoff = 3.0; % Hz
            if params.verbose, disp(['params.impacted_beats_low_cutoff = ', num2str(params.impacted_beats_low_cutoff)]), end
        end
        if ~isfield(params, 'impacted_beats_high_cutoff') || isempty(params.impacted_beats_high_cutoff)
            params.impacted_beats_high_cutoff = 50.0; % Hz
            if params.verbose, disp(['params.impacted_beats_high_cutoff = ', num2str(params.impacted_beats_high_cutoff)]), end
        end
        if ~isfield(params, 'pre_to_post_filter_power_ratio_th') || isempty(params.pre_to_post_filter_power_ratio_th)
            params.pre_to_post_filter_power_ratio_th = 3.0;
            if params.verbose, disp(['params.pre_to_post_filter_power_ratio_th = ', num2str(params.pre_to_post_filter_power_ratio_th)]), end
        end
        if ~isfield(params, 'impacted_beats_power_prctile') || isempty(params.impacted_beats_power_prctile)
            params.impacted_beats_power_prctile = 90.0;
            if params.verbose, disp(['params.impacted_beats_power_prctile = ', num2str(params.impacted_beats_power_prctile)]), end
        end
        if ~isfield(params, 'impacted_beats_power_prctile_frac') || isempty(params.impacted_beats_power_prctile_frac)
            params.impacted_beats_power_prctile_frac = 0.25;
            if params.verbose, disp(['params.impacted_beats_power_prctile_frac = ', num2str(params.impacted_beats_power_prctile_frac)]), end
        end
        pparams.ff_low_cutoff = params.impacted_beats_low_cutoff/fs;
        pparams.ff_high_cutoff = min(0.5, params.impacted_beats_high_cutoff/fs);
        pparams.pre_to_post_filter_power_ratio_th = params.pre_to_post_filter_power_ratio_th;
        pparams.percentile = params.impacted_beats_power_prctile;
        pparams.percentile_fraction = params.impacted_beats_power_prctile_frac;
        [~, peaks_OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC] = refine_peaks_filter_energy_impacted_beats(data_mn_all_channels_padded, data_filtered_mn_all_channels_padded, peak_indexes_padded, pparams);
        peaks_OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC = peaks_OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC(left_pad_len + 1 : left_pad_len + sig_len);
        peaks_all_method = cat(1, peaks_all_method, peaks_OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC);
        refinement_methods = cat(2, refinement_methods, 'OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC');
        if ~isfield(params, 'weight_OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC') || isempty(params.weight_OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC)
            params.weight_OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC = 1.0;
            if params.verbose, disp(['params.weight_OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC = ', num2str(params.weight_OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC)]), end
        end
        consensus_weights = cat(2, consensus_weights, params.weight_OMIT_BEATS_MOST_IMPACTED_BY_PRE_PROC);
    end

    % Envelope peaks far below the upper peak amplitudes
    if ~isfield(params, 'OMIT_LOW_AMP_PEAKS_PRCTL_FRAC') || isempty(params.OMIT_LOW_AMP_PEAKS_PRCTL_FRAC)
        params.OMIT_LOW_AMP_PEAKS_PRCTL_FRAC = true;
        if params.verbose, disp(['params.OMIT_LOW_AMP_PEAKS_PRCTL_FRAC = ', num2str(params.OMIT_LOW_AMP_PEAKS_PRCTL_FRAC)]), end
    end
    if params.OMIT_LOW_AMP_PEAKS_PRCTL_FRAC
        pparams.percentile = 90.0;
        pparams.percentile_fraction = 0.3;
        if params.verbose, disp(['   pparams.percentile = ', num2str(pparams.percentile)]), end
        if params.verbose, disp(['   pparams.percentile_fraction = ', num2str(pparams.percentile_fraction)]), end
        [~, peaks_OMIT_LOW_AMP_PEAKS_PRCTL_FRAC] = refine_peaks_low_amp_peaks_prctile_fraction(data_filtered_env, peak_indexes, pparams, params.PLOT_DIAGNOSTIC);
        peaks_all_method = cat(1, peaks_all_method, peaks_OMIT_LOW_AMP_PEAKS_PRCTL_FRAC);
        refinement_methods = cat(2, refinement_methods, 'OMIT_LOW_AMP_PEAKS_PRCTL_FRAC');
        if ~isfield(params, 'weight_OMIT_LOW_AMP_PEAKS_PRCTL_FRAC') || isempty(params.weight_OMIT_LOW_AMP_PEAKS_PRCTL_FRAC)
            params.weight_OMIT_LOW_AMP_PEAKS_PRCTL_FRAC = 1.0;
            if params.verbose, disp(['params.weight_OMIT_LOW_AMP_PEAKS_PRCTL_FRAC = ', num2str(params.weight_OMIT_LOW_AMP_PEAKS_PRCTL_FRAC)]), end
        end
        consensus_weights = cat(2, consensus_weights, params.weight_OMIT_LOW_AMP_PEAKS_PRCTL_FRAC);
    end

    % Beats of low power (STD) compared with the stronger beats
    if ~isfield(params, 'OMIT_LOW_POWER_BEATS') || isempty(params.OMIT_LOW_POWER_BEATS)
        params.OMIT_LOW_POWER_BEATS = true;
        if params.verbose, disp(['params.OMIT_LOW_POWER_BEATS = ', num2str(params.OMIT_LOW_POWER_BEATS)]), end
    end
    if params.OMIT_LOW_POWER_BEATS
        % max_amp_k_sigma = 2.0;
        pparams.beat_std_med_frac_th = 0.5;
        pparams.max_amp_prctile = 90.0;
        if params.verbose, disp(['   pparams.beat_std_med_frac_th = ', num2str(pparams.beat_std_med_frac_th)]), end
        if params.verbose, disp(['   pparams.max_amp_prctile = ', num2str(pparams.max_amp_prctile)]), end
        % peak_indexes_refined = refine_peaks_low_power_beats(data_filtered_env, peak_indexes, max_amp_k_sigma, beat_std_med_frac_th, params.PLOT_DIAGNOSTIC);
        [~, peaks_OMIT_LOW_POWER_BEATS] = refine_peaks_low_power_beats(data_filtered_mn_all_channels_padded, peak_indexes_padded, pparams.max_amp_prctile, pparams.beat_std_med_frac_th, params.PLOT_DIAGNOSTIC);
        peaks_OMIT_LOW_POWER_BEATS = peaks_OMIT_LOW_POWER_BEATS(left_pad_len + 1 : left_pad_len + sig_len);

        peaks_all_method = cat(1, peaks_all_method, peaks_OMIT_LOW_POWER_BEATS);
        refinement_methods = cat(2, refinement_methods, 'OMIT_LOW_POWER_BEATS');
        if ~isfield(params, 'weight_OMIT_LOW_POWER_BEATS') || isempty(params.weight_OMIT_LOW_POWER_BEATS)
            params.weight_OMIT_LOW_POWER_BEATS = 1.0;
            if params.verbose, disp(['params.weight_OMIT_LOW_POWER_BEATS = ', num2str(params.weight_OMIT_LOW_POWER_BEATS)]), end
        end
        consensus_weights = cat(2, consensus_weights, params.weight_OMIT_LOW_POWER_BEATS);
    end

    % Beats negatively correlated, on average, with the other beats
    if ~isfield(params, 'OMIT_NEG_CORRCOEF_BEATS') || isempty(params.OMIT_NEG_CORRCOEF_BEATS)
        params.OMIT_NEG_CORRCOEF_BEATS = true;
        if params.verbose, disp(['params.OMIT_NEG_CORRCOEF_BEATS = ', num2str(params.OMIT_NEG_CORRCOEF_BEATS)]), end
    end
    if params.OMIT_NEG_CORRCOEF_BEATS
        [~, peaks_OMIT_NEG_CORRCOEF_BEATS] = refine_peaks_waveform_similarity(data_filtered_mn_all_channels_padded, peak_indexes_padded, [], 'NEG-CORR', params.PLOT_DIAGNOSTIC);
        peaks_OMIT_NEG_CORRCOEF_BEATS = peaks_OMIT_NEG_CORRCOEF_BEATS(left_pad_len + 1 : left_pad_len + sig_len);

        peaks_all_method = cat(1, peaks_all_method, peaks_OMIT_NEG_CORRCOEF_BEATS);
        refinement_methods = cat(2, refinement_methods, 'OMIT_NEG_CORRCOEF_BEATS');
        if ~isfield(params, 'weight_OMIT_NEG_CORRCOEF_BEATS') || isempty(params.weight_OMIT_NEG_CORRCOEF_BEATS)
            params.weight_OMIT_NEG_CORRCOEF_BEATS = 1.0;
            if params.verbose, disp(['params.weight_OMIT_NEG_CORRCOEF_BEATS = ', num2str(params.weight_OMIT_NEG_CORRCOEF_BEATS)]), end
        end
        consensus_weights = cat(2, consensus_weights, params.weight_OMIT_NEG_CORRCOEF_BEATS);
    end

    % Beats whose mean envelope correlation coefficient with the others is an
    % outlier ('BEAT-STD'); OMIT_LOW_CORRCOEF_BEATS and its weight, when given,
    % serve as defaults for backward compatibility
    if ~isfield(params, 'OMIT_BEAT_STD_OUTLIER_BEATS') || isempty(params.OMIT_BEAT_STD_OUTLIER_BEATS)
        if isfield(params, 'OMIT_LOW_CORRCOEF_BEATS') && ~isempty(params.OMIT_LOW_CORRCOEF_BEATS)
            params.OMIT_BEAT_STD_OUTLIER_BEATS = params.OMIT_LOW_CORRCOEF_BEATS;
        else
            params.OMIT_BEAT_STD_OUTLIER_BEATS = true;
        end
        if params.verbose, disp(['params.OMIT_BEAT_STD_OUTLIER_BEATS = ', num2str(params.OMIT_BEAT_STD_OUTLIER_BEATS)]), end
    end
    if params.OMIT_BEAT_STD_OUTLIER_BEATS
        pparams.k_sigma = 3.0;
        if params.verbose, disp(['   pparams.k_sigma = ', num2str(pparams.k_sigma)]), end
        [~, peaks_OMIT_BEAT_STD_OUTLIER_BEATS] = refine_peaks_waveform_similarity(data_filtered_env_padded, peak_indexes_padded, pparams, 'BEAT-STD', params.PLOT_DIAGNOSTIC);
        %[~, peaks_OMIT_BEAT_STD_OUTLIER_BEATS] = refine_peaks_waveform_similarity(data_filtered_mn_all_channels_padded, peak_indexes_padded, pparams, 'BEAT-STD', params.PLOT_DIAGNOSTIC);
        peaks_OMIT_BEAT_STD_OUTLIER_BEATS = peaks_OMIT_BEAT_STD_OUTLIER_BEATS(left_pad_len + 1 : left_pad_len + sig_len);

        peaks_all_method = cat(1, peaks_all_method, peaks_OMIT_BEAT_STD_OUTLIER_BEATS);
        refinement_methods = cat(2, refinement_methods, 'OMIT_BEAT_STD_OUTLIER_BEATS');
        if ~isfield(params, 'weight_OMIT_BEAT_STD_OUTLIER_BEATS') || isempty(params.weight_OMIT_BEAT_STD_OUTLIER_BEATS)
            if isfield(params, 'weight_OMIT_LOW_CORRCOEF_BEATS') && ~isempty(params.weight_OMIT_LOW_CORRCOEF_BEATS)
                params.weight_OMIT_BEAT_STD_OUTLIER_BEATS = params.weight_OMIT_LOW_CORRCOEF_BEATS;
            else
                params.weight_OMIT_BEAT_STD_OUTLIER_BEATS = 1.0;
            end
            if params.verbose, disp(['params.weight_OMIT_BEAT_STD_OUTLIER_BEATS = ', num2str(params.weight_OMIT_BEAT_STD_OUTLIER_BEATS)]), end
        end
        consensus_weights = cat(2, consensus_weights, params.weight_OMIT_BEAT_STD_OUTLIER_BEATS);
    end

    % Beats of low median correlation (inner product) with the other beats
    if ~isfield(params, 'OMIT_LOW_CORR_BEATS') || isempty(params.OMIT_LOW_CORR_BEATS)
        params.OMIT_LOW_CORR_BEATS = true;
        if params.verbose, disp(['params.OMIT_LOW_CORR_BEATS = ', num2str(params.OMIT_LOW_CORR_BEATS)]), end
    end
    if params.OMIT_LOW_CORR_BEATS
        pparams.percentile = 90.0;
        pparams.percentile_fraction = 0.3;
        if params.verbose, disp(['   pparams.percentile = ', num2str(pparams.percentile)]), end
        if params.verbose, disp(['   pparams.percentile_fraction = ', num2str(pparams.percentile_fraction)]), end
        [~, peaks_OMIT_LOW_CORR_BEATS] = refine_peaks_waveform_similarity(data_filtered_mn_all_channels_padded, peak_indexes_padded, pparams, 'CORR', params.PLOT_DIAGNOSTIC);
        peaks_OMIT_LOW_CORR_BEATS = peaks_OMIT_LOW_CORR_BEATS(left_pad_len + 1 : left_pad_len + sig_len);

        peaks_all_method = cat(1, peaks_all_method, peaks_OMIT_LOW_CORR_BEATS);
        refinement_methods = cat(2, refinement_methods, 'OMIT_LOW_CORR_BEATS');
        if ~isfield(params, 'weight_OMIT_LOW_CORR_BEATS') || isempty(params.weight_OMIT_LOW_CORR_BEATS)
            params.weight_OMIT_LOW_CORR_BEATS = 1.0;
            if params.verbose, disp(['params.weight_OMIT_LOW_CORR_BEATS = ', num2str(params.weight_OMIT_LOW_CORR_BEATS)]), end
        end
        consensus_weights = cat(2, consensus_weights, params.weight_OMIT_LOW_CORR_BEATS);
    end

    % Beats of low median correlation coefficient with the other beats ('CORRCOEF')
    if ~isfield(params, 'OMIT_LOW_CORRCOEF_BEATS') || isempty(params.OMIT_LOW_CORRCOEF_BEATS)
        params.OMIT_LOW_CORRCOEF_BEATS = true;
        if params.verbose, disp(['params.OMIT_LOW_CORRCOEF_BEATS = ', num2str(params.OMIT_LOW_CORRCOEF_BEATS)]), end
    end
    if params.OMIT_LOW_CORRCOEF_BEATS
        pparams.percentile = 90.0;
        pparams.percentile_fraction = 0.3;
        if params.verbose, disp(['   pparams.percentile = ', num2str(pparams.percentile)]), end
        if params.verbose, disp(['   pparams.percentile_fraction = ', num2str(pparams.percentile_fraction)]), end
        [~, peaks_OMIT_LOW_CORRCOEF_BEATS] = refine_peaks_waveform_similarity(data_filtered_mn_all_channels_padded, peak_indexes_padded, pparams, 'CORRCOEF', params.PLOT_DIAGNOSTIC);
        peaks_OMIT_LOW_CORRCOEF_BEATS = peaks_OMIT_LOW_CORRCOEF_BEATS(left_pad_len + 1 : left_pad_len + sig_len);

        peaks_all_method = cat(1, peaks_all_method, peaks_OMIT_LOW_CORRCOEF_BEATS);
        refinement_methods = cat(2, refinement_methods, 'OMIT_LOW_CORRCOEF_BEATS');
        if ~isfield(params, 'weight_OMIT_LOW_CORRCOEF_BEATS') || isempty(params.weight_OMIT_LOW_CORRCOEF_BEATS)
            params.weight_OMIT_LOW_CORRCOEF_BEATS = 1.0;
            if params.verbose, disp(['params.weight_OMIT_LOW_CORRCOEF_BEATS = ', num2str(params.weight_OMIT_LOW_CORRCOEF_BEATS)]), end
        end
        consensus_weights = cat(2, consensus_weights, params.weight_OMIT_LOW_CORRCOEF_BEATS);
    end

    % Envelope peaks below a given percentile of the envelope peak amplitudes
    if ~isfield(params, 'OMIT_LOW_AMP_PEAKS_PRCTL_ABS') || isempty(params.OMIT_LOW_AMP_PEAKS_PRCTL_ABS)
        params.OMIT_LOW_AMP_PEAKS_PRCTL_ABS = true;
        if params.verbose, disp('params.OMIT_LOW_AMP_PEAKS_PRCTL_ABS = true'), end
    end
    if params.OMIT_LOW_AMP_PEAKS_PRCTL_ABS
        if ~isfield(params, 'peak_amps_hist_prctile') || isempty(params.peak_amps_hist_prctile)
            pparams.peak_amps_hist_prctile = 25.0;
            if params.verbose, disp('   pparams.peak_amps_hist_prctile = 25.0'), end
        else
            pparams.peak_amps_hist_prctile = params.peak_amps_hist_prctile;
        end
        [~, peaks_OMIT_LOW_AMP_PEAKS_PRCTL_ABS] = refine_peaks_low_amp_peaks_prctile(data_filtered_env_padded, peak_indexes_padded, 'PRCTILE', pparams.peak_amps_hist_prctile, params.PLOT_DIAGNOSTIC);
        peaks_OMIT_LOW_AMP_PEAKS_PRCTL_ABS = peaks_OMIT_LOW_AMP_PEAKS_PRCTL_ABS(left_pad_len + 1 : left_pad_len + sig_len);

        peaks_all_method = cat(1, peaks_all_method, peaks_OMIT_LOW_AMP_PEAKS_PRCTL_ABS);
        refinement_methods = cat(2, refinement_methods, 'OMIT_LOW_AMP_PEAKS_PRCTL_ABS');
        if ~isfield(params, 'weight_OMIT_LOW_AMP_PEAKS_PRCTL_ABS') || isempty(params.weight_OMIT_LOW_AMP_PEAKS_PRCTL_ABS)
            params.weight_OMIT_LOW_AMP_PEAKS_PRCTL_ABS = 1.0;
            if params.verbose, disp(['params.weight_OMIT_LOW_AMP_PEAKS_PRCTL_ABS = ', num2str(params.weight_OMIT_LOW_AMP_PEAKS_PRCTL_ABS)]), end
        end
        consensus_weights = cat(2, consensus_weights, params.weight_OMIT_LOW_AMP_PEAKS_PRCTL_ABS);
    end

    % Beats whose removal reduces the RR-interval STD (heart-rate outliers)
    if ~isfield(params, 'OMIT_BEAT_HRV_INCR_BEATS') || isempty(params.OMIT_BEAT_HRV_INCR_BEATS)
        params.OMIT_BEAT_HRV_INCR_BEATS = true;
        if params.verbose, disp(['params.OMIT_BEAT_HRV_INCR_BEATS = ', num2str(params.OMIT_BEAT_HRV_INCR_BEATS)]), end
    end
    if params.OMIT_BEAT_HRV_INCR_BEATS
        mmode = 'HEARTRATE'; % 'MORPHOLOGY' or 'HEARTRATE' or 'MORPHOLOGY-HEARTRATE'
        if params.verbose, disp(['   mmode = ', mmode]), end
        if ~isfield(params, 'HRV_INCR_CANDIDATE') || isempty(params.HRV_INCR_CANDIDATE)
            params.HRV_INCR_CANDIDATE = 'SNR';
            if params.verbose, disp(['params.HRV_INCR_CANDIDATE = ', params.HRV_INCR_CANDIDATE]), end
        end
        if ~any(strcmp(params.HRV_INCR_CANDIDATE, {'SNR', 'RR'}))
            error('peak_det_likelihood:HRV_INCR_CANDIDATE', 'params.HRV_INCR_CANDIDATE must be ''SNR'' or ''RR''');
        end
        % [~, peaks_OMIT_BEAT_HRV_INCR_BEATS] = refine_peaks_low_snr_beats(data_filtered_mn_all_channels_padded, peak_indexes_padded, mmode, params.PLOT_DIAGNOSTIC);
        [~, peaks_OMIT_BEAT_HRV_INCR_BEATS] = refine_peaks_low_snr_beats(data_filtered_env_padded, peak_indexes_padded, mmode, params.PLOT_DIAGNOSTIC, params.HRV_INCR_CANDIDATE);
        peaks_OMIT_BEAT_HRV_INCR_BEATS = peaks_OMIT_BEAT_HRV_INCR_BEATS(left_pad_len + 1 : left_pad_len + sig_len);

        peaks_all_method = cat(1, peaks_all_method, peaks_OMIT_BEAT_HRV_INCR_BEATS);
        refinement_methods = cat(2, refinement_methods, 'OMIT_BEAT_HRV_INCR_BEATS');
        if ~isfield(params, 'weight_OMIT_BEAT_HRV_INCR_BEATS') || isempty(params.weight_OMIT_BEAT_HRV_INCR_BEATS)
            params.weight_OMIT_BEAT_HRV_INCR_BEATS = 3.0;
            if params.verbose, disp(['params.weight_OMIT_BEAT_HRV_INCR_BEATS = ', num2str(params.weight_OMIT_BEAT_HRV_INCR_BEATS)]), end
        end
        consensus_weights = cat(2, consensus_weights, params.weight_OMIT_BEAT_HRV_INCR_BEATS);
    end

    % Beats whose removal raises the average-beat SNR (morphology outliers)
    if ~isfield(params, 'OMIT_BEAT_SNR_REDUC_BEATS') || isempty(params.OMIT_BEAT_SNR_REDUC_BEATS)
        params.OMIT_BEAT_SNR_REDUC_BEATS = true;
        if params.verbose, disp(['params.OMIT_BEAT_SNR_REDUC_BEATS = ', num2str(params.OMIT_BEAT_SNR_REDUC_BEATS)]), end
    end
    if params.OMIT_BEAT_SNR_REDUC_BEATS
        mmode = 'MORPHOLOGY'; % 'MORPHOLOGY' or 'HEARTRATE' or 'MORPHOLOGY-HEARTRATE'
        if params.verbose, disp(['   mmode = ', mmode]), end
        [~, peaks_OMIT_BEAT_SNR_REDUC_BEATS] = refine_peaks_low_snr_beats(data_filtered_mn_all_channels_padded, peak_indexes_padded, mmode, params.PLOT_DIAGNOSTIC, 'SNR');
        % [~, peaks_OMIT_BEAT_SNR_REDUC_BEATS] = refine_peaks_low_snr_beats(data_filtered_env_padded, peak_indexes_padded, mmode, params.PLOT_DIAGNOSTIC);
        peaks_OMIT_BEAT_SNR_REDUC_BEATS = peaks_OMIT_BEAT_SNR_REDUC_BEATS(left_pad_len + 1 : left_pad_len + sig_len);

        peaks_all_method = cat(1, peaks_all_method, peaks_OMIT_BEAT_SNR_REDUC_BEATS);
        refinement_methods = cat(2, refinement_methods, 'OMIT_BEAT_SNR_REDUC_BEATS');
        if ~isfield(params, 'weight_OMIT_BEAT_SNR_REDUC_BEATS') || isempty(params.weight_OMIT_BEAT_SNR_REDUC_BEATS)
            params.weight_OMIT_BEAT_SNR_REDUC_BEATS = 1.0;
            if params.verbose, disp(['params.weight_OMIT_BEAT_SNR_REDUC_BEATS = ', num2str(params.weight_OMIT_BEAT_SNR_REDUC_BEATS)]), end
        end
        consensus_weights = cat(2, consensus_weights, params.weight_OMIT_BEAT_SNR_REDUC_BEATS);
    end

    % Envelope peaks more than k_sigma STDs from the mean peak amplitude
    if ~isfield(params, 'OMIT_HIGH_STD_AMP') || isempty(params.OMIT_HIGH_STD_AMP)
        params.OMIT_HIGH_STD_AMP = true;
        if params.verbose, disp(['params.OMIT_HIGH_STD_AMP = ', num2str(params.OMIT_HIGH_STD_AMP)]), end
    end
    if params.OMIT_HIGH_STD_AMP
        pparams.k_sigma = 4.0;
        if params.verbose, disp(['   pparams.k_sigma = ', num2str(pparams.k_sigma)]), end
        [~, peaks_OMIT_HIGH_STD_AMP] = refine_peaks_high_amp_std(data_filtered_env_padded, peak_indexes_padded, pparams.k_sigma, params.PLOT_DIAGNOSTIC);
        peaks_OMIT_HIGH_STD_AMP = peaks_OMIT_HIGH_STD_AMP(left_pad_len + 1 : left_pad_len + sig_len);

        peaks_all_method = cat(1, peaks_all_method, peaks_OMIT_HIGH_STD_AMP);
        refinement_methods = cat(2, refinement_methods, 'OMIT_HIGH_STD_AMP');
        if ~isfield(params, 'weight_OMIT_HIGH_STD_AMP') || isempty(params.weight_OMIT_HIGH_STD_AMP)
            params.weight_OMIT_HIGH_STD_AMP = 1.0;
            if params.verbose, disp(['params.weight_OMIT_HIGH_STD_AMP = ', num2str(params.weight_OMIT_HIGH_STD_AMP)]), end
        end
        consensus_weights = cat(2, consensus_weights, params.weight_OMIT_HIGH_STD_AMP);
    end

    % Consensus: weighted vote fraction (or weighted vote count) of every sample
    num_peak_refinement_algorithms = size(peaks_all_method, 1);

    if isfield(params, 'NUM_VOTES_TO_KEEP_PEAK') && isfield(params, 'CONSENSUS_WEIGHTS_THRESHOLD') && ~isempty(params.NUM_VOTES_TO_KEEP_PEAK) && ~isempty(params.CONSENSUS_WEIGHTS_THRESHOLD)
        warning('params.NUM_VOTES_TO_KEEP_PEAK and params.CONSENSUS_WEIGHTS_THRESHOLD may not be set together; using only params.CONSENSUS_WEIGHTS_THRESHOLD');
    end

    if (~isfield(params, 'NUM_VOTES_TO_KEEP_PEAK') || isempty(params.NUM_VOTES_TO_KEEP_PEAK)) && (~isfield(params, 'CONSENSUS_WEIGHTS_THRESHOLD') || isempty(params.CONSENSUS_WEIGHTS_THRESHOLD))
        % params.NUM_VOTES_TO_KEEP_PEAK = ceil(num_peak_refinement_algorithms / 2); % majority vote
        params.CONSENSUS_WEIGHTS_THRESHOLD = 0.5; % majority vote
        if params.verbose, disp(['num_peak_refinement_algorithms = ', num2str(num_peak_refinement_algorithms), ', params.CONSENSUS_WEIGHTS_THRESHOLD = ', num2str(params.CONSENSUS_WEIGHTS_THRESHOLD)]), end
    end

    if isfield(params, 'CONSENSUS_WEIGHTS_THRESHOLD') && ~isempty(params.CONSENSUS_WEIGHTS_THRESHOLD)
        if params.CONSENSUS_WEIGHTS_THRESHOLD < 0 || params.CONSENSUS_WEIGHTS_THRESHOLD > 1
            error('params.CONSENSUS_WEIGHTS_THRESHOLD must be between 0 and 1');
        end
        peaks_weighted_average = sum(diag(consensus_weights) * peaks_all_method, 1) / sum(consensus_weights);
        peak_indexes_consensus = find(peaks_weighted_average >= params.CONSENSUS_WEIGHTS_THRESHOLD);
    else % params.NUM_VOTES_TO_KEEP_PEAK is given
        if params.NUM_VOTES_TO_KEEP_PEAK > num_peak_refinement_algorithms
            error('Number of required votes to keep a peak exceeds the number of voting algorithms');
        end
        peaks_consensus = sum(diag(consensus_weights) * peaks_all_method, 1);
        peak_indexes_consensus = find(peaks_consensus >= params.NUM_VOTES_TO_KEEP_PEAK);
    end

else
    peak_indexes_consensus = peak_indexes;
    num_peak_refinement_algorithms = 1;
end


% R-peak likelihood: weighted average of Gaussian bumps at each voter's peaks
if ~isfield(params, 'likelihood_sigma') || isempty(params.likelihood_sigma)
    params.likelihood_sigma = 0.01;
    if params.verbose, disp(['params.likelihood_sigma = ', num2str(params.likelihood_sigma)]), end
end
if ~isfield(params, 'max_likelihood_span') || isempty(params.max_likelihood_span)
    params.max_likelihood_span = 0.1;
    if params.verbose, disp(['params.max_likelihood_span = ', num2str(params.max_likelihood_span)]), end
end
qrs_likelihoods = zeros(num_peak_refinement_algorithms, sig_len);
for kk = 1 : num_peak_refinement_algorithms
    qrs_likelihoods(kk, :) = peak_surrounding_likelihood(sig_len, find(peaks_all_method(kk, :)), fs, 'GAUSSIAN', params.max_likelihood_span, params.likelihood_sigma);
end
qrs_likelihood = sum(diag(consensus_weights) * qrs_likelihoods, 1) / sum(consensus_weights);

% Relocate the envelope peaks to the signal peaks (RETURN_SIGNAL_PEAKS)
if params.PLOT_DIAGNOSTIC
    tt = (0 : size(data, 2) - 1) / fs;
    fg = figure;
    lgnd = {};
    plot(tt, data'); lgnd = cat(2, lgnd, 'data');
    hold on
    plot(tt, data_filtered'); lgnd = cat(2, lgnd, 'data_filtered');
    plot(tt, data_residual'); lgnd = cat(2, lgnd, 'data_residual');
    plot(tt, data_filtered_env); lgnd = cat(2, lgnd, 'data_filtered_env');
    plot(tt(bumps_indexes), data_filtered_env(bumps_indexes), 'go'); lgnd = cat(2, lgnd, 'bumps_indexes');
    plot(tt(peak_indexes), data_filtered_env(peak_indexes), 'rx', 'markersize', 18); lgnd = cat(2, lgnd, 'peak_indexes');
    plot(tt(peak_indexes_consensus), data_filtered_env(peak_indexes_consensus), 'ko', 'markersize', 24); lgnd = cat(2, lgnd, 'peak_indexes_consensus');
end

if ~isfield(params, 'RETURN_SIGNAL_PEAKS') || isempty(params.RETURN_SIGNAL_PEAKS)
    params.RETURN_SIGNAL_PEAKS = true;
    if params.verbose, disp(['params.RETURN_SIGNAL_PEAKS = ', num2str(params.RETURN_SIGNAL_PEAKS )]), end
end
if params.RETURN_SIGNAL_PEAKS
    if ~isfield(params, 'PEAK_SIGN') || isempty(params.PEAK_SIGN)
        params.PEAK_SIGN = 'AUTO';
        if params.verbose, disp(['params.PEAK_SIGN = ', params.PEAK_SIGN]), end
    end
    if ~isfield(params, 'envelope_to_peak_search_wlen') || isempty(params.envelope_to_peak_search_wlen)
        params.envelope_to_peak_search_wlen = 0.1;
        if params.verbose, disp(['   params.envelope_to_peak_search_wlen = ', num2str(params.envelope_to_peak_search_wlen)]), end
    end

    envelope_to_peak_search_wlen = floor(fs * params.envelope_to_peak_search_wlen / 2); % half window, samples

    % The data are masked by boxes around the peaks so that the search cannot
    % leave the neighborhood of its own candidate
    peak_likelihood_boxes = peak_surrounding_likelihood(sig_len, peak_indexes, fs, 'BOX', params.envelope_to_peak_search_wlen, []);
    peak_indexes = find_closest_peaks(data .* peak_likelihood_boxes(ones(size(data_filtered, 1), 1), :), peak_indexes, envelope_to_peak_search_wlen, params.PEAK_SIGN, params.PLOT_DIAGNOSTIC);

    peak_likelihood_boxes = peak_surrounding_likelihood(sig_len, peak_indexes_consensus, fs, 'BOX', params.envelope_to_peak_search_wlen, []);
    peak_indexes_consensus = find_closest_peaks(data .* peak_likelihood_boxes(ones(size(data_filtered, 1), 1), :), peak_indexes_consensus, envelope_to_peak_search_wlen, params.PEAK_SIGN, params.PLOT_DIAGNOSTIC);
end

if params.PLOT_DIAGNOSTIC
    figure(fg)
    plot(tt(peak_indexes), data(peak_indexes), 'mx', 'markersize', 18); lgnd = cat(2, lgnd, 'peak_indexes (post)');
    plot(tt(peak_indexes_consensus), data(peak_indexes_consensus), 'co', 'markersize', 24); lgnd = cat(2, lgnd, 'peak_indexes_consensus (post)');
    grid
    legend(lgnd, 'interpreter', 'none')
    set(gca, 'fontsize', 18)
    title('signal, filtered signal, signal envelope and bumps_indexes (all before refinement)')
    set(gca, 'fontsize', 18)
end

% Optional post-relocation refinement: keep the consensus peaks at the maxima of
% the amplitude-weighted likelihood
if ~isfield(params, 'POST_EXT_LIKELIHOOD_BASED_IMPROVEMENT') || isempty(params.POST_EXT_LIKELIHOOD_BASED_IMPROVEMENT)
    params.POST_EXT_LIKELIHOOD_BASED_IMPROVEMENT = false;
    if params.verbose, disp(['params.POST_EXT_LIKELIHOOD_BASED_IMPROVEMENT = ', num2str(params.POST_EXT_LIKELIHOOD_BASED_IMPROVEMENT)]), end
end
if params.POST_EXT_LIKELIHOOD_BASED_IMPROVEMENT
    likelihood_threshold = 0.4;
    if params.verbose, disp(['   likelihood_threshold = ', num2str(likelihood_threshold)]), end
    peak_indexes_consensus = refine_peaks_low_likelihood(data_filtered, peak_indexes_consensus, qrs_likelihood, likelihood_threshold, rpeak_search_half_wlen, params.PLOT_DIAGNOSTIC);
    % qrs_likelihood = peak_surrounding_likelihood(sig_len, peak_indexes_consensus, fs, params.max_likelihood_span, params.max_likelihood_span);
end

if isfield(params, 'PLOT_RESULTS') && isequal(params.PLOT_RESULTS, 1)
    lgnds = {};
    tt = (0 : length(data) - 1) / fs;
    figure('units','normalized','outerposition',[0 0.25 1 0.5])
    scatter(tt, data, 100, qrs_likelihood'*[0, 0, 0.5] + 0.5, 'filled'); lgnds = cat(2, lgnds, 'QRS likelihood (color-coded from gray to red)');
    hold on
    plot(tt, data); lgnds = cat(2, lgnds, 'signal');
    plot(tt, data_filtered); lgnds = cat(2, lgnds, 'filtered signal');
    plot(tt, data_filtered_env); lgnds = cat(2, lgnds, 'filtered signal power envelope');
    plot(tt(bumps_indexes), data_filtered_env(bumps_indexes), 'g.', 'markersize', 14); lgnds = cat(2, lgnds, 'bumps indexes');
    grid
    all_marks = {'o','+','*','.','x','s','d','>','v','<','^','p','h'};
    for ll = 1 : size(peaks_all_method, 1)
        pk_indx = find(peaks_all_method(ll, :));
        if pk_indx
            lgnds = cat(2, lgnds, refinement_methods(ll));
            plot(tt(pk_indx), data_filtered_env(pk_indx), all_marks{mod(ll - 1, size(peaks_all_method, 1)) + 1}, 'markersize', ll + 10);
        end
    end
    plot(tt(peak_indexes), data(peak_indexes), 'co', 'markersize', 16); lgnds = cat(2, lgnds, 'detected R-peaks');
    plot(tt(peak_indexes_consensus), data(peak_indexes_consensus), 'ko', 'MarkerFaceColor','r', 'markersize', 20); lgnds = cat(2, lgnds, 'corrected R-peaks');
    legend(lgnds, 'interpreter', 'none', 'Location','eastoutside');
    xlabel('time[s]');
    ylabel('Amplitude');
    set(gca, 'fontsize', 16)
    xlim([tt(1), tt(end)])
end

% Two candidates can be relocated to the same signal peak
peak_indexes = unique(peak_indexes);
peak_indexes_consensus = unique(peak_indexes_consensus);

% return final peaks
peaks = zeros(1, sig_len);
peaks(peak_indexes) = 1;

% clear consenus-based peaks, if no refinement was requested
% if ~params.REFINE_PEAKS
%     peak_indexes_consensus = [];
% end

end

% Local functions

function [data_filtered_padded, params] = preprocess_filter(data_padded, fs, sig_len, params)
% QRS-band filter of every channel (params.filter_type); fills in its defaults.
if ~isfield(params, 'filter_type') || isempty(params.filter_type)
    params.filter_type = 'WAVELET';
    if params.verbose, disp(['params.filter_type = ', params.filter_type]), end
end
switch params.filter_type
    case 'BYPASS' % No filter
        data_filtered_padded = data_padded;
    case 'MDMN' % Median + MA filter
        if ~isfield(params, 'wlen_md') || isempty(params.wlen_md)
            params.wlen_md = 0.075;
            if params.verbose, disp(['params.wlen_md = ', num2str(params.wlen_md)]), end
        end
        if ~isfield(params, 'wlen_mn') || isempty(params.wlen_mn)
            params.wlen_mn = 0.05;
            if params.verbose, disp(['params.wlen_mn = ', num2str(params.wlen_mn)]), end
        end
        data_filtered_padded = zeros(size(data_padded));
        for kk = 1 : size(data_padded, 1)
            bl1 = baseline_sliding_window(data_padded(kk, :), round(params.wlen_md * fs), 'md');
            bl2 = baseline_sliding_window(bl1, round(params.wlen_mn * fs), 'mn');
            data_filtered_padded(kk, :) = data_padded(kk, :) - bl2;
            if params.PLOT_DIAGNOSTIC
                figure
                plot(data_padded(kk, :));
                hold on
                plot(bl1);
                plot(bl2);
                plot(data_filtered_padded(kk, :));
                grid
                legend({'data', 'bl1', 'bl2', 'data_filtered'}, 'interpreter', 'none');
                title('MDMN-based preprocessing filter');
            end
        end
    case 'BANDPASS_FILTER' % Bandpass filter
        if ~isfield(params, 'bp_lower_cutoff') || isempty(params.bp_lower_cutoff)
            params.bp_lower_cutoff = 8.0;
            if params.verbose, disp(['params.bp_lower_cutoff = ', num2str(params.bp_lower_cutoff)]), end
        end
        if ~isfield(params, 'bp_upper_cutoff') || isempty(params.bp_upper_cutoff)
            params.bp_upper_cutoff = 40.0;
            if params.verbose, disp(['params.bp_upper_cutoff = ', num2str(params.bp_upper_cutoff)]), end
        end
        data_lp = lp_filter_zero_phase(data_padded, params.bp_upper_cutoff/fs);
        data_filtered_padded = data_lp - lp_filter_zero_phase(data_lp, params.bp_lower_cutoff/fs);
    case 'MD3MN' % Three median filters followed by a moving average
        if ~isfield(params, 'wlen_md1') || isempty(params.wlen_md1)
            params.wlen_md1 = 0.07;
            if params.verbose, disp(['params.wlen_md1 = ', num2str(params.wlen_md1)]), end
        end
        if ~isfield(params, 'wlen_md2') || isempty(params.wlen_md2)
            params.wlen_md2 = 0.08;
            if params.verbose, disp(['params.wlen_md2 = ', num2str(params.wlen_md2)]), end
        end
        if ~isfield(params, 'wlen_md3') || isempty(params.wlen_md3)
            params.wlen_md3 = 0.09;
            if params.verbose, disp(['params.wlen_md3 = ', num2str(params.wlen_md3)]), end
        end
        if ~isfield(params, 'wlen_mn') || isempty(params.wlen_mn)
            params.wlen_mn = 0.01;
            if params.verbose, disp(['params.wlen_mn = ', num2str(params.wlen_mn)]), end
        end
        data_filtered_padded = zeros(size(data_padded));
        for kk = 1 : size(data_padded, 1)
            bl1 = baseline_sliding_window(data_padded(kk, :), round(params.wlen_md1 * fs), 'md');
            bl2 = baseline_sliding_window(data_padded(kk, :), round(params.wlen_md2 * fs), 'md');
            bl3 = baseline_sliding_window(data_padded(kk, :), round(params.wlen_md3 * fs), 'md');
            baseline = baseline_sliding_window((bl1 + bl2 + bl3) / 3, round(params.wlen_mn * fs), 'mn');
            data_filtered_padded(kk, :) = data_padded(kk, :) - baseline;
        end

    case 'GAUSSIAN_MATCHED_FILTER' % Matched filter
        if ~isfield(params, 'gaus_match_filt_span') || isempty(params.gaus_match_filt_span)
            params.gaus_match_filt_span = 0.1;
            if params.verbose, disp(['params.gaus_match_filt_span = ', num2str(params.gaus_match_filt_span)]), end
        end
        if ~isfield(params, 'gaus_match_filt_sigma') || isempty(params.gaus_match_filt_sigma)
            params.gaus_match_filt_sigma = 0.01;
            if params.verbose, disp(['params.gaus_match_filt_sigma = ', num2str(params.gaus_match_filt_sigma)]), end
        end
        half_span = round(fs * params.gaus_match_filt_span/2);
        t_matched = (-half_span : half_span) / fs;
        match_filt_template = exp(-t_matched.^2/(2 * params.gaus_match_filt_sigma ^ 2));
        lag_match = round(length(match_filt_template)/2);
        data_filtered_padded = zeros(size(data_padded));
        for kk = 1 : size(data_padded, 1)
            band_passsed = conv(match_filt_template, data_padded(kk, :))/sum(match_filt_template.^2);
            data_filtered_padded(kk, :) = band_passsed(lag_match : size(data_padded, 2) + lag_match - 1); % aligned with the padded input
        end
    case 'MULT_MATCHED_FILTER_ENV' % multi-template matched filter
        if ~isfield(params, 'gaus_match_filt_span') || isempty(params.gaus_match_filt_span)
            params.gaus_match_filt_span = 0.1;
            if params.verbose, disp(['params.gaus_match_filt_span = ', num2str(params.gaus_match_filt_span)]), end
        end
        if ~isfield(params, 'gaus_match_filt_sigma') || isempty(params.gaus_match_filt_sigma)
            params.gaus_match_filt_sigma = 0.005;
            if params.verbose, disp(['params.gaus_match_filt_sigma = ', num2str(params.gaus_match_filt_sigma)]), end
        end
        half_span_in_samples = round(fs * params.gaus_match_filt_span/2);
        t_matched = (-half_span_in_samples : half_span_in_samples) / fs;
        match_filt_template1 = exp(-t_matched.^2/(2 * params.gaus_match_filt_sigma ^ 2));
        match_filt_template2 = diff(match_filt_template1);
        lag_match1 = round(length(match_filt_template1)/2);
        lag_match2 = round(length(match_filt_template2)/2);
        data_filtered_padded = zeros(size(data_padded));
        for kk = 1 : size(data_padded, 1)
            band_passsed1 = conv(match_filt_template1, data_padded(kk, :))/sum(match_filt_template1.^2);
            band_passsed1 = band_passsed1(lag_match1 : size(data_padded, 2) + lag_match1 - 1); % aligned with the padded input

            band_passsed2 = conv(match_filt_template2, data_padded(kk, :))/sum(match_filt_template2.^2);
            band_passsed2 = band_passsed2(lag_match2 : size(data_padded, 2) + lag_match2 - 1); % aligned with the padded input

            data_filtered_padded(kk, :) = sqrt(band_passsed1.^2 + band_passsed2.^2);
        end
    case 'WAVELET' % Wavelet denoiser
        if ~isfield(params, 'wden_type') || isempty(params.wden_type)
            params.wden_type = 'sym4'; % mother wavelet used for wavelet denoising
            if params.verbose, disp(['params.wden_type = ', params.wden_type]), end
        end
        if ~isfield(params, 'wden_upper_level') || isempty(params.wden_upper_level)
            f_high = min(49.0, fs/2); % rejects the powerline as well, either 50Hz or 60Hz
            params.wden_upper_level = round(log2(fs/f_high)); % Upper frequency range for the wavelet denoiser
            if params.verbose, disp(['params.wden_upper_level = ', num2str(params.wden_upper_level)]), end
        end
        if ~isfield(params, 'wden_lower_level') || isempty(params.wden_lower_level)
            % f_low = 27.0; % lower cutoff frequency
            f_low = 18.0; % lower cutoff frequency
            params.wden_lower_level = round(log2(fs/f_low)); % Lower frequency range for the wavelet denoiser
            if params.verbose, disp(['params.wden_lower_level = ', num2str(params.wden_lower_level)]), end
        end
        if params.wden_upper_level > params.wden_lower_level
            error('requested wavelet band too narrow, or sampling frequency is too low.')
        end

        data_filtered_padded = zeros(size(data_padded));
        for kk = 1 : size(data_padded, 1)
            % if sum(isnan(data_padded(kk, :)))
            %     disp('found nan')
            % end
            wt = modwt(data_padded(kk, :), params.wden_type, params.wden_lower_level);
            wtrec = zeros(size(wt));
            wtrec(params.wden_upper_level : params.wden_lower_level,:) = wt(params.wden_upper_level : params.wden_lower_level,:);
            data_filtered_padded(kk, :) = imodwt(wtrec, params.wden_type);
            if params.PLOT_DIAGNOSTIC
                figure
                plot(data_padded(kk, :));
                hold on
                plot(data_padded(kk, :) - data_filtered_padded(kk, :));
                plot(data_filtered_padded(kk, :));
                grid
                legend({'data', 'baseline', 'data_filtered'}, 'interpreter', 'none');
                title('wavelet-based preprocessing filter');
            end
        end
    otherwise
        error('Unknown preprocessing filter');
end
end

function [V, params] = principal_axes(qrs_band, params, num_comp)
% First num_comp principal axes (channels x num_comp) of the QRS-band leads,
% largest variance first. The covariance is taken after the detector's own tanh
% saturation, so a short artifact burst cannot take the first axis. Each axis is
% signed so that its largest weight is positive: eigenvector signs are arbitrary
% and differ between LAPACK builds, and POS/NEG need one sign.
if ~isfield(params, 'saturate') || isempty(params.saturate)
    params.saturate = 1;
end
if isequal(params.saturate, 1)
    if ~isfield(params, 'sat_k_sigma') || isempty(params.sat_k_sigma)
        params.sat_k_sigma = 8.0;
    end
    qrs_band = saturation_tanh(qrs_band, params.sat_k_sigma, 'ksigma');
end
x = qrs_band - mean(qrs_band, 2);
C = x * x' / size(x, 2);
[V, D] = eig((C + C') / 2); % symmetrized so both languages solve the same problem
[~, order] = sort(diag(D), 'descend');
V = V(:, order(1 : num_comp));
for j = 1 : num_comp
    [~, i_max] = max(abs(V(:, j)));
    if V(i_max, j) < 0
        V(:, j) = -V(:, j);
    end
end
end

function [peak_indexes, peaks] = find_closest_peaks(data, peak_indexes_candidates, peak_search_half_wlen, operation_mode, plot_results)
% data: channels x samples. Single channel: the peak of the signal in the
% window, with the polarity given by operation_mode (PEAK_SIGN). Multichannel:
% the peak of the multilead power envelope (the sum over channels of the
% squared samples) in the window; polarity does not enter. The leads peak at
% different times, so a multilead R time is a consensus time and may differ
% from any single lead's peak.
if ~any(strcmp(operation_mode, {'AUTO-BEAT-WISE', 'AUTO', 'POS', 'NEG', 'ABS'}))
    error('Undefined peak sign detection mode.');
end
sig_len = size(data, 2);
single = size(data, 1) == 1;
if single
    x = data;
    % polarity = sign(skew(data));
    polarity = sign(x(peak_indexes_candidates));
    polarity_dominant = mode(polarity);
else
    x = sum(data.^2, 1); % multilead power envelope: unsigned, no lead dominates by its sign
end
peak_indexes = [];
for jj = 1 : length(peak_indexes_candidates)
    segment = max(1, peak_indexes_candidates(jj) - peak_search_half_wlen) : min(sig_len, peak_indexes_candidates(jj) + peak_search_half_wlen);
    segment_first_index = segment(1);
    if ~single
        score = x(segment);
    else
        switch operation_mode
            case 'AUTO-BEAT-WISE'
                score = polarity(jj) * x(segment);
            case 'AUTO'
                score = polarity_dominant * x(segment);
            case 'POS'
                score = x(segment);
            case 'NEG'
                score = -x(segment);
            otherwise % 'ABS'
                score = abs(x(segment));
        end
    end
    [~, I_max] = max(score);
    pk_indx = I_max + segment_first_index - 1;
    peak_indexes = cat(2, peak_indexes, pk_indx);
end
peaks = zeros(1, sig_len);
peaks(peak_indexes) = 1;
if plot_results
    n = (1 : sig_len);
    figure('units','normalized','outerposition',[0.1 0.25 0.8 0.5])
    plot(n, data(1, :))
    hold on
    plot(n(peak_indexes_candidates), data(1, peak_indexes_candidates), 'gx', 'markersize', 18)
    plot(n(peak_indexes), data(1, peak_indexes), 'ro', 'markersize', 18)
    legend('data', 'input peaks', 'refined peaks', 'Location','eastoutside')
    title('find_closest_peaks', 'interpreter', 'none');
    set(gca, 'fontsize', 18)
    grid
end
end

function [peak_indexes, peaks] = refine_peaks_too_close_low_amp(data, peak_indexes_candidates, peak_search_half_wlen, mode, plot_results)
% Keeps the candidates that are the maximum ('POS') or minimum ('NEG') of
% data within +/- peak_search_half_wlen samples, so that of two candidates
% closer than the window only the larger survives.
sig_len = length(data);
peak_indexes = [];
for jj = 1 : length(peak_indexes_candidates)
    pk_index_candidate = peak_indexes_candidates(jj);
    segment = max(1, pk_index_candidate - peak_search_half_wlen) : min(sig_len, pk_index_candidate + peak_search_half_wlen);
    switch mode
        case 'POS'
            if max(data(segment)) == data(pk_index_candidate)
                peak_indexes = cat(2, peak_indexes, pk_index_candidate);
            end
        case 'NEG'
            if min(data(segment)) == data(pk_index_candidate)
                peak_indexes = cat(2, peak_indexes, pk_index_candidate);
            end
    end
end
peaks = zeros(1, sig_len);
peaks(peak_indexes) = 1;
if plot_results
    n = (1 : length(data));
    figure('units','normalized','outerposition',[0.1 0.25 0.8 0.5])
    plot(n, data)
    hold on
    plot(n(peak_indexes_candidates), data(peak_indexes_candidates), 'gx', 'markersize', 18)
    plot(n(peak_indexes), data(peak_indexes), 'ro', 'markersize', 18)
    legend('data', 'input peaks', 'refined peaks', 'Location','eastoutside')
    title('refine_peaks_too_close_low_amp', 'interpreter', 'none');
    set(gca, 'fontsize', 18)
    grid
end
end

function [peak_indexes_refined, peaks] = refine_peaks_low_amp_peaks_prctile(data_env, peak_indexes, method, pparam, plot_results)
% Keeps the peaks whose value in data_env reaches a threshold: the
% pparam-th percentile of the peak values ('PRCTILE') or the level pparam
% itself ('LEVEL').
switch method
    case 'PRCTILE'
        percentile = pparam;
        bumps_amp_threshold = prctile(data_env(peak_indexes), percentile);
    case 'LEVEL'
        bumps_amp_threshold = pparam;
end
peak_indexes_refined = peak_indexes(data_env(peak_indexes) >= bumps_amp_threshold);
peaks = zeros(1, length(data_env));
peaks(peak_indexes_refined) = 1;
if plot_results
    n = (1 : length(data_env));
    figure('units','normalized','outerposition',[0.1 0.25 0.8 0.5])
    plot(n, data_env)
    hold on
    plot(n(peak_indexes), data_env(peak_indexes), 'gx', 'markersize', 18)
    plot(n(peak_indexes_refined), data_env(peak_indexes_refined), 'ro', 'markersize', 18)
    legend('data', 'input peaks', 'refined peaks', 'Location','eastoutside')
    title('refine_peaks_low_amp_peaks_prctile', 'interpreter', 'none');
    set(gca, 'fontsize', 18)
    grid
end

end

function [peak_indexes_refined, peaks] = refine_peaks_low_amp_peaks_prctile_fraction(data, peak_indexes, pparams, plot_results)
% Omits the peaks below pparams.percentile_fraction times the
% pparams.percentile-th percentile of the peak amplitudes.
peak_indexes_refined = peak_indexes;
peak_amps = data(peak_indexes);
I_omit = peak_amps < pparams.percentile_fraction * prctile(peak_amps, pparams.percentile);
peak_indexes_refined(I_omit) = [];
peaks = zeros(1, length(data));
peaks(peak_indexes_refined) = 1;
if plot_results
    n = (1 : length(data));
    figure('units','normalized','outerposition',[0.1 0.25 0.8 0.5])
    plot(n, data)
    hold on
    plot(n(peak_indexes), data(peak_indexes), 'gx', 'markersize', 18)
    plot(n(peak_indexes_refined), data(peak_indexes_refined), 'ro', 'markersize', 18)
    legend('data', 'input peaks', 'refined peaks', 'Location','eastoutside')
    title('refine_peaks_low_amp_peaks_prctile_fraction', 'interpreter', 'none');
    set(gca, 'fontsize', 18)
    grid
end
end

function [peak_indexes_refined, peaks] = refine_peaks_high_amp_std(data, peak_indexes, k_sigma, plot_results)
% Omits the peaks whose amplitude is more than k_sigma standard deviations
% from the mean peak amplitude.
peak_indexes_refined = peak_indexes;
peak_amps = data(peak_indexes);
I_omit = abs(peak_amps - mean(peak_amps)) > k_sigma * std(peak_amps);
peak_indexes_refined(I_omit) = [];
peaks = zeros(1, length(data));
peaks(peak_indexes_refined) = 1;
if plot_results
    n = (1 : length(data));
    figure('units','normalized','outerposition',[0.1 0.25 0.8 0.5])
    plot(n, data)
    hold on
    plot(n(peak_indexes), data(peak_indexes), 'gx', 'markersize', 18)
    plot(n(peak_indexes_refined), data(peak_indexes_refined), 'ro', 'markersize', 18)
    legend('data', 'input peaks', 'refined peaks', 'Location','eastoutside')
    title('refine_peaks_high_amp_std', 'interpreter', 'none');
    set(gca, 'fontsize', 18)
    grid
end
end

function [peak_indexes_refined, peaks] = refine_peaks_waveform_similarity(data, peak_indexes, pparams, method, plot_results)
% Stacks the beats (windows of the median RR width) and omits the outliers of
% the beat-to-beat similarity, the diagonal (self-similarity) excluded:
% 'CORR' and 'CORRCOEF' - median inner product or correlation coefficient
% below percentile_fraction times its percentile-th percentile; 'ABS-CORRCOEF'
% - mean correlation coefficient below beat_corrcoef_th; 'NEG-CORR' - negative
% mean correlation coefficient; 'BEAT-STD' - mean correlation coefficient more
% than k_sigma STDs from its average over the beats.
event_width = 2 * round(median(diff(peak_indexes))/2) + 1;
stacked_beats = event_stacker(data, peak_indexes, event_width);
% Below, the average correlation of each beat with the others (excludes the beat itself)
switch method
    case 'CORR'
        rho_beats = stacked_beats * stacked_beats';
        avg_beat_corr_with_others = median(rho_beats + diag(nan(1, size(rho_beats, 1))), "omitnan");
        I_omit = avg_beat_corr_with_others < pparams.percentile_fraction * prctile(avg_beat_corr_with_others, pparams.percentile);
    case 'CORRCOEF'
        rho_beats = corrcoef(stacked_beats');
        avg_beat_corr_with_others = median(rho_beats + diag(nan(1, size(rho_beats, 1))), "omitnan");

        % I_omit = avg_beat_corr_with_others < min(pparams.max_corr_coef, pparams.max_corr_coef_fraction * max(avg_beat_corr_with_others));
        I_omit = avg_beat_corr_with_others < pparams.percentile_fraction * prctile(avg_beat_corr_with_others, pparams.percentile);
    case 'ABS-CORRCOEF'
        rho_beats = corrcoef(stacked_beats');
        avg_beat_corr_with_others = mean(rho_beats + diag(nan(1, size(rho_beats, 1))), "omitnan");
        I_omit = avg_beat_corr_with_others < pparams.beat_corrcoef_th; % omit beats with low correlations
    case 'NEG-CORR'
        rho_beats = corrcoef(stacked_beats');
        avg_beat_corr_with_others = mean(rho_beats + diag(nan(1, size(rho_beats, 1))), "omitnan");
        I_omit = avg_beat_corr_with_others < 0;
    case 'BEAT-STD'
        rho_beats = corrcoef(stacked_beats');
        avg_beat_corr_with_others = mean(rho_beats + diag(nan(1, size(rho_beats, 1))), "omitnan");
        I_omit = abs(avg_beat_corr_with_others - mean(avg_beat_corr_with_others)) > pparams.k_sigma * std(avg_beat_corr_with_others); %%%% & avg_beat_corr_with_others < pparams.beat_corrcoef_th;
    otherwise
        error('undefined mode')
end
peak_indexes_refined = peak_indexes;
peak_indexes_refined(I_omit) = [];
peaks = zeros(1, length(data));
peaks(peak_indexes_refined) = 1;
if plot_results
    n = (1 : length(data));
    figure('units','normalized','outerposition',[0.1 0.25 0.8 0.5])
    plot(n, data)
    hold on
    plot(n(peak_indexes), data(peak_indexes), 'gx', 'markersize', 18)
    plot(n(peak_indexes_refined), data(peak_indexes_refined), 'ro', 'markersize', 18)
    legend('data', 'input peaks', 'refined peaks', 'Location','eastoutside')
    title(['refine_peaks_waveform_similarity: ', method], 'interpreter', 'none');
    set(gca, 'fontsize', 18)
    grid
end
end

function [peak_indexes_refined, peaks] = refine_peaks_low_power_beats(data, peak_indexes, max_amp_prctile, beat_std_med_frac_th, plot_results)
% Omits the beats whose STD (over a window of the median RR width) is below
% beat_std_med_frac_th times the max_amp_prctile-th percentile of the beat STDs.
% peak_amps = data(peak_indexes);
event_width = 2 * round(median(diff(peak_indexes))/2) + 1;
[stacked_beats, num_non_zeros] = event_stacker(data, peak_indexes, event_width);
% compensates the STD of the boundary events zero-padded in event_stacker:
% the variance of a beat of num_non_zeros samples spread over event_width
% samples is scaled by (num_non_zeros-1)/(event_width-1), so the STD is
% rescaled by the square root of the inverse ratio
std_beats = std(stacked_beats, 0, 2)' .* sqrt((event_width - 1) ./ (num_non_zeros - 1));
% I_omit = std_beats < beat_std_med_frac_th*median(std_beats) & abs(peak_amps - mean(peak_amps)) > max_amp_k_sigma * std(peak_amps);
I_omit = std_beats < beat_std_med_frac_th * prctile(std_beats, max_amp_prctile); % & abs(peak_amps - mean(peak_amps)) > max_amp_k_sigma * std(peak_amps);
peak_indexes_refined = peak_indexes;
peak_indexes_refined(I_omit) = [];
peaks = zeros(1, length(data));
peaks(peak_indexes_refined) = 1;
if plot_results
    n = (1 : length(data));
    figure('units','normalized','outerposition',[0.1 0.25 0.8 0.5])
    plot(n, data)
    hold on
    plot(n(peak_indexes), data(peak_indexes), 'gx', 'markersize', 18)
    plot(n(peak_indexes_refined), data(peak_indexes_refined), 'ro', 'markersize', 18)
    legend('data', 'input peaks', 'refined peaks', 'Location','eastoutside')
    title('refine_peaks_low_power_beats', 'interpreter', 'none');
    set(gca, 'fontsize', 18)
    grid
end
end

function [peak_indexes_refined, peaks] = refine_peaks_low_likelihood(data, peak_indexes, qrs_likelihood, likelihood_threshold, peak_search_half_wlen, plot_results)
% Weights the likelihood by the normalized RMS amplitude of data and keeps the
% peaks that are its local maxima (within +/- peak_search_half_wlen) and reach
% likelihood_threshold.
sig_len = length(data);
signal_abs = sqrt(mean(data.^2, 1));
if max(signal_abs) > 0
    signal_likelihood = qrs_likelihood .* signal_abs/max(signal_abs);
end
bumps_indexes = find(signal_likelihood >= likelihood_threshold);
peak_indexes_refined = [];
for jj = 1 : length(bumps_indexes)
    index = bumps_indexes(jj);
    segment = max(1, index - peak_search_half_wlen) : min(sig_len, index + peak_search_half_wlen);
    if max(signal_likelihood(segment)) == signal_likelihood(index)
        peak_indexes_refined = cat(2, peak_indexes_refined, index);
    end
end

peak_indexes_refined = intersect(peak_indexes_refined, peak_indexes);

peaks = zeros(1, sig_len);
peaks(peak_indexes_refined) = 1;
if plot_results
    n = (1 : length(data));
    figure('units','normalized','outerposition',[0.1 0.25 0.8 0.5])
    plot(n, data)
    hold on
    plot(n(peak_indexes), data(peak_indexes), 'gx', 'markersize', 18)
    plot(n(peak_indexes_refined), data(peak_indexes_refined), 'ro', 'markersize', 18)
    legend('data', 'input peaks', 'refined peaks', 'Location','eastoutside')
    title('refine_peaks_low_likelihood', 'interpreter', 'none');
    set(gca, 'fontsize', 18)
    grid
end
end

function [peak_indexes_refined, peaks] = refine_peaks_low_snr_beats(data, peak_indexes, mmode, plot_results, candidate_rule)
% Greedy backward elimination of outlier beats. At each step one candidate
% beat is tested: with candidate_rule 'SNR' the beat whose removal maximizes
% the SNR of the remaining beats (robust weighted average beat against the
% beat-to-average residual); with 'RR' the beat whose removal minimizes the
% RR-interval STD. The candidate is removed if 'MORPHOLOGY': the SNR without it
% exceeds that of all beats; 'HEARTRATE': the RR-interval STD decreases;
% 'MORPHOLOGY-HEARTRATE': both. The elimination stops at the first rejection.
if ~any(strcmp(candidate_rule, {'SNR', 'RR'}))
    error('candidate_rule must be ''SNR'' or ''RR''');
end
% the SNRs are needed for the 'SNR' candidate and for the morphology test
need_snr = strcmp(candidate_rule, 'SNR') || ~strcmp(mmode, 'HEARTRATE');
max_itr = length(peak_indexes);
event_width = 2 * round(median(diff(peak_indexes))/2) + 1;
stacked_beats = event_stacker(data, peak_indexes, event_width);
if need_snr
    ECG_robust_mean = robust_weighted_average(stacked_beats);
    ECG_robust_mean_replicated = ones(length(peak_indexes), 1) * ECG_robust_mean;
    noise = stacked_beats - ECG_robust_mean_replicated;
    snr_initial = 20*log10(norm(ECG_robust_mean_replicated, 'fro')/norm(noise,'fro'));
else
    snr_initial = nan;
end

included_indexes = 1 : length(peak_indexes);
for itr = 1 : max_itr
    num_includes_beats = length(peak_indexes(included_indexes));
    rr_std = std(diff(peak_indexes(included_indexes)));
    snr_excluding_this_beat = nan(1, num_includes_beats);
    rr_std_excluding_this_beat = zeros(1, num_includes_beats);
    for p = 1 : num_includes_beats
        all_included_indexes_but_this_beat = included_indexes;
        all_included_indexes_but_this_beat(p) = [];

        if need_snr
            if ~isempty(all_included_indexes_but_this_beat)
                ECG_robust_mean = robust_weighted_average(stacked_beats(all_included_indexes_but_this_beat, :));
            else
                ECG_robust_mean = mean(stacked_beats(all_included_indexes_but_this_beat, :), 1);
            end
            ECG_robust_mean_replicated = ones(length(all_included_indexes_but_this_beat), 1) * ECG_robust_mean;
            noise = stacked_beats(all_included_indexes_but_this_beat, :) - ECG_robust_mean_replicated;
            snr_excluding_this_beat(p) = 20*log10(norm(ECG_robust_mean_replicated, 'fro')/norm(noise,'fro'));
        end

        rr_std_excluding_this_beat(p) = std(diff(peak_indexes(all_included_indexes_but_this_beat)));
    end
    if strcmp(candidate_rule, 'SNR')
        [~, I_worse_beat] = max(snr_excluding_this_beat);
    else % 'RR'
        [~, I_worse_beat] = min(rr_std_excluding_this_beat);
    end
    snr_excluding_worse_beat = snr_excluding_this_beat(I_worse_beat);
    switch mmode
        case 'MORPHOLOGY'
            if snr_excluding_worse_beat > snr_initial
                included_indexes(I_worse_beat) = [];
            else
                break;
            end
        case 'HEARTRATE'
            if rr_std_excluding_this_beat(I_worse_beat) < rr_std
                included_indexes(I_worse_beat) = [];
            else
                break;
            end
        case 'MORPHOLOGY-HEARTRATE'
            if snr_excluding_worse_beat > snr_initial && rr_std_excluding_this_beat(I_worse_beat) < rr_std
                included_indexes(I_worse_beat) = [];
            else
                break;
            end
    end
end

% make sure the first and last indexes are not removed
% if included_indexes(1) > 1
%     included_indexes = cat(2, 1, included_indexes);
% end
% if included_indexes(end) < length(peak_indexes)
%     included_indexes = cat(2, included_indexes, length(peak_indexes));
% end

peak_indexes_refined = peak_indexes(included_indexes);
peaks = zeros(1, length(data));
peaks(peak_indexes_refined) = 1;

if plot_results
    n = (1 : length(data));
    figure('units','normalized','outerposition',[0.1 0.25 0.8 0.5])
    plot(n, data)
    hold on
    plot(n(peak_indexes), data(peak_indexes), 'gx', 'markersize', 18)
    plot(n(peak_indexes_refined), data(peak_indexes_refined), 'ro', 'markersize', 18)
    legend('data', 'input peaks', 'refined peaks', 'Location','eastoutside')
    title('refine_peaks_low_snr_beats', 'interpreter', 'none');
    set(gca, 'fontsize', 18)
    grid
end

end

function [peak_indexes_refined, peaks] = refine_peaks_filter_energy_impacted_beats(data_pre_filter, data_post_filter, peak_indexes, pparams)
% Compares the beat powers (variances over windows of the median RR width) of
% the signal before and after the preprocessing filter, both band-limited to
% the same band, and keeps the beats whose power ratio is at most
% pre_to_post_filter_power_ratio_th and whose post-filter power is not too low.

% remove out-of band low and high frequency components if required
if isfield(pparams, 'ff_low_cutoff') && ~isempty(pparams.ff_low_cutoff)
    data_pre_filter = data_pre_filter - lp_filter_zero_phase(data_pre_filter, pparams.ff_low_cutoff);
    data_post_filter = data_post_filter - lp_filter_zero_phase(data_post_filter, pparams.ff_low_cutoff);
end
if isfield(pparams, 'ff_high_cutoff') && ~isempty(pparams.ff_high_cutoff)
    data_pre_filter = lp_filter_zero_phase(data_pre_filter, pparams.ff_high_cutoff);
    data_post_filter = lp_filter_zero_phase(data_post_filter, pparams.ff_high_cutoff);
end

% stack the pre- and post-filter beats
event_width = 2 * round(median(diff(peak_indexes))/2) + 1;
stacked_beats_pre_filter = event_stacker(data_pre_filter, peak_indexes, event_width);
stacked_beats_post_filter = event_stacker(data_post_filter, peak_indexes, event_width);

% calculate the power ratios of the beats before vs after filtering
pre_filter_beat_vars = var(stacked_beats_pre_filter, [], 2);
post_filter_beat_vars = var(stacked_beats_post_filter, [], 2);
pre_to_post_power_ratio =  pre_filter_beat_vars ./ post_filter_beat_vars;

% keep the beats NOT most impacted by the preprocessing (ratio at most the
% threshold) whose post-filter power is not too low
I_include = pre_to_post_power_ratio <= pparams.pre_to_post_filter_power_ratio_th ...
    & post_filter_beat_vars > pparams.percentile_fraction * prctile(post_filter_beat_vars, pparams.percentile);

peak_indexes_refined = peak_indexes(I_include);
peaks = zeros(1, size(data_pre_filter, 2));
peaks(peak_indexes_refined) = 1;

% close all
% figure
% plot(data_pre_filter)
% hold on
% plot(data_post_filter)
% nn = 1 : length(data_pre_filter);
% plot(nn(peak_indexes), data_pre_filter(peak_indexes), 'go', 'markersize', 18)
% grid on

end

function [data_enhanced, data_enhanced_env] = signal_specific_matched_filter(data, peak_indexes)
% Filters every channel with its time-reversed robust average beat (a matched
% filter), aligned with the input and rescaled to the input STD (a channel
% whose output is constant, e.g. an all-zero channel, is left unchanged); the
% envelope is the root sum of squares over the channels.
if length(peak_indexes) > 1
    event_width = 2 * round(median(diff(peak_indexes))/2) + 1;
    sig_len = size(data, 2);
    data_enhanced = zeros(size(data));
    for ch = 1 : size(data, 1)
        stacked_beats = event_stacker(data(ch, :), peak_indexes, event_width);
        robust_mean = robust_weighted_average(stacked_beats);
        matched_filter_out = conv(robust_mean(end : -1 : 1), data(ch, :));
        lag = round(length(robust_mean)/2);
        data_enhanced(ch, :) = matched_filter_out(lag : sig_len + lag - 1);
        s = std(data_enhanced(ch, :));
        if s > 0 && isfinite(s)
            data_enhanced(ch, :) = std(data(ch, :)) * data_enhanced(ch, :) / s;
        else % a constant (e.g. disconnected) channel has no scale: left as it is
            data_enhanced(ch, :) = data(ch, :);
        end
    end
else
    data_enhanced = data;
end
data_enhanced_env = sqrt(sum(data_enhanced.^2, 1));
end

function qrs_likelihood = peak_surrounding_likelihood(sig_len, peak_indexes, fs, method, max_span, likelihood_sigma)
% Convolves the peak impulse train with a Gaussian of width likelihood_sigma
% ('GAUSSIAN') or a box ('BOX'), both of span max_span (s), centered on the
% peaks; overlapping bumps are rescaled so the maximum is 1.
peaks = zeros(1, sig_len);
peaks(peak_indexes) = 1;
sig_len = length(peaks);

half_span = round(fs * max_span/2);
switch method
    case 'GAUSSIAN'
        tt = (-half_span : half_span) / fs;
        template = exp(-tt.^2/(2 * likelihood_sigma ^ 2));
    case 'BOX'
        template = ones(1, 2*half_span + 1);
end
lag = half_span + 1;
qrs_likelihood = conv(template, peaks);
qrs_likelihood = qrs_likelihood(lag : sig_len + lag - 1);
if max(qrs_likelihood(:)) > 1
    qrs_likelihood = qrs_likelihood / max(qrs_likelihood(:));
end

end



% Drafts (under development, not used)
%{
if 0
    if ~isfield(params, 'CORRECT_PEAKS_LIKELIHOOD_PEAKS') || isempty(params.CORRECT_PEAKS_LIKELIHOOD_PEAKS)
        params.CORRECT_PEAKS_LIKELIHOOD_PEAKS = false;
        if params.verbose, disp(['params.CORRECT_PEAKS_LIKELIHOOD_PEAKS = ', num2str(params.CORRECT_PEAKS_LIKELIHOOD_PEAKS)]), end
        if ~isfield(params, 'likelihood_power_env_hist_peak_th')
            params.likelihood_power_env_hist_peak_th = 85.0;
            if params.verbose, disp(['params.likelihood_power_env_hist_peak_th = ', num2str(params.likelihood_power_env_hist_peak_th)]), end
        end
    end
    if params.CORRECT_PEAKS_LIKELIHOOD_PEAKS
        qrs_likelihood = peak_surrounding_likelihood(sig_len, peak_indexes_consensus, fs, params.max_likelihood_span, params.max_likelihood_span);
        % bumps_indexes = refine_peaks_low_amp_peaks_prctile(data_filtered_mn_all_channels.* qrs_likelihood, 1:sig_len, params.likelihood_power_env_hist_peak_th, params.PLOT_DIAGNOSTIC);
        bumps_indexes = refine_peaks_low_amp_peaks_prctile(data_filtered_env.* qrs_likelihood, 1:sig_len, params.likelihood_power_env_hist_peak_th, params.PLOT_DIAGNOSTIC);

        % search for all local peaks within a given sliding window length
        if ~isfield(params, 'min_peak_distance') || isempty(params.min_peak_distance)
            params.min_peak_distance = 0.18;
            if params.verbose, disp(['params.min_peak_distance = ', num2str(params.min_peak_distance)]), end
        end
        rpeak_search_half_wlen = floor(fs * params.min_peak_distance);
        env_pk_detect_mode = 'POS';
        if params.verbose, disp(['env_pk_detect_mode = ', env_pk_detect_mode]), end
        peak_indexes_consensus = refine_peaks_too_close_low_amp(data_filtered_env, bumps_indexes, rpeak_search_half_wlen, env_pk_detect_mode, params.PLOT_DIAGNOSTIC);
    end
% qrs_likelihood = peak_surrounding_likelihood(sig_len, peak_indexes_consensus, fs, params.max_likelihood_span, params.max_likelihood_span);
end
%}
