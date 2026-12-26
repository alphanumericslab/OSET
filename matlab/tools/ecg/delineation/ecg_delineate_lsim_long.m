
function [positions, EXITFLAG] = ecg_delineate_lsim_long(data, fs, ecg_rpeaks_index, varargin)
% ecg_delineate_lsim_long - ECG fiducial points detector based on the LSIM energy approach.
%
%   [positions, EXITFLAG] = ecg_delineate_lsim_long(data, fs)
%   [positions, EXITFLAG] = ecg_delineate_lsim_long(data, fs, ecg_rpeaks_index)
%   [positions, EXITFLAG] = ecg_delineate_lsim_long(data, fs, ecg_rpeaks_index, ...
%       flag_post_processing, flag_prune_P, win_qrs, win_T, win_P, ...
%       max_clusters, twave_shape, time_prior_mode)
%
%   Detects the onset, peak and offset of the P-wave, QRS complex and T-wave
%   of every beat in a single-lead ECG. For P-, QRS- and T-wave onset/offset
%   delineation, LSIM uses the same two features: the absolute local
%   difference and the moving standard deviation. The difference feature is
%   scaled by the temporal prior (see time_prior_mode).
%
%   This is the long-recording variant of ECG_DELINEATE_LSIM. Before Toff is
%   searched, COMPUTE_QT_RR_PRIOR estimates a QT/RR curve per morphology
%   cluster from clean, low-heart-rate beats, and the T-wave search window of
%   every beat is rescaled to its own RR interval from that curve. This keeps
%   Toff on track when the heart rate drifts a lot within the recording, at
%   the cost of the extra qt_rr_prior computation, so it is meant for Holter
%   and exercise/stress-test ECG. Everything else is identical to
%   ECG_DELINEATE_LSIM, and Pon/P/Poff/QRSon/R/QRSoff/Ton/T are typically
%   unaffected (Pon can shift by a sample or two only through its own search
%   window sitting after the previous beat's Toff).
%
%   Inputs:
%       data:             Vector of input ECG data (powerline noise and
%                         baseline wander removed)
%       fs:               Sampling rate in Hz
%   (optional inputs, pass [] to use the default value):
%       ecg_rpeaks_index: R-peak indexes in samples. If empty or omitted,
%                         R-peaks are detected internally with
%                         peak_det_likelihood_long_recs (default [])
%       flag_post_processing: 0/1, if 1 RR-interval priors are used to refine
%                         the initial LSIM fiducial points (default 0)
%       flag_prune_P:     0/1, if 1 detected P-waves are pruned with the
%                         P-wave quality score P_score (default 0)
%       win_qrs:          window (s) for diff/std features of QRS on/off (default 0.01)
%       win_T:            window (s) for diff/std features of T on/off (default 0.02)
%       win_P:            window (s) for diff/std features of P on/off (default 0.01)
%                         With flag_post_processing = 1 the default windows are
%                         scaled by the median RR interval (factor 0.5 to 1).
%       max_clusters:     max number of FCM morphology clusters
%                         (default max(3,min(6,ceil(length(data)/(10*fs)))))
%       twave_shape:      'none', 'bi-phasic', 'min' or 'max' (default 'none')
%                         A forced shape ('min', 'max') whose extremum is
%                         not found in the average T-wave of a cluster
%                         fails the delineation (EXITFLAG.status =
%                         'failed'; the T- and P-wave points are NaN).
%       time_prior_mode:  'disabled' uses a scalar prior of 1; 'normalized'
%                         uses the local moving standard deviation divided by
%                         its 90th percentile (default 'disabled')
%
%   Outputs:
%       positions: struct with one entry per R-peak, locations in samples.
%                  Beats removed during preprocessing are NaN.
%                  Pon, P, Poff:     P-wave onset, peak and offset
%                  QRSon, R, QRSoff: QRS onset, R-peak and QRS offset
%                  Ton, T, Toff:     T-wave onset, first T-wave peak and offset
%                  P_score:          P-wave quality score in [0,1]
%                  beat_quality_score: correlation-based beat quality q
%                                    (0 for removed beats)
%                  beat_snr:         per-beat SNR in dB = 10*log10(q^2/(1-q^2)),
%                                    |q| clamped to [1e-4,0.9999]; q==0 -> -100 dB,
%                                    NaN -> NaN
%                                    (https://dsp.stackexchange.com/questions/75246/correlation-a-magnitude-or-power-quantity)
%                  index_clustering: per-beat FCM cluster label. The first and
%                                    last retained beats and removed beats are
%                                    NaN, since clustering uses interior beats only.
%                  rpeak_bp_lower_cutoff_hz: high-pass cutoff (Hz) used for the
%                                    internal R-peak detection, NaN when
%                                    ecg_rpeaks_index is given
%       EXITFLAG:  struct with .status ('succeeded'/'failed') and .message
%                  (the MException when a stage failed; the points detected
%                  before the failure are still returned)
%                  With fewer than 4 R-peaks the function returns before
%                  the beat clustering: status is 'succeeded' and every
%                  point except R is NaN. A record that reaches the
%                  clustering needs more beats: the number of R-peaks minus
%                  2 must exceed max(2, max_clusters), so 4 R-peaks fail
%                  with the default max_clusters of a record of up to 30 s,
%                  and a later stage can still fail (5 and 6 R-peaks do). A
%                  constant record without given R-peaks fails in the
%                  R-peak detection. A failed run returns status 'failed'
%                  with NaN points. Check status, message and the points
%                  you need before using the result.
%
%   Internal structure:
%       build_beat_context   - baseline/cluster preparation common to all waves
%       detect_qrs           - QRS onset / R / QRS offset
%       detect_twave         - T onset / T peak / T offset
%       detect_pwave         - P onset / P peak / P offset (+ P quality score)
%       lsim_onoff_detection - shared LSIM on/off transition decoder
%       regularize_interval  - shared RR-prior interval post-processing
%       cluster_beats_fcm    - shared fuzzy-c-means beat clustering
%
%   Requirements:
%     Signal Processing Toolbox (gausswin; via lp_filter_zero_phase, compute_qt_rr_prior)
%     Statistics and Machine Learning Toolbox (pdist2; via lsim_fit_detect)
%     Wavelet Toolbox, optional (via peak_det_likelihood): only when the R peaks are not given, with
%       peak_det_likelihood's default filter_type
%     Parallel Computing Toolbox, optional (parfor, via lsim_fit_detect): parallel batches; runs
%       serially without it
%
%   Example:
%       positions = ecg_delineate_lsim_long(ecg, fs);            % internal R-peaks
%       positions = ecg_delineate_lsim_long(ecg, fs, rpeaks, 1); % with post-processing
%       qt_ms = 1000*(positions.Toff - positions.QRSon)/fs;
%
%   See also ECG_DELINEATE_LSIM, COMPUTE_QT_RR_PRIOR, PEAK_DET_LIKELIHOOD_LONG_RECS.
%
%   TODO:
%       - P-wave amplitude score: the polarity sign multiplies
%         (P_amp - P_thr), so small inverted P waves always score 1;
%         candidate: exp(3*(sign_amp*P_amp - P_thr)/P_thr) or a polarity-free
%         (RMS/power-envelope) measure. Kept for reproducibility
%         (docs/TODO.md, T02).
%       - Noisy-P flag: the P-extremum jitter is measured over all beats,
%         not the cluster's (docs/TODO.md, T06); the per-cluster
%         variant was benchmarked with no accuracy difference. Kept.
%       - Edge beats: the first and last R-peaks get quality 0 and are
%         dropped (all points NaN); the next beats copy their neighbors'
%         R-relative offsets with quality 0, so 4 beats per record are not
%         delineated (large on 10-s records); positions.R returns the input
%         R-peaks while the other points use the re-located ones. Candidate:
%         exempt the edge beats from the low-quality removal (docs/TODO.md,
%         T03). Kept.
%       - QRS-onset guard: if any(this_qrson_index<1) indexes the features
%         with the invalid samples (error) and assigns the same cell twice
%         instead of skipping the beat; unreachable through the public
%         interface (docs/TODO.md, T07). Kept.
%       - Failed LSIM decoding: a NaN from lsim_fit_detect becomes the last
%         sample of the search block (min(length(this_index), NaN)), with no
%         flag (docs/TODO.md, T01). Kept.
%       - With flag_post_processing = 1, the context keeps the QRS onsets from
%         before regularize_interval while the offsets are read after it
%         (docs/TODO.md, T04). Kept.
%       - Random state: the fuzzy c-means initialization draws from the
%         global random stream, so the delineation depends on what ran
%         earlier in the session; call rng(seed) before LSIM for reproducible
%         results. Candidate: a local seeded stream (docs/TODO.md, T05).
%         Kept.
%
%   Reference:
%      Karimi S, Shamsollahi MB. Tractable maximum likelihood estimation for
%      latent structure influence models with applications to EEG & ECoG
%      processing. IEEE Trans Pattern Anal Mach Intell 2023;45(8):10466-10477.
%      doi:10.1109/TPAMI.2023.3244130 (the LSIM model used for the decoding)
%
%   Revision History:
%       2024: First release
%       2026: Included in OSET; fuzzy c-means clustering with fuzzy_c_means
%           (identical results; the Fuzzy Logic Toolbox is no longer needed)
%       2026: Removed debugging remnants and unused variables (no change
%           in the results); help: a forced twave_shape can fail the record
%       2026: Per-beat T-wave minimum: the second minimum is kept only
%           when it has a positive prominence (an unconditional
%           TF_min(2) = TF_minU overrode the test), as for the maximum;
%           results can change for beats of
%           'Umin' clusters
%       2026: The P-wave blocks of a noisy cluster are averaged across its
%           beats only; a one-beat cluster is no longer smoothed along its
%           samples
%       2026 (v5.1.0): A strip with too few beats for the beat clustering
%           (4 R-peaks, or more with a larger max_clusters) and a constant
%           record without R-peaks return EXITFLAG.status = 'failed' with
%           NaN positions instead of raising an error; results unchanged
%           otherwise. The TODO items refer to docs/TODO.md.
%
%   Authors:
%       Sajjad Karimi, Reza Sameni, 2024
%       Reza Sameni, 2026: update
%
%   The Open-Source Electrophysiological Toolbox
%   https://github.com/alphanumericslab/OSET
%
EXITFLAG.status = 'succeeded';
EXITFLAG.message = [];
rpeak_bp_lower_cutoff_hz = nan;

if nargin < 2
    error('data and fs are necessary for the fiducial detection')
end
if nargin < 3
    ecg_rpeaks_index = [];
end
if ~isscalar(fs)
    error('ecg_delineate_lsim_long:InputOrder', ...
        'fs must be a scalar. The input order is (data, fs, ecg_rpeaks_index, ...).');
end


fs_fd = fs;

sample_10ms = round(fs_fd*0.01);
sample_70ms = round(fs_fd*0.07);
sample_100ms = round(fs_fd*0.1);
sample_250ms = round(fs_fd*0.25);
sample_350ms = round(fs_fd*0.35);

% Check optional input arguments
if nargin > 3 && ~isempty(varargin{1})
    flag_post_processing = varargin{1};
else
    flag_post_processing = 0;
end

if nargin > 4 && ~isempty(varargin{2})
    flag_prune_P = varargin{2};
else
    flag_prune_P = 0;
end

if nargin > 8 && ~isempty(varargin{6})
    max_clusters = varargin{6};
else
    max_clusters = max(3,min(6,ceil(length(data)/(10*fs))));
end

if nargin > 9 && ~isempty(varargin{7})
    twave_shape = varargin{7};
else
    twave_shape = 'none'; % bi-phasic, min, max
end

if nargin > 10 && ~isempty(varargin{8})
    time_prior_mode = lower(strtrim(char(varargin{8})));
else
    time_prior_mode = 'disabled';
end
if ~ismember(time_prior_mode,{'disabled','normalized'})
    error('ecg_delineate_lsim_long:TimePriorMode', ...
        ['time_prior_mode must be ''disabled'' or ''normalized''; ' ...
        'received ''%s''.'],time_prior_mode);
end

if isempty(ecg_rpeaks_index)

    % A constant (or empty) record has no R peak to detect and no variance
    % for the detector's std ratios: the documented failure return, with no
    % beat.
    if isempty(data) || max(data(:)) == min(data(:))
        warning('LSIM failed in computing all fiducial points')
        EXITFLAG.status = 'failed';
        EXITFLAG.message = MException('ecg_delineate_lsim_long:constantRecord', ...
            'ecg_delineate_lsim_long: the record is constant; no R peak can be detected.');
        positions = lsim_nan_positions(0, nan(1,0), rpeak_bp_lower_cutoff_hz);
        return
    end

    data_channel = data(:)';
    seg_len_time = min(10,length(data_channel)/fs); % 10 seconds or signal length for data with shorter than 10s
    pad_len_time = 1;
    
    ecg_lp = zeros(1,15);
    for f = 1:15
        ecg_lp(f) = std(lp_filter_zero_phase(data_channel, f/fs))/std(data_channel);
    end
    f_low = find(ecg_lp<0.5,1, 'last');
    if ~isempty(f_low)
        peak_params.bp_lower_cutoff = f_low;
    else
        peak_params.bp_lower_cutoff = 8;
    end

    peak_params.bp_upper_cutoff = min(30, fs/2-1);

    peak_params.likelihood_power_env_hist_peak_th = 90;
    peak_params.p_signal_th = 90;
    peak_params.p_residual_th = 95;
    [~, rpeak_indexes_init] = peak_det_likelihood_long_recs(data_channel, fs, seg_len_time, pad_len_time, peak_params);

    rpeak_window_mask = false(size(data_channel));
    rpeak_half_window = round(0.075*fs);
    for rpeak_index = rpeak_indexes_init
        first_sample = max(1,rpeak_index-rpeak_half_window);
        last_sample = min(length(data_channel),rpeak_index+rpeak_half_window);
        rpeak_window_mask(first_sample:last_sample) = true;
    end

    ecg_lp = zeros(1,15);
    filtered_data = data_channel - lp_filter_zero_phase(data_channel, 0.5/fs);

    denominator_std = std(filtered_data(~rpeak_window_mask));
    init_ratio = std(filtered_data(rpeak_window_mask))/ denominator_std;


    ecg_lp(16) = init_ratio*4;
    for f = 1:15
        filtered_data = data_channel - lp_filter_zero_phase(data_channel, f/fs);
        if any(rpeak_window_mask) && any(~rpeak_window_mask)
            denominator_std = std(filtered_data(~rpeak_window_mask));
            if denominator_std > 0
                ecg_lp(f) = std(filtered_data(rpeak_window_mask))/ ...
                    denominator_std;
            else
                ecg_lp(f) = nan;
            end
        else
            ecg_lp(f) = nan;
        end
    end
    f_low = find(ecg_lp>init_ratio*3,1, 'first');
    if ~isempty(f_low)
        peak_params.bp_lower_cutoff = f_low;
    else
        peak_params.bp_lower_cutoff = 8;
    end
    rpeak_bp_lower_cutoff_hz = peak_params.bp_lower_cutoff;

    data_channel = data_channel - lp_filter_zero_phase(data_channel, peak_params.bp_lower_cutoff/fs);

    peak_params.likelihood_power_env_hist_peak_th = 95;
    peak_params.p_signal_th = 95;
    peak_params.p_residual_th = 97;

    [~, rpeak_indexes_in_{1}] = peak_det_likelihood_long_recs(data_channel, fs, seg_len_time, pad_len_time, peak_params);

    rr_ms = 1000*diff(rpeak_indexes_in_{1})/fs;
    shortterm_hrv = diff(rr_ms);
    shortterm_hrv(shortterm_hrv>1000 | shortterm_hrv<-1000) = [];
    sd2_val(1) = std(shortterm_hrv);

    peak_params.likelihood_power_env_hist_peak_th = 90;
    peak_params.p_signal_th = 90;
    peak_params.p_residual_th = 95;
    [~, rpeak_indexes_in_{2}] = peak_det_likelihood_long_recs(data_channel, fs, seg_len_time, pad_len_time, peak_params);


    rr_ms = 1000*diff(rpeak_indexes_in_{2})/fs;
    shortterm_hrv = diff(rr_ms);
    shortterm_hrv(shortterm_hrv>1000 | shortterm_hrv<-1000) = [];
    sd2_val(2) = std(shortterm_hrv);

    peak_params.likelihood_power_env_hist_peak_th = 85;
    peak_params.p_signal_th = 85;
    peak_params.p_residual_th = 90;
    [~, rpeak_indexes_in_{3}] = peak_det_likelihood_long_recs(data_channel, fs, seg_len_time, pad_len_time, peak_params);

    rr_ms = 1000*diff(rpeak_indexes_in_{3})/fs;
    shortterm_hrv = diff(rr_ms);
    shortterm_hrv(shortterm_hrv>1000 | shortterm_hrv<-1000) = [];
    sd2_val(3) = std(shortterm_hrv);

    [~,indmin] = min(sd2_val);

    ecg_rpeaks_index = rpeak_indexes_in_{indmin};


end

if length(ecg_rpeaks_index)<4
    L = length(ecg_rpeaks_index);

    positions.Pon = nan(1,L);
    positions.P = nan(1,L);
    positions.Poff = nan(1,L);

    positions.QRSon = nan(1,L);
    positions.R = nan(1,L);
    positions.QRSoff = nan(1,L);

    positions.Ton = nan(1,L);
    positions.T = nan(1,L);
    positions.Toff = nan(1,L);

    positions.P_score = zeros(1,L);
    positions.beat_quality_score = zeros(1,L);
    positions.beat_snr = bqs2snr(positions.beat_quality_score);
    positions.index_clustering = nan(1,L);
    positions.rpeak_bp_lower_cutoff_hz = rpeak_bp_lower_cutoff_hz;

    return
end


data = data(:)';
data = data - lp_filter_zero_phase(data, 0.5/fs);
ecg_rpeaks_index = ecg_rpeaks_index(:);
ecg_rpeaks_index_org = ecg_rpeaks_index;
ind_org = 1:length(ecg_rpeaks_index_org);


% The beat clustering of the preprocessing needs more inner beats than
% clusters; a strip that is too short for it is a failed delineation (NaN
% positions, the given R peaks), not an error.
try
    [beat_quality_score, ecg_rpeaks_index, P_rpeaks_index, max_min_r] = preprocess_rpeaks(data, ecg_rpeaks_index, fs, max(2,max_clusters));
catch err
    warning('LSIM failed in computing all fiducial points')
    EXITFLAG.status = 'failed';
    EXITFLAG.message = err;
    positions = lsim_nan_positions(length(ecg_rpeaks_index_org), ecg_rpeaks_index_org(:)', rpeak_bp_lower_cutoff_hz);
    return
end
% ecg_rpeaks_index_org = ecg_rpeaks_index;
beat_quality_twave = beat_quality_score;

% TODO (docs/TODO.md, T03): see the help
if flag_post_processing>0
    index_remove1 = find(beat_quality_score<0.5);
else
    index_remove1 = find(beat_quality_score<0.4);
end
ecg_rpeaks_index(index_remove1) =[];
ind_org(index_remove1) =[];
beat_quality_twave(index_remove1) =[];

rr_intervals_ecg = hr_smoother_conditional_z_score(ecg_rpeaks_index);
N = max(5,min(60,ceil(length(ecg_rpeaks_index)/20)));
rr_intervals_ecg(rr_intervals_ecg>1.75*fs) = 1.75*fs;
avg_intervals_ecg = movmean(rr_intervals_ecg,[N,N]);
index_remove = 1+find(((diff(ecg_rpeaks_index(:))./avg_intervals_ecg-1)<-0.4 & ~(diff(ecg_rpeaks_index(:))>0.8*fs)) | diff(ecg_rpeaks_index(:))<0.25*fs);
ecg_rpeaks_index(index_remove) =[];
beat_quality_twave(index_remove) =[];

index_remove2 = ind_org(index_remove);
index_remove = unique([index_remove1(:);index_remove2(:)]);

if flag_post_processing>0
    g_windows = min(1,max(0.5,1.25*median(avg_intervals_ecg)/fs));
else
    g_windows = 1;
end

if nargin > 5 && ~isempty(varargin{3})
    win_sample_qrs = round(fs*varargin{3});
else
    win_sample_qrs = round(1*sample_10ms*g_windows);
end

if nargin > 6 && ~isempty(varargin{4})
    win_sample_T = round(fs*varargin{4});
else
    win_sample_T = round(2*sample_10ms*g_windows);
end

if nargin > 7 && ~isempty(varargin{5})
    win_sample_P = round(fs*varargin{5});
else
    win_sample_P = round(sample_10ms*g_windows);
end



% G = gcd( fs_fd,fs );
% data = resample(data,fs_fd/G,fs/G);

try

    ctx = struct();
    ctx.data                 = data;
    ctx.ecg_rpeaks_index     = ecg_rpeaks_index;
    ctx.fs                   = fs;
    ctx.max_clusters         = max_clusters;
    ctx.flag_post_processing = flag_post_processing;
    ctx.flag_prune_P         = flag_prune_P;
    ctx.twave_shape          = twave_shape;
    ctx.time_prior_mode      = time_prior_mode;
    ctx.beat_quality_twave   = beat_quality_twave;
    ctx.max_min_r            = max_min_r;
    ctx.P_rpeaks_index       = P_rpeaks_index;
    ctx.win_sample_qrs       = win_sample_qrs;
    ctx.win_sample_T         = win_sample_T;
    ctx.win_sample_P         = win_sample_P;
    ctx.sample_10ms          = sample_10ms;
    ctx.sample_70ms          = sample_70ms;
    ctx.sample_100ms         = sample_100ms;
    ctx.sample_250ms         = sample_250ms;
    ctx.sample_350ms         = sample_350ms;

    ctx = build_beat_context(ctx);
    [positions, ctx] = detect_qrs(ctx);
    positions = detect_twave(ctx, positions);
    positions = detect_pwave(ctx, positions);

    L = length(ecg_rpeaks_index_org);
    index_R = 1:L;
    index_R(index_remove) =[];
    positions_out.Pon = nan(1,L);    positions_out.Pon(index_R) = positions.Pon;
    positions_out.P = nan(1,L);      positions_out.P(index_R) = positions.P;
    positions_out.Poff = nan(1,L);   positions_out.Poff(index_R) = positions.Poff;

    positions_out.QRSon = nan(1,L);  positions_out.QRSon(index_R) = positions.QRSon;
    positions_out.R = nan(1,L);      positions_out.R = ecg_rpeaks_index_org(:)';
    positions_out.QRSoff = nan(1,L); positions_out.QRSoff(index_R) = positions.QRSoff;

    positions_out.Ton = nan(1,L);    positions_out.Ton(index_R) = positions.Ton;
    positions_out.T = nan(1,L);      positions_out.T(index_R) = positions.T;
    positions_out.Toff = nan(1,L);   positions_out.Toff(index_R) = positions.Toff;

    positions_out.P_score = zeros(1,L);  positions_out.P_score(index_R) = positions.P_score;
    positions_out.beat_quality_score = zeros(1,L); positions_out.beat_quality_score(index_R) = positions.beat_quality_score;
    positions_out.beat_snr = bqs2snr(positions_out.beat_quality_score);
    cluster_labels = expand_cluster_labels(ctx.index_clustering, length(ecg_rpeaks_index));
    positions_out.index_clustering = nan(1,L);
    positions_out.index_clustering(index_R) = cluster_labels;
    positions_out.rpeak_bp_lower_cutoff_hz = rpeak_bp_lower_cutoff_hz;

    positions = positions_out;

catch err

    warning('LSIM failed in computing all fiducial points')
    EXITFLAG.status = 'failed';
    EXITFLAG.message = err;
    L = length(ecg_rpeaks_index_org);
    index_R = 1:L;
    index_R(index_remove) =[];

    if  exist('positions', 'var') == 0
        L = length(ecg_rpeaks_index_org);

        positions.Pon = nan(1,L);
        positions.P = nan(1,L);
        positions.Poff = nan(1,L);

        positions.QRSon = nan(1,L);
        positions.R = ecg_rpeaks_index_org(:)';
        positions.QRSoff = nan(1,L);

        positions.Ton = nan(1,L);
        positions.T = nan(1,L);
        positions.Toff = nan(1,L);

        positions.P_score = zeros(1,L);
        positions.beat_quality_score = zeros(1,L);
        positions.beat_snr = bqs2snr(positions.beat_quality_score);
        positions.index_clustering = nan(1,L);
        positions.rpeak_bp_lower_cutoff_hz = rpeak_bp_lower_cutoff_hz;
        if exist('ctx','var') && isfield(ctx,'index_clustering')
            cluster_labels = expand_cluster_labels(ctx.index_clustering, length(ecg_rpeaks_index));
            positions.index_clustering(index_R) = cluster_labels;
        end

        return
    end

    if ~isfield(positions,'Pon')
        positions_out.Pon = nan(1,L);
    else
        positions_out.Pon = nan(1,L);    positions_out.Pon(index_R) = positions.Pon;
    end
    if ~isfield(positions,'P')
        positions_out.P = nan(1,L);
    else
        positions_out.P = nan(1,L);      positions_out.P(index_R) = positions.P;
    end
    if ~isfield(positions,'Poff')
        positions_out.Poff = nan(1,L);
    else
        positions_out.Poff = nan(1,L);   positions_out.Poff(index_R) = positions.Poff;
    end

    if ~isfield(positions,'QRSon')
        positions_out.QRSon = nan(1,L);
    else
        positions_out.QRSon = nan(1,L); positions_out.QRSon(index_R) = positions.QRSon;
    end

    if ~isfield(positions,'R')
        positions_out.R = nan(1,L);
    else
        positions_out.R = nan(1,L);      positions_out.R = ecg_rpeaks_index_org(:)';
    end

    if ~isfield(positions,'QRSoff')
        positions_out.QRSoff = nan(1,L);
    else
        positions_out.QRSoff = nan(1,L); positions_out.QRSoff(index_R) = positions.QRSoff;
    end

    if ~isfield(positions,'Ton')
        positions_out.Ton = nan(1,L);
    else
        positions_out.Ton = nan(1,L);    positions_out.Ton(index_R) = positions.Ton;
    end

    if ~isfield(positions,'T')
        positions_out.T = nan(1,L);
    else
        positions_out.T = nan(1,L);      positions_out.T(index_R) = positions.T;
    end

    if ~isfield(positions,'Toff')
        positions_out.Toff = nan(1,L);
    else
        positions_out.Toff = nan(1,L);   positions_out.Toff(index_R) = positions.Toff;
    end


    if ~isfield(positions,'P_score')
        positions_out.P_score = zeros(1,L);
    else
        positions_out.P_score = zeros(1,L);  positions_out.P_score(index_R) = positions.P_score;
    end

    if ~isfield(positions,'beat_quality_score')
        positions_out.beat_quality_score = zeros(1,L);
    else
        positions_out.beat_quality_score = zeros(1,L); positions_out.beat_quality_score(index_R) = positions.beat_quality_score;
    end

    positions_out.beat_snr = bqs2snr(positions_out.beat_quality_score);
    positions_out.index_clustering = nan(1,L);
    if exist('ctx','var') && isfield(ctx,'index_clustering')
        cluster_labels = expand_cluster_labels(ctx.index_clustering, length(ecg_rpeaks_index));
        positions_out.index_clustering(index_R) = cluster_labels;
    end
    positions_out.rpeak_bp_lower_cutoff_hz = rpeak_bp_lower_cutoff_hz;

    positions = positions_out;
end

end

% ======================================================================
%  build_beat_context : baseline removal, beat blocks and FCM clustering
%  (shared preparation used by all three wave detectors)
% ======================================================================
function ctx = build_beat_context(ctx)

data             = ctx.data;
ecg_rpeaks_index = ctx.ecg_rpeaks_index;
fs               = ctx.fs;
max_clusters     = ctx.max_clusters;
sample_10ms      = ctx.sample_10ms;
sample_70ms      = ctx.sample_70ms;
sample_100ms     = ctx.sample_100ms;
sample_250ms     = ctx.sample_250ms;
sample_350ms     = ctx.sample_350ms;

    rr_intervals_ecg = hr_smoother_conditional_z_score(ecg_rpeaks_index);
    N = max(5,min(60,ceil(length(ecg_rpeaks_index)/20)));
    rr_intervals_ecg(rr_intervals_ecg>1.75*fs) = 1.75*fs;
    avg_intervals_ecg = movmean(rr_intervals_ecg,[N,N]);
    avg_intervals_ecg = [avg_intervals_ecg;avg_intervals_ecg(end)];
    rr_intervals_ecg = [rr_intervals_ecg;rr_intervals_ecg(end)];


    % pqrs_bloks = zeros(length(ecg_rpeaks_index)-2,sample_250ms+sample_70ms+1);
    % t_bloks = zeros(length(ecg_rpeaks_index)-2,round(sample_350ms*min(2,max(max(1,avg_intervals_ecg/(2*sample_350ms)))))-sample_70ms);
    % max_T = size(t_bloks,2);
    % max_qrs = size(t_bloks,2);

    % for p = 2:length(ecg_rpeaks_index)-1
    %     this_qrs_index = ecg_rpeaks_index(p)-min(sample_250ms,floor(0.3*rr_intervals_ecg(p-1))):ecg_rpeaks_index(p)+sample_70ms;
    %     if any(this_qrs_index<1)||any(this_qrs_index>length(data))
    %         continue;
    %     end

    %     if length(this_qrs_index)>max_qrs
    %         this_qrs_index = this_qrs_index(end-max_qrs+1:end);
    %     end

    %     pqrs_bloks(p-1,end-length(this_qrs_index)+1:end) = data(this_qrs_index) ;


    %     this_t_index = ecg_rpeaks_index(p)+sample_70ms+1:ecg_rpeaks_index(p)+min(sample_350ms*min(2,max(1,avg_intervals_ecg(p)/(2*sample_350ms))),floor(0.7*rr_intervals_ecg(p)));
    %     if any(this_t_index>length(data))
    %         continue;
    %     end

    %     if length(this_t_index)>max_T
    %         this_t_index = this_t_index(1:max_T);
    %     end

    %     t_bloks(p-1,1:length(this_t_index)) =  data(this_t_index);

    % end
    % ecg_blocks = [pqrs_bloks,t_bloks];

    ecg_raw = data;
    size_T = floor(sample_350ms*min(2,max(max(1,avg_intervals_ecg/(2*sample_350ms)))))-sample_70ms;
    beat_length = ceil(0.8*median(avg_intervals_ecg));
    sample_qrs = ceil(beat_length*0.4);
    sample_t = beat_length - sample_qrs;

    ecg_blocks_fcm = zeros(length(ecg_rpeaks_index)-2,beat_length);

    for p = 2:length(ecg_rpeaks_index)-1

        this_qrs_index = ecg_rpeaks_index(p)-min(sample_250ms,floor(0.3*rr_intervals_ecg(p-1))):ecg_rpeaks_index(p);
        next_qrs_index = ecg_rpeaks_index(p+1)-min(sample_250ms,floor(0.3*rr_intervals_ecg(p))):ecg_rpeaks_index(p+1);

        sample_T = size_T+sample_70ms;
        this_t_index = ecg_rpeaks_index(p)+1: max(ecg_rpeaks_index(p)+2*sample_70ms ,min(next_qrs_index(1)-1,ecg_rpeaks_index(p)+sample_T)) ;
        if length(this_t_index)<sample_70ms/2
            this_t_index = ecg_rpeaks_index(p)+sample_70ms+1:ecg_rpeaks_index(p)+2*sample_70ms;
        end

        if any(this_qrs_index<1)||any(this_qrs_index>length(ecg_raw))
            continue;
        end

        if any(this_t_index>length(ecg_raw))
            continue;
        end

        ecg_blocks_fcm(p-1,1:sample_qrs) = interp1(1:length(this_qrs_index), ecg_raw(this_qrs_index), linspace(1, length(this_qrs_index), sample_qrs), 'linear');
        ecg_blocks_fcm(p-1,sample_qrs+1:end) = interp1(1:length(this_t_index), ecg_raw(this_t_index), linspace(1, length(this_t_index), sample_t), 'linear');

    end

    max_val_fcm = prctile(ecg_blocks_fcm,99.5);
    min_val_fcm = prctile(ecg_blocks_fcm,0.5);

    for i = 1:size(ecg_blocks_fcm,2)
        ecg_blocks_fcm(ecg_blocks_fcm(:,i)>max_val_fcm(i),i) = max_val_fcm(i);
        ecg_blocks_fcm(ecg_blocks_fcm(:,i)<min_val_fcm(i),i) = min_val_fcm(i);
    end

    fcm_features = ecg_blocks_fcm; % [ecg_blocks_fcm, 10*(avg_intervals_ecg(2:end-1)-mean(avg_intervals_ecg))/fs, 3*((1:length(ecg_rpeaks_index)-2)'/length(ecg_rpeaks_index)-0.5)];
    fcm_features = fillmissing(fcm_features,"linear");


    [index_clustering, num_cls] = cluster_beats_fcm(fcm_features, max_clusters, beat_length);
    % check the beat quality Pwave quality
    ecg_blocks = fcm_features;
    clear cls_mn_ecg
    for c = 1:length(num_cls)
        ind_c = index_clustering(index_clustering(:,2)==num_cls(c),1);
        cls_mn_ecg(c,:) = mean(ecg_blocks(ind_c,:),1);
    end

    rpeak_intervals = cell(length(ecg_rpeaks_index)-2,1);
    baseline_intervals = cell(length(ecg_rpeaks_index)-2,1);
    T = length(data);
    for p = 2:length(ecg_rpeaks_index)-1
        rpeak_intervals{p-1} = (ecg_rpeaks_index(p)-sample_70ms:ecg_rpeaks_index(p)+sample_70ms)';
        this_t_index_end = ecg_rpeaks_index(p)+min(sample_350ms*min(2,max(1,avg_intervals_ecg(p)/(2*sample_350ms))),floor(0.7*rr_intervals_ecg(p)));
        next_p_start = ecg_rpeaks_index(p+1) - min(2*sample_70ms*min(2,max(1,avg_intervals_ecg(p)/(2*sample_350ms))),floor(0.25*rr_intervals_ecg(p)));
        this_t_index_end = max(1,this_t_index_end);
        next_p_start = min(T,next_p_start);
        baseline_intervals{p-1} = (ceil(this_t_index_end):floor(next_p_start))';
    end
    rpeak_intervals_mat = cell2mat( rpeak_intervals);
    baseline_intervals_mat = cell2mat( baseline_intervals);
    L = length(rpeak_intervals_mat);

ctx.avg_intervals_ecg      = avg_intervals_ecg;
ctx.rr_intervals_ecg       = rr_intervals_ecg;
ctx.index_clustering       = index_clustering;
ctx.num_cls                = num_cls;
ctx.ecg_blocks             = ecg_blocks;
ctx.rpeak_intervals_mat    = rpeak_intervals_mat;
ctx.baseline_intervals_mat = baseline_intervals_mat;

end

% ======================================================================
%  detect_qrs : QRS onset, R peak and QRS offset
% ======================================================================
function [positions, ctx] = detect_qrs(ctx)

data                   = ctx.data;
fs                     = ctx.fs;
ecg_rpeaks_index       = ctx.ecg_rpeaks_index;
sample_10ms            = ctx.sample_10ms;
sample_70ms            = ctx.sample_70ms;
sample_100ms           = ctx.sample_100ms;
sample_250ms           = ctx.sample_250ms;
sample_350ms           = ctx.sample_350ms;
win_sample_qrs         = ctx.win_sample_qrs;
rpeak_intervals_mat    = ctx.rpeak_intervals_mat;
baseline_intervals_mat = ctx.baseline_intervals_mat;
max_min_r              = ctx.max_min_r;
P_rpeaks_index         = ctx.P_rpeaks_index;
avg_intervals_ecg      = ctx.avg_intervals_ecg;
rr_intervals_ecg       = ctx.rr_intervals_ecg;
index_clustering       = ctx.index_clustering;
num_cls                = ctx.num_cls;
flag_post_processing   = ctx.flag_post_processing;
time_prior_mode        = ctx.time_prior_mode;
L = length(rpeak_intervals_mat);

    % Optimal filtering for QRS
    Cxy = zeros(1,17);
    for f = 1:16 % in Hz
        data_qrs = lp_filter_zero_phase(data, 35/fs);
        data_rh = data_qrs;
        data_qrs = data_qrs - lp_filter_zero_phase(data_qrs,0.5*f/fs);
        data_hat = [data_qrs(rpeak_intervals_mat)',ones(L,1)]*(pinv([data_qrs(rpeak_intervals_mat)',ones(L,1)])*data_rh(rpeak_intervals_mat)');

        temp_coef = corrcoef(data_hat,data_rh(rpeak_intervals_mat)');
        % Cxy(f) = 1-(norm(data_rh(rpeak_intervals_mat)' - data_hat)/  norm(data_rh(rpeak_intervals_mat)));
        Cxy(f) = temp_coef(1,2);
    end
    Cxy(f+1) =0;
    f = find(Cxy<0.975,1,'first')/2;

    win_sample_qrs = round(win_sample_qrs*min(1.25,max(0.75,4/f)));

    data_qrs = lp_filter_zero_phase(data, 35/fs);
    data_qrs = data_qrs - lp_filter_zero_phase(data_qrs,f/fs);

    for p = 1:length(ecg_rpeaks_index)
        if max_min_r(p)>0
            bias_est(p) = data_qrs(ecg_rpeaks_index(p)) - P_rpeaks_index(p);
        else
            bias_est(p) = data_qrs(ecg_rpeaks_index(p)) + P_rpeaks_index(p);
        end
    end

    ecg_denoised_std_prior = movstd(data_qrs,[3*win_sample_qrs,3*win_sample_qrs]);
    ecg_denoised_ndiff = [zeros(1,win_sample_qrs-ceil(win_sample_qrs/2)), data(:,win_sample_qrs+1:end) - data(:,1:end-win_sample_qrs),zeros(1,win_sample_qrs-floor(win_sample_qrs/2))];
    ecg_denoised_ndiff = abs(ecg_denoised_ndiff);

    baseline_std = movstd(data,[3*sample_10ms,3*sample_10ms]);
    perc_5 = prctile(baseline_std,1);
    perc_5 = max(10^-10,perc_5);
    baseline_std(baseline_std<perc_5) = perc_5;
    baseline_weights = 1./baseline_std.^4;
    % [aa_hist,bb_hist] = hist(data(baseline_intervals_mat),100);
    % [~,idx_max] = max(aa_hist);
    % data_bias = data - (bb_hist(max(1,idx_max-1)) + bb_hist(idx_max))/2;

    biase_est = sum(data(baseline_intervals_mat).*baseline_weights(baseline_intervals_mat))/sum(baseline_weights(baseline_intervals_mat));
    data_bias = data - biase_est;

    time_prior = select_time_prior(ecg_denoised_std_prior,time_prior_mode);
    % Unified LSIM transition feature: absolute local difference.
    data_r_diff = time_prior.*ecg_denoised_ndiff/2;
    ecg_denoised_std = time_prior.*movstd(data,[win_sample_qrs,win_sample_qrs]) ;

    md_data_r_diff = median(data_r_diff);

    % data_temp = lp_filter_zero_phase(data, 35/fs);
    % data_temp = data_temp - lp_filter_zero_phase(data_temp,0.5/fs);
    % data_env = abs(data_r);
    % [a_hist,b_hist] = hist(data_r,100);
    % [~,idx_max] = max(a_hist);
    % data_env = abs(data_r - b_hist(idx_max));

    data_env = abs(data_bias);

    pqrs_bloks_on = cell(2,length(ecg_rpeaks_index)-2);
    pqrs_bloks_on_index = cell(1,length(ecg_rpeaks_index)-2);

    mean_init_on_1 = cell(1,length(ecg_rpeaks_index)-2);
    mean_init_on_2 = cell(1,length(ecg_rpeaks_index)-2);

    first_qrson = nan * ecg_rpeaks_index;
    for p = 2:length(ecg_rpeaks_index)-1

        temp_index = ecg_rpeaks_index(p)-min(2*sample_100ms,round(avg_intervals_ecg(p)/5)):ecg_rpeaks_index(p)-sample_10ms;

        val_rpeak = max(data_env(ecg_rpeaks_index(p)-sample_70ms:ecg_rpeaks_index(p)+sample_70ms));
        if max_min_r(p)<0
            [TF,P] = islocalmax(data_bias(temp_index),'MaxNumExtrema',1,'MinProminence',0.5*val_rpeak);
        else
            [TF,P] = islocalmin(data_bias(temp_index),'MaxNumExtrema',1,'MinProminence',0.5*val_rpeak);
        end


        TF = find(TF);

        if ~isempty(TF)
            if abs(data_bias(temp_index(TF))) < 0.25*val_rpeak
                TF = [];
            end
        else
            gain_qrs = linspace(0.5*min(1,sample_70ms /length(temp_index)),1,length(temp_index));
            if max_min_r(p)<0
                [TF,P] = islocalmax(data_bias(temp_index).*gain_qrs,'MaxNumExtrema',1,'MinProminence',0.25*val_rpeak);
            else
                [TF,P] = islocalmin(data_bias(temp_index).*gain_qrs,'MaxNumExtrema',1,'MinProminence',0.25*val_rpeak);
            end

            TF = find(TF);
            if ~isempty(TF) && abs(data_bias(temp_index(TF))) < 0.15*val_rpeak
                TF = [];
            else
                [P,idx_sort] = sort(P,'descend');
                if ~isempty(TF) && (length(temp_index)-TF>5*sample_10ms)
                    TF = [];
                elseif isempty(TF) && 1.2*P(1)>0.25*val_rpeak && (length(temp_index)-idx_sort(1)<4*sample_10ms)
                    TF = idx_sort(1);
                end
            end
        end

        change_sign = 1;

        if ~isempty(TF) && sign(data_qrs(temp_index(TF))) ~= sign(data_qrs(ecg_rpeaks_index(p)))
            starting_peak_p = temp_index(TF);
            change_sign = -1;
        else
            starting_peak_p = ecg_rpeaks_index(p);
        end

        this_thr = 0.1*max(data_r_diff(starting_peak_p-3*sample_10ms:starting_peak_p)) + md_data_r_diff;
        max_sample_qrson_thr = 2*sample_100ms+1 - find(data_r_diff(starting_peak_p-2*sample_100ms:starting_peak_p) < this_thr, 1 ,"last");
        max_sample_qrson_thr = min(max_sample_qrson_thr,sample_100ms+sample_70ms);
        if ~isempty(TF)
            max_sample_qrson_thr = min(max_sample_qrson_thr,sample_70ms);
        else
            max_sample_qrson_thr = min(max_sample_qrson_thr,sample_100ms+sample_70ms);
        end
        if isempty(max_sample_qrson_thr)
            first_qrson(p) = starting_peak_p;
            max_sample_qrson_thr = sample_70ms;
        else
            first_qrson(p) = starting_peak_p-max_sample_qrson_thr;
        end

        max_sample_qrson_thr = 2*max_sample_qrson_thr;
        max_sample_qrson = round((sample_100ms+2*sample_10ms)*max(1,rr_intervals_ecg(p-1)/(2*sample_350ms)));
        if change_sign==1
            max_sample_qrson = max(max_sample_qrson,max_sample_qrson_thr);
        else
            max_sample_qrson = max(sample_70ms,max_sample_qrson_thr);
        end
        max_sample_qrson = min(max(max(sample_70ms,max_sample_qrson_thr),round(avg_intervals_ecg(p)/5)),max_sample_qrson);

        this_qrson_index = starting_peak_p-max_sample_qrson:starting_peak_p;
        % TODO (docs/TODO.md, T07): see the help
        if any(this_qrson_index<1)
            pqrs_bloks_on{1,p-1} = ecg_denoised_ndiff(this_qrson_index);
            pqrs_bloks_on{1,p-1} = ecg_denoised_std(this_qrson_index) ;
            pqrs_bloks_on_index{p-1} = this_qrson_index;
            continue;
        end

        if change_sign==1
            temp = ecg_denoised_std(this_qrson_index(1:end-3*sample_10ms));
        else
            temp = ecg_denoised_std(this_qrson_index);
        end


        if length(temp)>min(5*sample_10ms,round(avg_intervals_ecg(p)/10)) && mean(temp(end-2*sample_10ms:end )) < 3*mean(temp(1:2*sample_10ms))
            a = polyfit(1:length(temp),temp,2);
            if a(1)>0
                ind_drop_pq = round(-a(2)/(2*a(1)));
                ind_drop_pq = min(length(temp)-3*sample_10ms, max(1,ind_drop_pq));
            else
                ind_drop_pq =[];
            end
            if isempty(ind_drop_pq)
                ind_drop_pq = 1;
            end

            this_qrson_index = this_qrson_index(ind_drop_pq:end);
        end

        pwave_temp = data_bias(this_qrson_index(1)-sample_10ms*3:this_qrson_index(end));
        [TF,P] = islocalmax(pwave_temp,'MaxNumExtrema',1,'MinProminence',0.05*val_rpeak);
        TF_pmax = find(TF);
        [TF,P] = islocalmin(pwave_temp,'MaxNumExtrema',1,'MinProminence',0.05*val_rpeak);
        TF_pmin = find(TF);

        if ~isempty(TF_pmax) && ~isempty(TF_pmin) && abs(TF_pmax-TF_pmin)>3*sample_10ms && length(pwave_temp)-max(TF_pmax,TF_pmin)>3*sample_10ms && max(TF_pmax,TF_pmin)>5*sample_10ms
            ind_drop_pq = max(1,max(TF_pmax,TF_pmin)-sample_10ms*5);
            this_qrson_index = this_qrson_index(ind_drop_pq:end);
        end

        if change_sign>0 % if there is no change in rpeak allow more spaning
            dur_this = min(length(this_qrson_index)-1, max(sample_70ms,round(length(this_qrson_index)/2)));
        else
            dur_this = min(sample_70ms,round(length(this_qrson_index)/2));
        end

        gain_sig = ones(1,length(this_qrson_index));
        ind_extrm =[];
        if  change_sign>0
            rpeak_val = abs(data_bias(starting_peak_p));
        else
            rpeak_val = max(abs(data_bias(starting_peak_p)),abs(data_bias(ecg_rpeaks_index(p))));
        end

        if max_min_r(p)<0 && change_sign>0 || max_min_r(p)>0 && change_sign<0
            %flag_type = 'max';
            flag_type = 1;
            [TF,P] = islocalmax(data(this_qrson_index(end-dur_this:end-sample_10ms)),'MaxNumExtrema',1,'MinProminence',0.1*rpeak_val);
        else
            %flag_type = 'min';
            flag_type = -1;
            [TF,P] = islocalmin(data(this_qrson_index(end-dur_this:end-sample_10ms)),'MaxNumExtrema',1,'MinProminence',0.1*rpeak_val);
        end

        TF = find(TF);
        temp_index = this_qrson_index(end-dur_this:end-sample_10ms);
        if ~isempty(TF) && abs(data_bias(temp_index(TF))) > P(TF)/2
            first_try = 1;
        else
            TF = [];
            first_try = 0;
        end
        [p_sort,idx_sort] = sort(P,"descend");
        if ~isempty(TF) || (change_sign>0 && p_sort(2)~=0 && p_sort(1)/p_sort(2)>10 && p_sort(1)>0.03*rpeak_val && idx_sort(1)>idx_sort(2)) || (p_sort(2)==0 && p_sort(1)>0.05*rpeak_val) || (change_sign>0 && p_sort(1)>0.05*rpeak_val && dur_this-idx_sort(1)<4*sample_10ms)
            if isempty(TF)
                [~,TF]= max(P);
            end
            if (change_sign>0 && p_sort(1)>0.05*rpeak_val && dur_this-idx_sort(1)<4*sample_10ms)
                first_try = 1;
            end
            ind_extrm = length(this_qrson_index)-dur_this-1 +TF;
            P = P(TF);
        end


        if ~isempty(ind_extrm) && ind_extrm>2*sample_10ms && ind_extrm<length(this_qrson_index) - 2*sample_10ms
            temp = data(this_qrson_index(end-dur_this:end-sample_10ms));
            if flag_type>0
                sample_win_gain = TF - find(temp(1:TF)<temp(TF)-0.8*P,1,'last')+1;
            else
                sample_win_gain = TF - find(temp(1:TF)>temp(TF)+0.8*P,1,'last')+1;
            end

            if isempty(sample_win_gain)
                sample_win_gain = sample_10ms;
            end

            if ind_extrm-sample_win_gain > 2*sample_10ms * min(2,max(0.5,avg_intervals_ecg(p)/fs)) && sample_win_gain  < 1.2*(length(this_qrson_index) -ind_extrm + sample_10ms)
                temp = min(10,max(0,rpeak_val/P-1))*gausswin(2*sample_win_gain+1)';
                gain_sig(ind_extrm-sample_win_gain:ind_extrm) = gain_sig(ind_extrm-sample_win_gain:ind_extrm)+temp(sample_win_gain+1:end);
            else
                ind_extrm = [];
            end

        else
            ind_extrm = [];
        end

        if length(this_qrson_index)>sample_70ms
            temp = ecg_denoised_std(this_qrson_index);
            thr_pq = mean(temp(end-3*sample_10ms:end))/10;
            ind_last = find(temp(end-3*sample_10ms:end)<2*thr_pq,1,'last')-1;

            if isempty(ind_last)
                temp = ecg_denoised_std(this_qrson_index(1:end-2*sample_10ms));
                thr_pq = min(thr_pq/2,mean(temp(end-3*sample_10ms:end))/5);
                ind_last = find(temp(end-3*sample_10ms:end)<2*thr_pq,1,'last')-1;
                if isempty(ind_last)
                    ind_last = 0;
                end
            end
            [TF,P] = islocalmin(temp(1:end-3*sample_10ms+ind_last),'MaxNumExtrema',1,'MinProminence',thr_pq);
            ind_drop_pq = find(TF);

            if isempty(ind_extrm)
                ind_extrm = length(this_qrson_index);
            end

            if isempty(ind_drop_pq) || (ind_drop_pq> ind_extrm-2*sample_10ms && ind_extrm < length(this_qrson_index))|| temp(ind_drop_pq)> 5*mean(temp(1:ind_drop_pq)) || (ind_drop_pq> length(this_qrson_index)-4*sample_10ms )
                ind_drop_pq = 1;
            else
                ind_drop_pq = find(temp(1:ind_drop_pq)>temp(ind_drop_pq)+0.2*P(ind_drop_pq),1,'last');
                if isempty(ind_drop_pq)
                    ind_drop_pq = find(TF);
                end
            end

            if ind_drop_pq == 1
                temp = ecg_denoised_std(this_qrson_index);

                [TF,P] = islocalmax(temp(1:end-5*sample_10ms),'MaxNumExtrema',1,'MinProminence',thr_pq);
                ind_drop_pq = find(TF);

                if isempty(ind_drop_pq) || (ind_drop_pq> ind_extrm-5*sample_10ms && ind_extrm < length(this_qrson_index)) || (ind_drop_pq> length(this_qrson_index)-7*sample_10ms )
                    ind_drop_pq = 1;
                else
                    ind_drop_pq = ind_drop_pq +  find(temp(ind_drop_pq+1:end)<temp(ind_drop_pq)-0.8*P(ind_drop_pq),1,'last');
                    if isempty(ind_drop_pq)
                        ind_drop_pq = find(TF);
                    end
                end

            end

        else
            ind_drop_pq = 1;
        end

        if isempty(ind_extrm)
            ind_extrm = length(this_qrson_index);
        end
        ind_extrm = ind_extrm -ind_drop_pq +1;
        this_qrson_index = this_qrson_index(ind_drop_pq:end);
        prior_win = gausswin(4*max(sample_70ms ,length(this_qrson_index))+1)';
        prior_win = prior_win(ceil(length(prior_win)/2)-2*length(this_qrson_index):ceil(length(prior_win)/2)+2*length(this_qrson_index));
        gain_sig = gain_sig(ind_drop_pq:end).*prior_win(length(this_qrson_index)+2:2*length(this_qrson_index)+1);

        if change_sign>0 && first_try>0 && ind_drop_pq==1
            this_qrson_index = this_qrson_index(1:ind_extrm);
            gain_sig = gain_sig(1:ind_extrm);
        end

        pqrs_bloks_on{1,p-1} = data_r_diff(this_qrson_index).*gain_sig;
        pqrs_bloks_on{2,p-1} = ecg_denoised_std(this_qrson_index).*gain_sig ;

        pqrs_bloks_on_index{p-1} = this_qrson_index;
        dur_block(p-1,1) = length(this_qrson_index);

        data_r_diff(this_qrson_index) = data_r_diff(this_qrson_index).*gain_sig;
        ecg_denoised_std(this_qrson_index) = ecg_denoised_std(this_qrson_index).*gain_sig;

        dur_this = round(length(this_qrson_index)/2);
        mean_init_on_1{1,p-1} = [data_r_diff(this_qrson_index(1:dur_this));ecg_denoised_std(this_qrson_index(1:dur_this))];
        mean_init_on_2{1,p-1} = [data_r_diff(this_qrson_index(dur_this:end));ecg_denoised_std(this_qrson_index(dur_this:end))];

    end

    this_fiducials = lsim_onoff_detection(pqrs_bloks_on, mean_init_on_1, mean_init_on_2, pqrs_bloks_on_index, ...
        'qrson', 'last', dur_block, index_clustering, num_cls, ecg_rpeaks_index, length(data), fs, sample_10ms, ...
        -ceil(win_sample_qrs/2), [], '');

    % this_fiducials = min(first_qrson(:)',this_fiducials);

    positions.QRSon = this_fiducials;


    ecg_qrson_index = positions.QRSon(:);
    pqrs_bloks_off = cell(2,length(ecg_rpeaks_index)-2);
    pqrs_bloks_off_index = cell(1,length(ecg_rpeaks_index)-2);

    mean_init_off_1 = cell(1,length(ecg_rpeaks_index)-2);
    mean_init_off_2 = cell(1,length(ecg_rpeaks_index)-2);


    mn_qrson =  mean(ecg_rpeaks_index - ecg_qrson_index, 'omitmissing');
    sample_off_search = round(max(sample_100ms+2*sample_10ms, 3*sample_100ms - mn_qrson));
    first_qrsoff = nan * ecg_rpeaks_index;

    for p = 2:length(ecg_rpeaks_index)-1

        temp_index = ecg_rpeaks_index(p)+sample_10ms:ecg_rpeaks_index(p)+min(2*sample_100ms,round(avg_intervals_ecg(p)/5));

        val_rpeak = max(data_env(ecg_rpeaks_index(p)-sample_70ms:ecg_rpeaks_index(p)+sample_70ms));
        if max_min_r(p)<0
            [TF,P] = islocalmax(data_bias(temp_index),'MaxNumExtrema',1,'MinProminence',0.5*val_rpeak);
        else
            [TF,P] = islocalmin(data_bias(temp_index),'MaxNumExtrema',1,'MinProminence',0.5*val_rpeak);
        end

        TF = find(TF);

        if ~isempty(TF)
            if abs(data_bias(temp_index(TF))) < 0.25*val_rpeak
                TF = [];
            end
        elseif (ecg_rpeaks_index(p) - ecg_qrson_index(p)<sample_70ms) && isempty(TF)

            gain_qrs = linspace(1,0.5*min(1,sample_70ms /length(temp_index)),length(temp_index));
            if max_min_r(p)<0
                [TF,P] = islocalmax(data_bias(temp_index).*gain_qrs,'MaxNumExtrema',1,'MinProminence',0.25*val_rpeak);
            else
                [TF,P] = islocalmin(data_bias(temp_index).*gain_qrs,'MaxNumExtrema',1,'MinProminence',0.25*val_rpeak);
            end

            TF = find(TF);
            if ~isempty(TF) && abs(data_bias(temp_index(TF))) < 0.15*val_rpeak
                TF = [];
            else
                [P,idx_sort] = sort(P,'descend');
                if ~isempty(TF) && (TF>5*sample_10ms)
                    TF = [];
                elseif isempty(TF) && 1.2*P(1)>0.25*val_rpeak && (idx_sort(1)<4*sample_10ms)
                    TF = idx_sort(1);
                end
            end
        end


        change_sign = 1;
        if ~isempty(TF) && sign(data_qrs(temp_index(TF))) ~= sign(data_qrs(ecg_rpeaks_index(p)))
            stoping_peak_p = temp_index(TF);
            change_sign = -1;
        else
            stoping_peak_p = ecg_rpeaks_index(p);
        end

        this_thr = 0.1*data_r_diff(stoping_peak_p) + md_data_r_diff;
        max_sample_qrsoff_thr =  find(data_r_diff(stoping_peak_p:stoping_peak_p+2*sample_100ms) < this_thr, 1 ,"first");
        if ~isempty(TF)
            max_sample_qrsoff_thr = min(max_sample_qrsoff_thr,sample_70ms);
        else
            max_sample_qrsoff_thr = min(max_sample_qrsoff_thr,sample_100ms+sample_70ms);
        end
        if isempty(max_sample_qrsoff_thr)
            first_qrsoff(p) = stoping_peak_p;
            max_sample_qrsoff_thr = sample_70ms;
        else
            first_qrsoff(p) = stoping_peak_p + max_sample_qrsoff_thr;
        end

        max_sample_qrsoff_thr = 2*max_sample_qrsoff_thr;
        max_sample_qrsoff = round((sample_100ms+2*sample_10ms)*max(1,rr_intervals_ecg(p-1)/(2*sample_350ms)));
        max_sample_qrsoff = max([max_sample_qrsoff,min(max_sample_qrsoff_thr, sample_off_search)]);

        max_sample_qrsoff = min(max(max(sample_70ms,max_sample_qrsoff_thr),round(avg_intervals_ecg(p)/5)),max_sample_qrsoff);

        this_qrsoff_index = stoping_peak_p+sample_10ms:stoping_peak_p + max_sample_qrsoff;
        if any(this_qrsoff_index>length(data))
            continue;
        end

        falg_st = 0;
        temp = ecg_denoised_std(this_qrsoff_index);
        if length(temp)>min(sample_100ms,round(avg_intervals_ecg(p)/8)) && mean(temp(1:2*sample_10ms)) < 5*mean(temp(end-2*sample_10ms:end))
            a = polyfit(1:length(temp),temp,2);
            if a(1)>0
                ind_drop_st = round(-a(2)/(2*a(1)));
                ind_drop_st = min(length(temp), max(3*sample_10ms,ind_drop_st));
            else
                ind_drop_st =[];
            end
            if isempty(ind_drop_st)
                falg_st = 1;
                ind_drop_st = length(temp);
            end

            this_qrsoff_index = this_qrsoff_index(1:ind_drop_st);
        end

        dur_this = round(length(this_qrsoff_index)/2);
        gain_sig = ones(1,length(this_qrsoff_index));
        ind_extrm =[];

        if  change_sign>0
            rpeak_val = abs(data_bias(stoping_peak_p));
        else
            rpeak_val = max(abs(data_bias(stoping_peak_p)),abs(data_bias(ecg_rpeaks_index(p))));
        end

        if max_min_r(p)<0 && change_sign>0 || max_min_r(p)>0 && change_sign<0
            flag_type = 1;
            [TF,P] = islocalmax(data(this_qrsoff_index(sample_10ms:dur_this)),'MaxNumExtrema',1,'MinProminence',0.1*rpeak_val);
        else
            flag_type = -1;
            [TF,P] = islocalmin(data(this_qrsoff_index(sample_10ms:dur_this)),'MaxNumExtrema',1,'MinProminence',0.1*rpeak_val);
        end

        if ~isempty(TF)
            first_try = 1;
        else
            first_try = 0;
        end

        TF = find(TF);
        [p_sort,idx_sort] = sort(P,"descend");

        if ~isempty(TF) || (change_sign>0 && p_sort(2)~=0 && p_sort(1)/p_sort(2)>10 && p_sort(1)>0.03*rpeak_val && idx_sort(1)<idx_sort(2)) || (p_sort(2)==0 && p_sort(1)>0.05*rpeak_val) || (change_sign>0 && p_sort(1)>0.05*rpeak_val && idx_sort(1)<4*sample_10ms)
            if isempty(TF)
                [~,TF]= max(P);
            end
            if (change_sign>0 && p_sort(1)>0.05*rpeak_val && idx_sort(1)<4*sample_10ms)
                first_try = 1;
            end
            ind_extrm = sample_10ms-1 +TF;
            P = P(TF);
        end


        if ~isempty(ind_extrm)  && ind_extrm>2*sample_10ms && ind_extrm<length(this_qrsoff_index) - 2*sample_10ms
            temp = data(this_qrsoff_index(sample_10ms:dur_this));

            if flag_type>0
                sample_win_gain = find(temp(TF:end)<temp(TF)-0.8*P,1,'first')+1;
            else
                sample_win_gain = find(temp(TF:end)>temp(TF)+0.8*P,1,'first')+1;
            end

            if isempty(sample_win_gain)
                sample_win_gain = sample_10ms;
            end

            if  sample_win_gain  < 1.2*(ind_extrm+sample_10ms)
                temp = min(5,max(0,rpeak_val/P-1))*gausswin(2*sample_win_gain+1)';
                gain_sig(ind_extrm:ind_extrm+sample_win_gain) = gain_sig(ind_extrm:ind_extrm+sample_win_gain)+temp(1:sample_win_gain+1);
            else
                ind_extrm = [];
            end
        end

        if isempty(ind_extrm)
            ind_extrm = 1;
        end

        if change_sign>0 && first_try>0 && falg_st==1
            this_qrsoff_index = this_qrsoff_index(ind_extrm:end);
            gain_sig = gain_sig(ind_extrm:end);
        end

        pqrs_bloks_off{1,p-1} = data_r_diff(this_qrsoff_index).*gain_sig;
        pqrs_bloks_off{2,p-1} = ecg_denoised_std(this_qrsoff_index).*gain_sig ;
        pqrs_bloks_off_index{p-1} = this_qrsoff_index;
        dur_block(p-1,1) = length(this_qrsoff_index);

        data_r_diff(this_qrsoff_index) = data_r_diff(this_qrsoff_index).*gain_sig;
        ecg_denoised_std(this_qrsoff_index) = ecg_denoised_std(this_qrsoff_index).*gain_sig;

        dur_this = round(length(this_qrsoff_index)/2);
        mean_init_off_1{1,p-1} = [data_r_diff(this_qrsoff_index(1:dur_this));ecg_denoised_std(this_qrsoff_index(1:dur_this))];
        mean_init_off_2{1,p-1} = [data_r_diff(this_qrsoff_index(dur_this:end));ecg_denoised_std(this_qrsoff_index(dur_this:end))];

    end

    this_fiducials = lsim_onoff_detection(pqrs_bloks_off, mean_init_off_1, mean_init_off_2, pqrs_bloks_off_index, ...
        'qrsoff', 'first', dur_block, index_clustering, num_cls, ecg_rpeaks_index, length(data), fs, sample_10ms, ...
        0, [], '');

    positions.QRSoff = this_fiducials;


    % % ecg_qrsoff_index = positions.QRSoff;
    % % ecg_Twave = data_bias;
    % %
    % % for p = 2:length(ecg_rpeaks_index)-1
    % %
    % %     this_qrs_index = ecg_qrson_index(p) : ecg_qrsoff_index(p);
    % %     ecg_Twave(this_qrs_index) = linspace(ecg_Twave(this_qrs_index(1)),ecg_Twave(this_qrs_index(end)) , length(this_qrs_index) );
    % %
    % % end
    % %
    % % ecg_Twave = lp_filter_zero_phase(ecg_Twave, 30/fs);
    % %
    % % ecg_T_ndiff = [zeros(1,win_sample_T-ceil(win_sample_T/2)), ecg_Twave(win_sample_T+1:end) - ecg_Twave(1:end-win_sample_T),zeros(1,win_sample_T-floor(win_sample_T/2))];
    % % ecg_T_ndiff = abs(ecg_T_ndiff);
    % %
    % % std_data = std(ecg_Twave);
    % % std_diff = mean(ecg_T_ndiff)+2*std(ecg_T_ndiff);
    % % std_diff2 = mean(ecg_T_ndiff)+1*std(ecg_T_ndiff);
    % % for p = 2:length(ecg_rpeaks_index)-1
    % %
    % %     this_qrs_index = ecg_qrson_index(p) : ecg_qrsoff_index(p);
    % %     % abs(ecg_denoised_nT(this_qrs_index(1)))
    % %     if abs(ecg_Twave(this_qrs_index(1))) > std_data/2 && abs(ecg_Twave(this_qrs_index(1)) - ecg_Twave(this_qrs_index(end))) > std_data
    % %         [val_max,idx_max] = max(ecg_T_ndiff(ecg_qrson_index(p)-sample_70ms:ecg_qrson_index(p)-1));
    % %         idx_max = sample_70ms - idx_max+1;
    % %         if idx_max<3*sample_10ms && (positions.QRSoff(p) - positions.QRSon(p)) < 3*sample_100ms && (val_max>std_diff || (val_max>std_diff2 && abs(ecg_Twave(this_qrs_index(1))) > std_data && abs(ecg_Twave(this_qrs_index(1)) - ecg_Twave(this_qrs_index(end))) > std_data))
    % %             positions.QRSon(p) = positions.QRSon(p) - round(idx_max);
    % %         end
    % %     end
    % %
    % % end
    % %
    % % ecg_qrson_index = positions.QRSon;
    % % ecg_qrsoff_index = positions.QRSoff;
    % % ecg_Twave = data_bias;
    % %
    % % for p = 2:length(ecg_rpeaks_index)-1
    % %
    % %     this_qrs_index = ecg_qrson_index(p) : ecg_qrsoff_index(p);
    % %     ecg_Twave(this_qrs_index) = linspace(ecg_Twave(this_qrs_index(1)),ecg_Twave(this_qrs_index(end)) , length(this_qrs_index) );
    % %
    % % end
    % %
    % % ecg_Twave = lp_filter_zero_phase(ecg_Twave, 30/fs);
    % %
    % % ecg_T_ndiff = [zeros(1,win_sample_T-ceil(win_sample_T/2)), ecg_Twave(win_sample_T+1:end) - ecg_Twave(1:end-win_sample_T),zeros(1,win_sample_T-floor(win_sample_T/2))];
    % % ecg_T_ndiff = abs(ecg_T_ndiff);
    % %
    % % std_data = std(ecg_Twave);
    % % std_diff = mean(ecg_T_ndiff)+2*std(ecg_T_ndiff);
    % % std_diff2 = mean(ecg_T_ndiff)+1*std(ecg_T_ndiff);
    % % for p = 2:length(ecg_rpeaks_index)-1
    % %
    % %     this_qrs_index = ecg_qrson_index(p) : ecg_qrsoff_index(p);
    % %     if abs(ecg_Twave(this_qrs_index(end))) > std_data/2 && abs(ecg_Twave(this_qrs_index(1)) - ecg_Twave(this_qrs_index(end))) > std_data
    % %         [val_max,idx_max] = max(ecg_T_ndiff(ecg_qrsoff_index(p)+1:ecg_qrsoff_index(p)+sample_100ms));
    % %         if idx_max<4*sample_10ms && (positions.QRSoff(p) - positions.QRSon(p)) < 3*sample_100ms && (val_max>std_diff || (val_max>std_diff2 && abs(ecg_Twave(this_qrs_index(end))) > std_data && abs(ecg_Twave(this_qrs_index(1)) - ecg_Twave(this_qrs_index(end))) > 2*std_data))
    % %             positions.QRSoff(p) = positions.QRSoff(p) + round(idx_max);
    % %         end
    % %     end
    % %
    % % end


    if flag_post_processing>0
        positions.QRSon  = regularize_interval(positions.QRSon,  ecg_rpeaks_index, index_clustering, num_cls, fs, -1, [0.12,0.1,180], [120,120], 0.1);
        positions.QRSoff = regularize_interval(positions.QRSoff, ecg_rpeaks_index, index_clustering, num_cls, fs, +1, [0.12,0.1,180], [120,120], 0.1);
    end

ctx.data_bias       = data_bias;
% TODO (docs/TODO.md, T04): see the help
ctx.ecg_qrson_index = ecg_qrson_index;

end

% ======================================================================
%  detect_twave : T onset, T peak and T offset
% ======================================================================
function positions = detect_twave(ctx, positions)

data                 = ctx.data;
fs                   = ctx.fs;
ecg_rpeaks_index     = ctx.ecg_rpeaks_index;
data_bias            = ctx.data_bias;
ecg_qrson_index      = ctx.ecg_qrson_index;
sample_10ms          = ctx.sample_10ms;
sample_70ms          = ctx.sample_70ms;
sample_100ms         = ctx.sample_100ms;
sample_250ms         = ctx.sample_250ms;
sample_350ms         = ctx.sample_350ms;
win_sample_T         = ctx.win_sample_T;
avg_intervals_ecg    = ctx.avg_intervals_ecg;
rr_intervals_ecg     = ctx.rr_intervals_ecg;
beat_quality_twave   = ctx.beat_quality_twave;
index_clustering     = ctx.index_clustering;
num_cls              = ctx.num_cls;
flag_post_processing = ctx.flag_post_processing;
twave_shape          = ctx.twave_shape;
time_prior_mode      = ctx.time_prior_mode;

    %%  T-wave detection ##################################################################################################################
    %  ================= ##################################################################################################################

    % Per-cluster QT/RR prior from clean, low heart-rate beats. It rescales a
    % population QT-RR curve so that the T-wave search window of each beat
    % follows its RR interval (long recordings: Holter, exercise/stress test).
    qt_rr_prior = compute_qt_rr_prior(data_bias, ecg_rpeaks_index, ...
        ecg_qrson_index, positions.QRSoff, ...
        beat_quality_twave, avg_intervals_ecg, rr_intervals_ecg, ...
        index_clustering, num_cls, fs, win_sample_T);

    qt_curve = [168 181	196	211	225	238	250	262	274	284	295	304	313	322	331	338	346	353	...
        360	366	372	378	383	388	393	397	401	405	409	412	415	418	421	424	426	428	431	...
        433	435	436	438	439	441	442	443	445	446	447	448	449	449	450	451	452	452	453	...
        453	454	454	455	455	456	456	456	457	457	457	457	458	458	458	458	458];
    linear_rr = 200:25:2000;

    T_bloks_on = cell(2,length(ecg_rpeaks_index)-2);
    T_bloks_on_index = cell(1,length(ecg_rpeaks_index)-2);

    T_bloks_off = cell(2,length(ecg_rpeaks_index)-2);
    T_bloks_off_index = cell(1,length(ecg_rpeaks_index)-2);

    mean_init_Ton_1 = cell(1,length(ecg_rpeaks_index)-2);
    mean_init_Ton_2 = cell(1,length(ecg_rpeaks_index)-2);

    mean_init_Toff_1 = cell(1,length(ecg_rpeaks_index)-2);
    mean_init_Toff_2 = cell(1,length(ecg_rpeaks_index)-2);

    ecg_qrsoff_index = positions.QRSoff;
    ecg_Twave = data_bias;
    new_baseline = nan(length(ecg_rpeaks_index)-2,1);
    for p = 2:length(ecg_rpeaks_index)-1

        this_qrs_index = ecg_qrson_index(p) : ecg_qrsoff_index(p);
        ecg_Twave(this_qrs_index) = linspace(ecg_Twave(this_qrs_index(1)),ecg_Twave(this_qrs_index(end)) , length(this_qrs_index) );
        new_baseline(p-1) = ecg_Twave(this_qrs_index(end)) ;

    end

    ecg_Twave = lp_filter_zero_phase(ecg_Twave, 10/fs);
    ecg_Twave_org = ecg_Twave;
    % [aa_hist,bb_hist] = hist(ecg_denoised_nT,100);
    % [~,idx_max] = max(aa_hist);
    % ecg_Twave = ecg_Twave - median(new_baseline,'omitnan');

    data_length = length(ecg_Twave);

    T_peaks = nan(length(ecg_rpeaks_index),1);
    before_peak = nan(length(ecg_rpeaks_index),1);
    after_peak = nan(length(ecg_rpeaks_index),1);
    biphasic_shape = nan(length(ecg_rpeaks_index),1);
    T_type = cell(length(ecg_rpeaks_index),1);
    T_peaks_cls_samples = nan(length(num_cls),1);

    qt_curve_cls = cell(length(num_cls),1);
    for c = 1:length(num_cls)
        prior_QT = qt_rr_prior(c).median_QT;
        prior_RR = qt_rr_prior(c).median_RR;

        [~,idx_prior] = min(abs(linear_rr-prior_RR));
        qt_curve_cls{c} = (prior_QT/qt_curve(idx_prior)) * qt_curve;

        ind_c = index_clustering(index_clustering(:,2)==num_cls(c),1);
        cluster_ecg_beats = nan(length(ind_c),2*sample_350ms);
        cluster_ecg_samples = zeros(length(ind_c),1);
        cluster_qrs_samples = zeros(length(ind_c),1);

        for pcls = 1:length(ind_c)
            p = ind_c(pcls)+1;
            cluster_qrs_samples(pcls,1)= ecg_qrsoff_index(p) - ecg_qrson_index(p);
            t_end_p = qt_prior_twave_length(p, linear_rr, qt_curve_cls{c}, avg_intervals_ecg, ...
                ecg_qrson_index, ecg_qrsoff_index, fs, sample_10ms, sample_70ms);
            this_T_index = ecg_qrsoff_index(p)+1:ecg_qrsoff_index(p)+t_end_p;


            if any(this_T_index>length(data))
                continue;
            end

            if length(this_T_index)<2*sample_70ms
                this_T_index = ecg_qrsoff_index(p)+1:ecg_qrsoff_index(p)+ sample_250ms;
            elseif  length(this_T_index)>2*sample_350ms
                this_T_index = this_T_index(1:2*sample_350ms);
            end
            temp = ecg_Twave(this_T_index);
            cluster_ecg_beats(pcls,1:length(temp)) = temp;
            cluster_ecg_samples(pcls,1) = length(temp);

        end

        qrs_dur_cls = median(cluster_qrs_samples,'omitnan');
        avg_twave = mean(cluster_ecg_beats(:,1:round(mean(cluster_ecg_samples))), 1, 'omitmissing');
        avg_twave_smoothed = movmean(avg_twave,[sample_10ms,sample_10ms]);
        avg_twave_smoothed = fillmissing(avg_twave_smoothed,"nearest");
        avg_twave_cls{c} = avg_twave_smoothed;
        temp = avg_twave_smoothed(3*sample_10ms+1:end);
        T_peaks_cls_samples(c) = round(mean(cluster_ecg_samples));

        [TF,Pv_max] = islocalmax(temp,'MaxNumExtrema',2,'MinSeparation',sample_70ms,'MinProminence',0.1*std(temp));
        TF_max = find(TF);
        % temp2.*(temp-median(temp(1:20)))/max(temp2)
        [TF,Pv_min] = islocalmin(temp, 'MaxNumExtrema',2,'MinSeparation',sample_70ms,'MinProminence',0.1*std(temp));
        TF_min =find(TF);

        cond_Tpeak = 0;
        if isempty(TF_max) && isempty(TF_min) || (strcmp(twave_shape, 'bi-phasic') && (isempty(TF_max) || isempty(TF_min)))
            cond_Tpeak = 1;
            if strcmp(twave_shape, 'bi-phasic')
                if isempty(TF_max)
                    [TF,Pv_max] = islocalmax(temp,'MaxNumExtrema',2,'MinSeparation',sample_70ms,'MinProminence',0.01*std(temp));
                    TF_max = find(TF);
                end
                if isempty(TF_min)
                    [TF,Pv_min] = islocalmin(temp, 'MaxNumExtrema',2,'MinSeparation',sample_70ms,'MinProminence',0.01*std(temp));
                    TF_min =find(TF);
                end
            else
                [TF,Pv_max] = islocalmax(temp,'MaxNumExtrema',2,'MinSeparation',sample_70ms,'MinProminence',0.05*std(temp));
                TF_max = find(TF);
                [TF,Pv_min] = islocalmin(temp, 'MaxNumExtrema',2,'MinSeparation',sample_70ms,'MinProminence',0.05*std(temp));
                TF_min =find(TF);
            end

        end

        if isempty(TF_max) && isempty(TF_min) || (strcmp(twave_shape, 'bi-phasic') && (isempty(TF_max) || isempty(TF_min)))
            cond_Tpeak = 2;
            temp = temp  - linspace(mean(temp(1:2*sample_10ms)),mean(temp(end-2*sample_10ms:end)),length(temp));
            if strcmp(twave_shape, 'bi-phasic')
                if isempty(TF_max)
                    [TF,Pv_max] = islocalmax(temp,'MaxNumExtrema',2,'MinSeparation',sample_70ms,'MinProminence',0.01*std(temp));
                    TF_max = find(TF);
                end
                if isempty(TF_min)
                    [TF,Pv_min] = islocalmin(temp, 'MaxNumExtrema',2,'MinSeparation',sample_70ms,'MinProminence',0.01*std(temp));
                    TF_min =find(TF);
                end
            else
                [TF,Pv_max] = islocalmax(temp,'MaxNumExtrema',2,'MinSeparation',sample_70ms,'MinProminence',0.05*std(temp));
                TF_max = find(TF);
                [TF,Pv_min] = islocalmin(temp, 'MaxNumExtrema',2,'MinSeparation',sample_70ms,'MinProminence',0.05*std(temp));
                TF_min =find(TF);
            end

        end

        max_size = fs;

        if ~isempty(TF_max) && ~isempty(TF_min)

            % gain_twave = 1;min(1.1,max(1,median(avg_intervals_ecg,'omitmissing')/fs));
            thr_twavedur = 3*sample_100ms ;%-min(sample_100ms,qrs_dur_cls));

            [P_max,ind_max] = max(Pv_max);
            [P_min,ind_min] = max(Pv_min);

            if max(P_max/P_min ,P_min/P_max) < 4 && ~strcmp(twave_shape, 'bi-phasic') && (ind_max< thr_twavedur || ind_min< thr_twavedur )

                if  any(TF_max> thr_twavedur) || any(TF_min>thr_twavedur)
                    max_size = max([TF_max,TF_min])+5*sample_10ms;
                end

                if P_max/P_min<1.2
                    Pv_max(TF_max(TF_max>thr_twavedur)) = 0;
                    TF_max(TF_max>thr_twavedur) = [];
                elseif P_min/P_max<1.2
                    Pv_min(TF_min(TF_min>thr_twavedur)) = 0;
                    TF_min(TF_min>thr_twavedur) = [];
                end

                [P_max,ind_max] = max(Pv_max);
                [P_min,ind_min] = max(Pv_min);
                if ind_min - ind_max> 0
                    level_thr = ( mean(temp(1:ind_max))-mean(temp(ind_min:end)) ) / std(temp);
                else
                    level_thr = ( mean(temp(ind_max:end)) - mean(temp(1:ind_min)) ) / std(temp);
                end

                if ~isempty(TF_max) && ~isempty(TF_min) && (max(P_max/P_min ,P_min/P_max) >= 1.5 || max(P_max,P_min)< 0.75*std(temp) || level_thr>1.25 )&& max(P_max/P_min ,P_min/P_max) < 3 && ~isempty(TF_max) && ~isempty(TF_min)

                    if (level_thr>1.75 || abs(ind_min - ind_max)/ min(min(TF_max),min(TF_min)) > 1 || max(ind_min,ind_max)>0.9*thr_twavedur)...
                            && (max(ind_min,ind_max)>0.75*thr_twavedur ||  abs(ind_min - ind_max)> sample_100ms) && max(ind_min,ind_max)>0.7*thr_twavedur

                        if ind_min - ind_max>0 && (P_min/P_max<1.2 || P_min< 0.75*std(temp) || level_thr>1.75 ) && P_min/P_max<2
                            max_size = round(max([0.75*thr_twavedur, ind_min , ind_max] )+5*sample_10ms);
                            Pv_min(ind_min) = 0;
                            TF_min(TF_min==ind_min) = [];
                        elseif ind_max - ind_min >0 && (P_max/P_min<1.2 || P_max< 0.75*std(temp) || level_thr>1.75 ) && P_max/P_min<2
                            max_size = round(max([0.75*thr_twavedur, ind_min , ind_max] )+5*sample_10ms);
                            Pv_max(ind_max) = 0;
                            TF_max(TF_max==ind_max) = [];
                        end
                    end
                end

            end

        end

        temp = temp  - linspace(mean(temp(1:2*sample_10ms)),mean(temp(end-2*sample_10ms:end)),length(temp));
        temp = temp/100;

        if ~isempty(TF_max)
            P = Pv_max;
            if isscalar(TF_max)
                P_max=P(TF_max) + abs(temp(TF_max));
                P(TF_max) = 0;
                [P_maxU, TF_maxU] = max(P);
                if P_maxU>0
                    TF_max(2) = TF_maxU;
                end

            else
                P_max=P(TF_max(1))+ abs(temp(TF_max(1)));
                P_maxU=P(TF_max(2))+ abs(temp(TF_max(2)));
                if P_max < P_maxU  && P(TF_max(1))/P(TF_max(2))<4
                    TF_max = flip(TF_max);
                    P_max=P(TF_max(1))+ abs(temp(TF_max(1)));
                    P_maxU=P(TF_max(2))+ abs(temp(TF_max(2)));
                end
            end
        else
            P_max = 10^-10;
            P_maxU = 10^-12;
        end

        TF_max = 3*sample_10ms+TF_max;

        if ~isempty(TF_min)
            P = Pv_min;
            if isscalar(TF_min)
                P_min=P(TF_min)+ abs(temp(TF_min));
                P(TF_min) = 0;
                [P_minU, TF_minU] = max(P);
                if P_minU>0
                    TF_min(2) = TF_minU;
                end
            else
                P_min=P(TF_min(1))+ abs(temp(TF_min(1)));
                P_minU=P(TF_min(2))+ abs(temp(TF_min(2)));
                if P_min < P_minU && P(TF_min(1))/P(TF_min(2))<4
                    TF_min = flip(TF_min);
                    P_min=P(TF_min(1))+ abs(temp(TF_min(1)));
                    P_minU=P(TF_min(2))+ abs(temp(TF_min(2)));
                end
            end

        else
            P_min = 10^-10;
            P_minU = 10^-12;
        end

        TF_min = 3*sample_10ms+TF_min;



        if strcmp(twave_shape, 'bi-phasic') || (strcmp(twave_shape, 'none') && ~isempty(TF_max) && ~isempty(TF_min) && (max(TF_min(1),TF_max(1))< sample_350ms)  && ...
                ((max(P_max/P_min ,P_min/P_max) < 2  && abs(TF_min(1) - TF_max(1))<sample_100ms+5*sample_10ms ) || (((max(P_max/P_min ,P_min/P_max) < 3) && abs(TF_min(1) - TF_max(1))<sample_100ms+2*sample_10ms) ) ...
                || (((max(P_max/P_min ,P_min/P_max) < 4) && abs(TF_min(1) - TF_max(1))<sample_100ms)  && ((P_max>10^-10 || P_min>10^-10) && (min(P_min,P_max)/max(P_minU,P_maxU)>10)) )))

            T_type_cls{c} = 'bi-phasic';
            before_peak_cls(c) = min(TF_min(1), TF_max(1));
            after_peak_cls(c) = max(TF_min(1), TF_max(1));
            first_maxpeak(c) = TF_min(1) - TF_max(1) ;
            if P_min/P_max > 1 || (P_min/P_max >= 0.99 && TF_min(1)>TF_max(1))
                biphasic_shape_cls(c) = 1;
                T_peaks_cls(c) = TF_min(1);
            else
                biphasic_shape_cls(c) = 2;
                T_peaks_cls(c) = TF_max(1);
            end

        elseif (strcmp(twave_shape, 'none') && P_min/P_max > 3) || strcmp(twave_shape, 'min')
            T_type_cls{c} = 'min';
            before_peak_cls(c) = TF_min(1);
            after_peak_cls(c) = TF_min(1);
            T_peaks_cls(c) = TF_min(1);

        elseif (strcmp(twave_shape, 'none') && P_max/P_min > 3) || strcmp(twave_shape, 'max')
            T_type_cls{c} = 'max';
            before_peak_cls(c) = TF_max(1);
            after_peak_cls(c) = TF_max(1);
            T_peaks_cls(c) = TF_max(1);

        elseif length(TF_max)>1 && P_max/P_min > 2 && (TF_max(2)>TF_max(1) && TF_max(2)>TF_min(1) && TF_max(1)<TF_min(1)) % there is U wave
            T_type_cls{c} = 'Umax';
            before_peak_cls(c) = TF_max(1);
            after_peak_cls(c) = TF_max(1);
            T_peaks_cls(c) = TF_max(1);
            biphasic_shape_cls(c) = round(max(min(T_peaks_cls_samples(c),sample_350ms),(TF_max(2)+2*TF_min(1))/3));
        elseif length(TF_min)>1 && P_min/P_max > 2  && (TF_min(2)>TF_max(1) && TF_min(2)>TF_min(1)&& TF_max(1)>TF_min(1)) % there is U wave
            T_type_cls{c} = 'Umin';
            before_peak_cls(c) = TF_min(1);
            after_peak_cls(c) = TF_min(1);
            T_peaks_cls(c) = TF_min(1);
            biphasic_shape_cls(c) = round(max(min(T_peaks_cls_samples(c),sample_350ms),(TF_min(2)+2*TF_max(1))/3));
        else
            if P_max/P_min >= 1
                T_type_cls{c} = 'Nmax';
                before_peak_cls(c) = TF_max(1);
                after_peak_cls(c) = TF_max(1);
                T_peaks_cls(c) = TF_max(1);
                biphasic_shape_cls(c) = sample_350ms;
            elseif P_min/P_max > 1
                T_type_cls{c} = 'Nmin';
                before_peak_cls(c) = TF_min(1);
                after_peak_cls(c) = TF_min(1);
                T_peaks_cls(c) = TF_min(1);
                biphasic_shape_cls(c) = sample_350ms;
            end
        end

        % disp(T_type_cls{c})

        for pcls = 1:length(ind_c)
            p = ind_c(pcls)+1;
            t_end_p = qt_prior_twave_length(p, linear_rr, qt_curve_cls{c}, avg_intervals_ecg, ...
                ecg_qrson_index, ecg_qrsoff_index, fs, sample_10ms, sample_70ms);
            this_T_index = ecg_qrsoff_index(p)+1:ecg_qrsoff_index(p)+t_end_p;


            if any(this_T_index>length(data))
                continue;
            end

            if length(this_T_index)<2*sample_70ms && avg_intervals_ecg(p)/fs > 0.5
                this_T_index = ecg_qrsoff_index(p)+1:ecg_qrsoff_index(p)+sample_250ms;
            elseif  length(this_T_index)>2*sample_350ms
                this_T_index = this_T_index(1:2*sample_350ms);
            elseif length(this_T_index)> max_size
                this_T_index = this_T_index(1:max_size);
            end


            % a = polyfit(linspace(-1,1, length(temp)),temp,6);
            % temp = polyval(a,linspace(-1,1, length(temp)));

            counter_p = 1;
            while counter_p<8
                try
                if counter_p>1
                    this_T_index = this_T_index(1):this_T_index(1)+T_minL-1;
                end

                temp = ecg_Twave(this_T_index(3*sample_10ms+1:length(this_T_index)) );
                TF_max = [];
                TF_min = [];

                if   cond_Tpeak ==0
                    [TF,Pv_max] = islocalmax(temp,'MaxNumExtrema',2,'MinSeparation',sample_70ms,'MinProminence',0.1*std(temp));
                    TF_max = find(TF);
                    % temp2.*(temp-median(temp(1:20)))/max(temp2)
                    [TF,Pv_min] = islocalmin(temp, 'MaxNumExtrema',2,'MinSeparation',sample_70ms,'MinProminence',0.1*std(temp));
                    TF_min =find(TF);
                end

                if cond_Tpeak ==1 || (isempty(TF_max) && isempty(TF_min)) || ((isempty(TF_max) || isempty(TF_min)) && strcmp(T_type_cls{c},'bi-phasic'))
                    if strcmp(T_type_cls{c},'bi-phasic')
                        if isempty(TF_max)
                            [TF,Pv_max] = islocalmax(temp,'MaxNumExtrema',2,'MinSeparation',sample_70ms,'MinProminence',0.01*std(temp));
                            TF_max = find(TF);
                        end
                        if isempty(TF_min)
                            [TF,Pv_min] = islocalmin(temp, 'MaxNumExtrema',2,'MinSeparation',sample_70ms,'MinProminence',0.01*std(temp));
                            TF_min =find(TF);
                        end
                    else
                        [TF,Pv_max] = islocalmax(temp,'MaxNumExtrema',2,'MinSeparation',sample_70ms,'MinProminence',0.05*std(temp));
                        TF_max = find(TF);
                        [TF,Pv_min] = islocalmin(temp, 'MaxNumExtrema',2,'MinSeparation',sample_70ms,'MinProminence',0.05*std(temp));
                        TF_min =find(TF);
                    end

                end

                if cond_Tpeak ==2 || (isempty(TF_max) && isempty(TF_min)) || ((isempty(TF_max) || isempty(TF_min)) && strcmp(T_type_cls{c},'bi-phasic'))

                    temp = temp  - linspace(mean(temp(1:2*sample_10ms)),mean(temp(end-2*sample_10ms:end)),length(temp));
                    if strcmp(T_type_cls{c},'bi-phasic')
                        if isempty(TF_max)
                            [TF,Pv_max] = islocalmax(temp,'MaxNumExtrema',2,'MinSeparation',sample_70ms,'MinProminence',0.01*std(temp));
                            TF_max = find(TF);
                        end
                        if isempty(TF_min)
                            [TF,Pv_min] = islocalmin(temp, 'MaxNumExtrema',2,'MinSeparation',sample_70ms,'MinProminence',0.01*std(temp));
                            TF_min =find(TF);
                        end
                    else
                        [TF,Pv_max] = islocalmax(temp,'MaxNumExtrema',2,'MinSeparation',sample_70ms,'MinProminence',0.05*std(temp));
                        TF_max = find(TF);
                        [TF,Pv_min] = islocalmin(temp, 'MaxNumExtrema',2,'MinSeparation',sample_70ms,'MinProminence',0.05*std(temp));
                        TF_min =find(TF);
                    end
                end

                temp = temp  - linspace(mean(temp(1:2*sample_10ms)),mean(temp(end-2*sample_10ms:end)),length(temp));
                temp = temp/100;
                % temp = temp  - mean(temp);
                if ~isempty(TF_max)
                    P = Pv_max;
                    if length(TF_max)==1
                        P_max=P(TF_max) + abs(temp(TF_max));
                        P(TF_max) = 0;
                        [P_maxU, TF_maxU] = max(P);
                        if P_maxU>0
                            TF_max(2) = TF_maxU;
                        end
                    else
                        P_max=P(TF_max(1))+ abs(temp(TF_max(1)));
                        P_maxU=P(TF_max(2))+ abs(temp(TF_max(2)));
                        if P_max < P_maxU  && P(TF_max(1))/P(TF_max(2))<4
                            TF_max = flip(TF_max);
                            P_max=P(TF_max(1))+ abs(temp(TF_max(1)));
                            P_maxU=P(TF_max(2))+ abs(temp(TF_max(2)));
                        end
                    end
                else
                    P_max = 10^-10;
                    P_maxU = 10^-12;
                end

                TF_max = 3*sample_10ms+TF_max;

                if ~isempty(TF_min)
                    P = Pv_min;
                    if length(TF_min)==1
                        P_min=P(TF_min)+ abs(temp(TF_min));
                        P(TF_min) = 0;
                        [P_minU, TF_minU] = max(P);
                        if P_minU>0
                            TF_min(2) = TF_minU;
                        end
                    else
                        P_min=P(TF_min(1))+ abs(temp(TF_min(1)));
                        P_minU=P(TF_min(2))+ abs(temp(TF_min(2)));
                        if P_min < P_minU && P(TF_min(1))/P(TF_min(2))<4
                            TF_min = flip(TF_min);
                            P_min=P(TF_min(1))+ abs(temp(TF_min(1)));
                            P_minU=P(TF_min(2))+ abs(temp(TF_min(2)));
                        end
                    end

                else
                    P_min = 10^-10;
                    P_minU = 10^-12;
                end


                TF_min = 3*sample_10ms+TF_min;
                    if strcmp(T_type_cls{c},'max')
                        % if P_max/P_min <2
                        %     error('Twave modifying');
                        % end
                        T_type{p} = 'max';
                        before_peak(p) = TF_max(1);
                        after_peak(p) = TF_max(1);
                        T_peaks(p) = this_T_index(TF_max(1));

                    elseif strcmp(T_type_cls{c},'min')
                        % if P_min/P_max <2
                        %     error('Twave modifying');
                        % end
                        T_type{p} = 'min';
                        before_peak(p) = TF_min(1);
                        after_peak(p) = TF_min(1);
                        T_peaks(p) = this_T_index(TF_min(1));

                    elseif strcmp(T_type_cls{c},'bi-phasic')
                        % if (max(P_max/P_min ,P_min/P_max) > 10)
                        %     error('Twave modifying');
                        % elseif (first_maxpeak(c) >0 && TF_max(1)>=TF_min(1)) || (first_maxpeak(c) <=0 && TF_max(1)<=TF_min(1))
                        %     error('Twave modifying');
                        % elseif  abs(TF_max(1)-TF_min(1)) < abs(first_maxpeak(c))/2
                        %     error('Twave modifying');
                        % end
                        T_type{p} = 'bi-phasic';
                        before_peak(p) = min(TF_min(1), TF_max(1));
                        after_peak(p) = max(TF_min(1), TF_max(1));
                        if biphasic_shape_cls(c)==1
                            biphasic_shape(p) = 1;
                            T_peaks(p) = this_T_index(TF_min(1));
                        else
                            biphasic_shape(p) = 2;
                            T_peaks(p) = this_T_index(TF_max(1));
                        end

                    elseif strcmp(T_type_cls{c},'Umax') % there is U wave
                        % if P_max/P_min < 2
                        %     error('Twave modifying');
                        % end
                        T_type{p} = 'Umax';
                        before_peak(p) = TF_max(1);
                        after_peak(p) = TF_max(1);
                        T_peaks(p) = this_T_index(TF_max(1));
                        biphasic_shape(p) = round(max(min(length(this_T_index),sample_350ms),(TF_max(2)+2*TF_min(1))/3));

                    elseif strcmp(T_type_cls{c},'Umin') % there is U wave
                        % if P_min/P_max < 2
                        %     error('Twave modifying');
                        % end
                        T_type{p} = 'Umin';
                        before_peak(p) = TF_min(1);
                        after_peak(p) = TF_min(1);
                        T_peaks(p) = this_T_index(TF_min(1));
                        biphasic_shape(p) = round(max(min(length(this_T_index),sample_350ms),(TF_min(2)+2*TF_max(1))/3));

                    else
                        if strcmp(T_type_cls{c},'Nmax')
                            T_type{p} = 'Nmax';
                            before_peak(p) = TF_max(1);
                            after_peak(p) = TF_max(1);
                            T_peaks(p) = this_T_index(TF_max(1));
                            biphasic_shape(p) = sample_350ms;
                        elseif  strcmp(T_type_cls{c},'Nmin')
                            T_type{p} = 'Nmin';
                            before_peak(p) = TF_min(1);
                            after_peak(p) = TF_min(1);
                            T_peaks(p) = this_T_index(TF_min(1));
                            biphasic_shape(p) = sample_350ms;
                        end
                    end
                    this_T_index_cell{p} = this_T_index;
                    break

                catch

                    T_minL = max(1,min( ...
                        data_length-this_T_index(1)+1, ...
                        length(avg_twave_cls{c})));
                    ecg_Twave(this_T_index(1):this_T_index(1)+T_minL-1) = (ecg_Twave(this_T_index(1):this_T_index(1)+T_minL-1)  + counter_p*avg_twave_cls{c}(1:T_minL))/(1+counter_p);
                    counter_p = counter_p + 1;
                    if counter_p==7
                        ecg_Twave(this_T_index(1):this_T_index(1)+T_minL-1) = avg_twave_cls{c}(1:T_minL);
                    end
                    if counter_p==8
                        % Keep this beat local: use the cluster-mean waveform
                        % and let the normal interval post-processing refine it.
                        this_T_index = this_T_index(1): ...
                            this_T_index(1)+T_minL-1;
                        fallback_peak = round(T_peaks_cls(c));
                        if ~isfinite(fallback_peak)
                            fallback_peak = round(T_minL/2);
                        end
                        fallback_peak = min(T_minL,max(1,fallback_peak));
                        fallback_before = round(before_peak_cls(c));
                        fallback_after = round(after_peak_cls(c));
                        if ~isfinite(fallback_before)
                            fallback_before = fallback_peak;
                        end
                        if ~isfinite(fallback_after)
                            fallback_after = fallback_peak;
                        end
                        T_type{p} = T_type_cls{c};
                        before_peak(p) = min(T_minL,max(1,fallback_before));
                        after_peak(p) = min(T_minL,max(1,fallback_after));
                        biphasic_shape(p) = biphasic_shape_cls(c);
                        T_peaks(p) = this_T_index(fallback_peak);
                        this_T_index_cell{p} = this_T_index;
                        break
                    end
                end
            end


        end


    end

    % ecg_Twave = ecg_Twave_org;
    twave_time_prior_raw = movstd(ecg_Twave,[3*win_sample_T, 3*win_sample_T]);
    twave_time_prior = select_time_prior(twave_time_prior_raw,time_prior_mode);
    ecg_T_ndiff = [zeros(1,win_sample_T-ceil(win_sample_T/2)), ecg_Twave(win_sample_T+1:end) - ecg_Twave(1:end-win_sample_T),zeros(1,win_sample_T-floor(win_sample_T/2))];
    ecg_T_ndiff = abs(ecg_T_ndiff);
    % Unified LSIM transition feature: absolute local difference.
    ecg_T_ndiff = twave_time_prior.*ecg_T_ndiff/2;
    ecg_T_std = twave_time_prior.*movstd(ecg_Twave,[win_sample_T,win_sample_T]);

    % if flag_post_processing>0
    %     before_peak_cell = cell(length(num_cls),1);
    %     after_peak_cell = cell(length(num_cls),1);
    %     before_peak = before_peak(2:end-1);
    %     after_peak = after_peak(2:end-1);
    %
    %     for c = 1:length(num_cls)
    %
    %         ind_c = index_clustering(index_clustering(:,2)==num_cls(c),1);
    %         before_peak_cell{c,1}  = before_peak(ind_c);
    %         Md_temp = round(median( before_peak_cell{c,1}(:),'omitmissing'));
    %         before_peak_cell{c,1} = max(0,0.1*fs-Md_temp) +  before_peak_cell{c,1};
    %         before_peak_cell{c,1} = hr_smoother_conditional_z_score([zeros(length(ind_c),1), before_peak_cell{c,1}],0.25,0.15,60);
    %         before_peak_cell{c,1} = round( before_peak_cell{c,1})-max(0,0.1*fs-Md_temp);
    %
    %         after_peak_cell{c,1}  = after_peak(ind_c);
    %         Md_temp = round(median(after_peak_cell{c,1}(:),'omitmissing'));
    %         after_peak_cell{c,1} = max(0,0.1*fs-Md_temp) + after_peak_cell{c,1};
    %         after_peak_cell{c,1} = hr_smoother_conditional_z_score([zeros(length(ind_c),1),after_peak_cell{c,1}],0.25,0.15,60);
    %         after_peak_cell{c,1} = round(after_peak_cell{c,1})-max(0,0.1*fs-Md_temp);
    %
    %     end
    %
    %     before_peak = cell2mat(before_peak_cell);
    %     before_peak(index_clustering(:,1)) = before_peak;
    %     before_peak = [nan;before_peak;nan];
    %
    %     after_peak = cell2mat(after_peak_cell);
    %     after_peak(index_clustering(:,1)) = after_peak;
    %     after_peak = [nan;after_peak;nan];
    %
    % else
    before_peak = round(before_peak);
    after_peak = round(after_peak);
    % end

    for p = 2:length(ecg_rpeaks_index)-1

        if isnan(after_peak(p))
            after_peak(p) = 1;
        end
        % this_T_index = ecg_qrsoff_index(p)+1:ecg_qrsoff_index(p)+min(sample_350ms*max(1,avg_intervals_ecg(p)/(2*sample_350ms)), ecg_qrson_index(p+1) - ecg_qrsoff_index(p)-sample_70ms);

        this_T_index = this_T_index_cell{p};
        % if before_peak(p)> 3*length(this_T_index)/4
        %     this_T_index = unique([this_T_index,this_T_index_cell{p}]);
        % end

        if any(this_T_index>length(data))
            continue;
        end

        if length(this_T_index)<2*sample_70ms
            this_T_index = ecg_qrsoff_index(p)+1:ecg_qrsoff_index(p)+sample_250ms;
        end

        T_dur = length(this_T_index);
        if contains(T_type{p},'max')
            % T_peaks(p) = this_T_index(before_peak(p));
        elseif contains(T_type{p},'min')
            % T_peaks(p) = this_T_index(before_peak(p));
        elseif contains(T_type{p},'bi-phasic')
            % T_peaks(p) = this_T_index(before_peak(p));
        elseif contains(T_type{p},'Umax') ||  contains(T_type{p},'Umin')
            % T_peaks(p) = this_T_index(before_peak(p));
            this_T_index = this_T_index(1: min(T_dur,max(after_peak(p)+sample_70ms,biphasic_shape(p))));
        elseif contains(T_type{p},'Nmax') ||  contains(T_type{p},'Nmin')
            % T_peaks(p) = this_T_index(before_peak(p));
        end

        try
            this_bT_index = this_T_index(1:before_peak(p)-sample_10ms);
        catch
            this_bT_index = this_T_index(1:before_peak(p)/2);
        end

        dur_this = ceil(length(this_bT_index)/3);
        thr_ST = max(ecg_T_std(this_bT_index(2*dur_this:end)))/2;
        ind_drop_st = min(dur_this,find(ecg_T_std(this_bT_index)<thr_ST,1,"first"));
        if isempty(ind_drop_st)
            ind_drop_st = sample_10ms;
        end

        this_bT_index = this_bT_index(ind_drop_st:end);


        T_bloks_on{1,p-1} = ecg_T_ndiff(this_bT_index);
        T_bloks_on{2,p-1} = ecg_T_std(this_bT_index);

        T_bloks_on_index{p-1} = this_bT_index;

        dur_this = ceil(length(this_bT_index)/3);

        mean_init_Ton_1{1,p-1} = [ecg_T_ndiff(this_bT_index(1:dur_this));ecg_T_std(this_bT_index(1:dur_this))];
        mean_init_Ton_2{1,p-1} = [ecg_T_ndiff(this_bT_index(dur_this:end));ecg_T_std(this_bT_index(dur_this:end))];

        this_aT_index = this_T_index(after_peak(p)+win_sample_T:end);

        if isempty(this_aT_index)
            this_aT_index = this_T_index(ceil(before_peak(p)/2):end);
        elseif length(this_aT_index)<2*sample_10ms
            this_aT_index = this_T_index(after_peak(p):end);
        end


        temp = ecg_T_std(this_aT_index);
        if length(temp)>5*sample_10ms
            thr_tp = mean(temp(1:3*sample_10ms))/5;
            [TF,P] = islocalmin(temp(3*sample_10ms+1:end),'MaxNumExtrema',1,'MinProminence',thr_tp);
            ind_drop_pq = 3*sample_10ms+find(TF);

            if ~isempty(ind_drop_pq) && max(temp(ind_drop_pq:end))> 3*temp(ind_drop_pq) && max(temp(ind_drop_pq:end))> 2*thr_tp
                ind_drop_pq = [];
            elseif ~isempty(ind_drop_pq)
                [TF,P] = islocalmin(ecg_Twave(this_aT_index),'MaxNumExtrema',1);
                TF = find(TF);
                if ~isempty(TF)
                    ind_drop_pq = max(ind_drop_pq, min( length((this_aT_index)),TF+5*sample_10ms));
                else
                    ind_drop_pq =[];
                end
            end

            if isempty(ind_drop_pq)
                ind_drop_pq = length(temp);
            else

                if isempty(find(temp(ind_drop_pq+1:end)>1.2*temp(ind_drop_pq),1,'first'))
                    ind_drop_pq = min( length((this_aT_index)),TF+5*sample_10ms);
                else
                    ind_drop_pq = ind_drop_pq + find(temp(ind_drop_pq+1:end)>1.2*temp(ind_drop_pq),1,'first');
                end
            end

            this_aT_index = this_aT_index(1:ind_drop_pq);
        end

        prior_win = gausswin(4*max(sample_70ms ,length(this_aT_index))+1)';
        prior_win = prior_win(ceil(length(prior_win)/2)-2*length(this_aT_index):ceil(length(prior_win)/2)+2*length(this_aT_index));
        gain_sig =prior_win(2*length(this_aT_index)+1:3*length(this_aT_index));

        T_bloks_off{1,p-1} = ecg_T_ndiff(this_aT_index).*gain_sig;
        T_bloks_off{2,p-1} = ecg_T_std(this_aT_index).*gain_sig;

        T_bloks_off_index{p-1} = this_aT_index;

        ecg_T_ndiff(this_aT_index) = ecg_T_ndiff(this_aT_index).*gain_sig;
        ecg_T_std(this_aT_index) = ecg_T_std(this_aT_index).*gain_sig;

        dur_this = ceil(length(this_aT_index)/2);
        mean_init_Toff_1{1,p-1} = [ecg_T_ndiff(this_aT_index(1:dur_this));ecg_T_std(this_aT_index(1:dur_this))];
        mean_init_Toff_2{1,p-1} = [ecg_T_ndiff(this_aT_index(dur_this:end));ecg_T_std(this_aT_index(dur_this:end))];


    end


    if T_peaks(2)- ecg_rpeaks_index(2) + ecg_rpeaks_index(1)>0
        T_peaks(1) = T_peaks(2)- ecg_rpeaks_index(2) + ecg_rpeaks_index(1);
    end

    if T_peaks(end-1)- ecg_rpeaks_index(end-1) + ecg_rpeaks_index(end)<=length(data)
        T_peaks(end) = T_peaks(end-1)- ecg_rpeaks_index(end-1) + ecg_rpeaks_index(end);
    end

    positions.T = T_peaks';

    if flag_post_processing>0
        positions.T = regularize_interval(positions.T, ecg_rpeaks_index, index_clustering, num_cls, fs, +1, [0.20,0.15,60], [30,30], 0.1);
    end

    this_fiducials = lsim_onoff_detection(T_bloks_on, mean_init_Ton_1, mean_init_Ton_2, T_bloks_on_index, ...
        'on', 'first', [], index_clustering, num_cls, ecg_rpeaks_index, length(data), fs, sample_10ms, ...
        -ceil(win_sample_T/4), [], '');

    positions.Ton = this_fiducials;

    this_fiducials = lsim_onoff_detection(T_bloks_off, mean_init_Toff_1, mean_init_Toff_2, T_bloks_off_index, ...
        'off', 'first', [], index_clustering, num_cls, ecg_rpeaks_index, length(data), fs, sample_10ms, ...
        -ceil(win_sample_T/4), [], '');

    positions.Toff = this_fiducials;

    if flag_post_processing>0
        positions.Ton  = regularize_interval(positions.Ton,  ecg_rpeaks_index, index_clustering, num_cls, fs, +1, [0.20,0.15,60], [30,30], 0.1);
        positions.Toff = regularize_interval(positions.Toff, ecg_rpeaks_index, index_clustering, num_cls, fs, +1, [0.20,0.15,60], [30,30], 0.1);
    end

end

% ======================================================================
%  qt_prior_twave_length : QT/RR-prior based T-wave search window (shared by
%  the Ton and Toff passes of detect_twave)
% ======================================================================
function t_end_p = qt_prior_twave_length(p, linear_rr, qt_curve_cluster, avg_intervals_ecg, ...
    ecg_qrson_index, ecg_qrsoff_index, fs, sample_10ms, sample_70ms)

rr_ms_p = 1000 * avg_intervals_ecg(p) / fs;
qt_ms_p = interp1(linear_rr, qt_curve_cluster, rr_ms_p, 'linear', 'extrap');
qt_samp_p = round(qt_ms_p * fs / 1000);
guard_samp_p = max(round(0.2*max(0.5,rr_ms_p/1000) * qt_samp_p), 3*sample_10ms);
qrs_dur_p = ecg_qrsoff_index(p) - ecg_qrson_index(p);
t_search_len = qt_samp_p - qrs_dur_p + guard_samp_p;
t_end_p = max(2*sample_70ms, min(t_search_len, ecg_qrson_index(p+1) - ecg_qrsoff_index(p) - round(2*sample_70ms*(rr_ms_p/1000))));

end

% ======================================================================
%  detect_pwave : P onset, P peak, P offset and P-wave quality score
% ======================================================================
function positions = detect_pwave(ctx, positions)

data                 = ctx.data;
fs                   = ctx.fs;
ecg_rpeaks_index     = ctx.ecg_rpeaks_index;
data_bias            = ctx.data_bias;
ecg_qrson_index      = ctx.ecg_qrson_index;
sample_10ms          = ctx.sample_10ms;
sample_70ms          = ctx.sample_70ms;
sample_100ms         = ctx.sample_100ms;
sample_250ms         = ctx.sample_250ms;
sample_350ms         = ctx.sample_350ms;
win_sample_P         = ctx.win_sample_P;
avg_intervals_ecg    = ctx.avg_intervals_ecg;
rr_intervals_ecg     = ctx.rr_intervals_ecg;
index_clustering     = ctx.index_clustering;
num_cls              = ctx.num_cls;
ecg_blocks           = ctx.ecg_blocks;
flag_post_processing = ctx.flag_post_processing;
flag_prune_P         = ctx.flag_prune_P;
time_prior_mode      = ctx.time_prior_mode;

    %% P-wave Detection

    ecg_Toff_index = positions.Toff;

    ecg_denoised_nP = nan*data;
    for p = 2:length(ecg_rpeaks_index)-1

        temp_back = min( 2*sample_250ms, max(ecg_qrson_index(p)-ecg_Toff_index(p-1)-sample_10ms ,min(sample_250ms,floor(0.3*rr_intervals_ecg(p-1)))));
        temp_back = min(ecg_qrson_index(p)-ecg_Toff_index(p-1)-sample_10ms , temp_back);
        if temp_back<=sample_70ms
            temp_back = sample_100ms;
        end

        this_P_index = ecg_qrson_index(p)-temp_back: ecg_qrson_index(p)-sample_10ms;
        if any(this_P_index<1)||any(this_P_index>length(data))
            continue;
        end

        ecg_denoised_nP(this_P_index) = data_bias(this_P_index) ;
    end

    % [aa_hist,bb_hist] = hist(ecg_denoised_nP,100);
    % [~,idx_max] = max(aa_hist);
    % ecg_denoised_nP = ecg_denoised_nP - bb_hist(idx_max);

    ecg_denoised_nP = fillmissing(ecg_denoised_nP,'linear');
    ecg_denoised_nP = lp_filter_zero_phase(ecg_denoised_nP, 20/fs);
    % ecg_denoised_nP = ecg_denoised_nP - lp_filter_zero_phase(ecg_denoised_nP, 0.1/fs);


    ecg_P_ndiff = [zeros(1,win_sample_P-ceil(win_sample_P/2)), ecg_denoised_nP(win_sample_P+1:end) - ecg_denoised_nP(1:end-win_sample_P),zeros(1,win_sample_P-floor(win_sample_P/2))];
    ecg_P_ndiff = abs(ecg_P_ndiff);

    ecg_P_time_prior_raw = movstd(ecg_denoised_nP,[3*win_sample_P,3*win_sample_P]);
    ecg_P_time_prior = select_time_prior(ecg_P_time_prior_raw,time_prior_mode);
    % Unified LSIM transition feature: absolute local difference.
    ecg_P_diff = ecg_P_time_prior.*ecg_P_ndiff/2;
    ecg_P_std = ecg_P_time_prior.*movstd(ecg_denoised_nP,[win_sample_P,win_sample_P]);

    % a = figure('Position', [130 130 1500 800]);
    % lg = {};
    % % plot(t_second,data/3,LineWidth=1) ;lg = cat(2, lg, {'ECG'});
    % plot(t_second,ecg_denoised_nP,LineWidth=1.5) ;lg = cat(2, lg, {'ECG-P'});
    % hold on
    % plot(t_second,ecg_P_ndiff,LineWidth=1.5) ;lg = cat(2, lg, {'diff1'});
    % grid on
    % plot(t_second,ecg_P_std,LineWidth=1.5) ;lg = cat(2, lg, {'std'});
    % plot(t_second,ecg_P_diff,LineWidth=1.5) ;lg = cat(2, lg, {'diff'});

    P_bloks_off = cell(2,length(ecg_rpeaks_index)-2);
    P_bloks_off_index = cell(1,length(ecg_rpeaks_index)-2);

    P_bloks_on = cell(2,length(ecg_rpeaks_index)-2);
    P_bloks_on_index = cell(1,length(ecg_rpeaks_index)-2);

    mean_init_Poff_1 = cell(1,length(ecg_rpeaks_index)-2);
    mean_init_Poff_2 = cell(1,length(ecg_rpeaks_index)-2);

    mean_init_Pon_1 = cell(1,length(ecg_rpeaks_index)-2);
    mean_init_Pon_2 = cell(1,length(ecg_rpeaks_index)-2);


    % ecg_denoised_nP = 0*data;

    max_indexes = nan(length(ecg_rpeaks_index)-2,1);
    max_P_vals = nan(length(ecg_rpeaks_index)-2,1);
    min_indexes = nan(length(ecg_rpeaks_index)-2,1);
    min_P_vals = nan(length(ecg_rpeaks_index)-2,1);
    P_wave_blocks = zeros(length(ecg_rpeaks_index)-2, 2*sample_250ms);
    P_wave_blocks_std = zeros(length(ecg_rpeaks_index)-2, 2*sample_250ms);

    for p = 2:length(ecg_rpeaks_index)-1

        temp_back = min( 2*sample_250ms, max(ecg_qrson_index(p)-ecg_Toff_index(p-1)-sample_10ms ,min(sample_250ms,floor(0.3*rr_intervals_ecg(p-1)))));
        temp_back = min(ecg_qrson_index(p)-ecg_Toff_index(p-1)-sample_10ms , temp_back);
        if temp_back<=sample_70ms
            temp_back = sample_100ms;
        end

        this_P_index = ecg_qrson_index(p)-temp_back: ecg_qrson_index(p)-sample_10ms;
        if any(this_P_index<1)||any(this_P_index>length(data))
            continue;
        end

        % ecg_denoised_nP(this_P_index) = data(this_P_index) - linspace(data(this_P_index(1)),data(this_P_index(end)) , length(this_P_index) );
        temp_pindex = ecg_qrson_index(p)-2*sample_250ms-sample_10ms+1:ecg_qrson_index(p)-sample_10ms;
        temp_pindex(temp_pindex<1)=[];
        % temp_pindex(temp_pindex>length(data))=[];

        P_wave_blocks(p-1,end-length(temp_pindex)+1:end) = ecg_P_diff(temp_pindex);
        P_wave_blocks_std(p-1,end-length(temp_pindex)+1:end) = ecg_P_std(temp_pindex);
        % ecg_denoised_nP(this_P_index) = ecg_denoised_nP(this_P_index)/norm(ecg_denoised_nP(this_P_index));

        this_P_index = flip(this_P_index);

        [TF,P] = islocalmax(ecg_denoised_nP(this_P_index),'MaxNumExtrema',1);
        TF_max = find(TF);
        if ~isempty(TF_max)
            max_indexes(p-1) = TF_max;
            max_P_vals(p-1) = P(TF_max);
        end

        [TF,P] = islocalmin(ecg_denoised_nP(this_P_index),'MaxNumExtrema',1);
        TF_min = find(TF);
        if ~isempty(TF_min)
            min_indexes(p-1) = TF_min;
            min_P_vals(p-1) = P(TF_min);
        end

    end



    noisy_pwave = 0;
    clear mn_std_index

    for c = 1:length(num_cls)

        ind_c = index_clustering(index_clustering(:,2)==num_cls(c),1);

        if abs(mean(max_P_vals(ind_c),'omitmissing')) > abs(mean(min_P_vals(ind_c),'omitmissing'))
            std_index = max_indexes;
        else
            std_index = min_indexes;
        end

        % TODO (docs/TODO.md, T06): see the help
        mn_std_index(c) = mean(movstd(std_index,[60,60]),'omitmissing');

        if mean(mn_std_index(c),'omitmissing')>sample_10ms
            noisy_pwave(c) = 1;
            % average across the cluster's beats (dim 1): a one-beat
            % cluster is unchanged
            P_wave_blocks(ind_c,:) = movmean(P_wave_blocks(ind_c,:),[30,30],1);
            P_wave_blocks_std(ind_c,:) = movmean(P_wave_blocks_std(ind_c,:),[30,30],1);
        else
            noisy_pwave(c) = 0;
        end

    end


    for p = 2:length(ecg_rpeaks_index)-1

        temp_back = min( 2*sample_250ms, max(ecg_qrson_index(p)-ecg_Toff_index(p-1)-sample_10ms ,min(sample_250ms,floor(0.3*rr_intervals_ecg(p-1)))));
        temp_back = min(ecg_qrson_index(p)-ecg_Toff_index(p-1)-sample_10ms , temp_back);
        if temp_back<=sample_70ms
            temp_back = sample_100ms;
        end
        this_P_index = ecg_qrson_index(p)-temp_back: ecg_qrson_index(p)-sample_10ms;
        if any(this_P_index<1)||any(this_P_index>length(data))
            continue;
        end

        ecg_P_diff(this_P_index) = P_wave_blocks(p-1,end-length(this_P_index)+1:end) ;
        ecg_P_std(this_P_index) = P_wave_blocks_std(p-1,end-length(this_P_index)+1:end);
    end




    P_peaks = nan(length(ecg_rpeaks_index),1);
    Pbefore_peak = nan(length(ecg_rpeaks_index),1);
    Pafter_peak = nan(length(ecg_rpeaks_index),1);
    Pbiphasic_shape = nan(length(ecg_rpeaks_index),1);
    P_type = cell(length(ecg_rpeaks_index),1);
    P_type{1} = 'x';
    P_type{end} = 'x';

    for p = 2:length(ecg_rpeaks_index)-1

        % this_P_index = ecg_qrsoff_index(p)-round(min(0.66*(ecg_Toff_index(p-1)-ecg_qrsoff_index(p))),  (sample_100ms+sample_70ms)*max(1,avg_intervals_ecg(p)/(2*sample_350ms))):ecg_qrsoff_index(p);


        temp_back = min( 2*sample_250ms, max(min(ecg_qrson_index(p)-ecg_Toff_index(p-1)-sample_10ms,floor(0.4*rr_intervals_ecg(p-1))) ,min(sample_250ms,floor(0.3*rr_intervals_ecg(p-1)))));
        temp_back = min(ecg_qrson_index(p)-ecg_Toff_index(p-1)-sample_10ms , temp_back);
        if temp_back<=sample_70ms
            temp_back = sample_100ms;
        end
        this_P_index = ecg_qrson_index(p)-temp_back: ecg_qrson_index(p);

        if any(this_P_index>length(data))
            continue;
        end

        if length(this_P_index)<2*sample_10ms
            this_P_index = ecg_qrson_index(p)-sample_100ms-sample_70ms: ecg_qrson_index(p);
        end

        gain_P = linspace(1,0.5,length(this_P_index));
        this_P_index = flip(this_P_index);
        [TF,P] = islocalmax(ecg_denoised_nP(this_P_index),'MaxNumExtrema',2,'MinSeparation',sample_10ms);
        P = P.*gain_P;
        TF_max = find(TF);
        if ~isempty(TF_max)
            if length(TF_max)==1
                P_max=P(TF_max);
                P(TF_max) = 0;
                [P_maxU, TF_maxU] = max(P);
                TF_max(2) = TF_maxU;
            else
                P_max=P(TF_max(1));
                P_maxU=P(TF_max(2));
                if P_max < P_maxU
                    TF_max = flip(TF_max);
                    P_max=P(TF_max(1));
                    P_maxU=P(TF_max(2));
                end
            end
        else
            P_max = 10^-10;
            P_maxU = 10^-12;
            TF_max = ceil(length(this_P_index)/2);
        end

        [TF,P] = islocalmin(ecg_denoised_nP(this_P_index),'MaxNumExtrema',2,'MinSeparation',sample_10ms);
        P = P.*gain_P;
        TF_min = find(TF);
        if ~isempty(TF_min)
            if length(TF_min)==1
                P_min=P(TF_min);
                P(TF_min) = 0;
                [P_minU, TF_minU] = max(P);
                TF_min(2) = TF_minU;
            else
                P_min=P(TF_min(1));
                P_minU=P(TF_min(2));
                if P_min < P_minU
                    TF_min = flip(TF_min);
                    P_min=P(TF_min(1));
                    P_minU=P(TF_min(2));
                end
            end

        else
            P_min = 10^-10;
            P_minU = 10^-12;
            TF_min = ceil(length(this_P_index)/2);
        end

        if P_max/P_min >= 1
            P_type{p} = 'max';
            Pbefore_peak(p) = TF_max(1);
            Pafter_peak(p) = TF_max(1);
            P_peaks(p) = this_P_index(TF_max(1));
        elseif P_min/P_max > 1
            P_type{p} = 'min';
            Pbefore_peak(p) = TF_min(1);
            Pafter_peak(p) = TF_min(1);
            P_peaks(p) = this_P_index(TF_min(1));
        end

    end


    for p = 2:length(ecg_rpeaks_index)-1


        if isnan(Pafter_peak(p))
            Pafter_peak(p) = 1;
        end

        temp_back = min( 2*sample_250ms, max(ecg_qrson_index(p)-ecg_Toff_index(p-1)-sample_10ms ,min(sample_250ms,floor(0.3*rr_intervals_ecg(p-1)))));
        temp_back = min(ecg_qrson_index(p)-ecg_Toff_index(p-1)-sample_10ms , temp_back);
        if temp_back<=sample_70ms
            temp_back = sample_100ms;
        end

        this_P_index = ecg_qrson_index(p)-temp_back: ecg_qrson_index(p);

        if any(this_P_index>length(data))
            continue;
        end

        if length(this_P_index)<2*sample_10ms
            this_P_index = ecg_qrson_index(p)-sample_100ms-sample_70ms: ecg_qrson_index(p);
        end

        this_P_index = flip(this_P_index);

        T_dur = length(this_P_index);
        if contains(P_type{p},'max')
            P_peaks(p) = this_P_index(min(T_dur,Pbefore_peak(p)));
        elseif contains(P_type{p},'min')
            P_peaks(p) = this_P_index(min(T_dur,Pbefore_peak(p)));
        end


        try
            if Pbefore_peak(p)>4*sample_10ms
                this_bP_index = this_P_index(1:Pbefore_peak(p)-2*sample_10ms);
            elseif Pbefore_peak(p)>3*sample_10ms
                this_bP_index = this_P_index(1:Pbefore_peak(p)-sample_10ms);
            else
                this_bP_index = this_P_index(1:Pbefore_peak(p));
            end
        catch
            this_bP_index = this_P_index(1:round(Pbefore_peak(p)/2));
        end

        dur_this = ceil(length(this_bP_index)/3);
        thr_QP = max(ecg_P_std(this_bP_index(2*dur_this:end)))/5;
        ind_drop_qp = min(dur_this,find(ecg_P_std(this_bP_index)<thr_QP,1,"first"));
        if isempty(ind_drop_qp)
            ind_drop_qp = 1;
        end

        this_bP_index = this_bP_index(ind_drop_qp:end);

        P_bloks_off{1,p-1} = ecg_P_diff(this_bP_index); %P_bloks_on{1,p-1}(:,1:2*sample_10ms) = P_bloks_on{1,p-1}(:,1:2*sample_10ms).*linspace(0,1,2*sample_10ms);
        P_bloks_off{2,p-1} = ecg_P_std(this_bP_index);  %P_bloks_on{2,p-1}(:,1:2*sample_10ms) = P_bloks_on{2,p-1}(:,1:2*sample_10ms).*linspace(0,1,2*sample_10ms);
        P_bloks_off_index{p-1} = this_bP_index;

        dur_this = ceil(length(this_bP_index)/3);
        mean_init_Poff_1{1,p-1} = [ecg_P_diff(this_bP_index(1:dur_this));ecg_P_std(this_bP_index(1:dur_this))];
        mean_init_Poff_2{1,p-1} = [ecg_P_diff(this_bP_index(dur_this:end));ecg_P_std(this_bP_index(dur_this:end))];

        if length(this_P_index) - Pbefore_peak(p)>3*sample_10ms
            this_aP_index = this_P_index(Pafter_peak(p)+sample_10ms:end);
        else
            this_aP_index = this_P_index(Pafter_peak(p):end);
        end

        if isempty(this_aP_index)
            this_aP_index = this_P_index(ceil(Pbefore_peak(p)/2):end);
        elseif length(this_aP_index)<2*sample_10ms
            this_aP_index = this_P_index(Pafter_peak(p)-sample_10ms:end);
        end

        temp = ecg_P_std(this_aP_index);
        if length(temp)>5*sample_10ms
            thr_tp = mean(temp(1:2*sample_10ms))/10;
            [TF,P] = islocalmin(temp(2*sample_10ms+1:end),'MaxNumExtrema',1,'MinProminence',thr_tp);
            ind_drop_pq = 2*sample_10ms+find(TF);

            if isempty(ind_drop_pq)
                ind_drop_pq = length(temp);
            else
                ind_drop_pq = ind_drop_pq + find(temp(ind_drop_pq+1:end)>1.2*temp(ind_drop_pq),1,'first');
                if isempty(ind_drop_pq)
                    ind_drop_pq = 2*sample_10ms+find(TF);
                end
            end

            this_aP_index = this_aP_index(1:ind_drop_pq);
        end

        prior_win = gausswin(4*max(sample_70ms ,length(this_aP_index))+1)';
        prior_win = prior_win(ceil(length(prior_win)/2)-2*length(this_aP_index):ceil(length(prior_win)/2)+2*length(this_aP_index));
        gain_sig =prior_win(2*length(this_aP_index)+1:3*length(this_aP_index));

        P_bloks_on{1,p-1} = ecg_P_diff(this_aP_index).*gain_sig;
        P_bloks_on{2,p-1} = ecg_P_std(this_aP_index).*gain_sig;
        P_bloks_on_index{p-1} = this_aP_index;


        ecg_P_diff(this_aP_index) = ecg_P_diff(this_aP_index).*gain_sig;
        ecg_P_std(this_aP_index) = ecg_P_std(this_aP_index).*gain_sig;

        dur_this = ceil(length(this_aP_index)/2);
        mean_init_Pon_1{1,p-1} = [ecg_P_diff(this_aP_index(1:dur_this));ecg_P_std(this_aP_index(1:dur_this))];
        mean_init_Pon_2{1,p-1} = [ecg_P_diff(this_aP_index(dur_this:end));ecg_P_std(this_aP_index(dur_this:end))];


    end



    if P_peaks(2)- ecg_rpeaks_index(2) + ecg_rpeaks_index(1)>0
        P_peaks(1) = P_peaks(2)- ecg_rpeaks_index(2) + ecg_rpeaks_index(1);
    end

    if P_peaks(end-1)- ecg_rpeaks_index(end-1) + ecg_rpeaks_index(end)<=length(data)
        P_peaks(end) = P_peaks(end-1)- ecg_rpeaks_index(end-1) + ecg_rpeaks_index(end);
    end

    positions.P = P_peaks';
    if flag_post_processing>0
        positions.P = regularize_interval(positions.P, ecg_rpeaks_index, index_clustering, num_cls, fs, -1, [0.2,0.1,30], [], []);
    end

    this_fiducials = lsim_onoff_detection(P_bloks_off, mean_init_Poff_1, mean_init_Poff_2, P_bloks_off_index, ...
        'on', 'first', [], index_clustering, num_cls, ecg_rpeaks_index, length(data), fs, sample_10ms, ...
        sample_10ms, noisy_pwave, 'collapse2to1');

    positions.Poff = this_fiducials;
    this_fiducials = lsim_onoff_detection(P_bloks_on, mean_init_Pon_1, mean_init_Pon_2, P_bloks_on_index, ...
        'off', 'first', [], index_clustering, num_cls, ecg_rpeaks_index, length(data), fs, sample_10ms, ...
        0, noisy_pwave, 'collapse1to2');

    positions.Pon = this_fiducials;
    positions.R = ecg_rpeaks_index(:)';
    if flag_post_processing>0
        positions.Poff = regularize_interval(positions.Poff, ecg_rpeaks_index, index_clustering, num_cls, fs, -1, [0.2,0.1,30], [], []);
        positions.Pon  = regularize_interval(positions.Pon,  ecg_rpeaks_index, index_clustering, num_cls, fs, -1, [0.2,0.1,30], [], []);
    end


    % t_second = (0 : length(data)-1)/fs;
    % ecg_Toff_index_p = positions.Poff ;
    % ecg_Toff_index_p(isnan(ecg_Toff_index_p)) = [];
    % ecg_Ton_index_p = positions.Pon ;
    % ecg_Ton_index_p(isnan(ecg_Ton_index_p)) = [];
    % ecg_T_index_p = positions.P ;
    % ecg_T_index_p(isnan(ecg_T_index_p)) = [];
    %
    % a = figure('Position', [130 130 1000 500]);
    % lg = {};
    % plot(t_second,data,LineWidth=1.5) ;lg = cat(2, lg, {'ECG'});
    % hold on
    % plot(t_second,ecg_denoised_nP,LineWidth=1.5) ;lg = cat(2, lg, {'P-ECG'});
    % plot(t_second,ecg_P_std,LineWidth=1.5) ;lg = cat(2, lg, {'NW MVSD'});
    % plot(t_second,ecg_P_diff,LineWidth=1.5) ;lg = cat(2, lg, {'DIFF'});
    % grid on
    %
    % plot(t_second(ecg_T_index_p),data(ecg_T_index_p),'k*',LineWidth=2,MarkerSize=11) ;lg = cat(2, lg, {'T-peak'});
    % plot(t_second(ecg_Toff_index_p),data(ecg_Toff_index_p),'kx',LineWidth=2,MarkerSize=11) ;lg = cat(2, lg, {'OFF'});
    % plot(t_second(ecg_Ton_index_p),data(ecg_Ton_index_p),'k+',LineWidth=2,MarkerSize=11) ;lg = cat(2, lg, {'ON'});
    %
    % legend(lg,'Interpreter' ,'latex','orientation','horizontal','FontSize',14)
    % xlabel('time (sec)',Interpreter='latex',FontSize=14)
    % xlim([100,103])
    % xlim([100,101.5])


    % check the beat quality Pwave quality
    clear cls_mn_ecg
    for c = 1:length(num_cls)

        ind_c = index_clustering(index_clustering(:,2)==num_cls(c),1);
        cls_mn_ecg(c,:) = mean(ecg_blocks(ind_c,:),1);
    end

    beat_quality_score = (1/size(cls_mn_ecg,2)) *(ecg_blocks(:,:)-mean(ecg_blocks(:,:),2)) * (cls_mn_ecg-mean(cls_mn_ecg,2))' ./ (std(ecg_blocks(:,:),[],2)*std(cls_mn_ecg,[],2)');
    beat_quality_score = round(max(beat_quality_score,[],2),2);
    beat_quality_score = [0;beat_quality_score;0];

    QRSon_index = positions.QRSon;
    QRSon_index(isnan(QRSon_index)) = 1;

    QRS_dur = median(positions.QRSoff -  positions.QRSon,'omitmissing');
    R_amp = abs( median(data(positions.R)-data(QRSon_index)));
    P_thr = R_amp/20;

    P_indexes = [positions.Pon;positions.P; positions.Poff]';
    idx_notP = isnan(sum(P_indexes,2));
    P_indexes(idx_notP,:) = 1;

    P_amp = data(P_indexes(:,2))-(data(P_indexes(:,1))+data(P_indexes(:,3)))/2;
    sign_amp = sign(median(P_amp));

    if sign_amp>0
        P_amp = data(P_indexes(:,2))-max(data(P_indexes(:,1)),data(P_indexes(:,3)));
    else
        P_amp = data(P_indexes(:,2))-min(data(P_indexes(:,1)),data(P_indexes(:,3)));
    end

    % TODO (docs/TODO.md, T02): see the help
    P_amp_score = min(1,exp(3*sign_amp*(P_amp'-P_thr)/P_thr));
    P_dur_score = ( min(1,exp(-3*abs(P_indexes(:,3)-P_indexes(:,2)-QRS_dur/2)/max(sample_100ms/2,QRS_dur/2))) + min(1,exp(-3*abs(P_indexes(:,2)-P_indexes(:,1)-QRS_dur/2)/max(sample_100ms/2,QRS_dur/2))) )/2;
    PT_dur_score = (min(1,exp((min(sample_100ms, rr_intervals_ecg/6) -(QRSon_index'-P_indexes(:,1)))./min(sample_100ms, rr_intervals_ecg/6))) + min(1,exp(3*(QRSon_index'-P_indexes(:,3)-sample_10ms)./sample_10ms)) )/2;

    P_score = (P_amp_score + P_dur_score + PT_dur_score)/3;
    % P_score = movmean(P_score,[30,30]);
    P_score_fcm = P_score(:);
    P_score_fcm(isnan(P_score_fcm)) = 0.4;
    % TODO (docs/TODO.md, T05): see the help
    [fcm_centers, fcm_part_mat] = fuzzy_c_means(P_score_fcm(:), 2, 1.1, 25);
    [~,cluster_fcm] = max(fcm_part_mat);
    [~,cls_max] = max(fcm_centers);
    thr_fcm = mean(P_score_fcm(cluster_fcm==cls_max)) - 3*std(P_score_fcm(cluster_fcm==cls_max));

    thr_fcm = max(thr_fcm,0.5);
    thr_fcm = min(thr_fcm,0.65);
    if flag_prune_P>0
        ind_dropP = find(P_score<thr_fcm); %find(movmin(P_score<0.5,[30,30]));
        positions.Pon(ind_dropP) = nan;
        positions.P(ind_dropP) = nan;
        positions.Poff(ind_dropP) = nan;
    end

    positions.P_score = P_score';
    positions.beat_quality_score = beat_quality_score';
    positions.beat_snr = bqs2snr(positions.beat_quality_score);

end

% ======================================================================
%  lsim_onoff_detection : shared LSIM on/off transition decoder.
%  Replaces the six near-identical on/off detection blocks of the original
%  function. The per-call differences are passed as arguments:
%     type_det   - passed straight to lsim_fit_detect ('qrson','qrsoff','on','off')
%     lock_where - 'first' or 'last' (only QRS-onset uses 'last')
%     dur_block  - block lengths, only needed when lock_where=='last' (else [])
%     diff_offset- integer added after rounding (the "diff correction")
%     noisy_pwave/noisy_mode - P-wave noise collapse; [] / '' to disable
% ======================================================================
function this_fiducials = lsim_onoff_detection(obs_seqment_beats, mean_init_1, mean_init_2, bloks_index, ...
        type_det, lock_where, dur_block, index_clustering, num_cls, ecg_rpeaks_index, data_len, fs, sample_10ms, ...
        diff_offset, noisy_pwave, noisy_mode)

cls_onoff_det = cell(length(num_cls),1);
for c = 1:length(num_cls)

    ind_c = index_clustering(index_clustering(:,2)==num_cls(c),1);
    cls_seqment_beats = obs_seqment_beats(:,ind_c); init_state_1 = mean_init_1(ind_c); init_state_2 = mean_init_2(ind_c);
    v_trans_det = lsim_fit_detect(cls_seqment_beats,type_det, init_state_1, init_state_2);

    if ~isempty(noisy_pwave) && noisy_pwave(c)>0
        if strcmp(noisy_mode,'collapse2to1')
            v_trans_det(:,2) = v_trans_det(:,1);
        elseif strcmp(noisy_mode,'collapse1to2')
            v_trans_det(:,1) = v_trans_det(:,2);
        end
    end

    if contains(lock_where,'last')
        v_trans_det = dur_block(ind_c) - v_trans_det;
    end

    Md_temp = round(median(v_trans_det(:),'omitmissing'));
    v_trans_det = max(0,0.1*fs-Md_temp) + v_trans_det;

    v_trans_m = movmedian(mean(v_trans_det,2),[100,100],'omitmissing');
    v_trans_det(:,3) = mean(v_trans_det,2);

    v_trans_filtered = v_trans_det(:,3);
    for p = 1:length(ind_c)
        if abs(v_trans_det(p,1)-v_trans_det(p,2))>sample_10ms
            [val_ms,ind_min] = min(abs(v_trans_det(p,:)-v_trans_m(p)));
            v_trans_filtered(p,1) = v_trans_det(p,ind_min);
        end
    end

    cls_onoff_det{c} = v_trans_filtered;

    if contains(lock_where,'last')
        cls_onoff_det{c} = dur_block(ind_c) - (cls_onoff_det{c} - max(0,0.1*fs-Md_temp));
    else
        cls_onoff_det{c} = cls_onoff_det{c} - max(0,0.1*fs-Md_temp);
    end

    cls_onoff_det{c} = round(cls_onoff_det{c}) + diff_offset; % diff correction
    cls_onoff_det{c}(cls_onoff_det{c}<1) = 1;

end

temp = cell2mat(cls_onoff_det);
temp(index_clustering(:,1)) = temp;
cls_onoff_det_mat = [nan;temp;nan];

this_fiducials = nan(1,length(ecg_rpeaks_index));
for p = 2:length(ecg_rpeaks_index)-1
    this_index = bloks_index{p-1};
    % TODO (docs/TODO.md, T01): see the help
    this_fiducials(p) = this_index(min(length(this_index),cls_onoff_det_mat(p)));
    if p==2
        if this_fiducials(p)- ecg_rpeaks_index(p) + ecg_rpeaks_index(1)>0
            this_fiducials(1) = this_fiducials(p)- ecg_rpeaks_index(p) + ecg_rpeaks_index(1);
        end
    elseif p==length(ecg_rpeaks_index)-1
        if this_fiducials(p)- ecg_rpeaks_index(p) + ecg_rpeaks_index(p+1)<=data_len
            this_fiducials(p+1) = this_fiducials(p)- ecg_rpeaks_index(p) + ecg_rpeaks_index(p+1);
        end
    end
end

end

% ======================================================================
%  regularize_interval : shared RR-prior post-processing of one fiducial.
%  Replaces the eight near-identical flag_post_processing blocks.
%     direction  : +1 if the fiducial follows R (T,Ton,Toff,QRSoff)
%                  -1 if the fiducial precedes R (QRSon,P,Pon,Poff)
%     em_params  : [alpha, beta, max_dur] passed to hr_smoother_conditional_z_score
%     movmed_win : movmedian window; [] disables the median clamp (P-waves)
%     movmed_thr : relative threshold for the median clamp
% ======================================================================
function fiducials = regularize_interval(fiducials, ecg_rpeaks_index, index_clustering, num_cls, fs, direction, em_params, movmed_win, movmed_thr)

if direction>0
    dur_qrs = fiducials - ecg_rpeaks_index(:)';
else
    dur_qrs = ecg_rpeaks_index(:)' - fiducials;
end
md_temp = median(dur_qrs);
dur_qrs = max(0,0.1*fs-md_temp) + dur_qrs;

for c = 1:length(num_cls)
    ind_c = index_clustering(index_clustering(:,2)==num_cls(c),1) +1;
    dur_qrs(ind_c) = hr_smoother_conditional_z_score([zeros(length(ind_c),1),dur_qrs(ind_c)'],em_params(1),em_params(2),em_params(3));
    if ~isempty(movmed_win)
        ind_median = abs(dur_qrs(ind_c) - movmedian(dur_qrs(ind_c),movmed_win))/median(dur_qrs(ind_c))>movmed_thr;
        dur_qrs(ind_c(ind_median)) = median(dur_qrs(ind_c));
    end
end

dur_qrs = round(dur_qrs-max(0,0.1*fs-md_temp));
if direction>0
    fiducials = ecg_rpeaks_index(:)' + dur_qrs;
else
    fiducials = ecg_rpeaks_index(:)' - dur_qrs;
end

end

% ======================================================================
%  cluster_beats_fcm : shared fuzzy-c-means beat clustering (verbatim).
% ======================================================================
function [index_clustering, num_cls] = cluster_beats_fcm(fcm_features, max_clusters, beat_length)

    if max_clusters>1
        [N,D] = size(fcm_features);
        fcm_exponent = 1 + (1418/N+22.05)/D^2 + (12.33/N+0.243)*D^(-0.0406*log(N)-0.1134) ; % A simple and fast method to determine the parameters for fuzzy c-means cluster analysis
        fcm_exponent = min(2,max(fcm_exponent,1));
        % TODO (docs/TODO.md, T05): see the help
        optimal_clusters = find_optimal_clusters(fcm_features, max_clusters, fcm_exponent);
        [fcm_centers, fcm_part_mat] = fuzzy_c_means(fcm_features, optimal_clusters, fcm_exponent, 25);
        num_cluster = optimal_clusters;
    else
        num_cluster = 1;
    end

    if num_cluster>1
        sample_qrs = ceil(beat_length*0.4);
        Rt = corrcoef(fcm_centers(:,sample_qrs+1:end)','Rows','complete');
        Rqrs = corrcoef(fcm_centers(:,1:sample_qrs)','Rows','complete');
        while  min([cond(Rqrs),cond(Rt),cond(Rqrs+Rt)])>10 && num_cluster>1
            num_cluster = num_cluster-1;
            [fcm_centers, fcm_part_mat] = fuzzy_c_means(fcm_features, num_cluster, fcm_exponent, 25);
            if num_cluster==1
                break
            else
                Rt = corrcoef(fcm_centers(:,sample_qrs+1:end)','Rows','complete');
                Rqrs = corrcoef(fcm_centers(:,1:sample_qrs)','Rows','complete');
            end
        end

    end

    if num_cluster>1
        [~,cluster_fcm] = max(fcm_part_mat);
    else
        cluster_fcm = ones(1,size(fcm_features,1));
    end
    num_cls = num_cluster;
    index_clustering = [];
    count_cls = zeros(num_cls,1);
    for c = 1:num_cls
        index_temp = find(cluster_fcm==c);
        count_cls(c) = length(index_temp);
        index_clustering = [index_clustering;[index_temp(:),c*ones(length(index_temp),1)]];
    end

    num_cls = unique(index_clustering(:,2));

end

function [beat_quality_score, ecg_rpeaks_index, P_rpeaks_index, max_min_r, index_clustering] = preprocess_rpeaks(data, ecg_rpeaks_index, fs, max_clusters)

fs_fd = fs;
sample_350ms = round(fs_fd*0.350);
sample_70ms = round(fs_fd*0.07);
sample_100ms = round(fs_fd*0.1);
sample_250ms = round(fs_fd*0.25);

% Designing an optimal high-pass filter for QRS

rpeak_intervals = cell(length(ecg_rpeaks_index)-2,1);
for p = 2:length(ecg_rpeaks_index)-1
    rpeak_intervals{p-1} = (ecg_rpeaks_index(p)-sample_70ms:ecg_rpeaks_index(p)+sample_70ms)';
end
rpeak_intervals_mat = cell2mat( rpeak_intervals);
L = length(rpeak_intervals_mat);

Cxy = zeros(1,17);
for f = 1:16 % in Hz/2
    data_r = lp_filter_zero_phase(data, 35/fs);
    data_rh = data_r;
    data_r = data_r - lp_filter_zero_phase(data_r,0.5*f/fs);
    data_hat = [data_r(rpeak_intervals_mat)',ones(L,1)]*(pinv([data_r(rpeak_intervals_mat)',ones(L,1)])*data_rh(rpeak_intervals_mat)');

    temp_coef = corrcoef(data_hat,data_rh(rpeak_intervals_mat)');
    % Cxy(f) = 1-(norm(data_rh(rpeak_intervals_mat)' - data_hat)/  norm(data_rh(rpeak_intervals_mat)));
    Cxy(f) = temp_coef(1,2);
end
Cxy(f+1) =0;
f_opt_qrs = find(Cxy<0.975,1,'first')/2;

% Filtering ECG for enhancing QRS and adjust R-peak for different kind of
% beats in cases with different ECG beat shapes such as PVC

data_r = lp_filter_zero_phase(data, 35/fs);
data_r = data_r - lp_filter_zero_phase(data_r,f_opt_qrs/fs);

P_rpeaks_index = ecg_rpeaks_index;
max_min_r = 0*ecg_rpeaks_index;

for p = 1:length(ecg_rpeaks_index)

    this_qrs_index = ecg_rpeaks_index(p)-sample_100ms:ecg_rpeaks_index(p)+sample_100ms;
    this_qrs_index(this_qrs_index<1) = [];
    this_qrs_index(this_qrs_index>length(data)) =[];

    [TF,P] = islocalmin(data_r(this_qrs_index),'MaxNumExtrema',1);
    TF_min = find(TF);
    if ~isempty(TF_min)
        R_min = P(TF_min) * exp(-abs(TF_min-sample_100ms)/sample_250ms);
    else
        R_min =0;
    end

    [TF,P] = islocalmax(data_r(this_qrs_index),'MaxNumExtrema',1);
    TF_max = find(TF);
    if ~isempty(TF_max)
        R_max = P(TF_max) *exp(-abs(TF_max-sample_100ms)/sample_250ms);
    else
        R_max =0;
    end


    if R_max>= R_min && R_max>0
        ecg_rpeaks_index(p) = this_qrs_index(TF_max);
        P_rpeaks_index(p) = R_max;
        max_min_r(p) = 1;
    elseif R_min>0
        ecg_rpeaks_index(p) = this_qrs_index(TF_min);
        P_rpeaks_index(p) = R_min;
        max_min_r(p) = -1;
    else

        [R_min,TF_min] = min(data_r(this_qrs_index));
        R_min = abs(R_min);

        [R_max,TF_max] = max(data_r(this_qrs_index));
        R_max = abs(R_max);

        if R_max>= R_min && R_max>0
            ecg_rpeaks_index(p) = this_qrs_index(TF_max);
            P_rpeaks_index(p) = R_max;
            max_min_r(p) = 1;
        elseif R_min>0
            ecg_rpeaks_index(p) = this_qrs_index(TF_min);
            P_rpeaks_index(p) = R_min;
            max_min_r(p) = -1;
        end


    end

end


% avg_intervals_ecg = min(fs*1.5, 1.25*median(diff(ecg_rpeaks_index),'omitmissing'));

ecg_raw = data;


rr_intervals_ecg = hr_smoother_conditional_z_score(ecg_rpeaks_index);
rr_intervals_ecg = [rr_intervals_ecg;rr_intervals_ecg(end)];
avg_intervals_ecg = movmean(rr_intervals_ecg,[60,60]);
avg_intervals_ecg = [avg_intervals_ecg;avg_intervals_ecg(end)];

size_T = floor(sample_350ms*min(2,max(max(1,avg_intervals_ecg/(2*sample_350ms)))))-sample_70ms;
beat_length = ceil(0.8*median(avg_intervals_ecg));
sample_qrs = ceil(beat_length*0.4);
sample_t = beat_length - sample_qrs;

ecg_blocks_fcm = zeros(length(ecg_rpeaks_index)-2,beat_length);

for p = 2:length(ecg_rpeaks_index)-1

    this_qrs_index = ecg_rpeaks_index(p)-min(sample_250ms,floor(0.3*rr_intervals_ecg(p-1))):ecg_rpeaks_index(p);
    next_qrs_index = ecg_rpeaks_index(p+1)-min(sample_250ms,floor(0.3*rr_intervals_ecg(p))):ecg_rpeaks_index(p+1);

    sample_T = size_T+sample_70ms;
    this_t_index = ecg_rpeaks_index(p)+1: max(ecg_rpeaks_index(p)+2*sample_70ms ,min(next_qrs_index(1)-1,ecg_rpeaks_index(p)+sample_T)) ;

    if isempty(this_t_index)
        this_t_index = ecg_rpeaks_index(p)+sample_70ms+1:ecg_rpeaks_index(p)+2*sample_70ms;
    end

    if any(this_qrs_index<1)||any(this_qrs_index>length(ecg_raw))
        continue;
    end

    if any(this_t_index>length(ecg_raw))
        continue;
    end

    ecg_blocks_fcm(p-1,1:sample_qrs) = interp1([1:length(this_qrs_index)], ecg_raw(this_qrs_index), linspace(1, length(this_qrs_index), sample_qrs), 'linear');
    ecg_blocks_fcm(p-1,sample_qrs+1:end) = interp1([1:length(this_t_index)], ecg_raw(this_t_index), linspace(1, length(this_t_index), sample_t), 'linear');

end

max_val_fcm = prctile(ecg_blocks_fcm,99.5);
min_val_fcm = prctile(ecg_blocks_fcm,0.5);

for i = 1:size(ecg_blocks_fcm,2)
    ecg_blocks_fcm(ecg_blocks_fcm(:,i)>max_val_fcm(i),i) = max_val_fcm(i);
    ecg_blocks_fcm(ecg_blocks_fcm(:,i)<min_val_fcm(i),i) = min_val_fcm(i);
end

fcm_features = ecg_blocks_fcm;
fcm_features = fillmissing(fcm_features,"linear");
% fcm_features = zscore(fcm_features);


[index_clustering, num_cls] = cluster_beats_fcm(fcm_features, max_clusters, beat_length);

% check the beat quality Pwave quality
clear cls_mn_ecg
for c = 1:length(num_cls)

    ind_c = index_clustering(index_clustering(:,2)==num_cls(c),1);
    cls_mn_ecg(c,:) = mean(ecg_blocks_fcm(ind_c,sample_70ms:end-sample_100ms),1);
end

beat_quality_score = (1/size(cls_mn_ecg,2)) *(ecg_blocks_fcm(:,sample_70ms:end-sample_100ms)-mean(ecg_blocks_fcm(:,sample_70ms:end-sample_100ms),2)) * (cls_mn_ecg-mean(cls_mn_ecg,2))' ./ (std(ecg_blocks_fcm(:,sample_70ms:end-sample_100ms),[],2)*std(cls_mn_ecg,[],2)');
beat_quality_score = round(max(beat_quality_score,[],2),2);
beat_quality_score = [0;beat_quality_score;0];

end


function optimalClusters = find_optimal_clusters(data, maxClusters, fcm_exponent)
% Function to find the optimal number of clusters using the Xie-Beni index

% Initialize the Xie-Beni index array
xbIndices = zeros(maxClusters-1, 1);

for c = 2:maxClusters
    % Perform Fuzzy C-Means clustering
    [centers, U] = fuzzy_c_means(data, c, fcm_exponent, 100, 1e-5);

    % Calculate the Xie-Beni index
    try
        xbIndices(c-1) = calculateXieBeniIndex(data, centers, U, fcm_exponent);
    catch
        xbIndices(c-1) = inf;
    end
end

% Find the optimal number of clusters (minimum Xie-Beni index)
[~, optimalClusters] = min(xbIndices);
optimalClusters = optimalClusters + 1; % Adjusting index to match cluster count

% Plot the Xie-Beni index
% figure;
% plot(2:maxClusters, xbIndices, 'o-');
% xlabel('Number of clusters');
% ylabel('Xie-Beni index');
% title('Optimal number of clusters using Xie-Beni index');
end

function xbIndex = calculateXieBeniIndex(data, centers, U, fcm_exponent)
% Function to calculate the Xie-Beni index
U = U';
[numData, numClusters] = size(U);
m = fcm_exponent; % Fuzziness parameter

% Calculate the numerator of Xie-Beni index
numerator = sum(sum((U .^ m) .* (pdist2(data, centers) .^ 2)));

% Calculate the minimum distance between cluster centers
centerDistances = pdist2(centers, centers);
minDistance = min(centerDistances(centerDistances > 0)) ^ 2;

% Calculate Xie-Beni index
xbIndex = numerator / (numData * minDistance);
end


function time_prior = select_time_prior(raw_prior,time_prior_mode)
% Select the shared temporal prior used by the difference and STD features.
switch time_prior_mode
    case 'disabled'
        time_prior = 1;
    case 'normalized'
        time_prior = raw_prior/prctile(raw_prior,90);
    otherwise
        error('ecg_delineate_lsim_long:TimePriorMode', ...
            'Unsupported time-prior mode: %s.',time_prior_mode);
end
end


function labels = expand_cluster_labels(index_clustering, num_beats)
% Convert [interior-beat-index, cluster-label] rows to one value per beat.
% Clustering excludes the first and last beats, hence the +1 offset. Beats
% without a cluster assignment remain NaN.
labels = nan(1,num_beats);
if isempty(index_clustering)
    return
end
beat_index = index_clustering(:,1) + 1;
valid = beat_index>=1 & beat_index<=num_beats;
labels(beat_index(valid)) = index_clustering(valid,2);
end


function snr = bqs2snr(q)
% Per-beat SNR in dB from the beat_quality_score q, as 10*log10(q^2/(1-q^2)).
% |q| is clamped to [1e-4, 0.9999] so that q->0 / q->+-1 do not produce +-Inf.
% Removed / skipped beats are flagged in beat_quality_score and mapped to a
% sentinel instead of the formula:
%     q == 0    -> -100 dB
%     isnan(q)  -> NaN
snr = nan(size(q));
is_removed = (q == 0);
is_valid   = ~isnan(q) & ~is_removed;
qc = min(0.9999, max(0.0001, abs(q(is_valid))));
snr(is_valid)   = 10*log10(qc.^2 ./ (1 - qc.^2));
snr(is_removed) = -100;
end


function positions = lsim_nan_positions(L, R, rpeak_bp_lower_cutoff_hz)
% Output positions of a record that cannot be delineated: every fiducial
% point NaN except the given R peaks (1 x L).
positions.Pon = nan(1,L);
positions.P = nan(1,L);
positions.Poff = nan(1,L);
positions.QRSon = nan(1,L);
positions.R = R;
positions.QRSoff = nan(1,L);
positions.Ton = nan(1,L);
positions.T = nan(1,L);
positions.Toff = nan(1,L);
positions.P_score = zeros(1,L);
positions.beat_quality_score = zeros(1,L);
positions.beat_snr = bqs2snr(positions.beat_quality_score);
positions.index_clustering = nan(1,L);
positions.rpeak_bp_lower_cutoff_hz = rpeak_bp_lower_cutoff_hz;
end
