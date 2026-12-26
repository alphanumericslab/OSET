function qt_rr_prior = compute_qt_rr_prior(data_bias, ecg_rpeaks_index, ...
    ecg_qrson_index, ecg_qrsoff_index, ...
    beat_quality_twave, avg_intervals_ecg, rr_intervals_ecg, ...
    index_clustering, num_cls, fs, win_sample_T, quality_thr, rr_percentile)
% compute_qt_rr_prior - Per-cluster QT and RR prior from clean, slow, high-quality beats.
%
%   Estimates, for each beat-morphology cluster, the QT and RR intervals of a
%   clean subset of beats. The result is used by ecg_delineate_lsim_long as a
%   prior that adjusts the QT-RR curve, so that the T-wave offset search
%   stays robust in noisy or exercise segments, where the T wave is small and
%   may merge with the next P wave.
%
% Syntax:
%   qt_rr_prior = compute_qt_rr_prior(data_bias, ecg_rpeaks_index, ...
%       ecg_qrson_index, ecg_qrsoff_index, beat_quality_twave, ...
%       avg_intervals_ecg, rr_intervals_ecg, index_clustering, ...
%       num_cls, fs, win_sample_T, quality_thr, rr_percentile)
%
% Inputs:
%   data_bias          - Bias-corrected single-channel ECG (vector, 1 x T)
%   ecg_rpeaks_index   - R-peak sample indices, 1-based (N x 1)
%   ecg_qrson_index    - QRS onset sample indices (N x 1), i.e. positions.QRSon
%   ecg_qrsoff_index   - QRS offset sample indices (N x 1), i.e. positions.QRSoff
%   beat_quality_twave - Beat quality score per beat (N x 1), higher is better
%   avg_intervals_ecg  - Smoothed RR intervals in samples (N x 1)
%   rr_intervals_ecg   - RR intervals in samples (N x 1)
%   index_clustering   - (M x 2) matrix [inner_beat_index, cluster_id];
%                        inner_beat_index j (1-based) refers to beat j + 1,
%                        i.e. the inner beats 2..N-1
%   num_cls            - Vector of the unique cluster IDs
%   fs                 - Sampling frequency (Hz)
%   win_sample_T       - Window of the T-wave offset features (samples)
%   quality_thr        - (optional) Minimum quality of the clean subset.
%                        Default: 0.75
%   rr_percentile      - (optional) Percentile of the smoothed RR above which
%                        beats are selected (higher = prefer lower heart
%                        rate). Default: 50
%
% Outputs:
%   qt_rr_prior - Structure array with one element per cluster (1 x
%                 length(num_cls)); intervals are in milliseconds:
%     qt_rr_prior(c).QT              - QT intervals (ms) of the clean beats
%     qt_rr_prior(c).RR              - RR intervals (ms) of the clean beats
%     qt_rr_prior(c).median_QT       - Median QT (ms)
%     qt_rr_prior(c).median_RR       - Median RR (ms)
%     qt_rr_prior(c).qt_template     - QT measured on the average T-wave
%                                      template (ms)
%     qt_rr_prior(c).num_beats       - Number of clean beats used
%     qt_rr_prior(c).cluster_id      - Cluster identifier
%     qt_rr_prior(c).clean_beat_idx  - Indices of the clean beats in
%                                      ecg_rpeaks_index
%   Clusters with fewer than 2 clean beats (or a NaN median QT) inherit the
%   values of the cluster with the most clean beats (cluster_id kept), so
%   every cluster has a usable prior. If no cluster has 2 clean beats, the
%   empty defaults (NaN medians, num_beats = 0) are returned.
%
% Requirements:
%   Signal Processing Toolbox (gausswin; via lp_filter_zero_phase)
%
% Method:
%   1) T-wave signal: each QRS complex (onset to offset) is replaced by a
%      straight line, the result is low-pass filtered at 10 Hz (zero phase)
%      and shifted by the median QRS-offset level, which serves as the
%      isoelectric reference of the ST-T segment.
%   2) Clean subset per cluster: beats whose quality is at least
%      max(quality_thr, 90th percentile of the cluster). Among these, beats
%      with a smoothed RR at or above the rr_percentile percentile are kept
%      (slower rates separate the T wave from the next P wave). If too few
%      beats remain (fewer than max(3, 10% of the cluster)), the criteria are
%      relaxed step by step, down to all beats of the cluster.
%   3) T-wave segment of each clean beat: from the QRS offset to the earlier
%      of 420 ms (scaled by the RR in seconds when RR > 1 s) and 100 ms
%      before the next QRS onset; at most 700 ms, and a fixed 250 ms when the
%      available segment is shorter than 140 ms.
%   4) Template: the NaN-aware mean of the segments, smoothed by a +/-10 ms
%      moving average. The T peak is the most prominent local extremum after
%      the first 30 ms (either polarity); if none is found, the sample
%      farthest from the end-point baseline.
%   5) T offset (local function detect_toff): after the T peak, a feature
%      combining the absolute lagged difference and the moving standard
%      deviation (window win_sample_T) is weighted by a decaying half
%      Gaussian, which de-emphasises late activity such as the next P wave.
%      The offset is the first sample, 20 ms after the search start, where
%      the feature falls below 20% of its maximum over the first 50 ms.
%   6) QT = QRS duration + T offset measured from the QRS offset; computed
%      on the template (qt_template) and on every clean beat, whose T peak is
%      refined within +/-30 ms of the template peak. Per-beat QT outliers
%      beyond 3 robust standard deviations (1.4826 x MAD) are discarded when
%      more than 5 beats are available.
%
% Revision History:
%   2024: First release
%   2026: Help corrected (syntax; the output is a struct array in ms) and
%         method documented
%   2026 (v5.1.0): an empty num_cls returns an empty (1 x 0) structure array
%         (the output was undefined); records of fewer than three beats and
%         clusters without beats return the empty defaults
%
% Authors:
%   Sajjad Karimi, 2024
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

if nargin < 12 || isempty(quality_thr)
    quality_thr = 0.75;
end
if nargin < 13 || isempty(rr_percentile)
    rr_percentile = 50;
end

% Fixed durations in samples (fs need not be an integer)
sample_10ms  = round(fs * 0.01);
sample_70ms  = round(fs * 0.07);
sample_100ms = round(fs * 0.1);
sample_250ms = round(fs * 0.25);
sample_350ms = round(fs * 0.35);

N = length(ecg_rpeaks_index);
data_len = length(data_bias);
ecg_qrson_index  = ecg_qrson_index(:);
ecg_qrsoff_index = ecg_qrsoff_index(:);
ecg_rpeaks_index = ecg_rpeaks_index(:);

% T-wave signal: bridge each QRS by a straight line so that only the ST-T
% activity remains, low-pass at 10 Hz and reference it to the median
% QRS-offset level (same preprocessing as the T-wave search of
% ecg_delineate_lsim_long)
ecg_Twave = data_bias;
new_baseline = nan(N - 2, 1);
for p = 2:N-1
    idx_qrs = ecg_qrson_index(p):ecg_qrsoff_index(p);
    if isempty(idx_qrs) || idx_qrs(1) < 1 || idx_qrs(end) > data_len
        continue;
    end
    ecg_Twave(idx_qrs) = linspace(ecg_Twave(idx_qrs(1)), ...
        ecg_Twave(idx_qrs(end)), length(idx_qrs));
    new_baseline(p - 1) = ecg_Twave(idx_qrs(end));
end
ecg_Twave = lp_filter_zero_phase(ecg_Twave, 10 / fs);
ecg_Twave = ecg_Twave - median(new_baseline, 'omitnan');

% Pre-allocate so every cluster index is always valid downstream,
% even when a cluster has too few beats to estimate QT/RR.
qt_rr_prior = repmat(empty_cluster_struct(NaN), 1, 0); % no cluster: 1 x 0
for c = length(num_cls):-1:1
    qt_rr_prior(c) = empty_cluster_struct(num_cls(c));
end

for c = 1:length(num_cls)

    % Inner-beat indices for this cluster (1-based for beats 2..N-1)
    ind_c = index_clustering(index_clustering(:, 2) == num_cls(c), 1);
    p_all = ind_c + 1;  % corresponding ecg_rpeaks_index positions

    % Quality and avg RR for beats in this cluster
    quality_c = beat_quality_twave(p_all);
    avg_rr_c  = avg_intervals_ecg(p_all);

    % Clean subset, step 1: the best-quality beats of the cluster
    q_mask = quality_c >= max(quality_thr, prctile(quality_c, 90));

    % Step 2: among them, prefer slower beats (longer smoothed RR), whose T
    % wave is well separated from the next P wave
    if sum(q_mask) > 3
        rr_thr = prctile(avg_rr_c(q_mask), rr_percentile);
        clean_mask = q_mask & (avg_rr_c >= rr_thr);
    else
        clean_mask = q_mask;
    end

    % Relax the selection until enough beats remain, so that every cluster
    % gets its own estimate whenever possible
    min_beats = max(3, round(0.1 * length(ind_c)));
    if sum(clean_mask) < min_beats
        clean_mask = q_mask;
    end
    if sum(clean_mask) < min_beats
        % Relax quality threshold
        clean_mask = quality_c >= max(0.5, quality_thr - 0.25);
    end
    if sum(clean_mask) < 3
        % Fallback: use all beats in cluster
        clean_mask = true(size(ind_c));
    end

    clean_p = p_all(clean_mask);
    n_clean = length(clean_p);

    % T-wave segments from the QRS offset (rows NaN-padded to 700 ms)
    twave_beats   = nan(n_clean, 2 * sample_350ms);
    twave_lengths = zeros(n_clean, 1);
    qrs_dur       = zeros(n_clean, 1);

    for k = 1:n_clean
        p = clean_p(k);
        if p + 1 > N, continue; end % the next QRS onset is needed

        qrs_dur(k) = ecg_qrsoff_index(p) - ecg_qrson_index(p);

        % End: 420 ms (stretched for RR > 1 s) or 100 ms before the next
        % QRS onset, whichever comes first
        t_end = ecg_qrsoff_index(p) + min( ...
            (sample_350ms + sample_70ms) * max(1, avg_intervals_ecg(p) / fs), ...
            ecg_qrson_index(p + 1) - ecg_qrsoff_index(p) - sample_100ms);
        seg_idx = ecg_qrsoff_index(p) + 1 : t_end;

        if isempty(seg_idx) || seg_idx(end) > data_len || seg_idx(1) < 1
            continue;
        end
        % Too short (very fast rate or a QRS misdetection): use a fixed
        % 250 ms window; too long: cap at the 700 ms buffer
        if length(seg_idx) < 2 * sample_70ms
            seg_idx = ecg_qrsoff_index(p) + 1 : min(data_len, ecg_qrsoff_index(p) + sample_250ms);
        elseif length(seg_idx) > 2 * sample_350ms
            seg_idx = seg_idx(1 : 2 * sample_350ms);
        end
        if seg_idx(end) > data_len, continue; end

        seg = ecg_Twave(seg_idx);
        twave_beats(k, 1:length(seg)) = seg;
        twave_lengths(k) = length(seg);
    end

    valid_beat = twave_lengths > 0;
    n_valid = sum(valid_beat);

    % A template needs at least two segments
    if n_valid < 2
        qt_rr_prior(c) = empty_cluster_struct(num_cls(c));
        continue;
    end

    % Average T-wave template over the mean segment length, lightly smoothed
    avg_len = round(mean(twave_lengths(valid_beat)));
    avg_len = max(avg_len, 2 * sample_70ms);
    avg_tw  = mean(twave_beats(valid_beat, 1:avg_len), 1, 'omitmissing');
    avg_tw  = movmean(avg_tw, [sample_10ms, sample_10ms]);
    avg_tw  = fillmissing(avg_tw, "nearest");

    % T peak of the template: the more prominent of the largest local
    % maximum and minimum, skipping the first 30 ms (ST junction); if
    % there is no extremum, the sample farthest from the end-point baseline
    skip  = 3 * sample_10ms;
    tsrch = avg_tw(skip + 1 : end);

    [~, Pv_max] = islocalmax(tsrch, 'MaxNumExtrema', 2, ...
        'MinSeparation', sample_70ms, 'MinProminence', 0.05 * std(tsrch));
    [~, Pv_min] = islocalmin(tsrch, 'MaxNumExtrema', 2, ...
        'MinSeparation', sample_70ms, 'MinProminence', 0.05 * std(tsrch));

    [mx_v, mx_i] = max(Pv_max);
    [mn_v, mn_i] = max(Pv_min);

    if mx_v > 0 && mn_v > 0
        if mx_v >= mn_v
            t_peak_tmpl = mx_i + skip;
        else
            t_peak_tmpl = mn_i + skip;
        end
    elseif mx_v > 0
        t_peak_tmpl = mx_i + skip;
    elseif mn_v > 0
        t_peak_tmpl = mn_i + skip;
    else
        bl = mean([avg_tw(1:sample_10ms), avg_tw(max(1,end-sample_10ms+1):end)]);
        [~, t_peak_tmpl] = max(abs(avg_tw - bl));
    end

    % T offset of the template, relative to the QRS offset; QT is counted
    % from the QRS onset, hence the median QRS duration is added
    toff_tmpl = detect_toff(avg_tw, t_peak_tmpl, ...
        sample_10ms, sample_70ms, win_sample_T);

    qrs_dur_med = round(median(qrs_dur(valid_beat), 'omitnan'));
    qt_template = qrs_dur_med + toff_tmpl;

    % Per-beat QT and RR
    qt_vals = nan(n_clean, 1);
    rr_vals = nan(n_clean, 1);

    for k = 1:n_clean
        if ~valid_beat(k), continue; end
        p = clean_p(k);
        L = twave_lengths(k);

        bsig = twave_beats(k, 1:L);
        bsig = movmean(bsig, [sample_10ms, sample_10ms]);
        bsig = fillmissing(bsig, "nearest");

        % Refine the T peak within +/-30 ms of the template peak
        t_pk = min(t_peak_tmpl, L - sample_10ms);
        rgn  = max(1, t_pk - 3*sample_10ms) : min(L, t_pk + 3*sample_10ms);
        bl_b = mean([bsig(1:min(L,sample_10ms)), bsig(max(1,L-sample_10ms+1):L)]);
        [~, loc] = max(abs(bsig(rgn) - bl_b));
        t_pk = rgn(loc);

        % T offset of this beat
        toff_beat = detect_toff(bsig, t_pk, ...
            sample_10ms, sample_70ms, win_sample_T);

        qt_vals(k) = qrs_dur(k) + toff_beat;
        rr_vals(k) = rr_intervals_ecg(min(p, length(rr_intervals_ecg)));
    end

    % Reject QT outliers beyond 3 robust standard deviations (1.4826 x MAD
    % estimates the standard deviation of Gaussian data)
    ok = ~isnan(qt_vals);
    if sum(ok) > 5
        qt_md  = median(qt_vals(ok));
        qt_mad = 1.4826 * median(abs(qt_vals(ok) - qt_md));
        qt_vals(abs(qt_vals - qt_md) > 3 * qt_mad) = nan;
    end

    % Keep the beats with both intervals and convert samples to ms
    final = ~isnan(qt_vals) & ~isnan(rr_vals);

    qt_rr_prior(c).QT             = 1000*qt_vals(final)/fs;
    qt_rr_prior(c).RR             = 1000*rr_vals(final)/fs;
    qt_rr_prior(c).median_QT      = median(1000*qt_vals(final)/fs, 'omitnan');
    qt_rr_prior(c).median_RR      = median(1000*rr_vals(final)/fs, 'omitnan');
    qt_rr_prior(c).qt_template    = 1000*qt_template/fs;
    qt_rr_prior(c).num_beats      = sum(final);
    qt_rr_prior(c).cluster_id     = num_cls(c);
    qt_rr_prior(c).clean_beat_idx = clean_p(final);
end

% Clusters with too few beats inherit prior values from the best cluster,
% so downstream code can index qt_rr_prior(c) for every cluster c.
num_beats_arr = [qt_rr_prior.num_beats];
[max_beats, best_c] = max(num_beats_arr);
if max_beats >= 2
    for c = 1:length(num_cls)
        if qt_rr_prior(c).num_beats < 2 || isnan(qt_rr_prior(c).median_QT)
            cid = qt_rr_prior(c).cluster_id;
            qt_rr_prior(c) = qt_rr_prior(best_c);
            qt_rr_prior(c).cluster_id = cid;
        end
    end
end

end


function toff = detect_toff(sig, t_peak, sample_10ms, sample_70ms, win_T)
% detect_toff - T-wave offset of one beat (or template) segment.
%   sig starts at the QRS offset; t_peak is the T peak (samples, 1-based in
%   sig). The search starts win_T samples after the T peak. The feature is
%   the mean of the absolute lag-win_T difference and the +/-win_T moving
%   standard deviation (the features of ecg_delineate_lsim_long), both
%   weighted by a decaying half Gaussian that suppresses late activity (the
%   next P wave). The offset is the first sample, after 20 ms, where the
%   feature falls below 20% of its peak over the first 50 ms; otherwise the
%   feature minimum. Returns the offset in samples of sig (at most its
%   length); a segment too short to search returns its length, and a flat
%   feature returns one third of the search range.

    L = length(sig);
    after_start = min(t_peak + win_T, L);

    % Too little signal after the T peak to search
    if after_start >= L - 2 * sample_10ms
        toff = L;
        return;
    end

    after = sig(after_start:end);
    n = length(after);

    if n < 3 * sample_10ms
        toff = L;
        return;
    end

    % Decaying half Gaussian: the right half of a Gaussian window of
    % length 4 max(n, 70 ms) + 1 (padded with its last value if needed)
    gw_full = gausswin(4 * max(sample_70ms, n) + 1)';
    mid = ceil(length(gw_full) / 2);
    gw = gw_full(mid : min(length(gw_full), mid + n - 1));
    if length(gw) < n
        gw = [gw, gw(end) * ones(1, n - length(gw))];
    end

    % Slope feature: absolute difference over win_T samples
    nd = zeros(1, n);
    valid_rng = win_T + 1 : n;
    if ~isempty(valid_rng)
        nd(valid_rng) = abs(after(valid_rng) - after(valid_rng - win_T));
    end

    % Activity feature: moving standard deviation over +/-win_T samples
    ls = movstd(after, [win_T, win_T]);

    nd = nd .* gw;
    ls = ls .* gw;

    feat = (nd + ls) / 2;

    % Offset: first drop below 20% of the early feature peak, searched after
    % 20 ms so that the T-wave descent itself is not taken
    search_from = min(n, 2 * sample_10ms + 1);
    peak_f = max(feat(1 : min(n, 5 * sample_10ms)));

    if peak_f < 1e-10 % flat segment: no T-wave activity to track
        toff = after_start + round(n / 3);
        toff = min(toff, L);
        return;
    end

    thr = 0.20 * peak_f;
    idx = find(feat(search_from:end) < thr, 1, 'first');

    if isempty(idx)
        [~, idx] = min(feat(search_from:end));
    end
    idx = idx + search_from - 1;

    toff = after_start + idx - 1;
    toff = min(toff, L);
end


function s = empty_cluster_struct(cid)
% empty_cluster_struct - Default prior (NaN medians, no beats) of a cluster
%   with too few valid beats; cid is the cluster identifier.
    s.QT             = [];
    s.RR             = [];
    s.median_QT      = nan;
    s.median_RR      = nan;
    s.qt_template    = nan;
    s.num_beats      = 0;
    s.cluster_id     = cid;
    s.clean_beat_idx = [];
end
