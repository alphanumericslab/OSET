function out = ecg_delineate_12lead(ecg, fs, lead_names, opts)
% ecg_delineate_12lead - Fiducial points of a 12-lead (multilead) ECG: filtering, R
%   peaks, beat grouping, the average beat, its delineation, the per-beat median and
%   the Bayesian fusion of several delineators.
%
%   The chain:
%   1. Pacemaker spikes (remove_pace_spikes): pace_spike_detect on the 8 independent
%      leads and pace_spike_remove before filtering (GE's 12SL removes them too).
%   2. Filter: ecg_prefilter_diagnostic (zero-phase linear high-pass hp_cutoff_hz,
%      below the 0.67 Hz the AHA allows for zero-phase linear filters; zero-phase
%      mains notch when a 50/60 Hz line stands out), or another OSET baseline filter
%      (baseline_method).
%   3. R peaks: peak_det_likelihood on all leads (peak_det_likelihood_long_recs
%      beyond 60 s), then peak_det_refine_multilead (to the main QRS peak, one global
%      fiducial per beat), peak_det_reject_low_energy (T or P waves taken for beats)
%      and peak_det_gap_search (missed beats in long gaps).
%   4. Beats: beat_clustering_correlation (QRS-shape clusters; cluster 1 is the
%      dominant shape, its beats the "dominant" beats; near ties of cluster sizes
%      (bigeminy) go to the not premature, narrower cluster). A beat the record
%      does not wholly contain is incomplete: no cluster, no points
%      (cluster_exclude_incomplete; incomplete_beats).
%   5. Average beat: avg_beat_multilead (avg_kind of the dominant beats, all leads on
%      one axis, aligned on the R peak refined by the template lag), avg_pre_ms
%      before and avg_post_ms after it; the window after it ends
%      avg_post_rr_margin_ms before the next beat's R peak (at the RR that follows
%      the averaged beats), so that it holds no part of the next QRS at fast rates.
%   6. Points of the average beat: ecg_delineate_avg_beat (global multilead points
%      and the points of every lead), then, by fiducial_source:
%      - 'per_beat_median': ecg_delineate_per_beat_median (every dominant beat
%        delineated on its own, each wave the median over the beats that have it
%        when they are at least half of the beats);
%      - 'average': the average beat's own points;
%      - 'wavedet': the per-beat marks of the wavelet delineator
%        (ecg_delineate_wavedet, a port of ecg-kit's wavedet), given our R
%        peaks, merged as the per-beat medians;
%      - 'lsim': the per-beat marks of OSET's LSIM delineator (ecg_delineate_lsim,
%        single lead; the global point of a beat is the median over the leads),
%        merged likewise;
%      - 'bayes' (default): 'per_beat_median', then the global P onset and end, QRS
%        onset and end and T end replaced by ecg_delineate_fusion_bayes of three
%        delineators run on the same record, each with the parameters it was
%        calibrated with: OSET's per-beat median (the method 'ours' of the
%        calibration), wavedet and a third configuration per wave. bayes_reference
%        selects the calibration reference: '12sl' (default), the global fiducial
%        points measured by GE 12SL on 400 PTB-XL records, or 'cardiologists', the
%        LUDB cardiologists' annotations combined across the 12 leads. The per-beat
%        median supplies all lead-specific points (fused lead points scatter more,
%        and the 12-lead extremes taken from them pick up any lead where the other
%        methods end a wave late). The fusion can replace a global point only if the
%        per-beat median returned that point, so the per-beat median decides whether
%        a wave is present. If the fused wave would violate the order of the
%        neighboring fiducial points, the per-beat median's estimate is kept for
%        that wave. Each method's estimate is corrected by its training bias and the
%        corrected estimates are combined with the minimum-variance (BLUE) weights
%        of their training error covariance; a method more than bayes_gate_ms from
%        the median of the corrected estimates is left out. The gate comes before
%        the weights and takes the median over every method present: a method whose
%        weight is 0 with all methods present (in the shipped 12SL calibration, the
%        third method at the P onset and end) still runs and still counts in that
%        median, and it gets a weight when another method is left out (the weights
%        are recomputed over the methods left). When fiducial_source is left at its default ([]) and another
%        parameter differs from those the calibration was fitted with, the record
%        is delineated by 'per_beat_median' and the reason is kept in
%        info.fallback; an explicit 'bayes' with such parameters raises
%        ecg_delineate_12lead:param. Our delineator enters the fusion with its final
%        points, after the P-synchrony check (7) and the paced-onset clamp (9), as
%        in the calibration. A component that fails on the record's data is listed
%        in info.fusion.failed and the fusion weights the calibrated methods left,
%        point by point; when a point our delineator gives has no calibrated method
%        left, the record keeps our points and the reason is info.fallback. A point
%        at which the outlier gate leaves out every method is not delineated, and
%        neither is its wave: the P (onset, peak, end), QRS (onset, end) or T
%        (onset, peak, end) fields are left out of named_points.global_points (NaN
%        in global_points), and the point is listed in info.fusion.gated_out.
%        Without wavedet (wavedet): wavedet is an optional package with its own
%        terms (see third_party/README.md), kept in third_party/wavedet (Python: the
%        optional extra oset[wavedet]). The fusion's calibrations include
%        wavedet-based components ('12sl': wavedet; 'cardiologists': wavedet and
%        third:E_wd_Kron). With wavedet='required' (default) a missing package stops
%        the fusion with OSET:missingDependency, whose message names the package and
%        this option. wavedet='exclude' runs the fusion on the other methods only
%        (those that do not use wavedet): the wavedet-based components are not run,
%        even when present (the result is the same on every install), the warning
%        OSET:wavedetExcluded is issued, and they are listed in
%        info.fusion.excluded. The calibration is not refitted: each point is fused
%        from the methods left with their own biases and the calibration's
%        covariance restricted to them (fusion_blue recomputes the non-negative
%        minimum-variance weights over the methods present, so they sum to 1 again
%        and no NaN enters), as for a failed component. With two methods left (the
%        per-beat median and the third) the outlier gate, which needs at least
%        three, does not apply, and with the 'cardiologists' reference the QRS onset
%        and end come from the per-beat median alone (its bias-corrected estimate).
%        The results therefore differ from those of the full fusion, to which the
%        calibration's benchmark figures refer. Without the fusion (another
%        fiducial_source, or the fallback to 'per_beat_median') the option changes
%        nothing; with fiducial_source 'wavedet', 'exclude' raises
%        ecg_delineate_12lead:param.
%   7. The P wave of the average beat counts only when the dominant beats' P
%      segments match it (wave_synchrony_index >= p_sync_min): a P wave not
%      time-locked to the QRS (fibrillation, dissociation) is no P wave of the
%      average beat.
%   8. Points of every beat: every cluster's median beat is delineated the same way
%      and matched to its beats (ecg_beat_points_template). The P points of a
%      non-dominant cluster's beats are left out when the cluster's P wave starts
%      before the preceding beat's T end or the beat's P match is below
%      beat_p_min_corr_other.
%   9. Paced beats (paced_onset_at_spike): a QRS onset found up to
%      paced_onset_max_ms before a removed pace spike moves to the spike's last
%      sample (beats and average beats): ventricular activation cannot start before
%      its stimulus.
%
%   Thresholds without a printed source are marked "Added by interpretation" in the
%   help of the functions of the chain.
%
%   Limits: the chain expects a resting ECG with several beats of one dominant QRS
%   shape. Without any R peak it returns the filtered leads only (info.failure,
%   every point NaN). The fusion's calibrations were fitted at 500 Hz and on the 12
%   standard leads; at another sampling frequency it warns
%   (ecg_delineate_12lead:calibration_fs), and with fewer leads a component that
%   needs several leads drops out of the fusion. The fusion runs three delineators
%   on the record (the per-beat median, wavedet and a third method), so it takes
%   longer than the per-beat median alone. 'lsim' draws from MATLAB's global random
%   stream, so its points depend on the random state (and differ from the Python's).
%
% Syntax:
%   out = ecg_delineate_12lead(ecg, fs, lead_names)
%   out = ecg_delineate_12lead(ecg, fs, lead_names, Name=Value)
%
% Inputs:
%   ecg: The ECG, leads x samples, in uV (samples x leads is accepted when its
%       column count is the number of lead names and its row count is not). A lead
%       entirely NaN or flat (zero span) is left out (listed in info.dropped_leads);
%       isolated NaN samples are linearly interpolated
%   fs: Sampling frequency (Hz)
%   lead_names: Cell array (or string array) of lead names, one per row of ecg;
%       spelled as I, II, III, aVR, aVL, aVF, V1-V6 (case and punctuation are
%       normalized: AVR, MLII, V4r ...). The 8 independent leads I, II, V1-V6 make
%       the global curves. An inverted standard lead ('-aVR') is not supported
%       (error ecg_lead_name:inverted): negate the samples and pass the lead's
%       name
%   Name-Value options:
%   fiducial_source: 'bayes' (the default when []), 'per_beat_median', 'average',
%       'wavedet' or 'lsim' (see above)
%   hp_cutoff_hz: High-pass cut-off of the diagnostic prefilter (Hz; default 0.5)
%   baseline_method: 'highpass' (default; the prefilter's high-pass), or an OSET
%       baseline subtracted after the prefilter (without its high-pass): 'lp'
%       (zero-phase low-pass at baseline_lp_hz), 'median_200_600' (two medians, de
%       Chazal et al. 2004), 'mdmn' (a median then a moving mean), 'md_md_mn' (two
%       medians then a moving mean)
%   baseline_lp_hz: Cut-off of the 'lp' baseline (Hz; default 0.5)
%   baseline_median_ms, baseline_median2_ms: Lengths of the first and second stages
%       of the median baselines (ms; default 200, 600)
%   mains: Mains notch: 'auto' (default; when a 50/60 Hz line stands out), a
%       frequency (Hz), or [] (off)
%   remove_pace_spikes: Detect and remove pacemaker spikes before filtering
%       (default true)
%   pace_spike_half_width_ms: Half width of the removal of a pace spike (ms;
%       default 10)
%   paced_onset_at_spike: Move a QRS onset lying before a removed pace spike to the
%       spike's last sample (default true; Added by interpretation)
%   paced_onset_max_ms: Largest distance from such a QRS onset to the spike (ms;
%       default 40)
%   paced_spike_extra_ms: The pace spike of the average beat is searched in each
%       averaged beat up to 2 x paced_onset_max_ms + this before its R peak (ms;
%       default 100, 180 ms in all), which covers the delay from the stimulus to
%       the R peak of a paced QRS
%   rpeak_search_ms: Search half-window of the multilead R-peak refinement (ms;
%       default 100)
%   rpeak_refractory_ms: Refractory period between R peaks (ms; default 200)
%   rpeak_min_energy_frac: Candidates below this fraction of the 75th-percentile
%       QRS-band energy are rejected (unitless; default 0.02; 0: off). Empirical:
%       evaluated on PTB-XL records, not tuned
%   rpeak_gap_factor: Search back in RR gaps longer than this many median RR
%       (unitless; default 1.6; 0: off)
%   cluster_corr: Correlation threshold of the QRS-shape clusters (unitless;
%       default 0.9). Empirical (no record)
%   cluster_amp_ratio: Largest amplitude ratio within a cluster (unitless; default
%       2). Empirical (no record)
%   cluster_width_tol_ms: QRS-width tolerance of a cluster's members (ms; default
%       []: off)
%   cluster_tie_beats: Cluster sizes within this many beats are near ties (count;
%       default 1)
%   cluster_exclude_incomplete: true (default): a beat the record does not wholly
%       contain is incomplete and its shape is not judged. A beat is incomplete
%       when its clustering window (60 ms before to 80 ms after the R peak, plus
%       the 10 ms lag search of beat_clustering_correlation) leaves the record, or
%       enters a run at the start or end of the recorded ECG in which every lead
%       is constant (a record padded with a flat tail, whose last QRS is cut). It
%       gets no cluster (beat_labels 0), is not dominant, enters no average beat
%       and has no beat points; it is listed in incomplete_beats. Its R peak stays
%       in r_peaks, so the RR intervals and the rate are unchanged. When no beat of
%       the record is complete, every beat is clustered. false: every beat is
%       clustered, as in OSET 5.0.0 (a cut QRS at the record's edge could start a
%       cluster of its own); incomplete_beats is still returned. The parameter is
%       not part of the fusion's calibration: either value keeps the fusion
%   avg_kind: The average beat: 'median' (default), 'mean', 'robust_median',
%       'robust_mean' or 'best_beat' (avg_beat_multilead)
%   avg_pre_ms, avg_post_ms: Window of the average beat before and after the R peak
%       (ms; default 500, 700). 700 ms after the R peak holds a QT of about 650 ms
%       and the ST level at the J point + RR/8 up to an RR of 2000 ms (30 bpm). The
%       window after the R peak is at most avg_post_ms: see avg_post_rr_margin_ms.
%       The window before it is not capped by the RR: the delineator searches
%       nothing before the P search, which starts after the previous beat's QRS at
%       any rate.
%   avg_post_rr_margin_ms: The window after the R peak ends this long before the
%       next beat's R peak (ms; default 60; []: not capped): it is
%       min(avg_post_ms, RR - avg_post_rr_margin_ms), RR the 25th percentile of the
%       RRs that follow the averaged beats (the RR that bounds the delineator's T
%       search; a cluster's own beats for its median beat). Above about 86 bpm a
%       fixed 700 ms reaches the next beat, whose QRS (smeared by the beat-to-beat
%       RR changes) would enter the average beat and every beat's own window. The
%       default is half of 120 ms, the lower limit of a wide QRS (complete bundle
%       branch block; Surawicz et al. 2009): the next QRS onset precedes its R peak
%       by up to half of a wide QRS. The cap never takes the window below the
%       R-peak search half-width of the average-beat delineator
%       (qrs_peak_search_ms of delineator_params, 60 ms by default), so that the
%       average beat always holds the QRS: a margin at or above the RR (or a
%       lowered rpeak_refractory_ms) gives that floor. The defaults never reach it
%       (R peaks at least 200 ms apart, so at least 140 ms). With a single beat
%       there is no RR and the window is avg_post_ms.
%   delineator_params: Struct of overrides of the ecg_delineate_avg_beat defaults
%       (default [])
%   global_points: The global points: 'multilead' (default; from the multilead
%       curves) or 'extremes' (the earliest onset / latest end over the leads)
%   global_curve_leads: Leads of the global curves: 'independent' (default; I, II,
%       V1-V6) or 'all'
%   t_end_global: The global T end: 'per_beat' (default; the median over the beats
%       of each beat's global T end) or 'leads' (the latest of the merged lead T
%       ends, stepping past a lead more than 40 ms after the next latest)
%   wavedet_params: Struct of overrides of the ecg_delineate_wavedet defaults
%       (fiducial_source 'wavedet'; an empty struct is the same as []). They never
%       reach the components of the fusion, which run with their calibrated
%       parameters, so they (and wavedet_slr_leads) do not make the default fusion
%       fall back
%   wavedet_slr_leads: [] (default) or 'independent': wavedet's multilead rules
%       over I, II, V1-V6 only
%   bayes_reference: The calibration reference of the fusion. '12sl' (default):
%       GE 12SL's global points on 400 PTB-XL records; 12SL matches device
%       conventions (use it for measurements read against vendor criteria).
%       'cardiologists': the cardiologists' marks of the LUDB tuning half taken
%       across the 12 leads (earliest onset, latest end); use it for agreement with
%       LUDB-style annotators: it is best against the convention it was trained on,
%       does not carry over to QTDB and is worse against 12SL. With a custom
%       bayes_calibration, the name of one of its references. See
%       ecg_delineate_fusion_bayes
%   bayes_calibration: Calibration (struct or JSON path) of the fusion, e.g. one
%       refitted on the user's own annotations; default [] for the shipped
%       calibration of bayes_reference (python/src/oset/data/
%       ecg_delineate_fusion_bayes_12sl.json or ..._cardiologists.json)
%   bayes_gate_ms: Outlier gate of the fusion (ms; finite and > 0, or [] for no
%       gate; default 40; ecg_delineate_12lead:param otherwise, whatever the
%       fiducial_source)
%   wavedet: The fusion's wavedet-based components (wavedet is an optional
%       package in third_party/wavedet, with its own terms):
%       'required' (default): they run, and without the package the fusion stops
%       with OSET:missingDependency. 'exclude': they are not run, even when
%       present, so that the result is the same on every install; the fusion
%       weights the methods that do not use wavedet with the calibration restricted to
%       them (weights recomputed over the methods present, summing to 1, no NaN),
%       the warning OSET:wavedetExcluded is issued and the methods are listed in
%       info.fusion.excluded. The results differ from those of the full fusion
%       (see above). No effect without the fusion; ecg_delineate_12lead:param
%       with fiducial_source 'wavedet'
%   beat_min_corr: Smallest template correlation of a beat's points (unitless;
%       default 0.6). Empirical (no record)
%   beat_lag_ms: Struct of the lag ranges of the template matching per wave (ms);
%       default [] for struct('p', 20, 'qrs', 10, 't', 50)
%   beat_p_min_corr_other: P-match correlation needed by the P points of a
%       non-dominant cluster's beats (unitless; default 0.8). Empirical (no record)
%   p_sync_min: Smallest P-wave synchrony of the dominant beats (unitless
%       correlation; default 0.5; []: off)
%
% Outputs:
%   out: Struct. All indexes are 1-based samples, NaN = missing (absent or not
%       delineated); fiducial structs have the fields of OSET's fiducial format:
%       Pon, P, Poff, QRSon, R, QRSoff, Ton, T, Toff.
%       leads: 1 x leads cell array, the leads delineated (standard spelling), the
%           rows of every per-lead output
%       r_peaks: 1 x beats R peaks (record axis)
%       beat_labels: 1 x beats QRS-shape cluster of every beat (1 = the dominant
%           shape; 0 = an incomplete beat, no cluster)
%       dominant: 1 x beats logical, the beats of the dominant cluster
%       beat_lags: 1 x beats template lag of every beat (samples); the alignment
%           sample of beat i is r_peaks(i) + beat_lags(i)
%       cluster_corr: 1 x beats correlation of every beat with its QRS-shape
%           cluster's template (beat_clustering_correlation); NaN for an
%           incomplete beat
%       incomplete_beats: 1 x k R peaks (1-based samples, record axis) of the
%           incomplete beats: the beats the record does not wholly contain
%           (cluster_exclude_incomplete). Empty when there is none, and when no R
%           peak was found
%       template_corr: Struct {wave: 1 x beats} the correlation of every beat's
%           wave with its cluster's median beat in the template matching of the
%           per-beat points (ecg_beat_points_template); NaN where not matched
%       avg_beat: The average beats, leads x samples (uV), of the dominant beats
%       avg_center: Alignment sample (R peak) of the average beat (average-beat
%           axis); NaN when no R peak is found
%       avg_beats_used: Indices (1-based) of the beats averaged
%       global_points: Struct {fiducial: sample} the final global points
%           (average-beat axis; R = avg_center)
%       own_points: Struct {fiducial: sample} the global points of our delineator
%           before the Bayesian fusion (equal to global_points without the fusion)
%       global_points_multilead, global_points_extremes: Structs {fiducial: sample}
%           the multilead global points and the extremes over the leads
%       lead_points: Struct {fiducial: 1 x leads} plus the U wave (Uon, U, Uoff);
%           R = avg_center
%       beat_points: Struct {fiducial: 1 x beats} (record axis; R = r_peaks)
%       named_points: The same points in the delineator's naming (p_onset ...
%           t_offset, u_onset ...), keeping [] (absent) apart from a field left out
%           (not delineated): global_points, own, multilead, extremes (structs),
%           leads (1 x leads cell array of structs), beats (1 x beats cell array of
%           structs); an empty struct on failure
%       ecg_filtered: The filtered leads (uV), leads x samples
%       info: Struct: method (the fiducial_source run); fallback ([]; the cell
%           array of params that differ from the calibrated ones when the default
%           fusion fell back to 'per_beat_median'; or, with the fusion, the text of
%           the reason our points were kept: no calibrated method left for a
%           point); fusion ([], or a struct reference, weights {point: {method:
%           weight}}, failed {method: error text}, gated_out (cell array of
%           points), excluded (cell array of the wavedet-based methods left out
%           by wavedet='exclude'), calibration_fs_mismatch, plus fallback when
%           our points were kept; method fields are matlab.lang.makeValidName of
%           the method names, third:C_std8 -> third_C_std8); partial_window
%           (true when no dominant beat's full averaging window lies in the
%           record, so the beats were averaged on their partial windows; [] on
%           failure); per_beat_failed
%           (struct n (count) and reasons (struct array text, count) of the
%           per-beat delineations that raised; [] on failure); per_beat_points
%           (the points of every dominant beat delineated on its own, before the
%           per-beat median merges them; [] on failure and with the fiducial_source
%           'average', 'wavedet' or 'lsim'. A struct: names (1 x 11 cell array of the
%           point names p_onset, p_peak, p_offset, qrs_onset, qrs_offset, t_onset,
%           t_peak, t_offset, u_onset, u_peak, u_offset: the last axis of the
%           arrays), beats (1 x k, the index in r_peaks (1-based) of each beat
%           delineated: the rows), global_points (k x 11: each beat's global
%           multilead points) and leads (k x leads x 11: each beat's points per
%           lead), both in 1-based samples of the average-beat axis (subtract 1 and
%           divide by fs for seconds; R = avg_center), NaN = the beat does not have
%           the point (absent or not delineated; the U columns of global_points are
%           NaN: there is no global U wave), n_failed (count of the beats whose
%           delineation raised; they have no row) and average (struct global_points,
%           global_extremes, leads (cell array of structs): the average beat's own
%           points before the merge, in the delineator's naming, [] = absent, a field
%           left out = not delineated). The merge of ecg_delineate_per_beat_median
%           applied to them (wave by wave, the median, rounded half to even on the
%           0-based sample, over the beats that have the whole wave when these are at
%           least half of the beats, n_failed included in the count; otherwise,
%           without a delineated beat, and when the merged wave is out of order, the
%           wave of average) gives named_points.own (with global_points
%           'multilead') and named_points.leads as they are before the P-synchrony check, the paced-onset clamp and
%           t_end_global 'leads');
%           calibration_fs_mismatch (true when the fusion ran on an ECG whose fs
%           differs from the calibration's fs_hz; a warning is issued); failure ([]
%           or 'no R peak found'); filters (text); rr_ms and rr_next_ms (ms, NaN
%           when unknown); p_sync (NaN when unknown); sv_leads (cell array; [] on
%           failure); clusters (1 x clusters struct array indexed by the cluster
%           label, fields n, points (the cluster's global points, delineator
%           naming) and p_note ([] or text)); beat_p_corr (1 x beats, NaN where
%           unknown); pace_spikes and pace_spike_ends (1-based, record axis);
%           paced_onsets ([] or struct beats (count moved), avg_spike_ms (NaN when
%           no spike was placed on the average beat)); dropped_leads (cell array);
%           params (the full parameters, internal names); mains_hz (the mains
%           frequency the notch removed, Hz; [] when no notch was applied);
%           curves (the global curves of the average beat's delineation, see
%           ecg_delineate_avg_beat: struct sv (uV/ms with the default
%           curve_stat), t_rms and p_rms (uV), rows over the average-beat axis,
%           and t_search_end (1-based sample); [] on failure)
%
%   Errors: ecg_delineate_12lead:input (ecg and lead_names do not match, a lead is
%   given twice, no usable lead), ecg_delineate_12lead:param (a parameter that is
%   not valid, bayes_gate_ms among them, or fiducial_source 'bayes' with params
%   that differ from the calibrated ones), ecg_lead_name:inverted (an inverted
%   standard lead name such as '-aVR'), ecg_delineate_avg_beat:params and
%   ecg_delineate_avg_beat:<name> (an unknown field or rule value of
%   delineator_params), ecg_delineate_fusion_bayes:reference and
%   ecg_delineate_fusion_bayes:calibration (the fusion's calibration),
%   OSET:missingDependency (the fusion without wavedet on the path, wavedet
%   'required'). Warning: OSET:wavedetExcluded (wavedet 'exclude').
%
% Requirements:
%   Signal Processing Toolbox (via peak_det_likelihood)
%   Wavelet Toolbox (via peak_det_likelihood): with the R-peak detector's default filter_type
%     'WAVELET'
%   wavedet (third_party) (via ecg_delineate_wavedet): with the default fiducial_source 'bayes' (and
%     'wavedet'); MATLAB package oset_wavedet (ecg-kit port), not a MathWorks toolbox, kept in
%     third_party/wavedet with its own terms (see third_party/README.md) and added to the path by
%     setup_oset (see matlab/README.md)
%   Statistics and Machine Learning Toolbox, optional (via ecg_delineate_lsim): only for
%     fiducial_source 'lsim'
%   Parallel Computing Toolbox, optional (parfor, via lsim_fit_detect): only for fiducial_source
%     'lsim'; runs serially without it
%
% References:
%   Kligfield P, Gettes LS, Bailey JJ, et al. Recommendations for the
%   standardization and interpretation of the electrocardiogram: part I.
%   Circulation 2007;115:1306-1324. doi:10.1161/CIRCULATIONAHA.106.180200
%   Surawicz B, Childers R, Deal BJ, Gettes LS. AHA/ACCF/HRS recommendations for
%   the standardization and interpretation of the electrocardiogram: part III.
%   Circulation 2009;119:e235-e240. doi:10.1161/CIRCULATIONAHA.108.191095 (a QRS of
%   120 ms or more in complete bundle branch block)
%   Martinez JP, Almeida R, Olmos S, Rocha AP, Laguna P. A wavelet-based ECG
%   delineator: evaluation on standard databases. IEEE Trans Biomed Eng
%   2004;51(4):570-581. doi:10.1109/TBME.2003.821031
%   Karimi S, Sameni R. LSIM-Deli, the latent structure influence model delineator
%   (2024; see ecg_delineate_lsim)
%   Wagner P, Strodthoff N, Bousseljot RD, et al. PTB-XL, a large publicly
%   available electrocardiography dataset. Sci Data 2020;7:154.
%   doi:10.1038/s41597-020-0495-6
%   Strodthoff N, Mehari T, Nagel C, et al. PTB-XL+, a comprehensive
%   electrocardiographic feature dataset. Sci Data 2023;10:279.
%   doi:10.1038/s41597-023-02153-8
%
% Revision History:
%   2026: MATLAB port of the Python version (ecg-diagnosis project)
%   2026: paced_spike_extra_ms exposed as a parameter (it was a constant of the paced-spike helper; default
%         unchanged); the empirical defaults marked as such in the help
%   2026: The average beat's window after the R peak capped by the RR (avg_post_rr_margin_ms) and floored at the
%         delineator's qrs_peak_search_ms
%   2026: wavedet ('required', 'exclude'): the fusion can run without its wavedet-based components,
%         with the warning OSET:wavedetExcluded; the missing-dependency error names the package and the option
%   2026 (v5.1.0): cluster_exclude_incomplete (default true) and the output incomplete_beats: a beat the record
%         does not wholly contain (clustering window outside the record, or in a flat run of all recorded leads
%         at the record's edge) gets no cluster (beat_labels 0), is not dominant and has no beat points; its R
%         peak stays in r_peaks. Before (false), a QRS cut by the record's end could start a cluster of its own
%   2026 (v5.1.0): an invalid bayes_gate_ms is the error ecg_delineate_12lead:param naming it (the fusion raised
%         fusion_blue:gate); info carries mains_hz (the mains frequency notched) and curves (the average beat's
%         global curves); the help states the inverted-lead error and the role of a zero-weight method in the
%         outlier gate
%   2026 (v5.1.0): info carries per_beat_points: the points of every dominant beat before the per-beat median
%         merges them (no other output changes)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

arguments
    ecg {mustBeNumeric}
    fs (1,1) double {mustBePositive}
    lead_names
    opts.fiducial_source = []
    opts.hp_cutoff_hz = 0.5
    opts.baseline_method = 'highpass'
    opts.baseline_lp_hz = 0.5
    opts.baseline_median_ms = 200
    opts.baseline_median2_ms = 600
    opts.mains = 'auto'
    opts.remove_pace_spikes = true
    opts.pace_spike_half_width_ms = 10.0
    opts.paced_onset_at_spike = true
    opts.paced_onset_max_ms = 40.0
    opts.paced_spike_extra_ms = 100.0
    opts.rpeak_search_ms = 100.0
    opts.rpeak_refractory_ms = 200.0
    opts.rpeak_min_energy_frac = 0.02
    opts.rpeak_gap_factor = 1.6
    opts.cluster_corr = 0.9
    opts.cluster_amp_ratio = 2.0
    opts.cluster_width_tol_ms = []
    opts.cluster_tie_beats = 1
    opts.avg_kind = 'median'
    opts.avg_pre_ms = 500.0
    opts.avg_post_ms = 700.0
    opts.avg_post_rr_margin_ms = 60.0
    opts.delineator_params = []
    opts.global_points = 'multilead'
    opts.global_curve_leads = 'independent'
    opts.t_end_global = 'per_beat'
    opts.wavedet_params = []
    opts.wavedet_slr_leads = []
    opts.bayes_reference = '12sl'
    opts.bayes_calibration = []
    opts.bayes_gate_ms = 40.0
    opts.wavedet = 'required'
    opts.beat_min_corr = 0.6
    opts.beat_lag_ms = []
    opts.beat_p_min_corr_other = 0.8
    opts.p_sync_min = 0.5
    opts.cluster_exclude_incomplete = true
end
d = delineate_12lead_defaults();
% The full params, in the internal names of the chain.
p = struct();
names = fieldnames(d);
for i = 1 : numel(names)
    k = names{i};
    switch k
        case 'delineator'
            v = opts.delineator_params;
            if isempty(v), v = struct(); end
        case 'beat_lag_ms'
            v = opts.beat_lag_ms;
            if isempty(v), v = d.beat_lag_ms; end
        case 'fiducial_source'
            v = opts.fiducial_source;
            if isempty(v), v = 'bayes'; end
        otherwise
            v = opts.(k);
    end
    if isstring(v) && isscalar(v), v = char(v); end
    p.(k) = v;
end
% The default fusion falls back to our delineator when a calibrated param was changed: its biases and
% covariances hold only for the params it was fitted with. An explicit 'bayes' raises instead.
fallback = [];
if isempty(opts.fiducial_source)
    cal = load_calibration(p.bayes_calibration, p.bayes_reference);
    ref = matlab.lang.makeValidName(char(p.bayes_reference));
    if isfield(cal.references, ref)
        diff = delineate_12lead_bayes_diff(p, cal.references.(ref).methods.ours);
        if ~isempty(diff)
            p.fiducial_source = 'per_beat_median';
            fallback = diff;
        end
    end
end

% The leads: standard names, all-NaN or flat leads left out, isolated NaN samples interpolated.
x = double(ecg);
names = cellfun(@delineate_12lead_lead_name, cellstr(lead_names), 'UniformOutput', false);
names = names(:).';
% A samples x leads array (one column per name) is transposed; leads x samples is the documented layout.
if size(x, 2) == numel(names) && size(x, 1) ~= numel(names)
    x = x.';
end
if size(x, 1) ~= numel(names)
    error('ecg_delineate_12lead:input', '%d signals for %d lead names (ecg is leads x samples)', size(x, 1), ...
        numel(names));
end
if numel(unique(names)) ~= numel(names)
    error('ecg_delineate_12lead:input', 'a lead is given twice: [%s]', ...
        strjoin(cellfun(@(q) ['''' q ''''], names, 'UniformOutput', false), ', '));
end
rows = {}; leads = {}; dropped = {};
for i = 1 : numel(names)
    row = x(i, :);
    finite = isfinite(row);
    if ~any(finite) || max(row(finite)) - min(row(finite)) == 0
        dropped{end + 1} = names{i}; %#ok<AGROW>
        continue
    end
    if ~all(finite)
        idx = 0 : numel(row) - 1;
        row = np_interp(idx, idx(finite), row(finite));
    end
    rows{end + 1} = row; %#ok<AGROW>
    leads{end + 1} = names{i}; %#ok<AGROW>
end
if isempty(rows)
    error('ecg_delineate_12lead:input', 'no usable lead in the ECG');
end
% The chain, then its results in OSET's fiducial format (1-based samples, NaN for missing).
res = delineate_12lead_run(vertcat(rows{:}), fs, leads, p, fallback);
out = public_layout(res, dropped);
end

function out = public_layout(res, dropped)
% The public layout of the chain's results: the internal results of delineate_12lead_run (delineator naming,
% point structs per lead and per beat) turned into OSET's fiducial format (Pon ... Toff, 1-based samples, NaN for
% missing), with the run's diagnostics gathered in info. On failure (no R peak) every point is NaN and the
% per-beat outputs are empty.
% OSET fiducial name -> delineator name; R has none (it is the alignment sample). The U wave is reported per lead.
fid = {'Pon', 'p_onset'; 'P', 'p_peak'; 'Poff', 'p_offset'; 'QRSon', 'qrs_onset'; 'R', ''; ...
    'QRSoff', 'qrs_offset'; 'Ton', 't_onset'; 'T', 't_peak'; 'Toff', 't_offset'};
extra = {'Uon', 'u_onset'; 'U', 'u_peak'; 'Uoff', 'u_offset'};
nl = numel(res.leads);
r = res.r_peaks;
% The fallback reason: a changed param (before the run) or no calibrated method left (in the fusion).
fallback = res.fallback;
if isempty(fallback) && isstruct(res.bayes) && isfield(res.bayes, 'fallback')
    fallback = res.bayes.fallback;
end
info = struct();
info.method = res.params.fiducial_source;
info.fallback = fallback;
info.fusion = res.bayes;
info.partial_window = res.partial_window;
info.per_beat_failed = res.per_beat_failed;
info.per_beat_points = res.per_beat_points;
info.calibration_fs_mismatch = isstruct(res.bayes) && isfield(res.bayes, 'calibration_fs_mismatch') && ...
    res.bayes.calibration_fs_mismatch;
info.failure = res.failure;
info.filters = res.filters;
info.rr_ms = get_num(res, 'rr_ms');
info.rr_next_ms = get_num(res, 'rr_next_ms');
info.p_sync = get_num(res, 'p_sync');
if isfield(res, 'sv_leads'), info.sv_leads = res.sv_leads; else, info.sv_leads = []; end
if isfield(res, 'clusters')
    info.clusters = res.clusters;
else
    info.clusters = struct('n', {}, 'points', {}, 'p_note', {});
end
if isfield(res, 'beat_p_corr'), info.beat_p_corr = res.beat_p_corr; else, info.beat_p_corr = zeros(1, 0); end
info.pace_spikes = res.pace_spikes;
info.pace_spike_ends = res.pace_spike_ends;
if isfield(res, 'paced_onsets'), info.paced_onsets = res.paced_onsets; else, info.paced_onsets = []; end
info.dropped_leads = dropped;
info.params = res.params;
info.mains_hz = res.filter_info.mains;      % [] when no notch was applied
if isfield(res, 'curves'), info.curves = res.curves; else, info.curves = []; end
out = struct();
out.leads = res.leads;
out.r_peaks = r;
% No R peak: the same fields, all NaN (points) or empty (per-beat outputs), and the filtered leads.
if ~isempty(res.failure)
    empty = fiducial(struct(), NaN, fid);
    lp = struct();
    for i = 1 : size(fid, 1), lp.(fid{i, 1}) = NaN(1, nl); end
    for i = 1 : size(extra, 1), lp.(extra{i, 1}) = NaN(1, nl); end
    bp = struct();
    for i = 1 : size(fid, 1), bp.(fid{i, 1}) = zeros(1, 0); end
    out.beat_labels = zeros(1, 0); out.dominant = false(1, 0); out.beat_lags = zeros(1, 0);
    out.cluster_corr = zeros(1, 0); out.incomplete_beats = zeros(1, 0); out.template_corr = struct(); out.avg_beat = zeros(nl, 0);
    out.avg_center = NaN; out.avg_beats_used = zeros(1, 0);
    out.global_points = empty; out.own_points = empty;
    out.global_points_multilead = empty; out.global_points_extremes = empty;
    out.lead_points = lp; out.beat_points = bp; out.named_points = struct();
    out.ecg_filtered = res.signals;
    out.info = info;
    return
end
c = res.avg_center;
% Without the fusion, the own points are the global points.
own = res.own_points;
if isempty(own), own = res.global_points; end
beats = res.beats;
% The waves of the template correlations, sorted, NaN where a beat has no value.
waves = {};
for i = 1 : numel(res.beat_corr)
    waves = union(waves, fieldnames(res.beat_corr{i}));
end
template_corr = struct();
for w = 1 : numel(waves)
    v = NaN(1, numel(res.beat_corr));
    for i = 1 : numel(res.beat_corr)
        e = delineate_12lead_get(res.beat_corr{i}, waves{w});
        if ~isempty(e), v(i) = e; end
    end
    template_corr.(waves{w}) = v;
end
out.beat_labels = res.labels;
out.dominant = res.labels == 1;
out.beat_lags = res.lags;
out.cluster_corr = res.cluster_corr;
out.incomplete_beats = r(logical(res.incomplete));
out.template_corr = template_corr;
out.avg_beat = res.avg;
out.avg_center = c;
out.avg_beats_used = res.avg_beats_used;
out.global_points = fiducial(res.global_points, c, fid);
out.own_points = fiducial(own, c, fid);
out.global_points_multilead = fiducial(res.global_multilead, c, fid);
out.global_points_extremes = fiducial(res.global_extremes, c, fid);
out.lead_points = stack(res.avg_points, repmat(c, 1, nl), [fid; extra]);
out.beat_points = stack({beats.points}, r, fid);
out.named_points = struct('global_points', res.global_points, 'own', own, 'multilead', res.global_multilead, ...
    'extremes', res.global_extremes);
out.named_points.leads = res.avg_points;
out.named_points.beats = {beats.points};
out.ecg_filtered = res.signals;
out.info = info;
end

function f = fiducial(pts, r, fid)
% {OSET fiducial name: sample (NaN = absent or not delineated)} of one point struct; R = r.
f = struct();
for i = 1 : size(fid, 1)
    if isempty(fid{i, 2})
        f.(fid{i, 1}) = r;
    else
        v = delineate_12lead_get(pts, fid{i, 2});
        if isempty(v), v = NaN; end
        f.(fid{i, 1}) = v;
    end
end
end

function s = stack(pts, r, fid)
% {fiducial name: 1 x n} over the point structs pts (cell array), with R = r(k) for the k-th.
s = struct();
for i = 1 : size(fid, 1)
    v = NaN(1, numel(pts));
    for k = 1 : numel(pts)
        f = fiducial(pts{k}, r(k), fid(i, :));
        v(k) = f.(fid{i, 1});
    end
    s.(fid{i, 1}) = v;
end
end

function v = get_num(s, k)
% A number of the results, NaN when unknown (Python None).
v = NaN;
if isfield(s, k) && ~isempty(s.(k)), v = s.(k); end
end
