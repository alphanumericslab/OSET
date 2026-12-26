function tests = test_python_reference
% test_python_reference - Replay the stored Python reference calls on the MATLAB ports.
%
%   The Python reference cases of the functions from the ecg-diagnosis project are
%   stored with their calls in tests/reference/python_data/<function>/<case>.mat
%   (format: python/tests/stored_reference.py; cases: python/tests/
%   ecg_reference_cases.py). Every test of this file is one Python function: it
%   loops over that function's stored cases, rebuilds the call (record references
%   resolved from datasets/sample-data, the 0-based index arguments listed in
%   tests/reference/python_data/index_map.json made 1-based), runs the MATLAB port
%   and compares its outputs with the stored ones (index outputs made 1-based):
%   exact for integers, booleans, strings and indexes; floats to a relative 1e-9
%   (absolute 1e-12 near zero). A failure names the case and the output field.
%
%   Call convention, Python -> MATLAB: the arguments are bound to the Python
%   parameter names (PY_SIGNATURES below); the names that are positional in the
%   port (its arguments block or function line) are passed positionally ([] for
%   one left out before a later one), a Python params dict as a struct; every
%   other one as a name-value pair. A Python dict is a struct (key 'global' ->
%   field global_points, a numeric key k -> field fk), a tuple output is several
%   outputs, a list is a numeric array, cell array or struct array. None is []
%   in the RQ-943 point dicts (ecg_delineate_avg_beat and
%   ecg_delineate_per_beat_median global and leads, ecg_beat_points_template
%   points, the named points and cluster points of ecg_delineate_12lead), where a
%   key left out is a field left out; elsewhere None is NaN (a number or an index)
%   or [] (a label). A dict key that is not a MATLAB name is a field of
%   matlab.lang.makeValidName (the fusion's method 'third:C_std8' -> third_C_std8,
%   the reference '12sl' -> x12sl).
%
% Revision History:
%   2026: First version (replay of the stored calls of the ecg-diagnosis ports)
%   2026: The step-2 functions (ecg_delineate_12lead, ecg_delineate_per_beat_median,
%       ecg_delineate_fusion_bayes, ecg_delineate_fusion_bayes_fit)
%   2026: The generic BLUE fusion (fusion_blue, fusion_blue_fit, fusion_blue_load; step 4a)
%   2026: The parameters exposed by ecg-diagnosis RQ-949 in the signatures (atrial_activity_12lead,
%       beat_classify_12lead, ecg_morphology_qrs_12lead, rhythm_analysis_12lead)
%   2026: st_segment_shape and t_wave_morphology in the reordered Python signatures (params positional,
%       the levels and points keyword-only, as in MATLAB)
%   2026: A third-party tool (third_party/) that is not installed skips its replays (the entry point
%       given varargin reads the package function's signature; OSET:missingDependency assumes)
%
% Authors:
%   Reza Sameni, 2026
%
% The Open-Source Electrophysiological Toolbox (OSET)
% https://github.com/alphanumericslab/OSET

tests = functiontests(localfunctions);
end

% ------------------------------------------------------------------------------------------------- tests
function test_atrial_activity_12lead(tc), replay(tc, 'atrial_activity_12lead'); end
function test_atrial_activity_spectrum(tc), replay(tc, 'atrial_activity_spectrum'); end
function test_atrial_event_select(tc), replay(tc, 'atrial_event_select'); end
function test_atrial_peak_detect(tc), replay(tc, 'atrial_peak_detect'); end
function test_atrial_rhythm_march(tc), replay(tc, 'atrial_rhythm_march'); end
function test_av_conduction_pattern(tc), replay(tc, 'av_conduction_pattern'); end
function test_avg_beat_multilead(tc), replay(tc, 'avg_beat_multilead'); end
function test_avg_beat_trimmed_multilead(tc), replay(tc, 'avg_beat_trimmed_multilead'); end
function test_baseline_knot_lines(tc), replay(tc, 'baseline_knot_lines'); end
function test_beat_class_rhythm(tc), replay(tc, 'beat_class_rhythm'); end
function test_beat_classify_12lead(tc), replay(tc, 'beat_classify_12lead'); end
function test_beat_clustering_correlation(tc), replay(tc, 'beat_clustering_correlation'); end
function test_beat_select_similar(tc), replay(tc, 'beat_select_similar'); end
function test_ecg_beat_points_template(tc), replay(tc, 'ecg_beat_points_template'); end
function test_ecg_delineate_12lead(tc), replay(tc, 'ecg_delineate_12lead'); end
function test_ecg_delineate_avg_beat(tc), replay(tc, 'ecg_delineate_avg_beat'); end
function test_ecg_delineate_fusion_bayes(tc), replay(tc, 'ecg_delineate_fusion_bayes'); end
function test_ecg_delineate_fusion_bayes_fit(tc), replay(tc, 'ecg_delineate_fusion_bayes_fit'); end
function test_ecg_delineate_per_beat_median(tc), replay(tc, 'ecg_delineate_per_beat_median'); end
function test_ecg_delineate_wavedet(tc), replay(tc, 'ecg_delineate_wavedet'); end
function test_ecg_features_12lead(tc), replay(tc, 'ecg_features_12lead'); end
function test_ecg_frontal_axis(tc), replay(tc, 'ecg_frontal_axis'); end
function test_ecg_morphology_p_12lead(tc), replay(tc, 'ecg_morphology_p_12lead'); end
function test_ecg_morphology_qrs_12lead(tc), replay(tc, 'ecg_morphology_qrs_12lead'); end
function test_ecg_morphology_st_t_12lead(tc), replay(tc, 'ecg_morphology_st_t_12lead'); end
function test_ecg_prefilter_diagnostic(tc), replay(tc, 'ecg_prefilter_diagnostic'); end
function test_ecg_wave_components_nsca(tc), replay(tc, 'ecg_wave_components_nsca'); end
function test_envelope_poly_peak(tc), replay(tc, 'envelope_poly_peak'); end
function test_epsilon_wave_detect(tc), replay(tc, 'epsilon_wave_detect'); end
function test_fusion_blue(tc), replay(tc, 'fusion_blue'); end
function test_fusion_blue_fit(tc), replay(tc, 'fusion_blue_fit'); end
function test_fusion_blue_load(tc), replay(tc, 'fusion_blue_load'); end
function test_half_gaussian_bounds(tc), replay(tc, 'half_gaussian_bounds'); end
function test_masked_lag_correlation(tc), replay(tc, 'masked_lag_correlation'); end
function test_model_curve(tc), replay(tc, 'model_curve'); end
function test_p_wave_notches(tc), replay(tc, 'p_wave_notches'); end
function test_pace_spike_classify(tc), replay(tc, 'pace_spike_classify'); end
function test_pace_spike_detect(tc), replay(tc, 'pace_spike_detect'); end
function test_pace_spike_remove(tc), replay(tc, 'pace_spike_remove'); end
function test_pacing_analysis_12lead(tc), replay(tc, 'pacing_analysis_12lead'); end
function test_peak_det_gap_search(tc), replay(tc, 'peak_det_gap_search'); end
function test_peak_det_refine_multilead(tc), replay(tc, 'peak_det_refine_multilead'); end
function test_peak_det_reject_low_energy(tc), replay(tc, 'peak_det_reject_low_energy'); end
function test_precordial_transition(tc), replay(tc, 'precordial_transition'); end
function test_qrs_delta_wave(tc), replay(tc, 'qrs_delta_wave'); end
function test_qrs_wave_segments(tc), replay(tc, 'qrs_wave_segments'); end
function test_qrst_cancel_template(tc), replay(tc, 'qrst_cancel_template'); end
function test_rhythm_analysis_12lead(tc), replay(tc, 'rhythm_analysis_12lead'); end
function test_rs_interval(tc), replay(tc, 'rs_interval'); end
function test_segment_line(tc), replay(tc, 'segment_line'); end
function test_sqi_baseline_slope(tc), replay(tc, 'sqi_baseline_slope'); end
function test_sqi_beat_snr(tc), replay(tc, 'sqi_beat_snr'); end
function test_sqi_ecg_12lead(tc), replay(tc, 'sqi_ecg_12lead'); end
function test_sqi_flat_segments(tc), replay(tc, 'sqi_flat_segments'); end
function test_sqi_stroke_count(tc), replay(tc, 'sqi_stroke_count'); end
function test_st_level_model(tc), replay(tc, 'st_level_model'); end
function test_st_segment_shape(tc), replay(tc, 'st_segment_shape'); end
function test_t_wave_alternans_index(tc), replay(tc, 't_wave_alternans_index'); end
function test_t_wave_morphology(tc), replay(tc, 't_wave_morphology'); end
function test_tangent_baseline_bound(tc), replay(tc, 'tangent_baseline_bound'); end
function test_terminal_qrs_notch_slur(tc), replay(tc, 'terminal_qrs_notch_slur'); end
function test_vcg_construction(tc), replay(tc, 'vcg_construction'); end
function test_vcg_magnitude(tc), replay(tc, 'vcg_magnitude'); end
function test_vcg_max_vector(tc), replay(tc, 'vcg_max_vector'); end
function test_vcg_mean_spatial_velocity(tc), replay(tc, 'vcg_mean_spatial_velocity'); end
function test_vcg_mean_vector(tc), replay(tc, 'vcg_mean_vector'); end
function test_vcg_plane_angle(tc), replay(tc, 'vcg_plane_angle'); end
function test_vcg_rotation_index(tc), replay(tc, 'vcg_rotation_index'); end
function test_vcg_spatial_velocity(tc), replay(tc, 'vcg_spatial_velocity'); end
function test_wave_notches(tc), replay(tc, 'wave_notches'); end
function test_wave_synchrony_index(tc), replay(tc, 'wave_synchrony_index'); end

% ------------------------------------------------------------------------------------------------- tables
function sig = py_signature(func)
% The Python parameter names of every function, in order (the stored positional
% arguments are bound to them), as in python/src/oset (inspect.signature).
persistent t
if isempty(t)
    t = struct( ...
        'atrial_activity_12lead', ['delineation fs pacing band_hz rel_th noise_k abs_th_uv refractory_ms ' ...
            'mask_post_ms merge_ms flutter_rate_bpm flutter_oi_min flutter_oi_locked_min ' ...
            'flutter_rel_power_min pp_constant_tol_pct rr_irregular_tol_ms p_sync_min local_p_noise_k ' ...
            'p_consistent_corr p_consistent_share discrete_min_p repeat_tol_pct repeat_share self_window_ms ' ...
            'p_self_consistent_corr p_self_consistent_share fib_requires_irregular_rr af_nrmssd_min ' ...
            'af_coupled_share_max rr_min_nn discrete_min_p_share flutter_half_corr_min flutter_half_band_hz ' ...
            'flutter_cycle_corr_min march hide_pre_ms hide_t_ms march_pp_range_ms march_rr_stat af_coupled_tol_ms ' ...
            'rr_cluster_gap_ms rr_max_clusters rr_pattern_share rr_pattern_min_share select_p ' ...
            'select_corr_min select_pr_range_ms select_pr_tol_ms select_edge_ms select_hidden_corr_min ' ...
            'select_rhythm_corr_min marched_consistent_rhythm_corr select_fill select_fill_edge_ms ' ...
            'select_default_qrs_ms local_p_mask_guard_s local_p_onset_max_s local_p_onset_frac ' ...
            'repeat_base_ratio af_coupled_pr_max_ms rr_pattern_min_rr flutter_half_min_beats hide_lead_in_s ' ...
            'select_fill_extend_s peak_flutter_min_waves p_class_min_uv p_notch_params p_axis_vary_deg ' ...
            'p_axis_percentiles p_corr_lag_ms min_atrial_events march_select_rr_stat'], ...
        'atrial_activity_spectrum', 'residual fs mask band_hz peak_bw_hz n_harmonics nfft_hz original', ...
        'atrial_event_select', ['onsets corr beat_of qrs_onset qrs_offset t_offset fs n_samples on_rhythm hidden ' ...
            'corr_min hidden_corr_min rhythm_corr_min pr_range_ms pr_tol_ms qrs_ms edge_ms drop_incomplete'], ...
        'atrial_peak_detect', ['residual fs mask ref_peaks p_template template_points band_hz smooth_ms ' ...
            'refractory_ms rel_th noise_k abs_th edge_frac max_half_ms corr_lag_ms onset_from_template_corr ' ...
            'normalize noise_pct mask_guard_ms record_edge_ms nyquist_frac min_normalize_samples ' ...
            'min_unmasked_ms template_min_samples ref_half_ms ref_pct'], ...
        'atrial_rhythm_march', ['times fs n_samples hidden pp_range_ms max_divisor tol_pct tol_min_ms edge_ms ' ...
            'excused_cost miss_cost extra_cost min_hits min_hit_share min_event_share max_miss_share'], ...
        'av_conduction_pattern', ['p_onsets qrs_onsets fs eligible pr_range_ms pr_tol_ms pp_tol_pct rr_tol_ms ' ...
            'dissociation_range_ms ratio_share pp_constant drop_rr_ratio assoc_share_min drop_on_time'], ...
        'avg_beat_multilead', 'x peaks pre post method min_beats', ...
        'avg_beat_trimmed_multilead', 'x peaks pre post trim min_beats', ...
        'baseline_knot_lines', 'x knots window', ...
        'beat_class_rhythm', ['r_peaks fs dominant qrs_ms pr_ms p_corr paced atrial p_clear premature_ratio ' ...
            'escape_ratio ref_window pr_range_ms p_corr_min wide_qrs_ms wide_delta_ms pr_tol_ms ' ...
            'interp_sum_ratio fusion_pr_ms first_beat_pause pac_marked_ratio pac_pr_delta_ms ' ...
            'compensatory_pause_tol'], ...
        'beat_classify_12lead', ['ecg fs delineation lead_names atrial pacing quality premature_ratio ' ...
            'escape_ratio pr_range_ms p_corr_min wide_qrs_ms wide_delta_ms pr_tol_ms interp_sum_ratio ' ...
            'fusion_pr_ms pac_marked_ratio pac_pr_delta_ms premature_p_search premature_p_guard_ms ' ...
            'usable_min_corr usable_artifact_share stroke_uv strokes_per_s stroke_counts_as mains_hz ' ...
            'mains_q p_corr_lag_ms compensatory_pause_tol'], ...
        'beat_clustering_correlation', ['x fs peaks pre_ms post_ms corr_threshold amp_ratio max_lag_ms ' ...
            'width_tol_ms width_frac tie_beats premature_ratio tie_min_beats exclude_incomplete edge_signal ' ...
            'return_incomplete'], ...
        'beat_select_similar', 'x positions start end min_corr max_rel_rms min_keep', ...
        'ecg_beat_points_template', 'x fs positions template center template_points lag_ms margin_ms min_corr', ...
        'ecg_delineate_12lead', 'ecg fs lead_names', ...
        'ecg_delineate_avg_beat', 'avg fs r_index rr_ms params sv_leads next_ms', ...
        'ecg_delineate_fusion_bayes', 'estimates reference calibration gate_ms gate_min_methods', ...
        'ecg_delineate_fusion_bayes_fit', 'errors methods per_entry trim_sd sd_floor_ms', ...
        'ecg_delineate_per_beat_median', 'avg fs r_index ecg positions rr_ms params sv_leads next_ms avg_delineation', ...
        'ecg_delineate_wavedet', 'data fs ecg_rpeaks_index params leads', ...
        'ecg_features_12lead', ['ecg fs lead_names delineation delineate_params global_intervals detections ' ...
            'run_detectors atrial_peaks atrial_activity atrial_cycle_ms p_absent_in_af_flutter priors prior_pick ' ...
            'rr_regular_tol_ms pp_regular_tol_ms pr_constant_tol_ms pattern_max_period qrs_notch_min_dip_uv ' ...
            'qrs_notch_min_peaks jpoint_dynamic_change_uv pta_transient_change_uv p_configuration_amp_change_uv ' ...
            'p_configuration_dur_change_ms fuse_features reference feature_calibration gate_ms fused_method ' ...
            'wavedet return_info ptf_monophasic'], ...
        'ecg_frontal_axis', 'lead_i lead_avf augmented_gain', ...
        'ecg_morphology_p_12lead', ['delineation fs notch_params notch_interval_leads terminal_ms p_low_uv ' ...
            'p_low_leads'], ...
        'ecg_morphology_qrs_12lead', ['delineation fs qrs_window delta_params waves_params notch_params ' ...
            'jwave_params epsilon_params delta_onset beat_delta_min_leads broad_r_ms broad_s_ms ' ...
            'monophasic_neg_uv equiphasic_tol transition_tol terminal_ms tall_rs_uv tall_rs_min_leads ' ...
            'bizarre_reading bizarre_rs_interval_ms delta_confidence_step_pct plateau_is_slur beat_delta_pad_ms ' ...
            'bizarre_rs_definition'], ...
        'ecg_morphology_st_t_12lead', ['delineation fs qrs_window st_params t_params tall_t_uv ' ...
            'prominent_t_uv secondary_qrs_min_uv secondary_t_min_uv secondary_min_frac secondary_min_leads'], ...
        'ecg_prefilter_diagnostic', 'x fs hp_cutoff hp_order mains notch_q harmonics mains_detect_db', ...
        'ecg_wave_components_nsca', 'x r_peaks windows min_samples keep', ...
        'envelope_poly_peak', 'env a b order', ...
        'fusion_blue', 'values calibration gate gate_min_methods', ...
        'fusion_blue_fit', ['errors method_names trim_sd sd_floor min_records_per_entry quantity units reference ' ...
            'provenance'], ...
        'fusion_blue_load', 'calibration', ...
        'epsilon_wave_detect', 'x fs qrs_offset params st_end', ...
        'half_gaussian_bounds', 'x fs peak a b pol k params', ...
        'masked_lag_correlation', 'x fs lags mask band_hz tol_pct min_samples_ms nyquist_frac min_pairs', ...
        'model_curve', 'x n hg side poly', ...
        'p_wave_notches', 'x fs p_onset p_offset params', ...
        'pace_spike_classify', ['spikes r_peaks fs qrs_onsets v_lead_ms v_lead_r_ms max_lead_ms after_ms bv_ms ' ...
            'qrs_offsets in_qrs_chamber'], ...
        'pace_spike_detect', 'x fs amp_th min_channels median_ms merge_ms min_median_samples', ...
        'pace_spike_remove', 'x spikes fs half_width_ms extent', ...
        'pacing_analysis_12lead', ['ecg fs delineation lead_names amp_th_uv min_channels median_ms merge_ms ' ...
            'v_lead_ms v_lead_r_ms max_lead_ms after_ms bv_ms rv_min_paced_share rv_min_qrs_ms ' ...
            'rv_negative_leads rv_positive_leads min_unpaced_beats min_paced_share spike_in_qrs'], ...
        'peak_det_gap_search', ['x fs peaks gap_factor refractory_ms energy_frac band low_energy_frac ' ...
            'broad_frac min_peaks nyquist_frac half_s'], ...
        'peak_det_refine_multilead', 'x fs peaks search_ms refractory_ms', ...
        'peak_det_reject_low_energy', ['x fs peaks energy_frac broad_frac ref_percentile half_ms band ' ...
            'min_peaks nyquist_frac'], ...
        'precordial_transition', 'r_uV s_uV params', ...
        'qrs_delta_wave', 'x fs qrs_onset qrs_offset params', ...
        'qrs_wave_segments', 'x fs qrs_onset qrs_offset params', ...
        'qrst_cancel_template', ['x fs positions labels qrs_onsets qrs_offsets t_offsets next_p_onsets guard_ms ' ...
            't_margin_ms taper_ms mask_post_ms scale_range default_qrs_ms default_t_end_ms t_lag_ms'], ...
        'rhythm_analysis_12lead', ['delineation fs atrial beats pr_range_ms pr_tol_ms pp_tol_pct ' ...
            'rr_irregular_tol_ms dissociation_range_ms ratio_share sinus_p_positive_leads ' ...
            'sinus_arrhythmia_pp_pct sinus_arrhythmia_pp_ms sinus_arrhythmia_rule march_edge_ms march_rr_stat ' ...
            'tachy_bpm wide_qrs_ms flat_p_uv sync_tol_ms pause_pp_ratio no_p_share coupled_share coupled_pr_range_ms ' ...
            'rr_cluster_gap_ms chaotic_dominant_share chaotic_min_corr chaotic_min_beats tdp_min_beats ' ...
            'tdp_modulation psvt_rate_bpm psvt_abrupt_ratio bidirectional_axis_deg twa_uv twa_share ' ...
            'twa_min_beats capture_rr_ratio pp_skip_ratio v_run_min_beats blocked_pause_ratio ' ...
            'blocked_prev_ratio_min blocked_t_from_ms blocked_t_to_ms blocked_t_before_next_ms ' ...
            'blocked_residual_ratio blocked_residual_min_uv blocked_premature_pp_ratio blocked_conduct_ms ' ...
            'blocked_min_beats p_residual_window_ms min_p_events'], ...
        'rs_interval', 'waves qrs_onset fs rs_definition', ...
        'segment_line', 'x a b', ...
        'sqi_baseline_slope', 'x fs window_s median_ms', ...
        'sqi_beat_snr', 'x peaks fs pre_ms post_ms', ...
        'sqi_ecg_12lead', ['ecg fs delineation lead_names pacing stroke_uv strokes_per_s stroke_counts_as ' ...
            'artifact_marked_frac mains_hz mains_q wander_uv_per_s wander_marked_factor flat_window_ms ' ...
            'flat_range_uv absent_frac partial_min_s identical_tol_uv sqi_pre_ms sqi_post_ms sqi_clip_db ' ...
            'missing_leads_interfere marked_leads_interfere'], ...
        'sqi_flat_segments', 'x fs window_ms flat_range', ...
        'sqi_stroke_count', 'x fs min_stroke window_s', ...
        'st_level_model', 'x fs qrs_onset j t_onset p_offset at_ms model reference ref_ms', ...
        'st_segment_shape', 'x fs j_index params st_end t_peak level', ...
        't_wave_alternans_index', 'x fs qrs_onsets t_onsets t_offsets usable ref_ms min_beats', ...
        't_wave_morphology', 'x fs t_start t_peak t_offset params level u_peak', ...
        'tangent_baseline_bound', 'x fs peak a b pol side level line curve min_span', ...
        'terminal_qrs_notch_slur', 'x fs qrs_onset qrs_offset params', ...
        'vcg_construction', 'ecg lead_names lead_vectors plot_flag method matrix matrix_leads legacy', ...
        'vcg_magnitude', 'vcg plane', ...
        'vcg_max_vector', 'vcg start stop plane', ...
        'vcg_mean_spatial_velocity', 'vcg fs start stop norm', ...
        'vcg_mean_vector', 'vcg start stop', ...
        'vcg_plane_angle', 'v plane flip_second', ...
        'vcg_rotation_index', 'vcg start stop plane clockwise_positive area_tol', ...
        'vcg_spatial_velocity', 'vcg fs norm', ...
        'wave_notches', 'x fs start end sign level params', ...
        'wave_synchrony_index', 'x positions template center onset offset');
end
sig = strsplit(t.(func), ' ');
end

function a = adapter(func)
% The functions whose call or outputs need more than the generic convention:
%   rename: Python parameter -> MATLAB argument ({python, matlab; ...})
%   points: output locations (index-map grammar) of the RQ-943 point dicts, where a
%       key left out is a field left out and None is []
%   text_index: {output location, pattern}: a string output holding a 0-based index
%       (the pattern's token), which index_map.json cannot express
%   free_text: output locations (prefixes) of texts not compared (error messages,
%       which differ between the languages)
a = struct('rename', {cell(0, 2)}, 'points', {{}}, 'text_index', {cell(0, 2)}, 'free_text', {{}});
switch func
    case {'beat_select_similar', 'wave_notches'}
        a.rename = {'end', 'stop'};             % 'end' is a MATLAB keyword
    case 'ecg_delineate_avg_beat'
        a.points = {'global', 'leads/*'};
    case 'ecg_delineate_per_beat_median'
        a.points = {'global', 'leads/*', 'per_beat_points/average/global', 'per_beat_points/average/leads/*'};
    case 'ecg_delineate_12lead'
        a.points = {'named_points/global', 'named_points/own', 'named_points/multilead', 'named_points/extremes', ...
            'named_points/leads/*', 'named_points/beats/*', 'info/clusters/*/points', ...
            'info/per_beat_points/average/global', 'info/per_beat_points/average/leads/*'};
        a.free_text = {'info/fusion/failed/'};     % the error texts of a failed fusion component
    case 'ecg_beat_points_template'
        a.points = {'0/*'};
    case 'ecg_delineate_wavedet'
        a.text_index = {'multilead_mode', '^lead (\d+)$'};   % 'lead <row>' when SLR is not used
end
end

function tol = solver_tolerance(func, cname)
% [rtol, atol] of the cases whose output comes from an iterative solver, elementwise
% |actual - expected| <= atol + rtol*|expected| (as SOLVER_TOLERANCE of python/tests/
% unit/test_stored_references.py); [] for the default tolerance. The NLS fit of
% half_gaussian_bounds is scipy least_squares in Python and a bounded
% Levenberg-Marquardt in MATLAB: both converge to the same minimum only to the
% solvers' tolerances. The two settle the right-side width about 1.2e-6 apart
% (relative), so the MATLAB-vs-Python tolerance is wider than the Python test's.
t = {'half_gaussian_bounds', 'ecg_0006_II_t_nls_to_minimum', [1e-5, 1e-5]};
k = find(strcmp(t(:, 1), func) & strcmp(t(:, 2), cname), 1);
if isempty(k), tol = []; else, tol = t{k, 3}; end
end

% ------------------------------------------------------------------------------------------------- replay
function replay(tc, func)
p = ref_paths();
files = dir(fullfile(p.data, func, '*.mat'));
tc.assumeNotEmpty(files, [func ': no stored case']);
% an OSET entry point of a third-party tool (third_party/) that is not installed skips the test
target = regexp(fileread(which(func)), '(\w+\.\w+)\(varargin\{:\}\)', 'tokens', 'once');
tc.assumeTrue(isempty(target) || ~isempty(which(target{1})), [func ': ' char(target) ' is not on the path']);
map = index_map(func);
ad = adapter(func);
n_with_call = 0;
for k = 1 : numel(files)
    [~, cname] = fileparts(files(k).name);
    id = sprintf('%s/%s', func, cname);
    ad.solver_tol = solver_tolerance(func, cname);
    m = load(fullfile(files(k).folder, files(k).name));
    if ~isfield(m, 'args')
        continue                                 % written before the calls were stored
    end
    n_with_call = n_with_call + 1;
    try
        args = to_node(json_parse(m.args), m);
        kwargs = to_node(json_parse(m.kwargs), m);
        expected = to_node(json_parse(m.tree), m);
        [args, kwargs] = index_args(args, kwargs, map);
        for i = 1 : size(map.outputs, 1)
            expected = apply_index(expected, split_path(map.outputs{i, 1}), map.outputs{i, 2});
        end
        for i = 1 : size(ad.text_index, 1)
            expected = apply_index(expected, split_path(ad.text_index{i, 1}), ad.text_index(i, 2));
        end
        call = build_call(func, args, kwargs, ad);
    catch err
        tc.verifyFail(sprintf('%s: decoding failed: %s', id, err.message));
        continue
    end
    n_out = nargout(func);
    multi = strcmp(expected.t, 'list') && n_out > 1 && numel(expected.items) > 1;
    if multi
        n_req = min(n_out, numel(expected.items));
    else
        n_req = 1;
    end
    out = cell(1, n_req);
    try
        [out{:}] = feval(func, call{:});
    catch err
        % an optional tool that is not installed (e.g. third_party/wavedet off the path) skips the test
        tc.assumeFalse(strcmp(err.identifier, 'OSET:missingDependency'), sprintf('%s: %s', id, err.message));
        tc.verifyFail(sprintf('%s: the port raised %s: %s', id, err.identifier, err.message));
        continue
    end
    out = port_layout(func, out);
    msgs = {};
    if multi
        if n_req < numel(expected.items)
            msgs{end + 1} = sprintf('%d outputs expected, the port has %d', numel(expected.items), n_out); %#ok<AGROW>
        end
        for i = 1 : n_req
            msgs = compare(out{i}, expected.items{i}, sprintf('out%d', i), path_join('', i - 1), ad, msgs);
        end
    else
        msgs = compare(out{1}, expected, 'out', '', ad, msgs);
    end
    if ~isempty(msgs)
        shown = msgs(1 : min(8, numel(msgs)));
        more = '';
        if numel(msgs) > numel(shown)
            more = sprintf('\n    ... %d more', numel(msgs) - numel(shown));
        end
        tc.verifyFail(sprintf('%s:\n    %s%s', id, strjoin(shown, sprintf('\n    ')), more));
    end
end
tc.assumeGreaterThan(n_with_call, 0, [func ': no stored case holds its call']);
end

function out = port_layout(func, out)
% The outputs of the ports whose MATLAB layout differs from the Python dict on purpose, in the Python layout:
% ecg_delineate_12lead info.clusters is a struct array indexed by the 1-based cluster label (Python: a dict keyed
% by the 0-based label), info.per_beat_failed.reasons a struct array of text and count (Python: {text: count})
if strcmp(func, 'ecg_delineate_12lead')
    o = out{1};
    s = struct();
    for k = 1 : numel(o.info.clusters)
        s.(sprintf('f%d', k - 1)) = o.info.clusters(k);
    end
    o.info.clusters = s;
    if isstruct(o.info.per_beat_failed)
        r = struct();
        for k = 1 : numel(o.info.per_beat_failed.reasons)
            q = o.info.per_beat_failed.reasons(k);
            r.(matlab.lang.makeValidName(q.text)) = q.count;
        end
        o.info.per_beat_failed.reasons = r;
    end
    out{1} = o;
end
end

function p = ref_paths()
root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));   % the repository root
p.data = fullfile(root, 'tests', 'reference', 'python_data');
p.samples = fullfile(root, 'datasets', 'sample-data');
end

function map = index_map(func)
% The index map of one function: args {location, kind}, outputs {location, kind}
persistent all_maps
if isempty(all_maps)
    p = ref_paths();
    all_maps = json_parse(fileread(fullfile(p.data, 'index_map.json')));
end
a = all_maps('args');
a = a(func);
kinds = a('kinds');
map.args = cell(0, 2);
locs = [cellfun(@loc_str, a('args'), 'UniformOutput', false), a('kwargs')];
for i = 1 : numel(locs)
    kind = 'sample';
    if isKey(kinds, locs{i}), kind = kinds(locs{i}); end
    map.args(end + 1, :) = {locs{i}, kind};
end
map.n_positional = numel(a('args'));
o = all_maps('outputs');
o = o(func);
map.outputs = [keys(o)', values(o)'];
end

function s = loc_str(v)
if ischar(v), s = v; else, s = sprintf('%d', v); end
end

% ------------------------------------------------------------------------------------------------- call
function [args, kwargs] = index_args(args, kwargs, map)
% +1 to the index arguments (first segment: a position in args for the first
% n_positional entries, a name in kwargs for the others)
for i = 1 : size(map.args, 1)
    segs = split_path(map.args{i, 1});
    if i <= map.n_positional
        args = apply_index(args, segs, map.args{i, 2});
    else
        kwargs = apply_index(kwargs, segs, map.args{i, 2});
    end
end
end

function call = build_call(func, args, kwargs, ad)
% The MATLAB argument list of a stored Python call
py = py_signature(func);
[pos, nv] = port_arguments(func);
names = {}; vals = {};
for i = 1 : numel(args.items)
    names{end + 1} = py{i}; %#ok<AGROW>
    vals{end + 1} = args.items{i}; %#ok<AGROW>
end
for i = 1 : numel(kwargs.keys)
    names{end + 1} = kwargs.keys{i}; %#ok<AGROW>
    vals{end + 1} = kwargs.vals{i}; %#ok<AGROW>
end
for i = 1 : size(ad.rename, 1)
    names(strcmp(names, ad.rename{i, 1})) = ad.rename(i, 2); %#ok<AGROW>
end
positional = cell(1, numel(pos));
given = false(1, numel(pos));
named = {};
for i = 1 : numel(names)
    j = find(strcmp(pos, names{i}), 1);
    if ~isempty(j)
        positional{j} = to_matlab(vals{i});
        given(j) = true;
    else
        if ~isempty(nv) && ~any(strcmp(nv, names{i}))
            error('python_reference:argument', '%s: Python argument ''%s'' has no MATLAB counterpart', ...
                func, names{i});
        end
        named(end + 1 : end + 2) = {names{i}, to_matlab(vals{i})};
    end
end
last = find(given, 1, 'last');
if ~isempty(named)
    last = numel(pos);                           % the name-value pairs follow every positional argument
end
if isempty(last), last = 0; end
call = [positional(1 : last), named];
end

function [pos, nv] = port_arguments(func)
% Positional argument names and name-value option names of a MATLAB port: from its
% arguments block (opts.<name> lines are the options), else from its function line
persistent cache
if isempty(cache), cache = containers.Map(); end
if isKey(cache, func)
    c = cache(func); pos = c{1}; nv = c{2}; return
end
txt = fileread(which(func));
% an OSET entry point of a third-party tool (third_party/) passes varargin to its package function: read that one
target = regexp(txt, '(\w+\.\w+)\(varargin\{:\}\)', 'tokens', 'once');
if ~isempty(target) && ~isempty(which(target{1}))
    txt = fileread(which(target{1}));
end
lines = strsplit(txt, newline);
head = regexp(lines{find(startsWith(strtrim(lines), 'function'), 1)}, '\((.*)\)', 'tokens', 'once');
sig = strtrim(strsplit(head{1}, ','));
pos = {}; nv = {};
k = find(~cellfun(@isempty, regexp(lines, '^\s*arguments\s*$', 'once')), 1);
if isempty(k)
    pos = sig(~ismember(sig, {'opts', 'varargin'}));
else
    for i = k + 1 : numel(lines)
        l = lines{i};
        if ~isempty(regexp(l, '^\s*end\>', 'once')), break; end
        t = regexp(l, '^\s*([A-Za-z]\w*)(\.(\w+))?', 'tokens', 'once');
        if isempty(t), continue; end
        if isempty(t{2}), pos{end + 1} = t{1}; else, nv{end + 1} = t{2}(2 : end); end %#ok<AGROW>
    end
end
cache(func) = {pos, nv};
end

% ------------------------------------------------------------------------------------------------- nodes
% A decoded value is a node: t = 'leaf' (v: the numeric array, kind: 'float', 'int'
% or 'bool', scalar), 'dict' (keys, vals: cells), 'list' (items: cell), 'str' (v),
% 'bool' (v) or 'null'.
function n = to_node(j, m)
if isa(j, 'containers.Map')
    if isKey(j, '$dict')
        pairs = j('$dict');
        n = struct('t', 'dict', 'keys', {cell(1, numel(pairs))}, 'vals', {cell(1, numel(pairs))});
        for i = 1 : numel(pairs)
            key = pairs{i}{1};
            if ~ischar(key), key = num2str(key); end
            n.keys{i} = key;
            n.vals{i} = to_node(pairs{i}{2}, m);
        end
    elseif isKey(j, '$list')
        items = j('$list');
        n = struct('t', 'list', 'items', {cellfun(@(x) to_node(x, m), items, 'UniformOutput', false)});
    elseif isKey(j, 'record')
        n = struct('t', 'leaf', 'v', record_slice(j), 'kind', 'float', 'scalar', false);
    else
        k = j('$');
        shape = double(m.(sprintf('shape%d', k)));
        kind = m.(sprintf('kind%d', k));
        v = m.(sprintf('v%d', k));
        if isempty(shape)
            v = v(1);
        elseif isscalar(shape)
            v = reshape(v, 1, shape);
        else
            v = reshape(v, shape);
        end
        if strcmp(kind, 'bool'), v = logical(v); else, v = double(v); end
        n = struct('t', 'leaf', 'v', v, 'kind', kind, 'scalar', isKey(j, 'scalar') && isequal(j('scalar'), true));
    end
elseif ischar(j)
    n = struct('t', 'str', 'v', j);
elseif islogical(j)
    n = struct('t', 'bool', 'v', j);
elseif isempty(j)
    n = struct('t', 'null');
else
    error('python_reference:format', 'unexpected JSON value in a skeleton');
end
end

function v = record_slice(j)
% A record reference: rows and columns start+1:stop of a sample record's variable, or a
% stretch of one row ([row, [start, stop]])
persistent records
if isempty(records), records = containers.Map(); end
files = struct('ecg_0006', 'ecg_0006.mat');   % as stored_reference.RECORDS
name = j('record'); field = j('field');
key = [name '/' field];
if ~isKey(records, key)
    p = ref_paths();
    r = load(fullfile(p.samples, files.(name)), field);
    records(key) = double(r.(field));
end
a = records(key);
s = j('slice');
if iscell(s{1})
    v = a(s{1}{1} + 1 : s{1}{2}, s{2}{1} + 1 : s{2}{2});
else
    v = a(s{1} + 1, s{2}{1} + 1 : s{2}{2});      % a stretch of one row: [row, [start, stop]]
end
end

function v = to_matlab(n)
% The MATLAB value of an input node
switch n.t
    case {'leaf', 'str', 'bool'}
        v = n.v;
    case 'null'
        v = [];
    case 'dict'
        v = struct();
        for i = 1 : numel(n.keys)
            v.(field_name(n.keys{i})) = to_matlab(n.vals{i});
        end
    case 'list'
        c = cellfun(@to_matlab, n.items, 'UniformOutput', false);
        if isempty(c)
            v = [];
        elseif all(cellfun(@(x) (isnumeric(x) || islogical(x)) && isscalar(x), c))
            v = [c{:}];
        elseif all(cellfun(@(x) (isnumeric(x) || islogical(x)) && isrow(x), c)) && ...
                all(cellfun(@numel, c) == numel(c{1}))
            v = vertcat(c{:});
        elseif all(cellfun(@ischar, c))
            v = c;
        elseif all(cellfun(@(x) isstruct(x) && isscalar(x), c)) && same_fields(c)
            v = [c{:}];
        else
            v = c;
        end
end
end

function ok = same_fields(c)
f = fieldnames(c{1});
ok = all(cellfun(@(x) isequal(fieldnames(x), f), c));
end

function f = field_name(key)
% MATLAB field of a Python dict key
if strcmp(key, 'global')
    f = 'global_points';
elseif ~isempty(regexp(key, '^-?[\d.]+$', 'once'))
    f = ['f' strrep(strrep(key, '.', '_'), '-', 'm')];
elseif ~isempty(regexp(key, '^[A-Za-z]\w*$', 'once'))
    f = key;                                     % a keyword such as 'end' is a valid field name
else
    f = matlab.lang.makeValidName(key);          % e.g. the fusion's method 'third:C_std8' -> third_C_std8
end
end

% ------------------------------------------------------------------------------------------------- index map
function segs = split_path(s)
if isempty(s), segs = {}; else, segs = strsplit(s, '/'); end
end

function n = apply_index(n, segs, kind)
% 0-based -> 1-based at a location (segments: dict key, list position or '*')
if isempty(segs)
    n = shift(n, kind);
    return
end
s = segs{1}; rest = segs(2 : end);
switch n.t
    case 'dict'
        for i = 1 : numel(n.keys)
            if strcmp(s, '*') || strcmp(n.keys{i}, s)
                n.vals{i} = apply_index(n.vals{i}, rest, kind);
            end
        end
    case 'list'
        if strcmp(s, '*')
            for i = 1 : numel(n.items)
                n.items{i} = apply_index(n.items{i}, rest, kind);
            end
        else
            i = str2double(s) + 1;
            if i <= numel(n.items)
                n.items{i} = apply_index(n.items{i}, rest, kind);
            end
        end
    case 'leaf'
        if isempty(rest) && strcmp(s, '*')
            n = shift(n, kind);
        elseif isempty(rest)
            i = str2double(s) + 1;
            t = struct('t', 'leaf', 'v', n.v(i), 'kind', n.kind, 'scalar', true);
            t = shift(t, kind);
            n.v(i) = t.v;
        end
end
end

function n = shift(n, kind)
% Every numeric leaf at a location; 'line' is the (slope, value at sample 0) pair; a
% kind {pattern} is the index token of a string (adapter text_index)
switch n.t
    case 'str'
        if iscell(kind)
            r = regexp(n.v, kind{1}, 'tokenExtents', 'once');
            if iscell(r), r = r{1}; end
            if ~isempty(r)
                r = r(1, :);
                n.v = [n.v(1 : r(1) - 1), sprintf('%d', str2double(n.v(r(1) : r(2))) + 1), n.v(r(2) + 1 : end)];
            end
        end
    case 'leaf'
        if strcmp(kind, 'line')
            n.v(2) = n.v(2) - n.v(1);
        else
            v = n.v + 1;
            if strcmp(kind, 'position'), v(n.v == -1) = NaN; end
            n.v = v;
        end
    case 'list'
        if strcmp(kind, 'line')
            n.items{2}.v = n.items{2}.v - n.items{1}.v;
        else
            n.items = cellfun(@(x) shift(x, kind), n.items, 'UniformOutput', false);
        end
    case 'dict'
        n.vals = cellfun(@(x) shift(x, kind), n.vals, 'UniformOutput', false);
end
end

% ------------------------------------------------------------------------------------------------- compare
function msgs = compare(a, e, where, loc, ad, msgs)
% Append to msgs every difference of MATLAB value a from node e; loc is e's
% location in the index-map grammar (for the point dicts)
switch e.t
    case 'dict'
        if ~(isstruct(a) && isscalar(a))
            msgs{end + 1} = sprintf('%s: struct expected, got %s', where, describe(a));
            return
        end
        fe = cellfun(@field_name, e.keys, 'UniformOutput', false);
        fa = fieldnames(a)';
        missing = setdiff(fe, fa); extra = setdiff(fa, fe);
        if ~isempty(missing) || ~isempty(extra)
            msgs{end + 1} = sprintf('%s: fields missing {%s}, unexpected {%s}', where, strjoin(missing, ', '), ...
                strjoin(extra, ', '));
        end
        points = is_points(loc, ad);
        for i = 1 : numel(fe)
            if ~isfield(a, fe{i}), continue; end
            w = [where '.' fe{i}];
            if points && strcmp(e.vals{i}.t, 'null')
                if ~(isnumeric(a.(fe{i})) && isempty(a.(fe{i})))
                    msgs{end + 1} = sprintf('%s: [] expected (point dict None), got %s', w, ...
                        describe(a.(fe{i}))); %#ok<AGROW>
                end
            else
                msgs = compare(a.(fe{i}), e.vals{i}, w, path_join(loc, e.keys{i}), ad, msgs);
            end
        end
    case 'list'
        ne = numel(e.items);
        if ne == 0
            if ~isempty(a)
                msgs{end + 1} = sprintf('%s: empty expected, got %s', where, describe(a));
            end
            return
        end
        if isnumeric(a) || islogical(a) || isstring(a)
            rows = ~isvector(a) && size(a, 1) == ne;
            if ~(rows || numel(a) == ne)
                msgs{end + 1} = sprintf('%s: %d elements expected, got %s', where, ne, describe(a));
                return
            end
        elseif iscell(a) || isstruct(a)
            if numel(a) ~= ne
                msgs{end + 1} = sprintf('%s: %d elements expected, got %s', where, ne, describe(a));
                return
            end
        else
            msgs{end + 1} = sprintf('%s: a list of %d expected, got %s', where, ne, describe(a));
            return
        end
        for i = 1 : ne
            w = sprintf('%s(%d)', where, i);
            if iscell(a)
                ai = a{i}; w = sprintf('%s{%d}', where, i);
            elseif (isnumeric(a) || islogical(a)) && ~isvector(a)
                ai = a(i, :); w = sprintf('%s(%d, :)', where, i);
            else
                ai = a(i);
            end
            msgs = compare(ai, e.items{i}, w, path_join(loc, i - 1), ad, msgs);
        end
    case 'leaf'
        msgs = compare_leaf(a, e, where, msgs, ad);
    case 'str'
        if any(startsWith(loc, ad.free_text)) && ischar(a)
            return
        end
        if ~((ischar(a) && isequal(a, e.v)) || (isstring(a) && isscalar(a) && a == e.v))
            msgs{end + 1} = sprintf('%s: ''%s'' expected, got %s', where, e.v, describe(a));
        end
    case 'bool'
        if ~((islogical(a) || isnumeric(a)) && isscalar(a) && logical(a) == e.v)
            msgs{end + 1} = sprintf('%s: %s expected, got %s', where, mat2str(e.v), describe(a));
        end
    case 'null'
        % None: NaN for a number or an index, [] for a label (the stored skeleton does not say which)
        if ~(isempty(a) || ((isnumeric(a)) && isscalar(a) && isnan(a)))
            msgs{end + 1} = sprintf('%s: None ([] or NaN) expected, got %s', where, describe(a));
        end
end
end

function msgs = compare_leaf(a, e, where, msgs, ad)
if ~(isnumeric(a) || islogical(a))
    msgs{end + 1} = sprintf('%s: numeric %s expected, got %s', where, mat2str(size(e.v)), describe(a));
    return
end
ev = e.v;
if isempty(ev) && isempty(a)
    return
end
if isvector(ev) && isvector(a) && ~isscalar(ev) || isscalar(ev)
    same = numel(a) == numel(ev);
    if same, a = reshape(a, size(ev)); end
else
    same = isequal(size(a), size(ev));
end
if ~same
    msgs{end + 1} = sprintf('%s: size %s expected, got %s', where, mat2str(size(ev)), mat2str(size(a)));
    return
end
a = double(a); ev = double(ev);
if strcmp(e.kind, 'float') && ~isempty(ad.solver_tol)
    bad = ~(abs(a - ev) <= ad.solver_tol(2) + ad.solver_tol(1) * abs(ev) | (isnan(a) & isnan(ev)) | (a == ev));
elseif strcmp(e.kind, 'float')
    % relative to the array's scale (as oset_ref.compare): a sample near zero of a
    % large signal carries the rounding of the large ones
    fin = isfinite(ev);
    scale = max([reshape(abs(ev(fin)), [], 1); 0]);
    bad = ~(abs(a - ev) <= 1e-9 * scale + 1e-12 | (isnan(a) & isnan(ev)) | (a == ev));
else
    bad = ~(a == ev | (isnan(a) & isnan(ev)));
end
if any(bad(:))
    i = find(bad, 1);
    if isscalar(ev)
        msgs{end + 1} = sprintf('%s: %s expected, got %s (%s)', where, num2str(ev, 17), num2str(a, 17), e.kind);
    else
        msgs{end + 1} = sprintf('%s: %d of %d elements differ (%s); first at %d: %s expected, got %s', where, ...
            nnz(bad), numel(bad), e.kind, i, num2str(ev(i), 17), num2str(a(i), 17));
    end
end
end

function ok = is_points(loc, ad)
ok = false;
for i = 1 : numel(ad.points)
    pat = ['^' strrep(regexptranslate('escape', ad.points{i}), '\*', '[^/]+') '$'];
    if ~isempty(regexp(loc, pat, 'once'))
        ok = true; return
    end
end
end

function s = path_join(loc, seg)
if ~ischar(seg), seg = sprintf('%d', seg); end
if isempty(loc), s = seg; else, s = [loc '/' seg]; end
end

function s = describe(a)
if ischar(a)
    s = ['''' a ''''];
elseif (isnumeric(a) || islogical(a)) && isscalar(a)
    s = sprintf('%s %s', class(a), num2str(a, 17));
else
    s = sprintf('%s %s', class(a), mat2str(size(a)));
end
end

% ------------------------------------------------------------------------------------------------- JSON
function v = json_parse(str)
% Minimal JSON reader: object -> containers.Map (keys in any order), array -> 1 x n
% cell, string -> char, number -> double, true/false -> logical, null -> []
tok = regexp(str, '"(?:[^"\\]|\\.)*"|-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?|-?Infinity|NaN|true|false|null|[{}\[\]:,]', ...
    'match');
[v, k] = json_value(tok, 1);
assert(k > numel(tok), 'python_reference:json', 'trailing JSON text');
end

function [v, k] = json_value(tok, k)
t = tok{k};
switch t(1)
    case '{'
        v = containers.Map();
        k = k + 1;
        if tok{k}(1) == '}', k = k + 1; return; end
        while true
            key = json_string(tok{k});
            [val, k] = json_value(tok, k + 2);
            v(key) = val;
            if tok{k}(1) == '}', k = k + 1; return; end
            k = k + 1;                           % ','
        end
    case '['
        v = {};
        k = k + 1;
        if tok{k}(1) == ']', k = k + 1; return; end
        while true
            [v{end + 1}, k] = json_value(tok, k); %#ok<AGROW>
            if tok{k}(1) == ']', k = k + 1; return; end
            k = k + 1;
        end
    case '"'
        v = json_string(t); k = k + 1;
    case 't'
        v = true; k = k + 1;
    case 'f'
        v = false; k = k + 1;
    case 'n'
        v = []; k = k + 1;
    otherwise
        v = str2double(strrep(t, 'Infinity', 'Inf')); k = k + 1;
end
end

function s = json_string(t)
s = t(2 : end - 1);
if any(s == '\')
    s = regexprep(s, '\\u([0-9a-fA-F]{4})', '${char(hex2dec($1))}');
    s = strrep(strrep(strrep(strrep(s, '\"', '"'), '\/', '/'), '\n', newline), '\t', sprintf('\t'));
    s = strrep(s, '\\', '\');
end
end
