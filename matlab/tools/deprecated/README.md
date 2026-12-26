# Deprecated MATLAB functions

Functions of earlier OSET versions that were renamed or replaced. They are kept so that existing code keeps working: each one prints a deprecation warning and calls its replacement (or, when there is no replacement, explains why). Please use the new name in new code; `help <old name>` shows the replacement.

The list is maintained in [deprecations.csv](../../../deprecations.csv); `devtools/sync_deprecations.py` installs a wrapper for every renamed function. These are the names of OSET v4 and earlier, kept for compatibility. OSET v5 is the first official Python release (the earlier oset 0.1 package was an unannounced preview), so the Python package ships the new names only, with one exception: `oset.ecg.heart_rate_fragmentation0` (also in `oset.ecg.features`), the earlier heart rate fragmentation implementation, kept with a `DeprecationWarning` so that earlier results can be reproduced (use `hrf`). Python has no other deprecated names, aliases or former import paths.

`ECGBeatFitter.fig` is the GUIDE figure of the legacy `ECGBeatFitter` interface, kept for reference: the deprecated name `ECGBeatFitter` now calls `ecg_beat_fitter_gmm_gui`, which builds its window in code and does not use this file.

| Deprecated name | Use instead | Notes |
|---|---|---|
| `adaptive_filter` | `adaptive_filter_lms` | renamed 2026 (purpose-based names) |
| `adaptive_filter_multi_lag` | `adaptive_filter_lms_multi_lag` | renamed 2026 (purpose-based names) |
| `AdaptiveFilter` | `adaptive_filter_lms` |  |
| `AdaptiveFilterMultipleDelay` | `adaptive_filter_lms_multi_lag` |  |
| `arma_kalman_filter` | `arma_filter_kalman` | renamed 2026 (purpose-based names) |
| `band_lim_sig_sat_recov` | - | renamed 2026 (purpose-based names) to saturation_recovery, then moved to under-development |
| `BaseLine1` | `baseline_sliding_window` |  |
| `BaseLine2` | `baseline_sliding_window_twice` |  |
| `BaselineEstimator` | `baseline_filter` |  |
| `bdf2mat_main` | `emg_trials_from_bdf` | renamed 2026 (purpose-based names) |
| `BPFilter` | `bp_filter_dft` |  |
| `BPFilter2` | `bp_filter_dft_varlen` |  |
| `BPFilter3` | `bp_filter_dft_windowed` |  |
| `BPFilter4` | `bp_filter_complex_ma_alt` |  |
| `BPFilter5` | `bp_filter_complex_ma` |  |
| `BPFilter6` | `bp_filter_complex_equiripple` |  |
| `BPFilterComplex` | `bp_filter_complex_ma_fixed_tap` |  |
| `calculate_ecg_angle` | `ecg_angles` | renamed 2026 (purpose-based names) |
| `CalculateTimeLags` | `calculate_time_lags` |  |
| `CartesianSphericalTransform` | `cartesian_spherical_transform` |  |
| `ChannelIndex0` | `sqi_level_crossing` |  |
| `ChannelIndex1` | `sqi_fetal_band_energy` |  |
| `ChannelIndex10` | `sqi_matched_filter_rr_regularity` |  |
| `ChannelIndex11` | `sqi_periodic_noise_detector` |  |
| `ChannelIndex12` | `sqi_multi_matched_filter` |  |
| `ChannelIndex13` | `sqi_pseudo_periodicity` |  |
| `ChannelIndex14` | `sqi_beat_shape_variability` |  |
| `ChannelIndex15` | `sqi_envelope_periodicity` |  |
| `ChannelIndex2` | `sqi_power_fluctuation` |  |
| `ChannelIndex3` | `sqi_power_deviation` |  |
| `ChannelIndex4` | `sqi_negentropy` |  |
| `ChannelIndex5` | `sqi_zero_crossing` |  |
| `ChannelIndex6` | `sqi_hr_deviation` | merged into ChannelIndex8 (sqi_hr_deviation); the legacy index was never computed (returned zeros) |
| `ChannelIndex7` | `sqi_power_level_crossing` |  |
| `ChannelIndex8` | `sqi_hr_deviation` |  |
| `ChannelIndex9` | `sqi_beat_shape_variability` |  |
| `ColoredNoise` | `colored_noise_gen` |  |
| `ColumnSubspaceAngle` | `column_subspace_angle` |  |
| `conditional_median_filter` | `outlier_filter_median` | renamed 2026 (purpose-based names) |
| `Cost_gamma` | - | deprecated without replacement (cost computed inside optimal_smoothness_factor); kept in matlab/tools/deprecated |
| `Cost_lambda` | - | deprecated without replacement (cost computed inside optimal_smoothness_factor); kept in matlab/tools/deprecated |
| `DataScalingQuantization` | `data_scaling_quantization` | WFDB read/write tests helper (matlab/tests/wfdb-read-write), included in the toolbox in 2026 |
| `DipoleGenerator` | `vcg_gen_state_space` |  |
| `DipoleGenerator2` | `vcg_gen_direct_sum` |  |
| `DipoleGenerator3` | `vcg_gen_var_hr` | with additional input parameter method = 'LOOP'. |
| `DipoleGenerator4` | `vcg_gen_var_hr` | with additional input parameter method = 'MATRIX'. |
| `DipoleGeneratorAbnormal` | `vcg_gen_abnormal` |  |
| `DipoleGeneratorStochastic` | `vcg_gen_stochastic` |  |
| `drift_reject` | `baseline_sliding_window_twice` | sig = x - baseline_sliding_window_twice(x, L1, L2, approach) |
| `EASI` | `easi` |  |
| `easi_source_separation` | `easi` | renamed 2026 (short name; same arguments and outputs) |
| `ECGBeatFitter` | `ecg_beat_fitter_gmm_gui` |  |
| `ECGBeatFitterAuto` | `ecg_beat_fitter_gmm_auto` |  |
| `ECGBeatFitterAuto0` | `ecg_beat_fitter_gmm_auto_segments` |  |
| `ECGBeatVariance` | `avg_beat_calculator` |  |
| `ECGBeatVariance2` | `avg_beat_calculator` |  |
| `ECGChannelRanking` | `sqi_rank_channels` | the wrapper calls sqi_rank_channels with the legacy indexes and weights without ChannelIndex6 (divisor 5.5); outputs: score and ranking |
| `ECGModel` | `ecg_gen_from_phase` |  |
| `ECGModelError` | `ecg_gen_from_phase` |  |
| `ECGModelTimeBased` | `gaussian_mixture_model` |  |
| `ECGOptimizeModel` | `ecg_beat_fitter_gmm_optimize` |  |
| `ECGPhaseDomainMAPFilter` | `ecg_den_phase_domain_gp` |  |
| `ECGPhaseToMatrix` | `ecg_phase_to_matrix` |  |
| `ECGSmoothingPriors` | `ecg_den_seg_wise_smoother` |  |
| `ECGSmoothnessPriorsDenoiserBW` | `ecg_den_seg_wise_smoother_adaptive` |  |
| `ECGSmoothnessPriorsDenoiserBWFiltFilt` | `ecg_den_seg_wise_smoother_filtfilt` |  |
| `ECGSmoothnessPriorsDenoiserKF` | `ecg_den_smoothness_priors_kf` |  |
| `ECGSmoothnessPriorsDenoiserLTI` | `ecg_den_lti_smoother` | NOTE: ecg_den_lti_smoother accepts inputs in a different order. |
| `ECGTimeDomainMAPFilter` | `ecg_den_time_domain_gp` |  |
| `ecgWavesSoI_cRR` | `ecg_waves_soi_crr` |  |
| `ecgWavesSoI_k` | `ecg_waves_soi_k` |  |
| `ecgWavesSoI_RR` | `ecg_waves_soi_rr` |  |
| `ecgWavesSoI_RRT` | `ecg_waves_soi_rrt` |  |
| `EKSmoother` | `ecg_den_ekf_smoother` |  |
| `em_interval_calc` | `hr_smoother_conditional_z_score` | renamed 2026 (purpose-based names) |
| `EOGRemoval` | `eog_canceller_nsca` |  |
| `EstimateDimension` | `dimension_estimation` |  |
| `EventCanceller` | `event_canceller` |  |
| `events_snr` | `event_snr` | renamed 2026 (purpose-based names) |
| `EventStacker` | `event_stacker` |  |
| `fiducial_det_lsim` | `ecg_delineate_lsim` | argument order (data, ecg_rpeaks_index, fs, ...) becomes (data, fs, ecg_rpeaks_index, ...) |
| `fiducial_det_lsim_v1` | `ecg_delineate_lsim` | argument order (data, ecg_rpeaks_index, fs, ...) becomes (data, fs, ecg_rpeaks_index, ...); previous implementation: OSET v4 (branch v4-archived) |
| `fiducial_det_lsim_v2` | `ecg_delineate_lsim` | argument order (data, ecg_rpeaks_index, fs, ...) becomes (data, fs, ecg_rpeaks_index, ...); previous implementation: OSET v4 (branch v4-archived) |
| `FIND_in_phase_samples` | `find_in_phase_samples` |  |
| `GausFit` | `gaus_fit` |  |
| `GausGrad` | `gaus_grad` |  |
| `GausVal` | `gaus_val` |  |
| `heart_rate_fragmentation0` | `hrf` | earlier OSET implementation (formerly heart_rate_fragmentation; S. Karimi, S. S. Mousavi, R. Sameni), kept so that earlier results can be reproduced; does not follow the published algorithm |
| `HRCalculation1` | `hr_calculation` | Check the options in hr_calculation |
| `HRCalculation2` | `hr_calculation` | Check the options in hr_calculation |
| `HRCalculation3` | `hr_calculation` | Check the options in hr_calculation |
| `HRCalculation4` | `hr_calculation` | Check the options in hr_calculation |
| `HRCalculationFromPeaks` | `hr_from_peaks` |  |
| `HRSmoother` | `hr_smoother` |  |
| `HRSmoother2` | `hr_smoother_conditional` |  |
| `HTMLGenerator` | `html_generator` | class; methods AddTableHTML/AddTableRowHTML are add_table/add_table_row |
| `IFMCorrelator` | `ifm_correlator` |  |
| `InstCorr` | `instantaneous_correlation` |  |
| `InstParams` | `instantaneous_signal_params` |  |
| `intermediate_peak_det` | `peak_det_intermed` | renamed 2026 (purpose-based names) |
| `IntermediatePeakDetection` | `peak_det_intermed` |  |
| `jadeR` | `jade_r` | third-party JADE by J.-F. Cardoso (third_party/jade); included in OSET in 2026 |
| `KalmanARFilter` | `arma_filter_kalman` |  |
| `KalmanSmoother` | `tf_filter_kalman` |  |
| `KalmanSmoothingPriorsFilter` | `smoothness_prior_filter_kalman` |  |
| `KFNotch` | `notch_filter_kalman` | the AR-model copy of the EEG toolbox folder is notch_filter_kalman_ar |
| `KFNotch2` | `notch_filter_kalman_adaptive` |  |
| `KLPFilter` | `lp_filter_kalman` |  |
| `LaplacianEigenmap` | `laplacian_eigenmap` |  |
| `LinearWarp` | `linear_warp` |  |
| `LocalPeakDetection` | `peak_det_top_local_maxima` |  |
| `LPFilter` | `lp_filter_zero_phase` |  |
| `MatToBinaryFileConverter` | `write_binary_signal` |  |
| `mean_median_ecg_amp` | `ecg_fiducials_avg_amp` | renamed 2026 (purpose-based names) |
| `MeanECGExtraction` | `avg_beat_calculator_phase_domain` |  |
| `MFPeakDetector` | `peak_det_matched_filter_segment` |  |
| `MFPeakDetector2` | `peak_det_matched_filter_pwr_env` | causal mode; the plot flag (9th input) is handled by the wrapper |
| `MultichannelNotchFilter` | `notch_filter_sca` |  |
| `MultiLeadECGPlotter` | `ecg_strip_viewer_multichannel` |  |
| `MultiLeadECGPlotterStandardSize` | `ecg_strip_viewer_standard_grid` |  |
| `NoiseGenerator` | `biosignal_noise_gen` |  |
| `NoiseGeneratorSimple` | `biosignal_noise_gen` |  |
| `NSCA` | `nsca` | calls nsca with legacy = true (2026: the implementation before 2026, eig without regularization of the second covariance matrix) |
| `OptimalSmoothnessFactor` | `optimal_smoothness_factor` |  |
| `PeakDetection` | `peak_det_local_search` |  |
| `PeakDetection2` | `peak_det_modified_pan_tompkins` | Argument order changed (ksigma before flag); the wrapper inserts ksigma = [] (default 12) |
| `PeakDetection20` | `peak_det_amp_threshold` |  |
| `PeakDetection3` | `peak_det_matched_filter` |  |
| `PeakDetection4` | `peak_det_matched_filter_robust` |  |
| `PeakDetection5` | `peak_det_simple` |  |
| `PeakDetection6` | `peak_det_amp_threshold` |  |
| `PeakDetectionAdaptiveHR` | `peak_det_adaptive_hr` |  |
| `PeakDetectionProbabilistic` | `peak_det_likelihood` |  |
| `PeriodicDeflDecompositionKF` | `deflation_pica_den_kf` |  |
| `PeriodicDeflDecompositionWDEN` | `deflation_pica_den_wden` |  |
| `Phase_Ex_TFP` | `phase_est_tfp` |  |
| `Phase_Ex_Trad` | `phase_est_trad` |  |
| `Phase_Ex_ZPPP` | `phase_est_zppp` |  |
| `Phase_Features` | `phase_features` |  |
| `Phase_Features_MultiCh` | `phase_features_multi_ch` |  |
| `Phase_Features_SingleCh` | `phase_features_single_ch` |  |
| `PhaseCalculation` | `phase_calculator` |  |
| `PhaseCalculation2` | - | deprecated without replacement (incomplete; see phase_calculator); kept in matlab/tools/deprecated |
| `PhaseDomainECGFeatures` | `ecg_features_phase_domain` |  |
| `PhaseShifting` | `phase_shifter` |  |
| `PiCA` | `pica` | calls pica with legacy = true (2026: the implementation before 2026; in mode 2 eig without regularization, and matrices summed, not averaged, over the reference samples) |
| `PiCAMatrixes` | `pica_matrices_double_peaks` | calls pica_matrices_double_peaks with legacy = true (2026: the matrices are the sums over the reference samples, as before 2026; the new function returns their averages) |
| `PiCAMatrixes1` | `pica_matrices` | calls pica_matrices with legacy = true (2026: the matrices are the sums over the reference samples, as before 2026; the new function returns their averages) |
| `PlotECG` | `plot_multichannel_data` |  |
| `PLV_PhaseSeq` | `plv_phase_seq` | EMG toolbox (E. Seraj, K. Mahalingam), included in OSET in 2026 |
| `PLV_RawSig` | `plv_raw_sig` |  |
| `PolarDecomposition` | `polar_decomposition` |  |
| `PolyFit` | `polynomial_fit` |  |
| `PWCoherence` | `pw_coherence` | EMG toolbox (E. Seraj, K. Mahalingam), included in OSET in 2026 |
| `PWPLV` | `pw_plv` | EMG toolbox (E. Seraj, K. Mahalingam), included in OSET in 2026 |
| `QT_analysis_GaussianFit` | `qt_analysis_gaussian_fit` | ECG is now channels x samples (the wrapper transposes); second output is now the Bayesian QT interval |
| `qtIntGausFit_v1` | `qt_int_gaus_fit` | the wrapper calls qt_int_gaus_fit with soi_method 'fixed' (qt_int_gaus_fit(ecg, fs, 'fixed', ...)), the other inputs unchanged |
| `qtIntGausFit_v2` | `qt_int_gaus_fit` | the wrapper calls qt_int_gaus_fit with soi_method 'rr' (qt_int_gaus_fit(ecg, fs, 'rr', ...)), the other inputs unchanged |
| `qtIntGausFit_v3` | `qt_int_gaus_fit` | the wrapper calls qt_int_gaus_fit with soi_method 'knots' (qt_int_gaus_fit(ecg, fs, 'knots', ...)), the other inputs unchanged |
| `qtParamsGausFit` | `qt_params_gaus_fit` | ECG is now channels x samples (the wrapper transposes) |
| `qtParamsGausFit_cl` | `qt_params_gaus_fit_cl` | ECG is now channels x samples (the wrapper transposes) |
| `RandomMatrices` | `random_mat_max_col_space_ang` |  |
| `read_samp` | - | replaced by WFDB-x (wfdbx.read_record; https://wfdb-x.org): the wrapper warns and reads with WFDB-x (needs the MATLAB package wfdbx, an optional package installed separately), which also reads the gain fields (e.g. 100/m2) and the headers without a number of samples that the former OSET reader misread |
| `ReadBinaryFile` | `read_binary_signal` |  |
| `RelativeSpectralPower` | `relative_spectral_power` |  |
| `RemoveChannels` | - | deprecated without replacement; kept in matlab/tools/deprecated |
| `rls` | `adaptive_filter_rls` | renamed 2026 (purpose-based names) |
| `Rotate3D` | `rotation_matrix_3d` |  |
| `RWAverage` | `robust_weighted_average` |  |
| `SCA` | `sca_dft` |  |
| `SCA2` | `sca_ma` |  |
| `sca_notch_filter` | `notch_filter_sca` | renamed 2026 (moved to generic/filters; same arguments and outputs) |
| `SCA_NSCA` | `sca_nsca` |  |
| `sca_nsca_component_analysis` | `sca_nsca` | renamed 2026 (short name; same arguments and outputs) |
| `SCAmodified` | `sca_bp` |  |
| `SingleChannelECGGenerator` | `ecg_gen_gmm` |  |
| `SingleChannelECGGeneratorStochastic` | `ecg_gen_stochastic` |  |
| `SMFPeakDetector` | `peak_det_matched_filter_pwr_env` |  |
| `SpatioTemporalInnovationsFilterDesigner` | `spatio_temp_innovs_flt_designer` |  |
| `SQI1` | `sqi_rank_pseudo_periodicity` |  |
| `SQI2` | `sqi_rank_rpeak_amplitude` |  |
| `SQI3` | `sqi_rank_non_gaussianity` |  |
| `SQI4` | `sqi_rank_spectral_energy` |  |
| `SQI5` | `sqi_rank_power_variability` |  |
| `SQI6` | `sqi_rank_periodicity` |  |
| `SubspaceAngles` | `subspace_principal_angles` |  |
| `SynchPhaseTimes` | `synchronous_phase_samples` |  |
| `SynchPhaseTimes2` | `synchronous_phase_samples` |  |
| `Synth_EEG` | `eeg_gen_ar` |  |
| `tanh_saturation` | `saturation_tanh` | renamed 2026 (purpose-based names) |
| `TanhSaturation` | `saturation_tanh` |  |
| `TCPLV` | `tc_plv` | EMG toolbox (E. Seraj, K. Mahalingam), included in OSET in 2026 |
| `testAbnormalECGGenerator2` | - | deprecated demo; replaced by the example example_ecg_gen_twa2; kept in matlab/tools/deprecated |
| `tikhonov_regularization` | `smoothness_prior_filter_tikhonov` | renamed 2026 (purpose-based names) |
| `TikhonovRegularization` | `smoothness_prior_filter_tikhonov` |  |
| `time_variant_ar_kalman` | `tvar_identify_kalman` | renamed 2026 (purpose-based names) |
| `TimeDomainECGFeatures` | `ecg_features_time_domain` |  |
| `TimeVariantAR` | `tvar_identify_kalman` |  |
| `trigger_avg_TF_erp` | `trigger_avg_tf_erp` | EMG toolbox (E. Seraj, K. Mahalingam), included in OSET in 2026 |
| `TrimmedFilter` | `trimmed_filter` | pure MATLAB/Python trimmed_filter (2026) |
| `tvar_kalman_sys_identify` | `tvar_identify_kalman_adaptive` | renamed 2026 (purpose-based names) |
| `TwoStageSMFPeakDetectorRuleBasedCorrecction` | `peak_det_two_stage_matched_filter` |  |
| `VotingSQIs` | `sqi_rank_voting` |  |
| `wfdb_desc` | - | replaced by WFDB-x (wfdbx.read_header; https://wfdb-x.org): the wrapper warns and reads with WFDB-x (needs the MATLAB package wfdbx, an optional package installed separately), which also reads the gain fields (e.g. 100/m2) and the headers without a number of samples that the former OSET reader misread |

## obsolete/

Code archived for reference only, superseded by other tools (not on the path added by `setup_oset`, not part of the API): see [obsolete/README.md](obsolete/README.md).


*Generated by `devtools/folder_readmes.py` from the function headers and `devtools/function_index.csv`; do not edit by hand.*
