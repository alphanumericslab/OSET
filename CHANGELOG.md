# Changelog

## 5.1.1 (December 2026)

Version 5.1.1 is a bug-fix release of functions that 5.1.0 introduced, with corrections of the documentation. The
methods and scores of the benchmarks are unchanged. The fixes are the same in MATLAB and Python.

### Fixed

- `hrv`: the band powers of the Burg estimator are integrals of the autoregressive model itself. A spectral peak
  narrower than the frequency step gave a wrong power.
- `resp_est_ecg`: the mean R-peak amplitude is removed before the interpolation and the filter. R-peaks of equal
  amplitude give NaN with a warning; they gave an apparent respiration. Peak indexes that are not whole numbers are
  an error.
- `resp_features`: the default `f_smooth` follows the sampling frequency, so the function runs with its defaults on
  the 10 Hz output of `resp_est_ecg`.
- `resp_fusion_pca`: the common samples are those of the channels that are used; the gaps of a rejected channel no
  longer give NaN.
- `bp_features`: samples outside `valid_range` are excluded from the filters, the beats and the envelopes; they were
  only masked in the output.
- `resample_sliding_median`: the samples of a window no longer depend on the origin of the times (window edges are
  compared as elapsed times, within the rounding error of the time stamps).
- `signal_offset_image_xcorr`: `amp_range` also applies to the mean offset, a signal without a sample inside it is an
  error, and the default range is that of the finite samples.
- `state_space_identify_em`: the noise covariances are computed as sums of squares, without a floor in absolute
  units, so the estimates scale with the units of the data. An update that lowers the likelihood is not accepted.
  `P0` is required when `Q0` is zero.
- `state_space_filter_ekf`: in the adaptation of R, each innovation is referred to the observation noise with the D of
  its own sample.
- `sliding_lag_correlation`: an offset, a step or a drift elsewhere in the record no longer costs precision.
- `similarity_sync_avg_cov`: when the median distance is zero, only the pairs at zero distance have a similarity of 1
  (all pairs had). Identical events are an error.

### Documentation and tools

- Kalman filters: the warning and the documentation of a zero process or observation noise state what it means: with
  Q = 0 the measurements still correct the initial uncertainty P0, and with R = 0 they are taken as exact (results
  unchanged).
- With `OSET_REQUIRE_NOTEBOOKS=1`, a notebook whose optional package is missing fails instead of being skipped.
- The documentation of `similarity_sync_avg_cov` states that it compares the deviations of the events from their
  average, not the shape of the average event.
- The notes of 5.1.0 below on the bootstrap intervals are corrected: an interval need not contain its estimate.

## 5.1.0 (December 2026)

Version 5.1.0 addresses issues identified in an independent function-by-function review of
5.0.0, adds heart rate variability analysis and functions for further signals and tasks (blood
pressure, electrodermal activity, respiration, ECG images, Doppler ultrasound, component matching,
SOBI, state-space filtering and identification), and changes six groups of defaults. The table under
"Changed defaults" lists the new behavior and the settings that reproduce the previous behavior.
Results on valid input are unchanged unless a line below says otherwise.

### New

- **Heart rate variability.** `hrv` and its alias `heart_rate_variability` (from beat times and
  beat labels), in `ecg/features` of both languages: time-domain, Poincaré, frequency-domain
  (Lomb–Scargle, Welch and Burg), nonlinear (sample, approximate and multiscale entropy,
  detrended fluctuation analysis), phase-rectified signal averaging (deceleration and acceleration
  capacity) and heart rate turbulence indexes. The function documentation cites the source of each
  default: a 300 s Welch block, and a band reported only when the block (Welch) or the recording
  (the other estimators) holds at least 10 cycles of the band's lower edge, or of its upper edge
  for ULF, whose lower edge is zero (Task Force 1996); and a 5 % limit on the RR change of a PRSA
  anchor (Bauer et al. 2006). The default Lomb–Scargle estimator uses the accepted intervals at
  their own times; the FFT, Welch and Burg estimators interpolate linearly to a uniform series. Example
  `example_heart_rate_variability` and sections in the heart-rate tutorial and demos.
- **Delineation report.** A technical report on the design and validation of the 12-lead delineator
  ([benchmarks/ecg-delineation-detailed-report](benchmarks/ecg-delineation-detailed-report/README.md)).
- **Generic tools.** `sliding_lag_correlation` (`generic/statistics`): largest normalized
  cross-correlation of two signals in a sliding window, with its lag; `bandlimited_noise_gen`
  (`generic/noise`): band-limited Gaussian noise of zero mean and unit variance (example
  `example_sliding_lag_correlation`). `linear_dynamics_identify_ls` and `modal_analysis_ar`
  (`generic/modeling`): time-varying linear dynamics by least squares in a sliding window, and
  damped oscillatory modes from sliding AR models with a surrogate threshold (example
  `example_modal_analysis_ar`). `signal_offset_image_xcorr` (`generic/resampling`): time and
  amplitude offsets of a signal relative to a reference, tolerant of missing segments and outliers
  (used in `example_ecg_image_digitization`). `state_space_filter_ekf` (`generic/filters`): extended
  Kalman filter and fixed-interval smoother of a general state-space model given by functions or
  matrices, with missing observations, inputs, a forgetting factor, adaptive observation noise and
  state bounds (example `example_state_space_filter_ekf`). `state_space_identify_em`
  (`generic/modeling`): observation matrix and noise covariances of a linear state-space model with
  known dynamics, by expectation-maximization (example `example_state_space_identify_em`).
  `exponential_fit_sliding` (`generic/modeling`): local exponential growth or decay rate by
  log-linear regression in a sliding window (example `example_exponential_fit_sliding`).
  `signal_align_xcorr` and `resample_sliding_median` (`generic/resampling`): alignment of two
  recordings at the lag of their largest correlation coefficient, and uniform resampling of an
  irregular series by the median in a sliding time window (examples `example_signal_align_xcorr`,
  `example_resample_sliding_median`). The demo notebook of the generic examples is split
  into `demos_generic_filters`, `demos_generic_signals` and `demos_generic_linear_algebra`.
- **Component similarity and SOBI.** `similarity_autocorr_spectral`, `similarity_sync_avg_cov` and
  `similarity_mutual_importance` (new folder `bss/similarity`): waveform similarities for matching
  the components of two source separation runs (example `example_component_similarity`);
  `component_matching_greedy` (`bss/similarity`): one-to-one matching of the components of two
  source separations from a similarity matrix (Giulia Baldazzi; example
  `example_component_matching_greedy`). `sobi`
  (`bss/periodic`): second-order blind identification by joint diagonalization of lagged
  covariances; the implementation is kept under its own terms in `third_party/sobi/oset-port/`
  (example `example_sobi`).
- **Doppler ultrasound.** `doppler_gen_cw` (`acoustic`): baseband signal of a continuous-wave Doppler
  ultrasound device observing a moving reflector (example `example_doppler_gen_cw`).
- **ECG lead matrix.** `ecg_electrode_to_lead_matrix` (`ecg/modeling`): matrix from the electrode
  potentials to the leads of the standard ECG, and its pseudo-inverse (example
  `example_ecg_electrode_swap`).
- **Gaussian fit.** `gaus_fit_log_poly` (`ecg/modeling`): closed-form fit of a Gaussian kernel
  (Davood Fattahi; example `example_gaus_fit_log_poly`).
- **Blood pressure, electrodermal activity and respiration.** `bp_features` (new folder `bp`):
  systolic, diastolic, mean and pulse pressure trends of a continuous blood pressure waveform, with
  the peak and trough of every beat (example `example_bp_features`). `eda_features` (new folder
  `eda`): rising and falling segments of an electrodermal activity signal (level change, duration,
  mean and median level), per segment and as time series (example `example_eda_features`).
  `resp_features`, `resp_est_ecg` and `resp_fusion_pca` (new folder `resp`): breath detection and
  breath-to-breath period of a respiration signal, respiration estimated from the R-peak amplitudes
  of an ECG lead, and fusion of the estimates of several leads by their first principal component
  (example `example_ecg_derived_respiration`).
- **ECG images.** `ecg_image_grid_size_paper`, `ecg_image_grid_size_margdist`,
  `ecg_image_grid_size_matched_filter` and `ecg_image_grid_size_spectral` (grid size in pixels, from
  the paper width or from the image) and `ecg_image_to_sequence` (the trace of an image as a time
  series), in the new folder `ecg/image`; no MATLAB toolbox is needed (example
  `example_ecg_image_digitization`, demo notebook `demos_ecg_images`).
- **Per-beat points.** `ecg_delineate_per_beat_median` and `info` of `ecg_delineate_12lead` return
  `per_beat_points`, the points of every beat before the median merges them.
- **Under development.** `pvc_detect_beat_snr` (`under-development/ecg-beats`), `ecg_lead_lagged_cov`
  and `ecg_lead_swap_correct` (`under-development/ecg-lead-swap`), `uterine_activity_rms`
  (`under-development/fetal-monitoring-parameters`) and `esdas`
  (`under-development/coupled-source-separation`), each with a smoke test.

### Changed defaults

The table lists the new default of each function and, in the last column, the setting that
reproduces the 5.0.0 behavior. A row cites the publication when the definition comes from one; the
other rows are OSET design choices, described in the row.

| Function | 5.1.0 default | Reproduces 5.0.0 |
|---|---|---|
| `rs_interval`, `QRS_bizarre` of `ecg_morphology_qrs_12lead` | an RS complex is an R wave followed by an S wave and nothing else (Brugada et al. 1991, doi:10.1161/01.CIR.83.5.1649); QR, qRS, QS, monophasic R and rSR' complexes have no RS interval | `rs_definition = 'any_r_then_s'`, `bizarre_rs_definition = 'any_r_then_s'` |
| `st_segment_shape` | 'coved' names the ST shape from J ≥ 50 µV; the type 1 Brugada pattern is the caller's test J ≥ 200 µV | `coved_min_elev_uV = 200` |
| `beat_clustering_correlation`, `ecg_delineate_12lead` | a beat cut by the start or end of the record joins no cluster and no template and is reported (`incomplete_beats`); its R peak is kept | `exclude_incomplete = false`, `cluster_exclude_incomplete = false` |
| `pacing_analysis_12lead` | a pace spike inside a QRS complex is attached to no beat | `spike_in_qrs = 'next_beat'` |
| `atrial_activity_12lead` | the P-wave selection compares the atrial cycle with the mean RR interval, which keeps the blocked P waves of Wenckebach block | `march_select_rr_stat = 'median'` |
| `beat_class_rhythm`, `beat_classify_12lead` | the beat after a premature beat is exempt from the lateness test only up to a compensatory pause (`compensatory_pause_tol = 1.2`) | `inf` (dominant-shape beats) or `0` (narrow other-shape beats) |

New options that keep the 5.0.0 default: `saddleback_needs_positive_t` (`st_segment_shape`),
`ptf_monophasic` (`ecg_features_12lead`), `in_qrs_chamber` and `qrs_offsets`
(`pace_spike_classify`), `passband_dev` and `stopband_dev` (`bp_filter_complex_equiripple`),
`amp_bound`, `width_bound`, `center_bound` and `init_width` (`ecg_beat_fitter_gmm_optimize`).

### Fixed: results that change

- `ecg_den_ekf_smoother`: the phase distance of the amplitude update is taken at the current phase,
  as in the paper.
- `optimal_smoothness_factor`, `ecg_den_seg_wise_smoother_adaptive`, `ecg_den_seg_wise_smoother_filtfilt`:
  the smoothness cost includes the boundary residual. The previous calculation omitted it, which
  underestimated the smoothness cost and the L-curves and could change the penalty factor selected
  in modes 2 and 6. `LCurveSweepFator` is renamed
  `LCurveSweepFactor` (Python keeps the former keyword).
- `ecg_beat_fitter_gmm_optimize`: the amplitude bounds scale with the beat, so the fit no longer
  depends on the amplitude unit.
- `smoothness_prior_filter_kalman`: the H-infinity output no longer depends on the amplitude unit
  and no longer diverges for records in µV (new `theta_rel`); Python: the positional order follows
  MATLAB and `hinf` is keyword-only.
- `spatio_temp_innovs_flt_designer`: the innovations filters are scaled by sqrt(2π), so filtered
  unit-variance white noise has the designed spectrum.
- `sqi_rank_spectral_energy`: the index is the share of the channel power in the 1–70 Hz band, in
  [0, 1] and identical in both languages. The `sqi_rank_*` and `sqi_*` indexes give NaN, ranked
  last, to a dead channel or a channel with a NaN sample (such a channel could be ranked best).
- `data_scaling_quantization`: a NaN sample is written as the reserved missing-sample code and no
  longer zeroes its channel.
- `masked_lag_correlation`: only the integer lags inside the tolerance are searched.
- `ecg_strip_viewer_standard_grid`: the page is at 25 mm/s and 10 mm/mV for every number of leads.
- `ecg_morphology_qrs_12lead`: `broad_S` in a lead without an R wave needs an S or QS wave longer
  than `broad_s_ms` (it was true for every such lead).
- `ecg_features_12lead`: the T amplitudes are 0 when the T wave is marked absent (they were NaN).
- `qrst_cancel_template`: beats that cannot be canceled are masked over their QRS interval.
- `ecg_delineate_per_beat_median`, `ecg_delineate_12lead`: a beat whose delineation failed counts
  among the beats of the majority rule. `ecg_delineate_avg_beat`: `next_ms` bounds the T-wave search
  also without `rr_ms`; unknown parameter names are errors.
- `peak_det_simple` and the detectors built on it: the half window is `floor(0.5/ff)` without
  round-off loss (one sample wider for about 3 % of whole-number window lengths).
- `cpp/trimmed-mean-filter`: a NaN sample sorts last, as in MATLAB and Python (windows with a NaN
  returned a wrong order statistic); the command-line tool writes full-precision output and rejects
  malformed input. `cpp/fractional-resampler`: an output on the last input sample is no longer
  dropped; an output count beyond 2^31 − 1 is an error. `cpp/ring-buffer`: capacities that can
  stall are rejected.

### Fixed: degenerate and edge-case input

Empty, flat, all-zero, one-sample, single-beat or NaN-containing input now returns a documented
value (or a named error) instead of NaN, an endless loop, an index error or a different result in
the two languages, in: `peak_det_likelihood`, `peak_det_likelihood_long_recs`,
`peak_det_matched_filter_pwr_env`, `peak_det_matched_filter_segment`,
`peak_det_two_stage_matched_filter`, `peak_det_amp_threshold`, `ecg_delineate_lsim`,
`ecg_delineate_lsim_long`, `compute_qt_rr_prior`, `qt_estimator_sum_of_gaussians`,
`qt_analysis_gaussian_fit`, `qt_int_gaus_fit`, `ecg_waves_soi_k`, `ecg_features_phase_domain`,
`ecg_features_time_domain`, `vcg_loop_alignment`, `st_level_model`, `atrial_rhythm_march`,
`ecg_morphology_p_12lead`, `ecg_morphology_st_t_12lead`, `avg_beat_multilead`,
`avg_beat_trimmed_multilead`, `ecg_den_seg_wise_smoother`, `ecg_den_phase_domain_gp`,
`ecg_den_time_domain_gp`, `vcg_gen_state_space`, `vcg_gen_abnormal`, `vcg_gen_stochastic`,
`ecg_gen_stochastic`, `dimension_estimation`, `robust_weighted_average`, `warping_transform`,
`instantaneous_signal_params`, `fuzzy_c_means`, `markov_model_next_state_gen`, `sig_trend`,
`adaptive_filter_rls`, `trigger_synch`, `emg_quantification`, `load_and_preprocess_ecg`,
`preprocess_ecg_leads_for_leadwise_features` and `preprocess_for_ecg_angle_features`.

- `relative_spectral_power` accepts a single-channel signal as a row, a column or a plain vector
  (a column raised an error).
- `hrv` names the offending input and both lengths when `beat_labels` or `interval_mask` does not
  match the beat times.

### Fixed: MATLAB and Python agreement

- A vector is accepted in any orientation and one channel given as a column is one channel, in
  the filters (`lp_filter_zero_phase`, `baseline_filter`, `bp_filter_*`, `notch_filter_cls`,
  `outlier_filter`, …), the subspace functions (`column_subspace_angle`,
  `subspace_principal_angles`, `subspace_mapping`, `generalized_svd`), `ecg_polarity`,
  `t_wave_alternans_index`, `vcg_magnitude`, `atrial_peak_detect`, `gaus_val`, `sqi_baseline_slope`,
  `plv_raw_sig`, `phase_features`, `eog_canceller_nsca`, `ecg_strip_viewer_multichannel` and the
  delineation helpers.
- Argument order aligned with MATLAB in Python (`half_gaussian_bounds`,
  `ecg_delineate_per_beat_median`) and with Python in MATLAB (`ecg_delineate_avg_beat`); the 5.0.0
  forms are still accepted.
- `beat_classify_12lead`, `sqi_ecg_12lead`, `pacing_analysis_12lead` (Python): `ecg` may be samples
  × leads. `bp_filter_dft`, `bp_filter_dft_varlen` (Python): a negative lower edge is taken as 0.
- The morphology functions agree on waves that start or end at a zero sample.
- `import oset` exposes every domain as an attribute of the package.

### Deprecated names

- The v4 names `easi_source_separation`, `sca_notch_filter` and `sca_nsca_component_analysis` work
  again (wrappers of `easi`, `notch_filter_sca` and `sca_nsca`).

### Benchmarks

- The methods ran once, on 24 December 2026, under protocol version 2. For 5.1.0 no scored
  method was rerun: the archived outputs are rescored under protocol version 3 and the pages rebuilt.
- Sensitivity analysis of the per-beat median: its per-beat points, computed once more, merged by the
  mean and by the 20 % trimmed mean.
- The adjustment of the p values for multiple comparisons is removed. A difference is marked when
  its 95 % paired bootstrap interval excludes zero; tables print the paired difference with its
  interval and no p value.
- One rule for order statistics and their bootstrap resamples: a resample that contains each record
  once gives the point estimate.
- Agreement figures and tables use the same scored records; external-method caches carry the tool
  version.
- LUDB diagnosis strata are matched as whole words: "incomplete" bundle branch blocks were counted
  as complete (wide-QRS stratum 23 → 6 validation records); the strata tables are rebuilt.
- The PTB-XL tables of the pages use the reference row of the reports (the fusion fitted to
  each reference), for record and patient intervals.
- The LUDB across-lead reference convention is stated precisely, with the effect of an outlier
  rule on the reference T end; the split table opens every page and leaderboard; a rounded
  negative zero is printed "0.0".

### Documentation and tools

- Notebook figures that zoom into an ECG show at least one full beat first, with the zoomed part shaded.
- Function documentation, folder READMEs and the user's manual are aligned with the changes above; units, defaults
  and citations are stated where they were missing; dead links are replaced.
- Internal review citations are removed from the function documentation; each Revision History states the change.
- Parity: the comparison covers complex values, NaN masks, infinities and more outputs (Kalman
  covariances and gains, exit flags); "exact" means bit-identical, so 79 examples are now labeled
  "numerical" with unchanged results; 44 more paired examples are compared.
- Tools: `devtools/run_notebooks.py` runs every notebook only with `--all`; `devtools/impact.py`
  rejects unknown names; a parity case whose optional package is missing is reported as not run,
  never as failed; the developer instructions use `setup_oset('nosave')`.

## 5.0.0 (December 2026)

A redesign of OSET.

- **MATLAB and Python implementations.** The main toolbox functions exist in MATLAB (`matlab/tools/`) and in
  Python (package `oset`, `python/src/oset/`), with the same name and folder tree and, as far as each
  language allows, the same argument order, defaults and outputs. The functions available in one
  language only are listed, with the reason, in [docs/language_gaps.csv](docs/language_gaps.csv); the
  two signatures of each function (function documentation and user's manual) show the differences of optional
  arguments, and the match level of each function (folder READMEs) how closely the results agree on
  the shared reference cases.
- **Tests in both languages.** Unit tests in each language (`matlab/tests/`, `python/tests/`) and
  cross-language parity tests against shared reference data (`tests/reference/`): MATLAB reference
  outputs, recorded random draws replayed in Python, and the paired examples, which give the same
  results in both languages. The reference generators are included with OSET (`tests/reference/`), so that
  contributors with MATLAB generate the outputs of their parity cases. `oset.generic.random.rng(seed)`
  seeds the random draws of the Python functions as MATLAB's `rng(seed)`.
- **Sources only.** The repository ships source code and build instructions, never build outputs
  (executables, object files, MEX files).
- **New names.** Functions follow snake_case names that say the task first and the method last, in
  folders by modality (`ecg`, `eeg`, `emg`, `ppg`, `acoustic`), method family (`generic`, `bss`,
  `sqi`), `io` and `plot`. The v4 names keep working through deprecated wrappers that warn and call
  their replacement: the list is [deprecations.csv](deprecations.csv), the wrappers are in
  `matlab/tools/deprecated/`. OSET v5 is the first official Python release (the earlier `oset`
  0.1 package was an unannounced preview): Python ships only the new names, with no deprecated
  names, aliases or former import paths.
- **Documentation.** Every function has a help in a common layout, with units, defaults and
  references; every folder has a README listing its functions, their MATLAB/Python match level and
  authors; narrated examples and notebooks cover every function; guides of the included toolboxes
  are in [docs/](docs/README.md).
- **Datasets.** The sample records are unified in one format and naming (`<modality>_<NNNN>.mat`,
  variables `data`, `fs`, `description`), with an inventory in
  [datasets/sample-data/README.md](datasets/sample-data/README.md).
- **Benchmarks.** Benchmarks of the R-peak detectors and the ECG delineators on public databases,
  with their stored results ([benchmarks/](benchmarks/README.md)).
- **License.** OSET is distributed under the GNU Affero General Public License, version 3 or later
  (AGPL-3.0-or-later, [LICENSE](LICENSE)), and also under commercial licenses
  ([COMMERCIAL.md](COMMERCIAL.md)); contributions are accepted under the
  [Contributor License Agreement](CLA.md).
- **Third-party code** is kept apart, under its own terms, in [third_party/](third_party/README.md).
- **Review notes.** Some test comments cite "matlab_issues item N" or "RQ-N": an issue of the
  review logs of the conversion to version 5, kept by the maintainers and not part of this
  repository. The Revision History of each help states the change itself.
- **Open issues.** The known issues not fixed in this release, and the planned changes, are listed in
  [docs/TODO.md](docs/TODO.md).
- **Legacy code.** The OSET v4 tree is frozen on the branch
  [v4-archived](https://github.com/alphanumericslab/OSET/tree/v4-archived).

## Earlier versions

- 4.0 (December 2023): code base revision initiated
- 3.14 (June 2018): public release of the Git repository on GitHub
- 3.0 (September 2012): fetal ECG data and fetal ECG extraction code added
- 2.0 (May 2008): source separation algorithms added
- 1.0 (June 2006): initial release
