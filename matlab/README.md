# OSET for MATLAB

The MATLAB toolbox of OSET. Every function has a Python counterpart with the same name,
arguments and outputs in the `oset` Python package (`../python/src/oset/`); exceptions are listed in
[`../docs/language_gaps.csv`](../docs/language_gaps.csv).

## Setup

```matlab
run('matlab/setup_oset.m')        % from the repository root, once (the path is saved)
setup_oset('nosave')              % for this session only (the saved path is not changed)
help peak_det_likelihood          % documentation of any function
```

`setup_oset` adds the toolbox folders below (`tools/`), the examples (`examples/`) and the
datasets to the path, and warns when an OSET function is shadowed by another folder on the path
(e.g. an older OSET installation).

| Folder | Content |
|---|---|
| [tools/](tools/) | The toolbox: one folder per domain (below) and `deprecated/` |
| [examples/](examples/) | MATLAB examples, paired with the Python examples of `../python/examples/` |
| [tests/](tests/) | MATLAB test suite (`run_matlab_tests.m`) |

## Third-party tools

`setup_oset` also adds to the path the MATLAB folders of the third-party tools kept under their
own licenses in [../third_party/](../third_party/README.md) (every `third_party/<tool>/matlab` and
`third_party/<tool>/<part>/matlab` folder of the clone): the wavedet port of ecg-kit (GPL-2.0;
`ecg_delineate_wavedet`, and the default 12-lead delineation and features, whose fusion runs it;
`'wavedet', 'exclude'` runs them without it), the JADE port (`jade_r`), the SOBI implementation (`sobi`) and the BioSemi BDF reader
(`eeg_read_bdf`, `emg_trials_from_bdf`). Without a tool on the path, the OSET function that calls
it stops with the error `OSET:missingDependency`.

## Toolbox folders

The folders mirror the Python package: `matlab/tools/ecg/peak_detection/` holds the functions of `oset.ecg.peak_detection`. MATLAB has one namespace, so functions are called by name whatever their folder.

| Folder | Content | Subfolders |
|---|---|---|
| [ecg](tools/ecg/) | Electrocardiogram (ECG) processing | [peak_detection](tools/ecg/peak_detection/), [denoising](tools/ecg/denoising/), [delineation](tools/ecg/delineation/), [features](tools/ecg/features/), [phase](tools/ecg/phase/), [beats](tools/ecg/beats/), [modeling](tools/ecg/modeling/), [rhythm](tools/ecg/rhythm/), [morphology](tools/ecg/morphology/), [pacing](tools/ecg/pacing/), [image](tools/ecg/image/), [detections_12lead](tools/ecg/detections_12lead/) |
| [eeg](tools/eeg/) | Electroencephalogram (EEG) processing | [artifacts](tools/eeg/artifacts/), [erp](tools/eeg/erp/), [phase](tools/eeg/phase/), [connectivity](tools/eeg/connectivity/), [modeling](tools/eeg/modeling/) |
| [emg](tools/emg/) | Electromyogram (EMG) processing: onset detection and quantification | — |
| [ppg](tools/ppg/) | Photoplethysmogram (PPG) processing | — |
| [bp](tools/bp/) | Blood pressure waveform processing: systolic, diastolic, mean and pulse pressure trends | — |
| [eda](tools/eda/) | Electrodermal activity (skin conductance) processing: rising and falling segment features | — |
| [resp](tools/resp/) | Respiration: breath detection, respiration estimated from the ECG and fusion of the estimates of several channels | — |
| [acoustic](tools/acoustic/) | Acoustic and mechanical cardiac signals (phonocardiogram, seismocardiogram, Doppler ultrasound) | — |
| [sqi](tools/sqi/) | Signal quality indexes (SQI) | — |
| [bss](tools/bss/) | Blind and semi-blind source separation | [ica](tools/bss/ica/), [periodic](tools/bss/periodic/), [spectral](tools/bss/spectral/), [nonstationary](tools/bss/nonstationary/), [deflation](tools/bss/deflation/), [similarity](tools/bss/similarity/) |
| [generic](tools/generic/) | General-purpose signal processing | [filters](tools/generic/filters/), [modeling](tools/generic/modeling/), [time_frequency](tools/generic/time_frequency/), [events](tools/generic/events/), [statistics](tools/generic/statistics/), [machine_learning](tools/generic/machine_learning/), [linear_algebra](tools/generic/linear_algebra/), [resampling](tools/generic/resampling/), [noise](tools/generic/noise/), [quantization](tools/generic/quantization/), [compat](tools/generic/compat/) |
| [io](tools/io/) | Reading and writing data files (binary signals, WFDB, MATLAB v4, BioSemi BDF) | — |
| [plot](tools/plot/) | Plotting: multichannel data and ECG strip viewers | — |
| [deprecated](tools/deprecated/) | Old function names: each warns and calls its replacement | — |

Each folder has a README with its function list, the match level between the MATLAB and
Python versions and the authors.

## Conventions

- Function names are snake_case. Renamed functions keep their old name as a wrapper in
  `deprecated/` (listed in [`../deprecations.csv`](../deprecations.csv)).
- Multichannel data are channels x samples.
- Each function has a help header: description, syntax, inputs, outputs, revision history
  and authors.
- MathWorks toolboxes: most functions need only base MATLAB; the others are listed below and in
  the `Requirements:` section of their help. WFDB records are read with WFDB-x (package `wfdbx`,
  not part of OSET; see [Reading WFDB records: WFDB-x](#reading-wfdb-records-wfdb-x)).

## Reading WFDB records: WFDB-x

OSET reads WFDB (PhysioNet) records with [WFDB-x](https://wfdb-x.org), a conformance-tested
implementation of the WFDB library in MATLAB/Octave, Python and five other languages (R. Sameni,
arXiv 2611.01358; LGPL-2.1-or-later). It replaces OSET's own readers `wfdb_desc` and `read_samp`
(2026; now deprecated wrappers, the former code archived in
[`tools/deprecated/obsolete/wfdb-readers-oset/`](tools/deprecated/obsolete/wfdb-readers-oset/)).
WFDB-x is not bundled with OSET and OSET installs without it; only the functions that read WFDB
records need it, and only for WFDB records (`load_and_preprocess_ecg`, and `extract_ecg_features`
through it, also read OSET MAT-file records such as `datasets/sample-data/ecg_0006.mat` without it;
listed as *WFDB-x* in the table below and in their `Requirements:` help section). The sample
records of OSET are MAT-files: the example
[`examples/io/example_read_wfdb_record.m`](examples/io/example_read_wfdb_record.m) shows how a WFDB
record is read, and how it is converted to an OSET record. To install it, get a copy
of https://github.com/alphanumericslab/wfdb-x (plain MATLAB code, MATLAB R2019b or later, no
toolboxes) and add its `matlab` folder, the one that contains `+wfdbx`, to the path:

```matlab
addpath('/path/to/wfdb-x/matlab')   % then savepath, to keep it in later sessions
rec = wfdbx.read_record('100', 'physical', true);   % rec.signals: samples x channels
hdr = wfdbx.read_header('100');                     % hdr.fs, hdr.nsamples, hdr.siginfo
```

The tests that read WFDB records are skipped when `wfdbx` is not on the path; they also add the
folder named by the environment variable `WFDBX_MATLAB` (see `tests/unit/wfdbx_available.m`).
In Python, WFDB-x is the `wfdb-x` dependency of the package (`import wfdbx`).

## Required MATLAB toolboxes

OSET installs and runs without any MathWorks toolbox: `setup_oset` does not check for them, and
most functions need only base MATLAB. The functions below call toolbox functions, directly or
through another OSET function (*via*). Without the toolbox, such a function stops with MATLAB's
own error (`Undefined function ...`) when it reaches the call. Each of these functions states its
needs in a `Requirements:` section of its help, for example (`help peak_det_likelihood`):

```
Requirements:
  Signal Processing Toolbox (filtfilt; via lp_filter_zero_phase)
  Wavelet Toolbox (modwt, imodwt): with the default filter_type 'WAVELET'
```

**Required** means needed with the default settings; **optional** means needed only for the
method, option or feature named (the Parallel Computing Toolbox only speeds up `parfor` loops,
which run serially without it). The Python package needs none of these: its dependencies are
listed in [`../python/pyproject.toml`](../python/pyproject.toml). The examples in `examples/` use
these functions, and some call toolbox functions themselves (filter design, plots), so most of
them need the Signal Processing Toolbox.

<!-- toolbox-requirements:start (generated by devtools/matlab_requirements.py) -->

| Toolbox | Functions (required + optional) | Required by (default settings) | Optional: needed only for |
|---|---|---|---|
| Signal Processing Toolbox | 70 (53 + 17) | `bp_features`, `bp_filter_complex_equiripple`, `bp_filter_dft_windowed`, `compute_qt_rr_prior`, `deflation_pica_den_kf`, `ecg_angle_features`, `ecg_beat_fitter_gmm_auto`, `ecg_delineate_12lead`, `ecg_delineate_lsim`, `ecg_delineate_lsim_long`, `ecg_den_lti_smoother`, `ecg_features_12lead`, `ecg_polarity`, `ecg_strip_viewer_multichannel`, `ecg_strip_viewer_standard_grid`, `ecg_strip_viewer_waterfall`, `eda_features`, `eeg_gen_ar`, `emg_quantification`, `eog_canceller_nsca`, `extract_ecg_features`, `extract_ecg_features_leadwise`, `extract_ecg_features_multileads`, `fiducial_det_ppg`, `ifm_correlator`, `instantaneous_signal_params`, `lp_filter_kalman`, `lp_filter_zero_phase`, `lp_filter_zero_phase_2nd`, `notch_filter_sca`, `outlier_filter_median`, `peak_det_acoustic`, `peak_det_likelihood`, `peak_det_likelihood_long_recs`, `peak_det_modified_pan_tompkins`, `phase_est`, `phase_est_tfp`, `phase_est_trad`, `phase_est_zppp`, `phase_features_multi_ch`, `phase_features_single_ch`, `plv_raw_sig`, `ppg_interval_features`, `preprocess_ecg_leads_for_leadwise_features`, `preprocess_for_ecg_angle_features`, `pw_coherence`, `pw_plv`, `relative_spectral_power`, `resp_features`, `sig_trend`, `spatio_temp_innovs_flt_designer`, `sqi_envelope_periodicity`, `tc_plv` | `baseline_filter`: for method 'LP'<br>`biosignal_noise_gen`: for real noise types 2-5 at fs other than 360 Hz<br>`common_mode_noise_canceller`: when fc > 0<br>`ecg_delineate_wavedet`: for filter_bank 'general', at sampling rates without stored filters<br>`ecg_den_seg_wise_smoother`: when withwindow is set<br>`ecg_features_phase_domain`: when params.window is set<br>`ecg_features_time_domain`: when params.window is set<br>`equalizer_filter_design`: for plot_results<br>`erp_extractor_rwa`: for baseline_filter 'SINGLE-ORDER-IIR' or enhancer_filter<br>`hr_calculation`: for peak_det_method 'LOCAL-PEAKS-REFINED', 'POWER-ENVELOPE' or 'MULTI-LEAD-POWER-ENVELOPE'<br>`modal_analysis_ar`: with the default method 'burg'<br>`peak_det_matched_filter_pwr_env`: for mode 'NON-CAUSAL'<br>`sca_bp`: for method 'DESIGN_FILTER'<br>`spectral_component_analysis_bp`: for method 'DESIGN_FILTER'<br>`sqi_fetal_band_energy`: when fs is not 1000 Hz<br>`sqi_rank_channels`: for the index sqi_fetal_band_energy at fs other than 1000 Hz<br>`trigger_avg_tf_erp`: for method 'STFT' |
| Wavelet Toolbox | 18 (14 + 4) | `deflation_pica_den_wden`, `ecg_angle_features`, `ecg_delineate_12lead`, `ecg_den_wavelet`, `ecg_features_12lead`, `ecg_strip_viewer_multichannel`, `ecg_strip_viewer_standard_grid`, `ecg_strip_viewer_waterfall`, `extract_ecg_features`, `extract_ecg_features_leadwise`, `extract_ecg_features_multileads`, `peak_det_acoustic`, `peak_det_likelihood`, `peak_det_likelihood_long_recs` | `biosignal_noise_gen`: for real noise types 2-5<br>`ecg_delineate_lsim`: when the R peaks are not given, with peak_det_likelihood's default filter_type<br>`ecg_delineate_lsim_long`: when the R peaks are not given, with peak_det_likelihood's default filter_type<br>`eog_canceller_nsca`: for shrinkage_method 'wden' |
| Statistics and Machine Learning Toolbox | 16 (11 + 5) | `dimension_estimation`, `ecg_angle_features`, `ecg_delineate_lsim`, `ecg_delineate_lsim_long`, `em_lsim`, `extract_ecg_features`, `extract_ecg_features_leadwise`, `extract_ecg_features_multileads`, `gmm_pdf`, `instantaneous_signal_params`, `lsim_fit_detect` | `ecg_delineate_12lead`: for fiducial_source 'lsim'<br>`ecg_features_12lead`: for delineate_params fiducial_source 'lsim'<br>`eog_canceller_nsca`: for num_comp_est_method 'opt'<br>`peak_det_acoustic`: for the plot_inst_freq plot<br>`viterbi_chmm`: for full covariances, sigma_diag false |
| Optimization Toolbox | 6 (6 + 0) | `gaus_fit`, `qt_analysis_gaussian_fit`, `qt_estimator_sum_of_gaussians`, `qt_int_gaus_fit`, `qt_params_gaus_fit`, `qt_params_gaus_fit_cl` | — |
| DSP System Toolbox | 6 (4 + 2) | `extract_ecg_features`, `notch_filter_sca`, `preprocess_ecg_leads_for_leadwise_features`, `relative_spectral_power` | `equalizer_filter_design`: for 'MIN_PHASE' filters<br>`spatio_temp_innovs_flt_designer`: for 'MIN_PHASE' filters |
| Image Processing Toolbox | 1 (0 + 1) | — | `ecg_den_phase_domain_gp`: for SMOOTH_PHASE 'GAUSSIAN' |
| Parallel Computing Toolbox | 9 (0 + 9) | — | `ecg_angle_features`: parallel batches; runs serially without it<br>`ecg_delineate_12lead`: for fiducial_source 'lsim'; runs serially without it<br>`ecg_delineate_lsim`: parallel batches; runs serially without it<br>`ecg_delineate_lsim_long`: parallel batches; runs serially without it<br>`ecg_features_12lead`: for delineate_params fiducial_source 'lsim'; runs serially without it<br>`extract_ecg_features`: parallel batches; runs serially without it<br>`extract_ecg_features_leadwise`: parallel batches; runs serially without it<br>`extract_ecg_features_multileads`: parallel batches; runs serially without it<br>`lsim_fit_detect`: parallel batches; runs serially without it |
| WFDB-x | 2 (0 + 2) | — | `extract_ecg_features`: for WFDB records (OSET MAT-file records are read without it); MATLAB package wfdbx, not a MathWorks toolbox, an optional package installed separately (see matlab/README.md): https://github.com/alphanumericslab/wfdb-x<br>`load_and_preprocess_ecg`: for WFDB records (OSET MAT-file records are read without it); MATLAB package wfdbx, not a MathWorks toolbox, an optional package installed separately (see matlab/README.md): https://github.com/alphanumericslab/wfdb-x |
| wavedet (third_party) | 3 (3 + 0) | `ecg_delineate_12lead`, `ecg_delineate_wavedet`, `ecg_features_12lead` | — |
| BDF reader (third_party) | 2 (2 + 0) | `eeg_read_bdf`, `emg_trials_from_bdf` | — |

87 of 405 public MATLAB functions need at least one toolbox.

<!-- toolbox-requirements:end -->

The table and the help sections are generated from
[`../devtools/matlab_toolboxes.csv`](../devtools/matlab_toolboxes.csv) (one row per function and
toolbox) by `devtools/matlab_requirements.py` (`--check` verifies them; part of the code base
tests). To update the CSV after a change, list the products a function needs with
`matlab.codetools.requiredFilesAndProducts(file)`: it reports every product of the call tree,
including the ones used only on optional code paths, so each one is classified from the code.

## Tests

```matlab
run('matlab/tests/run_matlab_tests.m')   % from the repository root
```

runs the parity tests (MATLAB against the committed reference outputs in
`tests/reference/`) and the unit tests in `matlab/tests/unit/`. See [`../tests/README.md`](../tests/README.md).
