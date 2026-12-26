# Under development

Research code and work in progress: functions that are not finished, not validated, or depend
on unresolved issues, research scripts and notebooks. **Experimental**: shipped with the repository
but not part of the OSET API (not in the pip package, not on the path added by `setup_oset`), with
no MATLAB/Python parity guarantee; it may change or be removed in any release. Use at your own
risk.

The code is grouped by application, one folder each, with its MATLAB and Python files side by side.

| Folder | Content |
|---|---|
| [`baseline-wander/`](baseline-wander/) | Baseline wander removal: a Kalman-filter baseline estimator and test scripts (curve fitting, periodicity maximization) |
| [`bss/`](bss/) | Blind source separation: earlier variants of periodic component analysis (`PiCA2` to `PiCA5`) and an orthogonal generalized eigenvalue decomposition |
| [`coupled-source-separation/`](coupled-source-separation/README.md) | `esdas` (Python): separation of dynamically coupled sources with presumed dynamics, from the lagged covariances, with its smoke test; nonconvex fit from random initial points, to be studied and validated |
| [`data-driven-gp-filter/`](data-driven-gp-filter/README.md) | Data-driven Gaussian process and MAP filters for ECG denoising in the phase and time domains, and the MATLAB research scripts of the data-driven GP filter article |
| [`ecg-beats/`](ecg-beats/README.md) | `pvc_detect_beat_snr` (Python): candidate premature ventricular contractions from the SNR of each beat against the median beat, with its smoke test; to be validated on annotated records |
| [`ecg-beat-alignment/`](ecg-beat-alignment/) | ECG beat and VCG loop alignment: time-warping matrices, morphology alignment, synthetic channels from R-wave-aligned beats |
| [`ecg-lead-swap/`](ecg-lead-swap/README.md) | Detection and correction of swapped ECG electrodes by covariance matching (`ecg_lead_lagged_cov`, `ecg_lead_swap_correct`; Python), with their smoke tests; needs a population template |
| [`ecg-modeling/`](ecg-modeling/) | ECG models and generators: abnormal dipole generator, sum-of-Gaussians models (time and frequency domains), modified van der Pol oscillator, atrial fibrillation generator, ECG parameter database generators |
| [`ecg-smoothness-priors/`](ecg-smoothness-priors/) | Research scripts and figures of the ECG smoothness priors paper |
| [`eeg-based-seizure-detection/`](eeg-based-seizure-detection/) | EEG-based seizure detection: feature extraction, feature selection and result analysis scripts |
| [`fetal-monitoring-parameters/`](fetal-monitoring-parameters/README.md) | Fetal heart rate parameters and uterine contraction analysis; `uterine_activity_rms` (MATLAB and Python): uterine activity index from multichannel abdominal recordings, with its smoke tests; to be validated against a tocogram |
| [`filtering/`](filtering/) | Filter design and denoising: white-noise Wiener filter, synchronous averaging in white noise, equalizer filter design between two databases |
| [`gaussian-kernel-fitting/`](gaussian-kernel-fitting/) | Gaussian kernel and Gaussian process model fitting, noise variance estimation |
| [`ml-ready-data-structure/`](ml-ready-data-structure/README.md) | Generic data structure for AI-ML-ready feature tables (record and codebase MD5 checksums, parameters and method chains in JSON), with MATLAB and Python template pipelines; by Somayyeh Mousavi (2024). Its sample records are read from `datasets/test-data/` |
| [`nonuniform-sampling/`](nonuniform-sampling/) | Signal reconstruction from nonuniform samples (HRV, saturated Doppler signals) |
| [`peak-detection/`](peak-detection/) | R-peak detection: an advanced Pan-Tompkins detector, a matched-filter peak refiner, a parameter-extraction sample, peak detection of acoustic (Doppler) recordings |
| [`plotting/`](plotting/) | Plotting drafts: standard-size multi-lead ECG plots, ECG comparison plots, an interactive 3D electrode selector |
| [`saturation-recovery/`](saturation-recovery/) | `saturation_recovery` (MATLAB and Python): recovery of saturated signals by iterative band-limited filtering, with its unit tests, test scripts and notebook |
| [`signal-quality/`](signal-quality/) | Signal quality indexes: `sqi_hr_dynamics` (MATLAB and Python, heart-rate dynamics SQI) with its demo, and a signal quality check of PhysioNet Challenge 2023 EEG/ECG records |
| [`wfdb-read-write/`](wfdb-read-write/README.md) | Comparison of WFDB read/write tools (WFDB C tools, the WFDB MATLAB toolbox and wfdb-python), with modified copies of `mat2wfdb`/`rdsamp` (WFDB toolbox) and of wfdb-python's `_signal.py` |

Functions moved here from the toolbox say why in their help (a TODO note) and in
[`../docs/language_gaps.csv`](../docs/language_gaps.csv). A function moves to
the toolbox (`matlab/`, `python/src/oset/`) once it is finished, documented, ported to both languages
and tested (see `../tests/README.md`).

Some research scripts need external tools or data that are not in the repository (private
records are read from `datasets/test-data/` through `test_data_path`): `wfdb-read-write/` (the
WFDB tools; its quantization helper is now the toolbox function `data_scaling_quantization`,
`oset.io`), `ecg-smoothness-priors/ReadData.m` (private PhysioNet folders read through `rdsamp`)
and `signal-quality/test_sqi_hr_dynamics.m` (a local heart-rate file).

The unit tests of `saturation_recovery` run from its folder: `test_saturation_recovery_unit.m`
(MATLAB) and `python -m pytest test_saturation_recovery_unit.py` (Python).
