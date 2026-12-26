# TODO: open issues and planned changes

The changes, fixes and checks that are known but not yet done. Released versions are fixed: an item is
done in a later release, never patched in place. When an item is done, its row moves to
[Done](#done) with the version that includes it, and the change is listed in the
[CHANGELOG](../CHANGELOG.md).

**Release column.** *minor* (5.x): a fix or addition that keeps the published results and signatures
(a changed result only where the old one was an error); *major* (6.0): a change of published
results, default behavior or signatures. Unless stated, every item concerns both MATLAB and Python,
and its fix must change both in the same way.

**Sources.** *review*: the independent pre-release review of 24 December 2026; *review 5.1.0*: the
function-by-function review of 25 December 2026, whose fixes are version 5.1.0; *help*: the TODO
section in the function's help (MATLAB) or docstring (Python), where the item is described in full;
*benchmark*: the benchmark reports in [benchmarks/](../benchmarks/README.md); *example*: the example named in the item.

## Algorithms

| ID | Area | Item | Source | Release |
|---|---|---|---|---|
| T01 | LSIM-Deli (`ecg_delineate_lsim`, `ecg_delineate_lsim_long`) | A failed LSIM decoding (NaN) becomes the last sample of its search window, with no flag, so it cannot be told apart from a boundary found there. Candidate: keep a validity mask and return NaN or a flagged imputation. | help, review 18 | major |
| T02 | LSIM-Deli | The P-wave amplitude score is not symmetric in the wave polarity: the polarity sign multiplies the amplitude minus the threshold, so small inverted P waves always score 1. Candidate: apply the sign to the amplitude first, or a polarity-free measure; test a waveform and its negation. | help, review 18 | major |
| T03 | LSIM-Deli | Edge beats: the first and last R peaks get quality 0 and are dropped; the next beats copy their neighbors' R-relative offsets, so 4 beats per record are not delineated (large on 10-s records); `positions["R"]` returns the input R peaks while the other points use the re-located ones. | help, review 18 | major |
| T04 | LSIM-Deli | With `flag_post_processing = 1` the QRS onsets are read before `regularize_interval` and the offsets after it. | help | major |
| T05 | LSIM-Deli | The fuzzy c-means initialization draws from the global random stream: results depend on what ran before in the process (call `rng(seed)` first). Candidate: a local seeded stream. | help | major |
| T06 | LSIM-Deli | The noisy-P flag measures the P-extremum jitter over all beats, not over the beat's cluster (the per-cluster variant gave no accuracy difference). | help | major |
| T07 | LSIM-Deli | The QRS-onset guard indexes the features with invalid samples; unreachable through the public interface. | help | minor |
| T08 | LSIM-Deli | The T end is on average 10 ms early against the QT Database annotations (`example_lsim_building_blocks`). | example | major |
| T09 | `gmm_pdf`, `gmm_pdf_fast` | Missing values: `gmm_pdf` raises when every dimension of an observation is missing; `gmm_pdf_fast` keeps a factor 1/sqrt(2 pi) per missing scalar instead of marginalizing it (log-likelihood lowered by 0.919 per missing scalar, AIC and BIC raised by 1.838; normalized state probabilities unchanged for a shared missingness pattern). Define one policy and test both against the same marginal densities. | help, review 18 | major |
| T10 | `em_lsim` | The covariance repair skips a matrix with a single non-positive eigenvalue; the stored best model is one M-step ahead of the iteration with the largest log-likelihood; `extra.plot` and `extra.check_convergence` are required (no defaults). | help, review 18 | major |
| T11 | `fuzzy_c_means` | The behavior for a cluster whose total membership is zero is not specified. | review 17 | minor |
| T13 | `ecg_gen_from_phase` | Return the analytic Jacobians to speed up the least-squares fits. | help | minor |
| T14 | R-peak detection pipeline (`ecg_delineate_12lead`) | On the four paced MIT-BIH records the pipeline's R peaks have a robust bias of +73.6 ms against the beat labels (the likelihood detectors: -11.1 to -5.6 ms); cause not analyzed. | benchmark | minor |
| T24 | `emg_quantification` | The ECG removal subtracts the smoothed 1–30 Hz component of each trial, EMG content of that band included. Candidate: a template or adaptive ECG canceller that keeps the low-frequency EMG. | review 5.1.0 | major |
| T25 | `sqi_pseudo_periodicity`, `sqi_multi_matched_filter` | In the all-channel methods of `sqi_pseudo_periodicity` ('GEVD', 'TRACE', 'EVD' and the legacy ones) a NaN sample in one channel makes the index of every channel NaN (excluding the channel from the covariances is a change of method). `sqi_multi_matched_filter`: the second score is Inf with a single beat block, which ranks first. | review 5.1.0 | minor |
| T26 | `notch_filter_cls` | An SVD is computed and not used. | review 5.1.0 | minor |
| T27 | `ecg_den_phase_domain_gp` (Python), `ecg_den_seg_wise_smoother_adaptive` | `ecg_den_phase_domain_gp` raises `IndexError` in Python for a record with a single R peak. `ecg_den_seg_wise_smoother_adaptive` (MATLAB) reads a column vector as one-sample channels; with a forgetting factor of 0 the adaptive smoothers keep the initial factor for the whole record. | review 5.1.0 | minor |
| T28 | `ecg_den_ekf_smoother` (Python) | Raises `LinAlgError` in the smoother pass when an a-priori covariance is exactly singular (P0 = 0 with a rank-one Q), where MATLAB only warns. Define one behavior. | review 5.1.0 | minor |
| T29 | `gmm_pdf_fast`, `em_lsim` | Cross-channel cancellation of the padded component slots and the parameter count of AIC/BIC (described in the function documentation; LSIM family). | help | major |
| T30 | Gaussian-fit QT functions (`qt_analysis_gaussian_fit`, `qt_int_gaus_fit`) | Tuning values are fixed inside the functions (detector settings, initial kernel widths, level and baseline windows); making them inputs needs an interface decision, since the positional forms are read by count. | review 5.1.0 | minor |
| T31 | `ecg_delineate_12lead` | Delineate a chosen subset of beats of an already processed record (`ecg_delineate_12lead_beats(res, beats)`), without repeating the filtering, detection and clustering. | users | major |
| T32 | `hrv` | Add the HRV triangular index and TINN; the error messages differ in wording between MATLAB and Python. | review 5.1.0 | minor |
| T33 | `extract_ecg_features` | At a sampling frequency of 100 Hz no mains notch lies below fs/2, so the function cannot run with a notch; add an option to skip it. | review 5.1.0 | minor |
| T34 | `vcg_loop_alignment`, `peak_det_matched_filter_segment` | `vcg_loop_alignment`: an all-zero moving segment gives gain 0 and a finite residual, so such a shift can still be selected. `peak_det_matched_filter_segment`: an all-zero template divides by the template power (NaN output). | review 5.1.0 | minor |
| T35 | `ecg_morphology_st_t_12lead`, 12-lead detections | A lead whose T window is shorter than `t_min_samples` has no T height (no fallback to the plain extremum). The Python detections helper rounds half to even where MATLAB rounds half away from zero (no difference reproduced). | review 5.1.0 | minor |
| T36 | `ecg_morphology_qrs_12lead` (RS interval) | With `qrs_window = 'union'` (the default) the RS interval of a precordial lead starts at the earlier of the lead's and the global QRS onset, not strictly at the lead's own R-wave onset (`qrs_window = 'lead'` gives it). Decide whether the RS interval is always measured from the lead's own onset. | review 5.1.0 | minor |
| T37 | `ecg_delineate_wavedet` against Martínez et al. 2004 | Four Table III checks of `test_benchmarks_smoke.py::test_wavedet_reproduces_martinez_2004` fail (P onset early on six records, P end two samples early, QRS onset bias); cause open. | benchmark | minor |
| T38 | Benchmarks | Noise stress test (R peaks): the partial last noisy segment (about 66 s) of each NSTDB record is not scored; score it in the next full run (changes every noise-stress number). `run_all --from-archive` does not pass the sealed run to `ecg-wavedet-variants/implementations` (run by hand with `--test-run`). Archive export: `ref_time_ms` of the LUDB lead tables is offset from the across-lead tables. Optional: a guarded across-lead T-end reference (80 ms T-peak grouping) as a sensitivity row of `ludb_across`. | review 5.1.0 | minor |

## Language gaps

The functions whose MATLAB and Python versions differ (a missing option or a numerically different
solver) are listed with their reasons in [language_gaps.csv](language_gaps.csv); the rows with status
*partial* are open (for example the `DESIGN_FILTER` option of `spectral_component_analysis_bp`, the
`lsqnonlin` fits of the QT Gaussian models, `em_lsim` without an initial model).

## Packaging and documentation

| ID | Area | Item | Source | Release |
|---|---|---|---|---|
| T15 | Python package | Choose the PyPI distribution name (the name `oset` belongs to an unrelated package), then publish; until then OSET installs from source. The relative links of `python/README.md` must become absolute before it is shown on a package index page. | maintainers | minor |
| T16 | Bibliography | Five entries remain undated (`glasgow12lead`, `aami_ec11`, `mathworks_matfile`, `numpydocs`, `scipydocs`); add the dates or access dates once verified. | review 15 | minor |
| T17 | Test data | The PhysioNet HRF test files (`datasets/test-data/physionet-hrf/timeseries_1PVC*.txt`) are not in the repository; three HRF tests are skipped without them. | review | minor |

## Testing infrastructure

| ID | Area | Item | Source | Release |
|---|---|---|---|---|
| T18 | MATLAB | A native MATLAB CI job (unit tests, parity, examples), or a versioned release log of these runs. | review | minor |
| T19 | Installation | Install the wheel and the sdist in fresh environments on the oldest and newest supported Python, and MATLAB on a clean path, on each platform; check legacy and new names differing only in case (for example `PiCA`, `pica`). | review | minor |
| T20 | Notebooks | Run the public notebooks in fresh Jupyter kernels in CI (they run headless today) and review the long BSS demonstrations' run time. | review | minor |
| T39 | Deprecated wrappers | 25 deprecated MATLAB wrappers are checked for existence and help only, not executed. | review 5.1.0 | minor |
| T40 | C++ | The C++ tests are run by hand (`cpp/README.md`); add them to the release runs of T18. | review 5.1.0 | minor |
| T41 | Parity | No parity case for `ecg_delineate_wavedet`; the references of two functions do not regenerate bit for bit; some example variables differ in name between the MATLAB and Python versions; a stale `sca_bp` case name in `matlab_parity.csv`. | review 5.1.0 | minor |
| T42 | Review citations | Unit-test comments and the two fusion calibration files (written by `bayes_calibrate.py`) still cite internal review items ("matlab_issues item N", "RQ-N"); replace them by plain descriptions. | review 5.1.0 | minor |

## Experimental code (`under-development/`)

Not part of the release; listed so they are not forgotten.

| ID | Area | Item | Source |
|---|---|---|---|
| T21 | `ml-ready-data-structure` | `merge_json_files.ipynb` needs its upstream files and output folder; `Generate_MD5_Checksum.ipynb` needs local signal files (document the run order, add a small redistributable fixture). | review |
| T22 | `wfdb-read-write`, `saturation-recovery` | Rename their `test_` notebooks (`test_` is reserved for tests) when they leave `under-development/`. | maintainers |
| T23 | `under-development/` | The TODO notes in its scripts (`saturation-recovery`, `signal-quality`, `data-driven-gp-filter`). | help |

## Done

| ID | Item | Release |
|---|---|---|
| T12 | `data_scaling_quantization`: a NaN sample is written as the reserved missing-sample code in both languages. | 5.1.0 |
