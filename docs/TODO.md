# TODO: open issues and planned changes

The changes, fixes and checks that are known but not yet done. Released versions are fixed: an item is
done in a later release, never patched in place. When an item is done, its row moves to
[Done](#done) with the version that includes it, and the change is listed in the
[CHANGELOG](../CHANGELOG.md).

**Release column.** *minor* (5.x): a fix or addition that keeps the published results and signatures
(a changed result only where the old one was an error); *major* (6.0): a change of published
results, default behaviour or signatures. Unless stated, every item concerns both MATLAB and Python,
and its fix must change both in the same way.

**Sources.** *review*: the independent pre-release review of 24 December 2026; *help*: the TODO
section in the function's help (MATLAB) or docstring (Python), where the item is described in full;
*benchmark*: the benchmark reports in [benchmarks/](../benchmarks/README.md); *example*: the example named in the item.

## Algorithms

| ID | Area | Item | Source | Release |
|---|---|---|---|---|
| T01 | LSIM-Deli (`ecg_delineate_lsim`, `ecg_delineate_lsim_long`) | A failed LSIM decoding (NaN) becomes the last sample of its search window, with no flag, so it cannot be told apart from a boundary found there. Candidate: keep a validity mask and return NaN or a flagged imputation. | help, review 18 | major |
| T02 | LSIM-Deli | The P-wave amplitude score is not symmetric in the wave polarity: the polarity sign multiplies the amplitude minus the threshold, so small inverted P waves always score 1. Candidate: apply the sign to the amplitude first, or a polarity-free measure; test a waveform and its negation. | help, review 18 | major |
| T03 | LSIM-Deli | Edge beats: the first and last R peaks get quality 0 and are dropped; the next beats copy their neighbours' R-relative offsets, so 4 beats per record are not delineated (large on 10-s records); `positions["R"]` returns the input R peaks while the other points use the re-located ones. | help, review 18 | major |
| T04 | LSIM-Deli | With `flag_post_processing = 1` the QRS onsets are read before `regularize_interval` and the offsets after it. | help | major |
| T05 | LSIM-Deli | The fuzzy c-means initialization draws from the global random stream: results depend on what ran before in the process (call `rng(seed)` first). Candidate: a local seeded stream. | help | major |
| T06 | LSIM-Deli | The noisy-P flag measures the P-extremum jitter over all beats, not over the beat's cluster (the per-cluster variant gave no accuracy difference). | help | major |
| T07 | LSIM-Deli | The QRS-onset guard indexes the features with invalid samples; unreachable through the public interface. | help | minor |
| T08 | LSIM-Deli | The T end is on average 10 ms early against the QT Database annotations (`example_lsim_building_blocks`). | example | major |
| T09 | `gmm_pdf`, `gmm_pdf_fast` | Missing values: `gmm_pdf` raises when every dimension of an observation is missing; `gmm_pdf_fast` keeps a factor 1/sqrt(2 pi) per missing scalar instead of marginalizing it (absolute likelihoods, AIC and BIC lowered; normalized state probabilities unchanged for a shared missingness pattern). Define one policy and test both against the same marginal densities. | help, review 18 | major |
| T10 | `em_lsim` | The covariance repair skips a matrix with a single non-positive eigenvalue; the stored best model is one M-step ahead of the iteration with the largest log-likelihood; `extra.plot` and `extra.check_convergence` are required (no defaults). | help, review 18 | major |
| T11 | `fuzzy_c_means` | The behaviour for a cluster whose total membership is zero is not specified. | review 17 | minor |
| T12 | `data_scaling_quantization` | A NaN sample becomes 0 in MATLAB and an unspecified integer in Python: map it to the reserved missing code in both. | review 16 | minor |
| T13 | `ecg_gen_from_phase` | Return the analytic Jacobians to speed up the least-squares fits. | help | minor |
| T14 | R-peak detection pipeline (`ecg_delineate_12lead`) | On the four paced MIT-BIH records the pipeline's R peaks have a robust bias of +73.6 ms against the beat labels (the likelihood detectors: -11.1 to -5.6 ms); cause not analysed. | benchmark | minor |

## Language gaps

The functions whose MATLAB and Python versions differ (a missing option or a numerically different
solver) are listed with their reasons in [language_gaps.csv](language_gaps.csv); the rows with status
*partial* are open (for example the `DESIGN_FILTER` option of `spectral_component_analysis_bp`, the
`lsqnonlin` fits of the QT Gaussian models, `em_lsim` without an initial model).

## Packaging and documentation

| ID | Area | Item | Source | Release |
|---|---|---|---|---|
| T15 | Python package | Choose the PyPI distribution name (the name `oset` belongs to an unrelated package), then publish; until then OSET installs from source. | maintainers | minor |
| T16 | Bibliography | Five entries remain undated (`glasgow12lead`, `aami_ec11`, `mathworks_matfile`, `numpydocs`, `scipydocs`); add the dates or access dates once verified. | review 15 | minor |
| T17 | Test data | The PhysioNet HRF test files (`datasets/test-data/physionet-hrf/timeseries_1PVC*.txt`) are not in the repository; three HRF tests are skipped without them. | review | minor |

## Testing infrastructure

| ID | Area | Item | Source | Release |
|---|---|---|---|---|
| T18 | MATLAB | A native MATLAB CI job (unit tests, parity, examples), or a versioned release log of these runs. | review | minor |
| T19 | Installation | Install the wheel and the sdist in fresh environments on the oldest and newest supported Python, and MATLAB on a clean path, on each platform; check legacy and new names differing only in case (for example `PiCA`, `pica`). | review | minor |
| T20 | Notebooks | Run the public notebooks in fresh Jupyter kernels in CI (they run headless today) and review the long BSS demonstrations' run time. | review | minor |

## Experimental code (`under-development/`)

Not part of the release; listed so they are not forgotten.

| ID | Area | Item | Source |
|---|---|---|---|
| T21 | `ml-ready-data-structure` | `merge_json_files.ipynb` needs its upstream files and output folder; `Generate_MD5_Checksum.ipynb` needs local signal files (document the run order, add a small redistributable fixture). | review |
| T22 | `wfdb-read-write`, `saturation-recovery` | Rename their `test_` notebooks (`test_` is reserved for tests) when they leave `under-development/`. | maintainers |
| T23 | `under-development/` | The TODO notes in its scripts (`saturation-recovery`, `signal-quality`, `data-driven-gp-filter`). | help |

## Done

None yet. A finished item moves here as a row of a table with its ID, the item and the release that includes it.
