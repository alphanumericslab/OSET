# Provenance of the stored reference cases

Each file `<function>/<case>.mat` holds a call (args and kwargs) and the output of that call.

**Args.** The inputs are recorded by `make_python_reference.py` (`ecg_reference_cases.run_case`) from the analysis
chain of OSET main 44e8ae7, with NumPy 2.5.5, SciPy 1.18.1 and Python 3.15.2 on macOS 26.6.1 arm64. This is the
interpreter of the ecg-diagnosis project. Each function of that chain gives bitwise the same output as its original
in ecg-diagnosis, the fixed copy under `oset/python/src/oset/contrib` at ecg-diagnosis 23b26c4.

**Outputs.** Every output is f(stored args), computed in the reference environment: NumPy 2.2.6, SciPy 1.15.3 and
Python 3.10.13 on macOS 26.6.1 arm64, the interpreter of the OSET gate. In that environment every stored call
reproduces its output bitwise. The ecg-diagnosis copies of the functions also give these outputs bitwise, from the
same args, in both environments. The exception is `vcg_construction`, an OSET function with no copy there.

**Other environments.** With NumPy 2.5.5 / SciPy 1.18.1 (the ecg-diagnosis interpreter), 455 of the 482 stored
calls are bitwise equal (counted on OSET main 2b16e77a, 471 calls, 444 bitwise, plus the nine cases of the 3b
follow-up, `ecg_morphology_qrs_12lead/ecg_0006_no_v5`, `beat_classify_12lead/ecg_0006_no_lead_present` and the seven
of `fusion_blue`, `fusion_blue_fit` and `fusion_blue_load`, `beat_classify_12lead/ecg_0006_artifact_derived_only`
(ecg-diagnosis RQ-955) and `sqi_ecg_12lead/ecg_0006_mains_only_v3` (ecg-diagnosis RQ-949), recorded in that
interpreter and bitwise equal in both). The other 27 differ by
at most 1.5e-12 of the largest |expected| of the array. One exception is the least-squares fit of
`half_gaussian_bounds/ecg_0006_II_t_nls_to_minimum`, which differs by 5.2e-6 uV (3.8e-8 relative). The largest
difference per function, over the arrays of its outputs (max |difference| over the array, and that divided by the
array's max |expected|), is:

| Function | Cases | Max abs difference | Of max\|expected\| |
|---|---|---|---|
| `ecg_prefilter_diagnostic` | 6 | 5.6e-10 | 3.3e-13 |
| `ecg_delineate_12lead` | 5 | 2.2e-10 | 1.6e-13 |
| `atrial_activity_12lead` | 3 | 8.2e-11 | 3.8e-13 |
| `atrial_peak_detect` | 3 | 6.7e-11 | 1.5e-12 |
| `ecg_delineate_avg_beat` | 4 | 5.7e-13 | 8.4e-16 |
| `ecg_delineate_per_beat_median` | 1 | 7.1e-15 | 1.4e-17 |
| `masked_lag_correlation` | 3 | 3.6e-15 | 4.5e-15 |
| `sqi_beat_snr` | 1 | 7.1e-15 | 3.2e-16 |
| `half_gaussian_bounds` | 1 | 5.2e-6 | 3.8e-8 |

`ecg_delineate_fusion_bayes` is bitwise equal in both environments (all its cases); before the fusion was rebuilt on
`fusion_blue` (step 4a) one case, `estimates_cardiologists`, differed by 7.1e-15. The counts were made by repeating
every stored call in the ecg-diagnosis interpreter and comparing with the stored output (`stored_reference.compare`,
exact). The earlier totals (421 of 437, 16 differing) were counted when there were 437 stored calls.

The two `ecg_prefilter_diagnostic/synthetic_mains50_auto_harmonics2_*` cases (50 Hz mains and its second
harmonic, detected automatically, at fs 500 Hz and 257.3 Hz) were recorded later in the same way: args from the
ecg-diagnosis interpreter, outputs recomputed with `--from-stored-calls` in the reference environment. Between the two
environments they differ by at most 1.3e-10 uV (1.1e-13 of the largest |expected|).

The `ecg_features_12lead` cases (migration step 4b) were recorded in the same way. All but one run the whole
12-lead chain (filters, delineation, fusion) inside the stored call, so between the two environments their values
differ by up to 4.3e-11 of the value: the average beats' filter rounding (about 1e-10 uV) carried into the
amplitudes. The case given its delineation (`lbbb_synthetic_given_delineation`) differs by at most 3.3e-15. In the
reference environment every one is bitwise.

`ecg_features_12lead` (2026-12-23, the 12SL measurement-matrix keys and the MATLAB port): the outputs of the nine
cases above were recomputed from their stored calls (`--from-stored-calls`) for the new keys; every earlier key is
bitwise its previous value. The ten new cases (`ecg_0009`, `ecg_0006_250hz`, `ecg_0006_short`, `ecg_0006_no_v5`,
`no_p_synthetic`, `lbbb_synthetic`, `av_block_synthetic`, `ecg_0006_fused_wavedet_exclude`,
`ecg_0006_priors_earliest`, `ecg_0006_given_full_delineation`) were recorded in the reference environment, args and
outputs from one run.

`python/tests/unit/test_stored_references.py` therefore repeats the stored calls within 1e-11 of the largest
|expected| of each array. The NLS case keeps its own solver tolerance.

`vcg_construction` (item 68, 2026-12-22): the outputs of `ecg_0006_lead_vectors`, `ecg_0007_lead_vectors` and
`lead_vectors_custom` were recomputed from their stored calls (`--from-stored-calls`) for the new default method. The
five new cases reuse stored args: `*_lead_vectors_legacy` and `lead_vectors_custom_legacy` are the calls of those three
cases with `legacy=True`, whose outputs are bitwise the previous stored outputs; `*_quasi_orthogonal` are the calls of
`*_kors` with `method="quasi_orthogonal"`.

**Regenerating.** The outputs were recomputed in the reference environment with `make_python_reference.py
--from-stored-calls`, which keeps the args and rewrites only the outputs that change. A full run of
`make_python_reference.py` records args and outputs together from one run. The args then come from the chain in the
interpreter that runs it. In the reference environment, the args of 266 files would change in their last digits, by
up to 5.6e-10 uV. If you do a full run, update the args line above.
