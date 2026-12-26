# OSET eeg: MATLAB

Electroencephalogram processing: artifact removal, event-related potentials and functional connectivity (phase locking value, coherence).

Every function has the same name, argument order and outputs in MATLAB (`matlab/tools/eeg/`) and Python (`oset.eeg`); exceptions are listed in [docs/language_gaps.csv](../../../docs/language_gaps.csv). Multichannel data are channels x samples; indexes are 1-based in MATLAB and 0-based in Python.

Location: `matlab/tools/eeg/`.

Run `setup_oset` (in `matlab/`) once to put the toolbox, with all its subfolders, on the path (it saves the path; `setup_oset('nosave')` for the current session only, as the tests and development sessions do); `help <function>` shows the documentation of each function. The subfolders mirror the Python subpackages.

## Subpackages (5)

| Subpackage | Content | Functions |
|---|---|---|
| [`artifacts/`](artifacts/) | EOG and other artifact removal | 1 |
| [`connectivity/`](connectivity/) | Functional connectivity: phase locking value and coherence | 5 |
| [`erp/`](erp/) | Event-related potentials: trial synchronization, averaging and quantification | 5 |
| [`modeling/`](modeling/) | Synthetic EEG | 1 |
| [`phase/`](phase/) | Instantaneous phase, frequency and amplitude (Hilbert, Z-PPP and TFP methods) and phase features | 7 |

## artifacts/ (1)

| Function | Description | MATLAB | Python | Examples | Match | Authors |
|---|---|---|---|---|---|---|
| `eog_canceller_nsca` | Removes ocular (EOG) artifacts from multichannel EEG by iterative nonstationary component analysis (NSCA) | [eog_canceller_nsca.m](artifacts/eog_canceller_nsca.m) | [x](../../../python/src/oset/eeg/artifacts/eog_canceller_nsca.py) | [nb](../../../python/notebooks/eeg/example_eog_cancel_erp_ext_rwa.ipynb) · [m](../../examples/eeg/example_eog_cancel_erp_ext_rwa.m) | numerical (<= 1e-12) | Reza Sameni |

## connectivity/ (5)

| Function | Description | MATLAB | Python | Examples | Match | Authors |
|---|---|---|---|---|---|---|
| `plv_phase_seq` | Pairwise phase locking value (PLV) of instantaneous phase sequences | [plv_phase_seq.m](connectivity/plv_phase_seq.m) | [x](../../../python/src/oset/eeg/connectivity/plv_phase_seq.py) | [nb](../../../python/notebooks/eeg/example_plv.ipynb) · [m](../../examples/eeg/example_plv.m) | numerical (<= 1e-12) | Esmaeil Seraj, Karthiga Mahalingam, Reza Sameni |
| `plv_raw_sig` | Phase locking value (PLV) of multichannel signals (or of two signals) at one frequency, from the raw signals | [plv_raw_sig.m](connectivity/plv_raw_sig.m) | [x](../../../python/src/oset/eeg/connectivity/plv_raw_sig.py) | [nb](../../../python/notebooks/eeg/example_plv.ipynb) · [m](../../examples/eeg/example_plv.m) | numerical (<= 1e-12) | Esmaeil Seraj, Reza Sameni |
| `pw_coherence` | Pairwise magnitude squared coherence (MSC) of EEG channels in 1-s steps around the movement onset | [pw_coherence.m](connectivity/pw_coherence.m) | [x](../../../python/src/oset/eeg/connectivity/pw_coherence.py) | [nb](../../../python/notebooks/eeg/example_eeg_connectivity.ipynb) · [m](../../examples/eeg/example_eeg_connectivity.m) | numerical (<= 1e-12) | Esmaeil Seraj, Karthiga Mahalingam, Reza Sameni |
| `pw_plv` | Pairwise phase locking value (PLV) of EEG channels in 1-s steps around the movement onset | [pw_plv.m](connectivity/pw_plv.m) | [x](../../../python/src/oset/eeg/connectivity/pw_plv.py) | [nb](../../../python/notebooks/eeg/example_eeg_connectivity.ipynb) · [m](../../examples/eeg/example_eeg_connectivity.m) | numerical (<= 1e-12) | Esmaeil Seraj, Karthiga Mahalingam, Reza Sameni |
| `tc_plv` | Time course of the phase locking value (PLV) between EEG channels in 1-s steps around the movement onset | [tc_plv.m](connectivity/tc_plv.m) | [x](../../../python/src/oset/eeg/connectivity/tc_plv.py) | [nb](../../../python/notebooks/eeg/example_eeg_connectivity.ipynb) · [m](../../examples/eeg/example_eeg_connectivity.m) | numerical (<= 1e-12) | Esmaeil Seraj, Karthiga Mahalingam, Reza Sameni |

## erp/ (5)

| Function | Description | MATLAB | Python | Examples | Match | Authors |
|---|---|---|---|---|---|---|
| `erp_extractor_rwa` | Event-related potential (ERP) extraction by robust weighted synchronous averaging | [erp_extractor_rwa.m](erp/erp_extractor_rwa.m) | [x](../../../python/src/oset/eeg/erp/erp_extractor_rwa.py) | [nb](../../../python/notebooks/eeg/example_erp_extractor_rwa.ipynb) · [m](../../examples/eeg/example_erp_extractor_rwa.m) | numerical (<= 1e-12) | Reza Sameni |
| `erp_quantification` | ERP quantification: areas of the event-related desynchronization (ERD) and synchronization (ERS) events relative to a reference period | [erp_quantification.m](erp/erp_quantification.m) | [x](../../../python/src/oset/eeg/erp/erp_quantification.py) | [nb](../../../python/notebooks/eeg/example_erp_analysis.ipynb) · [m](../../examples/eeg/example_erp_analysis.m) | numerical (<= 1e-12) | Esmaeil Seraj, Karthiga Mahalingam, Reza Sameni |
| `trigger_avg_erp` | Trigger-averaged ERP time course (band power) of an EEG rhythm around the movement onset | [trigger_avg_erp.m](erp/trigger_avg_erp.m) | [x](../../../python/src/oset/eeg/erp/trigger_avg_erp.py) | [nb](../../../python/notebooks/eeg/example_erp_analysis.ipynb) · [m](../../examples/eeg/example_erp_analysis.m) | numerical (<= 1e-12) | Esmaeil Seraj, Karthiga Mahalingam, Reza Sameni |
| `trigger_avg_tf_erp` | Trigger-averaged time-frequency power map of the EEG around the movement onset (STFT, CWT or narrow-band channels) | [trigger_avg_tf_erp.m](erp/trigger_avg_tf_erp.m) | [x](../../../python/src/oset/eeg/erp/trigger_avg_tf_erp.py) | [nb](../../../python/notebooks/eeg/example_erp_analysis.ipynb) · [m](../../examples/eeg/example_erp_analysis.m) | numerical (<= 1e-12) | Esmaeil Seraj, Karthiga Mahalingam, Reza Sameni |
| `trigger_synch` | Synchronizes EEG (and EMG) trials on their movement onsets | [trigger_synch.m](erp/trigger_synch.m) | [x](../../../python/src/oset/eeg/erp/trigger_synch.py) | [nb](../../../python/notebooks/eeg/example_erp_time_frequency.ipynb) · [m](../../examples/eeg/example_erp_time_frequency.m) | exact | Esmaeil Seraj, Karthiga Mahalingam, Reza Sameni |

## modeling/ (1)

| Function | Description | MATLAB | Python | Examples | Match | Authors |
|---|---|---|---|---|---|---|
| `eeg_gen_ar` | Synthetic EEG from the autoregressive (AR) models of consecutive windows of a real EEG | [eeg_gen_ar.m](modeling/eeg_gen_ar.m) | [x](../../../python/src/oset/eeg/modeling/eeg_gen_ar.py) | [nb](../../../python/notebooks/eeg/example_eeg_gen_ar.ipynb) · [m](../../examples/eeg/example_eeg_gen_ar.m) | numerical (<= 1e-12) | Esmaeil Seraj, Reza Sameni |

## phase/ (7)

| Function | Description | MATLAB | Python | Examples | Match | Authors |
|---|---|---|---|---|---|---|
| `phase_est` | Instantaneous phase, frequency and envelope of a signal in one band by the transfer function perturbation (TFP) method | [phase_est.m](phase/phase_est.m) | [x](../../../python/src/oset/eeg/phase/phase_est.py) | [nb](../../../python/notebooks/eeg/tutorial_eeg_phase_analysis.ipynb) · [m](../../examples/eeg/example_erp_time_frequency.m) | numerical (<= 1e-12) | Esmaeil Seraj, Karthiga Mahalingam, Reza Sameni |
| `phase_est_tfp` | Instantaneous phase, frequency and amplitude of a signal in one band by the transfer function perturbation (TFP) method | [phase_est_tfp.m](phase/phase_est_tfp.m) | [x](../../../python/src/oset/eeg/phase/phase_est_tfp.py) | [nb](../../../python/notebooks/eeg/example_eeg_phase_estimation.ipynb) · [m](../../examples/eeg/example_eeg_phase_estimation.m) | numerical (<= 1e-12) | Esmaeil Seraj, Reza Sameni |
| `phase_est_trad` | Instantaneous phase, frequency and amplitude of a signal in 1-Hz-spaced narrow bands (1 to max_f Hz) by the conventional analytic-signal approach | [phase_est_trad.m](phase/phase_est_trad.m) | [x](../../../python/src/oset/eeg/phase/phase_est_trad.py) | [nb](../../../python/notebooks/eeg/example_eeg_phase_estimation.ipynb) · [m](../../examples/eeg/example_eeg_phase_estimation.m) | numerical (<= 1e-12) | Esmaeil Seraj, Reza Sameni |
| `phase_est_zppp` | Instantaneous phase, frequency and amplitude of a signal in 1-Hz-spaced narrow bands (1 to max_f Hz) by the zero-pole perturbation phase estimation method (Z-PPP) | [phase_est_zppp.m](phase/phase_est_zppp.m) | [x](../../../python/src/oset/eeg/phase/phase_est_zppp.py) | [nb](../../../python/notebooks/eeg/example_eeg_phase_estimation.ipynb) · [m](../../examples/eeg/example_eeg_phase_estimation.m) | numerical (<= 1e-5) | Esmaeil Seraj, Reza Sameni |
| `phase_features` | Phase features of one or two phase sequences: instantaneous frequency and phase resetting, phase shift and phase locking events | [phase_features.m](phase/phase_features.m) | [x](../../../python/src/oset/eeg/phase/phase_features.py) | [nb](../../../python/notebooks/eeg/example_eeg_phase_features.ipynb) · [m](../../examples/eeg/example_eeg_phase_features.m) | exact | Esmaeil Seraj, Reza Sameni |
| `phase_features_multi_ch` | Phase difference features of two signals at one frequency: phase resetting, phase shift and phase locking events, phase difference and its variation | [phase_features_multi_ch.m](phase/phase_features_multi_ch.m) | [x](../../../python/src/oset/eeg/phase/phase_features_multi_ch.py) | [nb](../../../python/notebooks/eeg/example_eeg_phase_features.ipynb) · [m](../../examples/eeg/example_eeg_phase_features.m) | numerical (<= 1e-12) | Esmaeil Seraj, Reza Sameni |
| `phase_features_single_ch` | Phase features of a signal at one frequency: instantaneous frequency and phase resetting, phase shift and phase locking events | [phase_features_single_ch.m](phase/phase_features_single_ch.m) | [x](../../../python/src/oset/eeg/phase/phase_features_single_ch.py) | [nb](../../../python/notebooks/eeg/example_eeg_phase_features.ipynb) · [m](../../examples/eeg/example_eeg_phase_features.m) | numerical (<= 1e-12) | Esmaeil Seraj, Reza Sameni |

**Match** is the agreement between the MATLAB and Python versions over the parity tests (`tests/reference`): *exact* (bit-identical outputs in every parity case), *numerical (<= tol)* (largest relative difference, relative to the largest value of the output; *Python references*: the MATLAB port replays the stored calls of the Python reference cases, `tests/reference/python_data*/`), *via example <name>: <level>* (the function has no parity case: the level is that of the variables compared in a paired example that calls it, which are the results of the whole script; *exact* there means that every compared variable is bit-identical), *partial*, *MATLAB only*, *Python only* or *not compared* (plots, file I/O, functions without a parity case). The levels are measured in the reference environment (the NumPy and SciPy versions named in `tests/reference/python_data/ORIGIN.md`); with other versions the last digits, and so a level next to a boundary, can differ. **Examples** links the first Python notebook (*nb*) and the first MATLAB example (*m*) that use the function; all of them are listed in the [function gallery](../../../docs/function-gallery.md). **Authors** are those of the Authors sections of the MATLAB help and the Python docstring.

*Generated by `devtools/folder_readmes.py` from the function headers and `devtools/function_index.csv`; do not edit by hand.*
