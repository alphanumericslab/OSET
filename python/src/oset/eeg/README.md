# OSET eeg: Python

Electroencephalogram processing: artifact removal, event-related potentials and functional connectivity (phase locking value, coherence).

Every function has the same name, argument order and outputs in MATLAB (`matlab/tools/eeg/`) and Python (`oset.eeg`); exceptions are listed in [docs/language_gaps.csv](../../../../docs/language_gaps.csv). Multichannel data are channels x samples; indexes are 1-based in MATLAB and 0-based in Python.

Location: `oset.eeg` (`python/src/oset/eeg/`).

```python
from oset.eeg.modeling import eeg_gen_ar  # subpackage
from oset.eeg import eeg_gen_ar  # the same function, domain level
help(eeg_gen_ar)  # numpydoc documentation
```

## Subpackages (5)

| Subpackage | Content | Functions |
|---|---|---|
| [`oset.eeg.artifacts`](artifacts/) | EOG and other artifact removal | 1 |
| [`oset.eeg.connectivity`](connectivity/) | Functional connectivity: phase locking value and coherence | 5 |
| [`oset.eeg.erp`](erp/) | Event-related potentials: trial synchronization, averaging and quantification | 5 |
| [`oset.eeg.modeling`](modeling/) | Synthetic EEG | 1 |
| [`oset.eeg.phase`](phase/) | Instantaneous phase, frequency and amplitude (Hilbert, Z-PPP and TFP methods) and phase features | 7 |

## oset.eeg.artifacts (1)

| Function | Description | MATLAB | Python | Examples | Match | Authors |
|---|---|---|---|---|---|---|
| `eog_canceller_nsca` | Removes ocular (EOG) artifacts from multichannel EEG by iterative nonstationary component analysis (NSCA) | [x](../../../../matlab/tools/eeg/artifacts/eog_canceller_nsca.m) | [eog_canceller_nsca.py](artifacts/eog_canceller_nsca.py) | [nb](../../../notebooks/eeg/example_eog_cancel_erp_ext_rwa.ipynb) · [m](../../../../matlab/examples/eeg/example_eog_cancel_erp_ext_rwa.m) | numerical (<= 1e-12) | Reza Sameni |

## oset.eeg.connectivity (5)

| Function | Description | MATLAB | Python | Examples | Match | Authors |
|---|---|---|---|---|---|---|
| `plv_phase_seq` | Pairwise phase locking value (PLV) of instantaneous phase sequences | [x](../../../../matlab/tools/eeg/connectivity/plv_phase_seq.m) | [plv_phase_seq.py](connectivity/plv_phase_seq.py) | [nb](../../../notebooks/eeg/example_plv.ipynb) · [m](../../../../matlab/examples/eeg/example_plv.m) | numerical (<= 1e-12) | Esmaeil Seraj, Karthiga Mahalingam, Reza Sameni |
| `plv_raw_sig` | Phase locking value (PLV) of multichannel signals (or of two signals) at one frequency, from the raw signals | [x](../../../../matlab/tools/eeg/connectivity/plv_raw_sig.m) | [plv_raw_sig.py](connectivity/plv_raw_sig.py) | [nb](../../../notebooks/eeg/example_plv.ipynb) · [m](../../../../matlab/examples/eeg/example_plv.m) | numerical (<= 1e-12) | Esmaeil Seraj, Reza Sameni |
| `pw_coherence` | Pairwise magnitude squared coherence (MSC) of EEG channels in 1-s steps around the movement onset | [x](../../../../matlab/tools/eeg/connectivity/pw_coherence.m) | [pw_coherence.py](connectivity/pw_coherence.py) | [nb](../../../notebooks/eeg/example_eeg_connectivity.ipynb) · [m](../../../../matlab/examples/eeg/example_eeg_connectivity.m) | numerical (<= 1e-12) | Esmaeil Seraj, Karthiga Mahalingam, Reza Sameni |
| `pw_plv` | Pairwise phase locking value (PLV) of EEG channels in 1-s steps around the movement onset | [x](../../../../matlab/tools/eeg/connectivity/pw_plv.m) | [pw_plv.py](connectivity/pw_plv.py) | [nb](../../../notebooks/eeg/example_eeg_connectivity.ipynb) · [m](../../../../matlab/examples/eeg/example_eeg_connectivity.m) | numerical (<= 1e-12) | Esmaeil Seraj, Karthiga Mahalingam, Reza Sameni |
| `tc_plv` | Time course of the phase locking value (PLV) between EEG channels in 1-s steps around the movement onset | [x](../../../../matlab/tools/eeg/connectivity/tc_plv.m) | [tc_plv.py](connectivity/tc_plv.py) | [nb](../../../notebooks/eeg/example_eeg_connectivity.ipynb) · [m](../../../../matlab/examples/eeg/example_eeg_connectivity.m) | numerical (<= 1e-12) | Esmaeil Seraj, Karthiga Mahalingam, Reza Sameni |

## oset.eeg.erp (5)

| Function | Description | MATLAB | Python | Examples | Match | Authors |
|---|---|---|---|---|---|---|
| `erp_extractor_rwa` | Event-related potential (ERP) extraction by robust weighted synchronous averaging | [x](../../../../matlab/tools/eeg/erp/erp_extractor_rwa.m) | [erp_extractor_rwa.py](erp/erp_extractor_rwa.py) | [nb](../../../notebooks/eeg/example_erp_extractor_rwa.ipynb) · [m](../../../../matlab/examples/eeg/example_erp_extractor_rwa.m) | numerical (<= 1e-12) | Reza Sameni |
| `erp_quantification` | ERP quantification: areas of the event-related desynchronization (ERD) and synchronization (ERS) events relative to a reference period | [x](../../../../matlab/tools/eeg/erp/erp_quantification.m) | [erp_quantification.py](erp/erp_quantification.py) | [nb](../../../notebooks/eeg/example_erp_analysis.ipynb) · [m](../../../../matlab/examples/eeg/example_erp_analysis.m) | numerical (<= 1e-12) | Esmaeil Seraj, Karthiga Mahalingam, Reza Sameni |
| `trigger_avg_erp` | Trigger-averaged ERP time course (band power) of an EEG rhythm around the movement onset | [x](../../../../matlab/tools/eeg/erp/trigger_avg_erp.m) | [trigger_avg_erp.py](erp/trigger_avg_erp.py) | [nb](../../../notebooks/eeg/example_erp_analysis.ipynb) · [m](../../../../matlab/examples/eeg/example_erp_analysis.m) | numerical (<= 1e-12) | Esmaeil Seraj, Karthiga Mahalingam, Reza Sameni |
| `trigger_avg_tf_erp` | Trigger-averaged time-frequency power map of the EEG around the movement onset (STFT, CWT or narrow-band channels) | [x](../../../../matlab/tools/eeg/erp/trigger_avg_tf_erp.m) | [trigger_avg_tf_erp.py](erp/trigger_avg_tf_erp.py) | [nb](../../../notebooks/eeg/example_erp_analysis.ipynb) · [m](../../../../matlab/examples/eeg/example_erp_analysis.m) | numerical (<= 1e-12) | Esmaeil Seraj, Karthiga Mahalingam, Reza Sameni |
| `trigger_synch` | Synchronizes EEG (and EMG) trials on their movement onsets | [x](../../../../matlab/tools/eeg/erp/trigger_synch.m) | [trigger_synch.py](erp/trigger_synch.py) | [nb](../../../notebooks/eeg/example_erp_time_frequency.ipynb) · [m](../../../../matlab/examples/eeg/example_erp_time_frequency.m) | exact | Esmaeil Seraj, Karthiga Mahalingam, Reza Sameni |

## oset.eeg.modeling (1)

| Function | Description | MATLAB | Python | Examples | Match | Authors |
|---|---|---|---|---|---|---|
| `eeg_gen_ar` | Synthetic EEG from the autoregressive (AR) models of consecutive windows of a real EEG | [x](../../../../matlab/tools/eeg/modeling/eeg_gen_ar.m) | [eeg_gen_ar.py](modeling/eeg_gen_ar.py) | [nb](../../../notebooks/eeg/example_eeg_gen_ar.ipynb) · [m](../../../../matlab/examples/eeg/example_eeg_gen_ar.m) | numerical (<= 1e-12) | Esmaeil Seraj, Reza Sameni |

## oset.eeg.phase (7)

| Function | Description | MATLAB | Python | Examples | Match | Authors |
|---|---|---|---|---|---|---|
| `phase_est` | Instantaneous phase, frequency and envelope of a signal in one band by the transfer function perturbation (TFP) method | [x](../../../../matlab/tools/eeg/phase/phase_est.m) | [phase_est.py](phase/phase_est.py) | [nb](../../../notebooks/eeg/tutorial_eeg_phase_analysis.ipynb) · [m](../../../../matlab/examples/eeg/example_erp_time_frequency.m) | numerical (<= 1e-12) | Esmaeil Seraj, Karthiga Mahalingam, Reza Sameni |
| `phase_est_tfp` | Instantaneous phase, frequency and amplitude of a signal in one band by the transfer function perturbation (TFP) method | [x](../../../../matlab/tools/eeg/phase/phase_est_tfp.m) | [phase_est_tfp.py](phase/phase_est_tfp.py) | [nb](../../../notebooks/eeg/example_eeg_phase_estimation.ipynb) · [m](../../../../matlab/examples/eeg/example_eeg_phase_estimation.m) | numerical (<= 1e-12) | Esmaeil Seraj, Reza Sameni |
| `phase_est_trad` | Instantaneous phase, frequency and amplitude of a signal in 1-Hz-spaced narrow bands (1 to max_f Hz) by the conventional analytic-signal approach | [x](../../../../matlab/tools/eeg/phase/phase_est_trad.m) | [phase_est_trad.py](phase/phase_est_trad.py) | [nb](../../../notebooks/eeg/example_eeg_phase_estimation.ipynb) · [m](../../../../matlab/examples/eeg/example_eeg_phase_estimation.m) | numerical (<= 1e-12) | Esmaeil Seraj, Reza Sameni |
| `phase_est_zppp` | Instantaneous phase, frequency and amplitude of a signal in 1-Hz-spaced narrow bands (1 to max_f Hz) by the zero-pole perturbation phase estimation method (Z-PPP) | [x](../../../../matlab/tools/eeg/phase/phase_est_zppp.m) | [phase_est_zppp.py](phase/phase_est_zppp.py) | [nb](../../../notebooks/eeg/example_eeg_phase_estimation.ipynb) · [m](../../../../matlab/examples/eeg/example_eeg_phase_estimation.m) | numerical (<= 1e-5) | Esmaeil Seraj, Reza Sameni |
| `phase_features` | Phase features of one or two phase sequences: instantaneous frequency and phase resetting, phase shift and phase locking events | [x](../../../../matlab/tools/eeg/phase/phase_features.m) | [phase_features.py](phase/phase_features.py) | [nb](../../../notebooks/eeg/example_eeg_phase_features.ipynb) · [m](../../../../matlab/examples/eeg/example_eeg_phase_features.m) | exact | Esmaeil Seraj, Reza Sameni |
| `phase_features_multi_ch` | Phase difference features of two signals at one frequency: phase resetting, phase shift and phase locking events, phase difference and its variation | [x](../../../../matlab/tools/eeg/phase/phase_features_multi_ch.m) | [phase_features_multi_ch.py](phase/phase_features_multi_ch.py) | [nb](../../../notebooks/eeg/example_eeg_phase_features.ipynb) · [m](../../../../matlab/examples/eeg/example_eeg_phase_features.m) | numerical (<= 1e-12) | Esmaeil Seraj, Reza Sameni |
| `phase_features_single_ch` | Phase features of a signal at one frequency: instantaneous frequency and phase resetting, phase shift and phase locking events | [x](../../../../matlab/tools/eeg/phase/phase_features_single_ch.m) | [phase_features_single_ch.py](phase/phase_features_single_ch.py) | [nb](../../../notebooks/eeg/example_eeg_phase_features.ipynb) · [m](../../../../matlab/examples/eeg/example_eeg_phase_features.m) | numerical (<= 1e-12) | Esmaeil Seraj, Reza Sameni |

**Match** is the agreement between the MATLAB and Python versions over the parity tests (`tests/reference`): *exact* (bit-identical outputs in every parity case), *numerical (<= tol)* (largest relative difference, relative to the largest value of the output; *Python references*: the MATLAB port replays the stored calls of the Python reference cases, `tests/reference/python_data*/`), *via example <name>: <level>* (the function has no parity case: the level is that of the variables compared in a paired example that calls it, which are the results of the whole script; *exact* there means that every compared variable is bit-identical), *partial*, *MATLAB only*, *Python only* or *not compared* (plots, file I/O, functions without a parity case). The levels are measured in the reference environment (the NumPy and SciPy versions named in `tests/reference/python_data/ORIGIN.md`); with other versions the last digits, and so a level next to a boundary, can differ. **Examples** links the first Python notebook (*nb*) and the first MATLAB example (*m*) that use the function; all of them are listed in the [function gallery](../../../../docs/function-gallery.md). **Authors** are those of the Authors sections of the MATLAB help and the Python docstring.

*Generated by `devtools/folder_readmes.py` from the function headers and `devtools/function_index.csv`; do not edit by hand.*
