# ERP, connectivity and EMG analysis toolbox

The **ERP_Connectivity_EMG_Analysis** toolbox by Esmaeil Seraj and Karthiga Mahalingam
(<https://github.com/EsiSeraj/ERP_Connectivity_EMG_Analysis>, 2018) provides MATLAB tools for
three aspects of the study of the human motor cortex: (1) ERP estimation and quantification,
(2) cortical functional connectivity (phase locking value, coherence) and (3) EMG
quantification. In OSET its functions are in the folders of their topic (the same in MATLAB,
`matlab/tools/<domain>/<subpackage>/`, and Python, `oset.<domain>.<subpackage>`):

| Topic | Functions | Location |
|---|---|---|
| EMG | `emg_onset`, `emg_quantification`, `emg_trials_from_bdf` | `emg` |
| ERP | `trigger_synch`, `trigger_avg_erp`, `trigger_avg_tf_erp`, `erp_quantification` | `eeg/erp` |
| Phase | `phase_est` | `eeg/phase` |
| Connectivity | `plv_phase_seq`, `pw_coherence`, `pw_plv`, `tc_plv` | `eeg/connectivity` |
| Drift and trend | `baseline_sliding_window_twice` (`drift_reject` is deprecated: `x - baseline_sliding_window_twice(x, L1, L2, approach)`), `sig_trend` | `generic/filters` |
| Files | `eeg_read_bdf` (BioSemi BDF), `task_separator` | `io` |

`ERP_CFC_EMG_User_Guide_Ver1.0.pdf` is the toolbox's user guide; the references to cite are
listed below.

## Source and references

The functions were adapted from the toolbox, Copyright (C) 2018 Esmaeil Seraj, and included in OSET
with its authors' permission (2026); the OSET [LICENSE](../../LICENSE) covers them. The Source
section of each function's help names the original function and lists the changes made in OSET.
`eeg_read_bdf` (BioSemi BDF reader, distributed with the toolbox) is by Gleb Tcheslavski and keeps
its own terms (see [third_party/README.md](../../third_party/README.md)). Please cite:

1. E. Seraj and K. Mahalingam, "Essential Motor Cortex Signal Processing: an ERP and functional
   connectivity MATLAB toolbox - User Guide," arXiv:1907.02862, 2019.
   <https://arxiv.org/abs/1907.02862> (`ERP_CFC_EMG_User_Guide_Ver1.0.pdf` in this folder)
2. E. Seraj and R. Sameni, "Robust electroencephalogram phase estimation with applications in
   brain-computer interface systems," Physiological Measurement, vol. 38, no. 3, pp. 501-523, 2017.
   <https://doi.org/10.1088/1361-6579/aa5bba> (`phase_est`, `plv_phase_seq`)
3. R. Sameni and E. Seraj, "A robust statistical framework for instantaneous electroencephalogram
   phase and frequency estimation and analysis," Physiological Measurement, vol. 38, no. 12,
   pp. 2141-2163, 2017. <https://doi.org/10.1088/1361-6579/aa93a1> (the transfer function
   perturbation method of `phase_est`, used by `pw_plv` and `tc_plv`; `plv_phase_seq`)

## Changes in OSET (2026)

- Renamed to snake_case: `PLV_PhaseSeq` -> `plv_phase_seq`, `PWCoherence` -> `pw_coherence`,
  `PWPLV` -> `pw_plv`, `TCPLV` -> `tc_plv`, `trigger_avg_TF_erp` -> `trigger_avg_tf_erp` (the
  old names are deprecated wrappers in `matlab/tools/deprecated/`).
- The local copies of `BaseLine2` and `BPFilter5` are replaced by the OSET functions
  `baseline_sliding_window_twice` and `bp_filter_complex_ma` (identical results for the window
  lengths used by the toolbox).
- `pw_plv` and `tc_plv` no longer start a parallel pool.
- Errors that made several functions unusable were fixed (see the revision history of each
  function).
- The demo scripts (`test_EMGanalysis_main`, `test_ERPanalysis_main`,
  `test_connectivity_main`) need the private BioSemi recordings of the original study and are
  not part of this release (they are on the branch [v4-archived](https://github.com/alphanumericslab/OSET/tree/v4-archived)); the notebook
  `python/notebooks/emg/tutorial_emg_erp_connectivity.ipynb` demonstrates every function on the
  OSET sample records.
- 2026-10 reorganization: the functions moved from a single `emg` folder to the folders of
  their topic (table above); their names did not change.
