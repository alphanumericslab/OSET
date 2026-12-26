# Cerebral Signal Phase Analysis toolbox in OSET

The toolbox of Esmaeil Seraj and Reza Sameni (instantaneous phase, frequency and envelope of EEG
rhythms) is part of OSET since 2026, in both languages, with snake_case names. The legacy names are
deprecated MATLAB wrappers.

| Legacy name | OSET function | MATLAB folder / Python subpackage |
|---|---|---|
| `Phase_Ex_Trad` | `phase_est_trad` | `eeg/phase`, `oset.eeg.phase` |
| `Phase_Ex_ZPPP` | `phase_est_zppp` | `eeg/phase`, `oset.eeg.phase` |
| `Phase_Ex_TFP` | `phase_est_tfp` (and `phase_est`, the version of the EMG toolbox) | `eeg/phase`, `oset.eeg.phase` |
| `Phase_Features`, `Phase_Features_SingleCh`, `Phase_Features_MultiCh` | `phase_features`, `phase_features_single_ch`, `phase_features_multi_ch` | `eeg/phase`, `oset.eeg.phase` |
| `PLV_RawSig`, `PLV_PhaseSeq` | `plv_raw_sig`, `plv_phase_seq` | `eeg/connectivity`, `oset.eeg.connectivity` |
| `Synth_EEG` | `eeg_gen_ar` | `eeg/modeling`, `oset.eeg.modeling` |
| `KFNotch` (this folder), `KalmanSmoother` | `notch_filter_kalman_ar`, `tf_filter_kalman` | `generic/filters`, `oset.generic.filters` |
| `BPFilter5`, `LPFilter` | `bp_filter_complex_ma`, `lp_filter_zero_phase` | `generic/filters`, `oset.generic.filters` |

The test signals Z001-Z003 (Bonn EEG database, set Z) and their phases are the sample record
`datasets/sample-data/eeg_0002.mat`; `python/notebooks/eeg/tutorial_eeg_phase_analysis.ipynb`
demonstrates every function. The help of the conventional ('Trad') estimator describes its passband
and its default stop band.

**Source.** The functions were adapted from the original MATLAB toolbox of Esmaeil Seraj and Reza
Sameni (2012-2017) and migrated into OSET in 2026: snake_case names with deprecated wrappers for the
legacy names, Python ports, and the fixes listed in the Source and Revision History sections of each
function's help (for example the band filters and the band frequencies of `phase_est_trad` and
`phase_est_zppp`, the perturbations of `phase_est_zppp`, the phase-difference padding of
`phase_features*`, and the power modes of `eeg_gen_ar`).

**References.** Please cite the original studies and the user guide when you use these functions:

1. E. Seraj and R. Sameni, "Robust electroencephalogram phase estimation with applications in
   brain-computer interface systems," Physiological Measurement, vol. 38, no. 3, pp. 501-523, 2017.
   <https://doi.org/10.1088/1361-6579/aa5bba> (the zero-pole perturbation method, `phase_est_zppp`,
   and the phase features, `phase_features*`)
2. R. Sameni and E. Seraj, "A robust statistical framework for instantaneous electroencephalogram
   phase and frequency estimation and analysis," Physiological Measurement, vol. 38, no. 12,
   pp. 2141-2163, 2017. <https://doi.org/10.1088/1361-6579/aa93a1> (the Monte Carlo framework,
   `phase_est_tfp`, and its effect on phase locking values)
3. E. Seraj, "Cerebral Signal Instantaneous Parameters Estimation MATLAB Toolbox - User Guide Version
   2.3," arXiv:1610.02249, 2016. <https://arxiv.org/abs/1610.02249> (the user guide of the toolbox,
   `User_Guide_Ver2.3.pdf` in this folder)

The original README of the toolbox follows, abridged (its citation list predates the published
versions above).

---

# EEG-PhaseFreq-Analysis
Cerebral Signal's Instantaneous Parameters (Phase, Frequency &amp; Envelope) Estimation &amp; Analysis MATLAB Toolbox

This document (link provided above) is meant to help individuals use the "Cerebral Signal Phase Analysis" toolbox which implements different methods for estimating the instantaneous phase and frequency of a signal and calculating some related popular quantities. The latest version of toolbox documentation can be downloaded directly at the address:
	https://arxiv.org/pdf/1610.02249v3.pdf

The toolbox, a set of MATLAB routines, was distributed at the address:
	http://oset.ir (the page of the toolbox, `category.php?dir=Tools`, is no longer online; the functions are now part of OSET, see the table above)

The purpose of this toolbox is to calculate the instantaneous phase and frequency sequences of cerebral signals (EEG, MEG, etc.) and some related popular features and quantities in brain studies and Neuroscience such as Phase Shift, Phase Resetting, Phase Locking Value (PLV), Phase Difference and more, to help researchers in these fields.

# Citation
If you use the toolbox in a work of your own that you wish to publish, please make sure to cite the the user manual, and the original studies as below properly. This way you will contribute to helping other scholars find these items.

	[1] Esmaeil Seraj, “Cerebral Signal Instantaneous Parameters Estimation MATLAB Toolbox - User Guide Version 2.3,” arXiv Preprint, Jul. 2018 [Online]. Available: https://arxiv.org/abs/1610.02249

	[2] Esmaeil Seraj and Reza Sameni, “Robust Electroencephalogram Phase Estimation with Applications in Brain-computer Interface Systems,”Physiological Measurement, vol. 38, no. 3, pp. 501–523, Feb. 2017. [Published Online]DOI: 10.1088/1361-6579/aa5bba

	[3] Reza Sameni and Esmaeil Seraj, “A Robust Statistical Framework for Instantaneous Electroencephalogram Phase and Frequency Analysis,” Physiological Measurement, vol. 38, no. 12, pp. 2141–2163, Nov. 2017. [Published Online] DOI: 10.1088/1361-6579/aa93a1


