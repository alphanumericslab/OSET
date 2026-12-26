# OSET bss: MATLAB

Blind and semi-blind source separation: independent component analysis (JADE, EASI), periodic (PiCA, AMUSE), spectral (SCA) and nonstationary (NSCA) component analysis, and deflation by periodic component analysis and denoising.

Every function has the same name, argument order and outputs in MATLAB (`matlab/tools/bss/`) and Python (`oset.bss`); exceptions are listed in [docs/language_gaps.csv](../../../docs/language_gaps.csv). Multichannel data are channels x samples; indexes are 1-based in MATLAB and 0-based in Python.

Location: `matlab/tools/bss/`.

Run `setup_oset` (in `matlab/`) once to put the toolbox, with all its subfolders, on the path (it saves the path; `setup_oset('nosave')` for the current session only, as the tests and development sessions do); `help <function>` shows the documentation of each function. The subfolders mirror the Python subpackages.

## Subpackages (6)

| Subpackage | Content | Functions |
|---|---|---|
| [`deflation/`](deflation/) | Deflation by periodic component analysis and denoising | 2 |
| [`ica/`](ica/) | Independent component analysis (JADE, EASI) and multidimensional ICA projectors | 3 |
| [`nonstationary/`](nonstationary/) | Nonstationary component analysis (NSCA) | 3 |
| [`periodic/`](periodic/) | Periodic component analysis (PiCA), AMUSE, SOBI and the PiCA matrices | 7 |
| [`similarity/`](similarity/) | Similarity of source components and their one-to-one matching, to match the components of two separations | 4 |
| [`spectral/`](spectral/) | Spectral component analysis (SCA) | 6 |

## deflation/ (2)

| Function | Description | MATLAB | Python | Examples | Match | Authors |
|---|---|---|---|---|---|---|
| `deflation_pica_den_kf` | Cardiac (e.g. maternal ECG) signal suppression from multichannel recordings by deflation, using periodic component analysis and extended Kalman smoothing | [deflation_pica_den_kf.m](deflation/deflation_pica_den_kf.m) | [x](../../../python/src/oset/bss/deflation/deflation_pica_den_kf.py) | [nb](../../../python/notebooks/fetal-ecg/example_mecg_cancellation_deflation_kf.ipynb) · [m](../../examples/fetal-ecg/example_mecg_cancellation_deflation_kf.m) | numerical (<= 1e-12) | Reza Sameni |
| `deflation_pica_den_wden` | Cardiac (e.g. maternal ECG) signal suppression from multichannel recordings by deflation, using periodic component analysis and wavelet denoising | [deflation_pica_den_wden.m](deflation/deflation_pica_den_wden.m) | [x](../../../python/src/oset/bss/deflation/deflation_pica_den_wden.py) | [nb](../../../python/notebooks/bss/example_periodic_components.ipynb) · [m](../../examples/bss/example_periodic_components.m) | numerical (<= 1e-12) | Reza Sameni |

## ica/ (3)

| Function | Description | MATLAB | Python | Examples | Match | Authors |
|---|---|---|---|---|---|---|
| `easi` | Adaptive blind source separation with the EASI (equivariant adaptive separation via independence) algorithm | [easi.m](ica/easi.m) | [x](../../../python/src/oset/bss/ica/easi.py) | [nb](../../../python/notebooks/bss/example_periodic_components.ipynb) · [m](../../examples/bss/example_periodic_components.m) | numerical (<= 1e-12) | Reza Sameni |
| `jade_r` | Blind separation of real signals with JADE (joint approximate diagonalization of eigenmatrices) | [jade_r.m](ica/jade_r.m) | [x](../../../python/src/oset/bss/ica/jade_r.py) | [nb](../../../python/notebooks/bss/example_component_matching_greedy.ipynb) · [m](../../examples/bss/example_component_matching_greedy.m) | numerical (<= 1e-12) | Reza Sameni |
| `mica_projectors` | Multidimensional independent component analysis (MICA) projection matrices from an estimated mixing matrix | [mica_projectors.m](ica/mica_projectors.m) | [x](../../../python/src/oset/bss/ica/mica_projectors.py) | [nb](../../../python/notebooks/bss/example_periodic_components.ipynb) · [m](../../examples/bss/example_periodic_components.m) | numerical (<= 1e-12) | Reza Sameni |

## nonstationary/ (3)

| Function | Description | MATLAB | Python | Examples | Match | Authors |
|---|---|---|---|---|---|---|
| `nonstationary_component_analysis` | Nonstationary component analysis (NSCA): alias of nsca (same arguments and outputs) | [nonstationary_component_analysis.m](nonstationary/nonstationary_component_analysis.m) | [x](../../../python/src/oset/bss/nonstationary/nonstationary_component_analysis.py) | - | not compared | Reza Sameni |
| `nsca` | Nonstationary component analysis (NSCA): extraction of temporal nonstationarities from multichannel data | [nsca.m](nonstationary/nsca.m) | [x](../../../python/src/oset/bss/nonstationary/nsca.py) | [nb](../../../python/notebooks/eeg/example_erp_nsca.ipynb) · [m](../../examples/eeg/example_erp_nsca.m) | numerical (<= 1e-8) | Reza Sameni |
| `sca_nsca` | Components ranked by in-band (spectral) energy versus energy over selected samples (nonstationary) | [sca_nsca.m](nonstationary/sca_nsca.m) | [x](../../../python/src/oset/bss/nonstationary/sca_nsca.py) | [nb](../../../python/notebooks/bss/example_spectral_components.ipynb) · [m](../../examples/bss/example_spectral_components.m) | numerical (<= 1e-12) | Reza Sameni |

## periodic/ (7)

| Function | Description | MATLAB | Python | Examples | Match | Authors |
|---|---|---|---|---|---|---|
| `amuse` | Algorithm for Multiple Unknown Signals Extraction (AMUSE): blind source separation at a fixed lag by generalized eigenvalue decomposition | [amuse.m](periodic/amuse.m) | [x](../../../python/src/oset/bss/periodic/amuse.py) | [nb](../../../python/notebooks/bss/example_periodic_components.ipynb) · [m](../../examples/bss/example_periodic_components.m) | numerical (<= 1e-12) | Reza Sameni |
| `calculate_time_lags` | Phase-matched time lags of pseudo-periodic component analysis (PiCA) from the R-peaks and the ECG phase | [calculate_time_lags.m](periodic/calculate_time_lags.m) | [x](../../../python/src/oset/bss/periodic/calculate_time_lags.py) | [nb](../../../python/notebooks/bss/example_periodic_components.ipynb) · [m](../../examples/bss/example_periodic_components.m) | exact | Reza Sameni |
| `periodic_component_analysis` | Pseudo-periodic component analysis (PiCA): alias of pica (same arguments and outputs) | [periodic_component_analysis.m](periodic/periodic_component_analysis.m) | [x](../../../python/src/oset/bss/periodic/periodic_component_analysis.py) | - | not compared | Reza Sameni |
| `pica` | Pseudo-periodic component analysis (PiCA): linear decomposition of multichannel data into components ranked by their beat-to-beat periodicity | [pica.m](periodic/pica.m) | [x](../../../python/src/oset/bss/periodic/pica.py) | [nb](../../../python/notebooks/ecg/example_ecg_ica_pca_pica_components.ipynb) · [m](../../examples/ecg/example_ecg_ica_pca_pica_components.m) | numerical (<= 1e-8) | Reza Sameni |
| `pica_matrices` | Covariance and phase-matched lagged covariance matrices of pseudo-periodic component analysis (PiCA) | [pica_matrices.m](periodic/pica_matrices.m) | [x](../../../python/src/oset/bss/periodic/pica_matrices.py) | [nb](../../../python/notebooks/ecg/example_ecg_ica_pca_pica_components.ipynb) · [m](../../examples/ecg/example_ecg_ica_pca_pica_components.m) | numerical (<= 1e-12) | Reza Sameni |
| `pica_matrices_double_peaks` | Covariance and phase-matched lagged covariance matrices of pseudo-periodic component analysis (PiCA) for two R-peak sequences | [pica_matrices_double_peaks.m](periodic/pica_matrices_double_peaks.m) | [x](../../../python/src/oset/bss/periodic/pica_matrices_double_peaks.py) | [nb](../../../python/notebooks/bss/example_periodic_components.ipynb) · [m](../../examples/bss/example_periodic_components.m) | numerical (<= 1e-12) | Reza Sameni |
| `sobi` | Second-order blind identification (SOBI): blind source separation by joint diagonalization of lagged covariance matrices | [sobi.m](periodic/sobi.m) | [x](../../../python/src/oset/bss/periodic/sobi.py) | [nb](../../../python/notebooks/bss/example_sobi.ipynb) · [m](../../examples/bss/example_sobi.m) | numerical (<= 1e-8) | Reza Sameni |

## similarity/ (4)

| Function | Description | MATLAB | Python | Examples | Match | Authors |
|---|---|---|---|---|---|---|
| `component_matching_greedy` | One-to-one matching of the components of two sets, by decreasing similarity | [component_matching_greedy.m](similarity/component_matching_greedy.m) | [x](../../../python/src/oset/bss/similarity/component_matching_greedy.py) | [nb](../../../python/notebooks/bss/example_component_matching_greedy.ipynb) · [m](../../examples/bss/example_component_matching_greedy.m) | exact | Giulia Baldazzi, Reza Sameni |
| `similarity_autocorr_spectral` | Similarity of the channels of two signals, from their autocorrelations or their spectra | [similarity_autocorr_spectral.m](similarity/similarity_autocorr_spectral.m) | [x](../../../python/src/oset/bss/similarity/similarity_autocorr_spectral.py) | [nb](../../../python/notebooks/bss/example_component_similarity.ipynb) · [m](../../examples/bss/example_component_similarity.m) | numerical (<= 1e-12) | Reza Sameni |
| `similarity_mutual_importance` | Joint importance of the channel pairs of two signals, from the channel variances | [similarity_mutual_importance.m](similarity/similarity_mutual_importance.m) | [x](../../../python/src/oset/bss/similarity/similarity_mutual_importance.py) | [nb](../../../python/notebooks/bss/example_component_similarity.ipynb) · [m](../../examples/bss/example_component_similarity.m) | numerical (<= 1e-12) | Reza Sameni |
| `similarity_sync_avg_cov` | Similarity of the channels of two signals, from the covariances of their stacked events | [similarity_sync_avg_cov.m](similarity/similarity_sync_avg_cov.m) | [x](../../../python/src/oset/bss/similarity/similarity_sync_avg_cov.py) | [nb](../../../python/notebooks/bss/example_component_similarity.ipynb) · [m](../../examples/bss/example_component_similarity.m) | numerical (<= 1e-8) | Reza Sameni |

## spectral/ (6)

| Function | Description | MATLAB | Python | Examples | Match | Authors |
|---|---|---|---|---|---|---|
| `sca_bp` | Spectral component analysis (SCA) with time-domain bandpass filtering | [sca_bp.m](spectral/sca_bp.m) | [x](../../../python/src/oset/bss/spectral/sca_bp.py) | [nb](../../../python/notebooks/bss/example_spectral_components.ipynb) · [m](../../examples/bss/example_spectral_components.m) | numerical (<= 1e-12) | Reza Sameni |
| `sca_dft` | Spectral component analysis (SCA) in the Fourier domain: mixtures ranked by their energy in a frequency band | [sca_dft.m](spectral/sca_dft.m) | [x](../../../python/src/oset/bss/spectral/sca_dft.py) | [nb](../../../python/notebooks/bss/example_spectral_components.ipynb) · [m](../../examples/bss/example_spectral_components.m) | numerical (<= 1e-12) | Reza Sameni |
| `sca_ma` | Spectral component analysis (SCA) with a multi-stage moving-average bandpass filter | [sca_ma.m](spectral/sca_ma.m) | [x](../../../python/src/oset/bss/spectral/sca_ma.py) | [nb](../../../python/notebooks/bss/example_spectral_components.ipynb) · [m](../../examples/bss/example_spectral_components.m) | numerical (<= 1e-8) | Reza Sameni |
| `spectral_component_analysis_bp` | Spectral component analysis (SCA) with bandpass filtering: alias of sca_bp (same arguments and outputs) | [spectral_component_analysis_bp.m](spectral/spectral_component_analysis_bp.m) | [x](../../../python/src/oset/bss/spectral/spectral_component_analysis_bp.py) | - | not compared | Reza Sameni |
| `spectral_component_analysis_dft` | Spectral component analysis (SCA) in the Fourier domain: alias of sca_dft (same arguments and outputs) | [spectral_component_analysis_dft.m](spectral/spectral_component_analysis_dft.m) | [x](../../../python/src/oset/bss/spectral/spectral_component_analysis_dft.py) | - | not compared | Reza Sameni |
| `spectral_component_analysis_ma` | Spectral component analysis (SCA) with a multi-stage moving-average filter: alias of sca_ma (same arguments and outputs) | [spectral_component_analysis_ma.m](spectral/spectral_component_analysis_ma.m) | [x](../../../python/src/oset/bss/spectral/spectral_component_analysis_ma.py) | - | not compared | Reza Sameni |

**Match** is the agreement between the MATLAB and Python versions over the parity tests (`tests/reference`): *exact* (bit-identical outputs in every parity case), *numerical (<= tol)* (largest relative difference, relative to the largest value of the output; *Python references*: the MATLAB port replays the stored calls of the Python reference cases, `tests/reference/python_data*/`), *via example <name>: <level>* (the function has no parity case: the level is that of the variables compared in a paired example that calls it, which are the results of the whole script; *exact* there means that every compared variable is bit-identical), *partial*, *MATLAB only*, *Python only* or *not compared* (plots, file I/O, functions without a parity case). The levels are measured in the reference environment (the NumPy and SciPy versions named in `tests/reference/python_data/ORIGIN.md`); with other versions the last digits, and so a level next to a boundary, can differ. **Examples** links the first Python notebook (*nb*) and the first MATLAB example (*m*) that use the function; all of them are listed in the [function gallery](../../../docs/function-gallery.md). **Authors** are those of the Authors sections of the MATLAB help and the Python docstring.

*Generated by `devtools/folder_readmes.py` from the function headers and `devtools/function_index.csv`; do not edit by hand.*
