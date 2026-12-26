# Test data (external and private recordings)

Recordings used by some research scripts in `under-development/` (and by legacy scripts not in this
release) that are not part of the repository (private, too large or public databases to download). The scripts read
them with `test_data_path(...)` (in this folder), so no machine-specific path appears in the code:
copy the files below into this folder, keeping the subfolders. `setup_oset` adds `datasets/` (this
folder included) to the MATLAB path, so files loaded by bare name are also found here.

Some recordings recovered for these scripts are kept by the maintainers outside the public folder
until they are verified; the files below are missing or too large for the repository.

Nothing in this folder is committed except this README, `test_data_path.m` and `.gitignore`.
Examples and notebooks never need these files, and the tests run without them: they use the
records in `datasets/sample-data` (three optional checks of the `hrf` unit tests read files of
this folder and are skipped without them; see below).

## Private recordings

| Path in `test-data/` | Used by |
| --- | --- |
| `013000/*.mat`, `g1/*.mat` | `under-development/filtering/test_equalizer_filter_design_large_dataset.m` |
| `EEG.mat` | legacy EEG scripts `Test_Synth_EEG.m`, `Test_StstclFrmwrk_SNRver_KalmanSmooth.m` (not in this release; bare name) |

## Seizure detection (Kaggle AES Seizure Prediction data and saved results)

`under-development/eeg-based-seizure-detection/`:

| Path in `test-data/` | Content |
| --- | --- |
| `Seizure/<subject>/<subject>_<mode>_segment_<nnnn>.mat` | raw segments; subjects `Dog_1` ... `Dog_5`, `Patient_1`, `Patient_2` |
| `Seizure/SourcesWithResultsBackup/testFreqDomainEnergyIncreaseRate01.txt` | saved features, `AnalyzeResults*` |
| `Seizure/SourcesWithResultsBackup/testICASubspaceAngles01.txt` | idem |
| `Seizure/SourcesWithResultsBackup/testWeightedHistogramAveraging02.txt` | idem |
| `Seizure/SourcesWithResultsBackup/testProcessSeizureEEG_EnergyDistributions01.txt` | idem |
| `Seizure/SourcesWithResultsBackup/testProcessSeizureEEGICAOnNormalizedHistogram.txt` | idem |
| `Seizure/SourcesWithResultsBackup/testProcessSeizureEEGAllSpectralFeatures3.txt`, `...4.txt` | idem |
| `Seizure/SourcesWithResultsBackup/testSpectralAnalysis01.txt` | `AnalyzeResults03.m` |
| `Seizure/SourcesWithResultsBackup/testProcessSeizureEEGRWAofRawSpectra.txt` | `testAnalyzeResults14_SpectralFeaturesFunction.m` |
| `Seizure/SourcesWithResultsBackup/testProcessSeizureEEGPhaseAmplitudeFeatures*_{amp,phase}*.txt`, `testProcessSeizureEEGSpectralWaveletFeatures4.txt` | idem (commented) |
| `Seizure/SourcesWithResultsBackup/SVMOptimizedParamters02.txt` | `AnalyzeResults10_WithCrossValidation.m` (bare name) |

## ECG smoothness priors paper (`under-development/ecg-smoothness-priors/`)

| Path in `test-data/` | Content |
| --- | --- |
| `ECGData/Normal/*.dat, *.hea` | WFDB records, 128 Hz (MIT-BIH Normal Sinus Rhythm database) |
| `ECGData/Arrhythmia/*.dat, *.hea` | WFDB records, 360 Hz (MIT-BIH Arrhythmia database) |
| `ECGData/PTB/*.dat, *.hea` | WFDB records, 1 kHz (PTB diagnostic ECG database) |
| `ECGData/{Normal,Arrhythmia,PTB}/AllDataSmootherResults<Type><NN>_<Method>_Backup.txt` | saved results read by `PaperFigures_AnalyzeResults*` and not recovered (01, 04, `Normal07_...Optimized.txt`, `06_ComparisonWithWavelet_Backup`, `PTB06_ComparisonWithWavelet2_Backup` (146 MB)) |
| `ECGData/AllResultsRawFiles/AllDataSmootherResultsPTB06_ComparisonWithWavelet2FewSubjects_Backup.txt`, `...PTB08_KnownVarianceOptimizedFewSubjects_Backup.txt` | `PaperFigures_AnalyzeResults_CompareAllMethodsOptimized{2,3,4}.m` (not found; `_90Subjects` variants exist) |

## ECG parameter database generators (`under-development/ecg-modeling/generatefile*.m`)

| Path in `test-data/` | Content |
| --- | --- |
| `Baseline Wander Comparison/ECG Normal Sinus/30SecSegments/seg_<nnn>.mat` | input segments |
| `Baseline Wander Comparison/ECG Normal Sinus/30SecSegmentsParams/seg_<nnn>_params.mat` | input fits |
| `Baseline Wander Comparison/ECG PTB Database/` | PTB records and fitted parameters |
| `ECG Parameter Database/{Normal Sinus Database,PTB Database,Misc}/` | outputs (the committed copy is `datasets/ecg-parameters-dataset`) |

## Public databases (PhysioNet)

Download with `wget -r -N -c -np https://physionet.org/files/<database>/<version>/` from this
folder, which creates the `physionet.org/files/...` layout the scripts expect (convert the WFDB
records to `.mat` with `wfdb2mat` where a script reads `.mat` files).

| Path in `test-data/` | Used by |
| --- | --- |
| `physionet.org/files/ptbdb/1.0.0/` | `nonuniform-sampling/*`, `gaussian-kernel-fitting/*`, a legacy multi-lead viewer example (not in this release), others (commented) |
| `physionet.org/files/qtdb/1.0.0/` | `under-development/data-driven-gp-filter/test_ecg_map_filters.m`, `testECGFeaturesBag*.m` |
| `physionet.org/files/circor-heart-sound/1.0.3/` | a legacy filter-design example (not in this release) |
| `PhysioNetChallenges2023/Sample_files_new/{BIDMC_updated,ULB_updated}/ICARE_*.mat` | `under-development/signal-quality/test01_signal_quality_chacking.m`, `under-development/wfdb-read-write/test_data_scaling_quantization.m` |
| `ml-ready-data-structure/sample_data/A00{03..10}.{hea,mat}`, `ml-ready-data-structure/sample_data/subfolder/A000{1,2}.{hea,mat}` | `under-development/ml-ready-data-structure/` (MATLAB and Python pipelines). Records A0001 to A0010 of `physionet.org/files/challenge-2021/1.0.3/training/cpsc_2018/g1/` (CC BY 4.0), copied as they are (layout in that folder's `sample_data/README.md`) |

## Heart rate fragmentation test series (optional)

The unit tests of `hrf` (`python/tests/unit/test_hrf.py`, `matlab/tests/unit/test_hrf.m`) also check
the three test series of the PhysioNet HRF software against the values of its README, and skip that
check when the files are missing. They are not committed: the PhysioNet project has its own terms
(see its page). Download them from
https://physionet.org/content/heart-rate-fragmentation-code/1.0.0/ (M. Costa, "Software for computing
Heart Rate Fragmentation", version 1.0.0, PhysioNet, 2024, doi:10.13026/0mzj-gn98) and keep their names:

| Path in `test-data/` | Content |
| --- | --- |
| `physionet-hrf/timeseries_1PVC.txt`, `timeseries_1PVC_1outlier.txt`, `timeseries_1PVC_2outliers.txt` | R-peak times (s, 4 ms grid) and beat types (1 sinus, 2 PVC, 3 PAC) |

## Delineation benchmark databases

Read in place by the benchmark suite (`benchmarks/`, see `benchmarks/README.md`); never copy them into the
repository. The data root is `$OSET_DATA_ROOT` or, when it is not set, this folder; under it every database keeps
its PhysioNet folder name, as in a mirror made with `wget -r -N -c -np https://physionet.org/files/<db>/<version>/`
(then `OSET_DATA_ROOT=<mirror>/physionet.org/files`). Symbolic links are fine. A benchmark whose database is
missing is skipped with a message.

| Key | Folder under the data root | Content used | License | Source |
| --- | --- | --- | --- | --- |
| `ludb` | `ludb/1.0.1/` (`RECORDS`, `data/<n>.{hea,dat,i,ii,...,v6}`) | 200 records, 12 leads, 10 s, 500 Hz; cardiologists' P, QRS, T marks per lead | ODC-By 1.0 | https://physionet.org/content/ludb/1.0.1/ |
| `qtdb` | `qt-database-1.0.0/` (`RECORDS`, `<rec>.{hea,dat,q1c,q2c}`) | 105 two-lead records, 250 Hz; cardiologists' marks `q1c`, `q2c` | ODC-By 1.0 | https://physionet.org/content/qtdb/1.0.0/ |
| `butpdb` | `but-pdb-1.0.0/` (`RECORDS`, `<nn>.{hea,dat,pwave}`) | 50 two-lead records, 360 Hz; P-peak marks | CC BY 4.0 | https://physionet.org/content/but-pdb/1.0.0/ |
| `pwave` | `pwave-1.0.0/` (`RECORDS`, `<rec>.{hea,dat,pwave}`) | 12 MIT-BIH records with every P wave marked | ODC-By 1.0 | https://physionet.org/content/pwave/1.0.0/ |
| `mitdb` | `mit-bih-arrhythmia-database-1.0.0/` (`RECORDS`, `<rec>.{hea,dat,atr}`) | 48 two-lead records, 30 min, 360 Hz; beat labels | ODC-By 1.0 | https://physionet.org/content/mitdb/1.0.0/ |
| `nstdb` | `mit-bih-noise-stress-test-database-1.0.0/` (`RECORDS`, `118e*`, `119e*`) | MIT-BIH 118 and 119 with noise at 24 to -6 dB | ODC-By 1.0 | https://physionet.org/content/nstdb/1.0.0/ |
| `ptbxl` | `ptb-xl/` (`records500/<NNNNN>/<id>_hr.{hea,dat}`) | 12-lead records, 10 s, 500 Hz (1.0.3) | CC BY 4.0 | https://physionet.org/content/ptb-xl/1.0.3/ |
| `ptbxl_plus` | `ptb-xl-plus/` (`features/12sl_features.csv`) | GE 12SL global intervals (1.0.1) | CC BY 4.0 | https://physionet.org/content/ptb-xl-plus/1.0.1/ |

The PhysioNet folder names differ from the short names of the download URLs (`qt-database-1.0.0` for
`qtdb/1.0.0`, ...): rename or link the folders accordingly. The stored record lists are in
`benchmarks/config/splits/` (their inputs in `benchmarks/config/sources/`). PTB-XL+ also holds the outputs of the University of Glasgow Program (Uni-G), used as a separate reference, and of ECGDeli, never used as a reference.
