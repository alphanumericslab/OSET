# R-peak detection: every detector

> [!NOTE]
> Run `20261224T162447Z_93b9d5c` (OSET commit 93b9d5c, 2026-12-24T16:24:47+00:00; test set: validation_disclosed). The rules, colors, data-use labels and caveats are explained in [How to read these pages](../HOW-TO-READ.md).

## Data: training, validation and unseen test

Training, validation and the unseen test set, per database, reported separately: the databases are never pooled, and an unseen test set shares no record with training or validation. **Training**: records used to fit or tune a method; **validation**: records the numbers on these pages come from; **unseen test set**: records held out of every fit, tuning and choice, scored once. A database without an unseen test set gives validation numbers only, never test numbers. Subjects are given where the database names them (PTB-XL: patients).

| Database | Reference | In the database | Training (fit or tuning) | Validation | Unseen test set |
|---|---|---|---|---|---|
| MIT-BIH arrhythmia | human beat labels | 48 records (47 subjects) | 22 records (22 subjects), DS1, to develop OSET's R-peak detectors | 22 records (22 subjects), DS1 again, not a separate validation set | 22 records (22 subjects), DS2; reported during development by ecg-diagnosis, so not untouched, **locked** |
| LUDB | human annotations, 12 leads | 200 records | 100 records, to fit the shipped cardiologist-trained fusion and develop OSET's delineators; 200 records in 5 folds, for the cross-fitted fusion, each fold scored by the calibration fitted on the other four | 100 records, seen during development | **none**: every record was seen during development |
| MIT-BIH noise stress test | beats of the clean records | 12 records (2 subjects) | none set aside | 12 records (2 subjects), every noisy record, seen during development; its two clean records are in MIT-BIH DS1 | **none**: every record was seen during development |

- MIT-BIH arrhythmia: DS1 and DS2 are record-disjoint (de Chazal et al. 2004); records 201 and 202 come from the same subject, 201 in DS1 and 202 in DS2.
- LUDB: The tuning and validation halves are record-disjoint (the database does not name its subjects); the cross-fitted fusion is the only method fitted on validation records, by 5-fold cross-validation, never on the fold it scores.

**Se and PPV against the SNR, every detector**

![Se and PPV against the SNR for every detector, in groups of four](figures-leaderboard/robustness_snr_all.png)

*Se (top) and PPV (bottom), %, against the signal-to-noise ratio of the MIT-BIH noise stress test (2 source records, 12 noisy records, 2 leads, 360 Hz; reference: the clean records' human beat labels), every detector the run scored (13: OSET likelihood ENV, OSET likelihood EIG, OSET likelihood EIG-ENV k=1, OSET likelihood EIG-ENV k=2, OSET 12-lead pipeline, Pan-Tompkins (OSET), Pan-Tompkins, no refractory (OSET), NeuroKit2 (neurokit), NeuroKit2 Hamilton 2002, NeuroKit2 Engelse-Zeelenberg, NeuroKit2 Christov 2004, NeuroKit2 Elgendi 2010, NeuroKit2 Kalidas 2017) in groups of four; marker: the score at each SNR, slightly offset in x so that the CI bars do not hide each other; bar: 95 % CI over (record, segment) units, descriptive. "clean": the records without added noise.*

**Every detector, MIT-BIH DS1 and LUDB.** The record sets differ in their detector sets and reference rows (MIT-BIH DS1: reference row OSET 12-lead pipeline; not scored: OSET likelihood EIG-ENV k=3; MIT-BIH paced: reference row OSET 12-lead pipeline; not scored: OSET likelihood EIG-ENV k=3; LUDB: reference row OSET likelihood ENV; not scored: OSET likelihood EIG-ENV k=2).


*MIT-BIH DS1* (data use: development (DS1); reference row: OSET 12-lead pipeline)

*Robust bias: the median over records of each record's median error. Robust SD: 1.4826 × the median absolute deviation (MAD) of those record medians.*

| Detector | Se (%) [95 % CI] | PPV (%) [95 % CI] | R robust bias (ms) [95 % CI] | R robust SD (ms) |
|---|---|---|---|---|
| OSET likelihood ENV | 99.54 [99.20, 99.82] | 99.49 [98.83, 99.92] | +1.4 [+0.0, +2.8] | 2.1 |
| OSET likelihood EIG | 99.39 [98.93, 99.74] | 99.27 [98.15, 99.94] | +1.4 [+0.0, +2.8] | 2.1 |
| OSET likelihood EIG-ENV k=1 | 99.38 [98.92, 99.74] | 99.26 [98.13, 99.95] | +2.8 [+0.0, +2.8] | 4.1 |
| OSET likelihood EIG-ENV k=2 | 99.56 [99.25, 99.81] | 99.50 [98.88, 99.91] | +1.4 [+0.0, +2.8] | 2.1 |
| OSET 12-lead pipeline (ref.) | 99.73 [99.48, 99.90] | 99.49 [98.83, 99.93] | +1.4 [+0.0, +2.8] | 2.1 |
| Pan-Tompkins (OSET) | 95.65 [91.27, 99.27] | 98.80 [97.21, 99.84] | +2.8 [+1.4, +2.8] | 2.1 |
| Pan-Tompkins, no refractory (OSET) | 95.85 [91.55, 99.49] | 98.14 [95.86, 99.69] | +2.8 [+1.4, +2.8] | 2.1 |
| NeuroKit2 (neurokit) | 97.83 [95.07, 99.74] | 99.34 [98.36, 99.91] | +0.0 [+0.0, +0.0] | 0.0 |
| NeuroKit2 Hamilton 2002 | 96.64 [94.26, 98.32] | 93.81 [89.81, 96.84] | +50.0 [+36.1, +63.9] | 20.6 |
| NeuroKit2 Engelse-Zeelenberg | 87.27 [78.60, 94.23] | **99.73** [99.26, 99.98] | +2.8 [+2.8, +2.8] | 0.0 |
| NeuroKit2 Christov 2004 | 98.29 [97.04, 99.28] | 92.90 [87.99, 96.59] | +0.0 [-5.6, +2.8] | 6.2 |
| NeuroKit2 Elgendi 2010 | 97.93 [94.66, 99.77] | 97.82 [94.25, 99.67] | +72.2 [+69.4, +75.0] | 4.1 |
| NeuroKit2 Kalidas 2017 | 98.05 [96.47, 99.27] | 98.38 [96.08, 99.75] | +34.7 [+31.9, +36.1] | 6.2 |

*MIT-BIH paced* (data use: paced records (in neither DS1 nor DS2); reference row: OSET 12-lead pipeline)

| Detector | Se (%) [95 % CI] | PPV (%) [95 % CI] | R robust bias (ms) [95 % CI] | R robust SD (ms) |
|---|---|---|---|---|
| OSET likelihood ENV | 99.66 [99.32, 99.92] | 99.84 [99.55, 100.00] | -5.6 [-22.2, +36.1] | 14.4 |
| OSET likelihood EIG | 99.12 [98.29, 99.70] | 99.44 [98.84, 99.92] | -11.1 [-22.2, -2.8] | 8.2 |
| OSET likelihood EIG-ENV k=1 | 99.51 [99.31, 99.73] | 99.78 [99.53, 99.96] | -5.6 [-22.2, +27.8] | 14.4 |
| OSET likelihood EIG-ENV k=2 | 99.56 [99.11, 99.89] | 99.85 [99.59, 100.00] | -5.6 [-22.2, +36.1] | 14.4 |
| OSET 12-lead pipeline (ref.) | 98.80 [96.53, 99.97] | 99.64 [98.99, 99.99] | +73.6 [+0.0, +88.9] | 20.6 |
| Pan-Tompkins (OSET) | 95.76 [89.16, 99.61] | 99.79 [99.61, 99.92] | +2.8 [-2.8, +5.6] | 2.1 |
| Pan-Tompkins, no refractory (OSET) | 95.76 [89.16, 99.61] | 99.63 [99.26, 99.85] | +2.8 [-2.8, +5.6] | 2.1 |
| NeuroKit2 (neurokit) | 99.92 [99.86, 99.97] | 99.97 [99.95, 100.00] | -2.8 [-16.7, +0.0] | 2.1 |
| NeuroKit2 Hamilton 2002 | 99.37 [99.16, 99.71] | 98.23 [97.74, 98.67] | +38.9 [+33.3, +47.2] | 6.2 |
| NeuroKit2 Engelse-Zeelenberg | 26.22 [9.79, 45.89] | **99.84** [99.73, 100.00] | -4.2 [-5.6, +0.0] | 2.1 |
| NeuroKit2 Christov 2004 | 96.99 [92.14, 99.72] | 87.49 [84.30, 91.32] | -5.6 [-13.9, -2.8] | 4.1 |
| NeuroKit2 Elgendi 2010 | 99.84 [99.73, 99.94] | 99.86 [99.73, 99.97] | +6.9 [+0.0, +86.1] | 6.2 |
| NeuroKit2 Kalidas 2017 | 99.71 [99.53, 99.89] | 99.70 [99.21, 99.97] | +11.1 [-2.8, +16.7] | 6.2 |

*LUDB* (data use: validation (records seen during development); reference row: OSET likelihood ENV)

| Detector | Se (%) [95 % CI] | PPV (%) [95 % CI] | R robust bias (ms) [95 % CI] | R robust SD (ms) |
|---|---|---|---|---|
| OSET likelihood ENV (ref.) | 100.00 [100.00, 100.00] | 100.00 [100.00, 100.00] | +4.0 [+4.0, +6.0] | 3.0 |
| OSET likelihood EIG | 99.78 [99.32, 100.00] | 100.00 [100.00, 100.00] | +4.0 [+4.0, +5.5] | 3.0 |
| OSET likelihood EIG-ENV k=1 | 99.78 [99.32, 100.00] | 100.00 [100.00, 100.00] | +4.0 [+4.0, +6.0] | 3.0 |
| OSET likelihood EIG-ENV k=3 | 100.00 [100.00, 100.00] | 100.00 [100.00, 100.00] | +4.0 [+4.0, +6.0] | 3.0 |
| OSET 12-lead pipeline | 100.00 [100.00, 100.00] | 100.00 [100.00, 100.00] | +4.0 [+4.0, +6.0] | 3.0 |
| Pan-Tompkins (OSET) | 99.12 [97.37, 100.00] | 95.54 [92.09, 98.58] | +4.0 [+2.0, +4.0] | 3.0 |
| Pan-Tompkins, no refractory (OSET) | 99.12 [97.37, 100.00] | 92.49 [88.16, 96.61] | +4.0 [+2.0, +4.0] | 3.0 |
| NeuroKit2 (neurokit) | 98.13 [95.51, 99.89] | 99.89 [99.66, 100.00] | +4.0 [+2.0, +4.0] | 3.0 |
| NeuroKit2 Hamilton 2002 | 91.18 [88.95, 93.12] | 90.28 [86.67, 93.39] | +23.0 [-26.0, +38.0] | 66.7 |
| NeuroKit2 Engelse-Zeelenberg | 78.28 [71.56, 84.45] | 100.00 [100.00, 100.00] | +4.0 [+4.0, +6.0] | 3.0 |
| NeuroKit2 Christov 2004 | 98.90 [97.85, 99.67] | 85.27 [79.65, 90.75] | +8.0 [+6.0, +10.0] | 5.9 |
| NeuroKit2 Elgendi 2010 | 94.27 [92.53, 95.74] | 97.83 [96.09, 99.11] | +72.5 [+68.0, +76.0] | 11.1 |
| NeuroKit2 Kalidas 2017 | 99.23 [97.62, 100.00] | 98.90 [96.76, 100.00] | +36.0 [+34.0, +37.0] | 5.9 |
