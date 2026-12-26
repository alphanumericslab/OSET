# R-peak detection: finding every beat

Beat detection (Se, PPV) against the beat annotations, and under noise. *How this differs:* R-peak detection comes **before** the [fiducial points](../ecg-fiducial-points/README.md) and the [12-lead measurements](../ecg-12lead-measurements/README.md).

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

## 0. The answer

The reference is the beat annotations. OSET 12-lead pipeline on MIT-BIH DS1 (2-lead ambulatory records, seen during development) finds 99.73 [99.48, 99.90] % of the beats with a PPV of 99.49 [98.83, 99.93] %; OSET likelihood ENV finds 99.54 % (Se lower by 0.19 points (95 % CI 0.05 to 0.34 points)) and Pan-Tompkins (OSET) 95.65 %.

**Against human annotations**

| Situation | Reference | Method | Measured result (paired 95 % CI) | Data use | Caveat |
|---|---|---|---|---|---|
| Beat detection, 2-lead ambulatory | beat labels | OSET 12-lead pipeline | Se 99.73 [99.48, 99.90] %; every other detector's Se is lower, paired CI below 0 (largest upper bound -0.05 points) | [MIT-BIH DS1, 22 records](mitdb/results/LATEST/report.md), validation (seen) | paced records (open point) [1] |
| Beat detection, resting 12-lead | human QRS annotations | no OSET detector singled out | OSET 12-lead pipeline, OSET likelihood ENV, OSET likelihood EIG-ENV k=3: Se 100 %, PPV 100 %; paired Se: the CI includes 0 for every OSET detector, so the direction is unresolved | [LUDB](ludb/results/LATEST/report.md), validation (seen), 100 records | direction unresolved |
| Beat detection, noisy recordings | beat labels | descriptive, no recommendation | PPV at 0 dB: OSET likelihood ENV 64.1 %, OSET 12-lead pipeline 59.0 % | [noise stress test](nstdb/results/LATEST/report.md), validation (seen) | 2 source records, one noise type [2] |

*Robust bias: the median over records of each record's median error. Robust SD: 1.4826 × the median absolute deviation (MAD) of those record medians.*

1. On the 4 paced records the pipeline's R peak lies +73.6 [+0.0, +88.9] ms from the reference R (robust bias).
2. The bootstrap resamples the (record, segment) units of 12 noisy records built from 2 MIT-BIH records, so its intervals are not a paired test across subjects. At 0 dB the shared OSET R peaks keep Se 90.9 %; the delineator with the highest share (OSET LSIM) keeps 30.6 % of its clean QRS onsets within the CSE tolerance.

**Practical**

| Situation | Reference | Method | Measured result (paired 95 % CI) | Data use | Caveat |
|---|---|---|---|---|---|
| MATLAB or Python | – | descriptive, no recommendation: either | every OSET method exists in both | – | the benchmarks ran Python [3] |

3. The MATLAB twins are checked against Python reference outputs ([test_python_reference.m](../../matlab/tests/unit/test_python_reference.m)).

## 1. The reference: beat annotations

Two kinds of beat annotation are used and scored separately: MIT-BIH's beat labels (2-lead ambulatory; "Two cardiologists independently reviewed each recording, correcting beat detections and classifications", [PhysioNet](https://physionet.org/content/mitdb/1.0.0/)) and the LUDB human QRS annotations grouped into beats (12-lead resting).

| Database | fs (Hz) | Leads | Reference | Data use |
|---|---|---|---|---|
| MIT-BIH arrhythmia 1.0.0 | 360 | 2 (ambulatory) | human beat labels (AAMI EC57) | DS1: development; paced: in neither DS1 nor DS2; DS2 locked |
| LUDB 1.0.1 | 500 | 12 (resting) | human QRS annotations grouped into beats | validation (seen) |
| MIT-BIH noise stress test 1.0.0 | 360 | 2 | the clean records' beat labels | validation (seen) |

## 2. Against the MIT-BIH/LUDB beat annotations

**Figure 1. OSET 12-lead pipeline misses the fewest DS1 beats; on LUDB see Table 1**

![Missed beats and false detections per detector](figures/q1_missed_and_false.png)

OSET 12-lead pipeline misses 0.27 % of the MIT-BIH DS1 beats, Pan-Tompkins (OSET) 16 times as many. Missed beats (100 − Se) and false detections (100 − PPV), % of beats, each in its own panel, log scale (0 drawn at the left edge), per database: MIT-BIH DS1 (22 records, 2 leads, 360 Hz), the MIT-BIH paced records (4), LUDB (100 records, 12 leads, 500 Hz); reference: the human beat labels (MIT-BIH) and the LUDB human QRS annotations grouped into beats. Detectors: OSET 12-lead pipeline, the R peaks of the delineation chain on all leads; OSET likelihood ENV, EIG and EIG-ENV k, the likelihood detector with its multilead modes; Pan-Tompkins (OSET), OSET's implementation of the published method, with and without the refractory period; NeuroKit2's detectors (external, gray and hollow) where the run scored them. Marker: the score; bar: its 95 % CI; faded: the paired 95 % CI against the reference row includes 0, or the detector has no paired test in this run. Beyond the axis (drawn as an arrow on the edge): NeuroKit2 Engelse-Zeelenberg on MIT-BIH paced, 73.8 % missed beats.

**Table 1. On DS1 OSET 12-lead pipeline has the highest Se (99.73 %); in PPV no difference is detected for 7 of the 12 other detectors with a paired test.** Se and PPV (%) with the R-peak timing error (robust statistics). Bold: the paired 95 % CI against the reference row lies wholly above 0 (not adjusted for the number of comparisons). Detectors whose stored scores are equal in every column (identical detections) are merged. The record sets differ in their detector sets and reference rows (MIT-BIH DS1: reference row OSET 12-lead pipeline; not scored: OSET likelihood EIG-ENV k=3; MIT-BIH paced: reference row OSET 12-lead pipeline; not scored: OSET likelihood EIG-ENV k=3; LUDB: reference row OSET likelihood ENV; not scored: OSET likelihood EIG-ENV k=2).

*MIT-BIH DS1* (data use: development (DS1); reference row: OSET 12-lead pipeline)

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

**R-peak timing.** On DS1 every detector's R peak lies within 72.2 ms of the reference R (robust bias; one sample is 2.8 ms).

**Table 2. The paced records (open point).**

| Detector | Records | R robust bias (ms) [95 % CI] | R robust SD (ms) |
|---|---|---|---|
| OSET 12-lead pipeline | 4 paced | +73.6 [+0.0, +88.9] | 20.6 |

## 3. Where it breaks

**Figure 2. At 0 dB SNR NeuroKit2 Engelse-Zeelenberg has the highest PPV of the detectors**

![Se and PPV against the signal-to-noise ratio](figures/robustness_snr.png)

PPV at 0 dB: NeuroKit2 Engelse-Zeelenberg 65.7 %, OSET likelihood ENV 64.1 %, OSET likelihood EIG-ENV k=2 63.7 %, OSET likelihood EIG-ENV k=1 60.3 %, NeuroKit2 Kalidas 2017 60.1 %, OSET likelihood EIG 60.1 %, OSET 12-lead pipeline 59.0 %, NeuroKit2 Elgendi 2010 54.5 %, NeuroKit2 Hamilton 2002 52.9 %, NeuroKit2 (neurokit) 52.1 %, Pan-Tompkins (OSET) 46.8 %, Pan-Tompkins, no refractory (OSET) 45.3 %, NeuroKit2 Christov 2004 43.0 %; Se at 0 dB of OSET 12-lead pipeline 91.7 %. Se and PPV (%) against the signal-to-noise ratio of the MIT-BIH noise stress test (2 source records, 12 noisy records, 2 leads, 360 Hz; reference: the clean records' human beat labels), each in its own panel, for the headline detectors (OSET 12-lead pipeline, OSET likelihood ENV, OSET likelihood EIG-ENV k=1, Pan-Tompkins (OSET), NeuroKit2 Engelse-Zeelenberg); markers are offset slightly in x so that the CI bars do not hide each other; bars: 95 % CIs that resample (record, segment) units of 2 source records, not subjects, so they are descriptive. A noisy record is scored on its six whole two-minute noisy segments (minutes 5 to 27); the last noisy stretch, cut short by the end of the record after about 66 s, is not scored. Every detector: [the detector comparison](LEADERBOARD.md).

## 4. Limits, and what each claim rests on

Every scored record was seen during development; MIT-BIH DS2 (the test list of de Chazal et al.) is locked until the detectors are frozen.

| Claim | Database | Records | Beats or values | Data use |
|---|---|---|---|---|
| Beat detection, 2-lead ambulatory (Table 1, Figure 1) | [MIT-BIH DS1](mitdb/results/LATEST/report.md) | 22 | 42463 beats | validation (seen) |
| Paced records, open point | MIT-BIH paced | 4 | 7307 beats | in neither DS1 nor DS2 |
| Beat detection, resting 12-lead (Table 1, Figure 1) | [LUDB](ludb/results/LATEST/report.md) | 100 | 907 beats | validation (seen) |
| Noise (Figure 2) | [noise stress test](nstdb/results/LATEST/report.md) | 2 (12 noisy) | 1693 beats per SNR | validation (seen) |

- The noise stress test has 2 source records and one noise type.
- Pan-Tompkins is OSET's implementation of a published method. The external detectors are NeuroKit2's, run on one lead with NeuroKit2's own cleaning and defaults (the Methods table below); no other external detector is compared.

**Methods.**

| Group | Short name | Function | Call |
|---|---|---|---|
| OSET 12-lead pipeline (default) | OSET 12-lead pipeline | [`ecg_delineate_12lead`](../../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)) | the R peaks of the delineation chain (`out["r_peaks"]`), all leads |
| OSET likelihood detectors | OSET likelihood ENV, EIG, EIG-ENV k | [`peak_det_likelihood`](../../python/src/oset/ecg/peak_detection/peak_det_likelihood.py) ([MATLAB](../../matlab/tools/ecg/peak_detection/peak_det_likelihood.m)) | `params=None` (ENV), `{'MULTILEAD_MODE': 'EIG'}` or `{'MULTILEAD_MODE': 'EIG-ENV', 'NUM_EIG_COMPONENTS': k}` |
| Classical baseline (OSET implementation) | Pan-Tompkins (OSET), no refractory | [`peak_det_modified_pan_tompkins`](../../python/src/oset/ecg/peak_detection/peak_det_modified_pan_tompkins.py) ([MATLAB](../../matlab/tools/ecg/peak_detection/peak_det_modified_pan_tompkins.m)) | defaults; `refractory=False` for the pre-2026 behavior |
| External (benchmark-only, not OSET; never a reference) | NeuroKit2 (neurokit), NeuroKit2 Hamilton 2002, NeuroKit2 Engelse-Zeelenberg, NeuroKit2 Christov 2004, NeuroKit2 Elgendi 2010, NeuroKit2 Kalidas 2017 | `neurokit2.ecg_peaks` (NeuroKit2 0.3.0) | `nk.ecg_peaks(nk.ecg_clean(lead, fs, method), fs, method, correct_artifacts=False)` on one lead in mV (MLII or II, else the record's first signal); [common/external/README.md](../common/external/README.md) |

```python
from oset.ecg.peak_detection import peak_det_likelihood
_, _, r_peaks, _ = peak_det_likelihood(ecg, fs)   # ecg: channels x samples; r_peaks: 0-based indexes
```

```matlab
[~, ~, r_peaks] = peak_det_likelihood(ecg, fs);   % ecg: channels x samples; r_peaks: 1-based indexes
```

Reports: [MIT-BIH](mitdb/results/LATEST/report.md), [LUDB](ludb/results/LATEST/report.md), [noise stress test](nstdb/results/LATEST/report.md); every detector: [the detector comparison](LEADERBOARD.md).
