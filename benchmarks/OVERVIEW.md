# OSET benchmarks: which method, for which reference

> [!NOTE]
> Run `20261224T162447Z_93b9d5c` (OSET commit 93b9d5c, 2026-12-24T16:24:47+00:00; test set: validation_disclosed). The rules, colors, data-use labels and caveats are explained in [How to read these pages](HOW-TO-READ.md).

*Uni-G: the University of Glasgow Program, whose measurements PTB-XL+ provides.*

| Situation | Method | Measured error (mean ± SD) | Evidence |
|---|---|---|---|
| QRS and T boundaries, 12 leads, against human annotations | OSET fusion (human annotations) | QT -10.8 ± 27.6 ms (SD over beats; 200 cross-fitted LUDB records) | **A**: QT RMS lower by 7.5 ms (95 % CI 6.1 to 8.9 ms) against OSET per-beat median on the same records (mean -25.1 → -10.8 ms) |
| Intervals, 12 leads, against GE 12SL | OSET fusion (12SL), the default | QT +1.3 ± 15.4 ms (SD over records; 1413 PTB-XL fold 9 records) | **A**: QT RMS lower by 1.8 ms (95 % CI 1.1 to 2.6 ms) against OSET per-beat median on the same records |
| Intervals, 12 leads, against Uni-G | OSET fusion (Uni-G) (benchmark-only) | QT +1.6 ± 14.6 ms (SD over records; 1415 PTB-XL fold 9 records) | **A**: QT RMS lower by 2.3 ms (95 % CI 1.5 to 3.3 ms) against OSET per-beat median on the same records |
| Beat detection, 2-lead ambulatory | OSET 12-lead pipeline | Se 99.73 [99.48, 99.90] %, PPV 99.49 [98.83, 99.93] % (MIT-BIH DS1, 22 records) | **A**: every other detector's Se is lower, paired CI below 0 (largest upper bound -0.05 points) |
| ST deviation against human annotations | OSET average beat | +13.3 ± 73.3 µV (SD over episode peaks; EDB) | **B**: against OSET per-beat median, RMS: no difference detected (Δ = +0.7 µV, 95 % CI -3.2 to +6.5 µV); the interval also includes 0 for OSET per-beat median, OSET wavedet, OSET LSIM; among the eligible methods without an optional dependency, OSET average beat was the fastest in this run |

**Evidence grades.** **A**: a paired 95 % CI on the same records supports the row. **B**: validation numbers only (no paired CI supports the choice, e.g. the fastest of several methods whose intervals include 0). **C**: not scored in this run. Every number is a validation number (the PTB-XL test set, scored once, is in the [fiducial page, Section 8](ecg-fiducial-points/README.md#8-the-locked-test-pre-registered)); the full decision tables, with their data use and caveats, are on each page. [How to read these pages](HOW-TO-READ.md) gives the rules.

![QT error of each method against human annotations and against GE 12SL](figures/overview_qt.png)

*QT error, method − reference (ms); each panel has its own rows and scale. (a) Against the LUDB human annotations (taken across the 12 leads): the LUDB validation half, 100 records, 907 beats, 12 leads, 500 Hz, SD over beats; † on the 200 cross-fitted records. (b) Against GE 12SL's global QT (PTB-XL+): PTB-XL fold 9, 1420 validation records, 500 Hz, not used for calibration, SD over records. Methods: OSET fusion (human annotations) †: Bayesian fusion of OSET per-beat median, OSET wavedet and a third configuration per wave, calibrated to the LUDB human annotations on the other folds (5-fold cross-fitting); OSET fusion (12SL): the same fusion, calibrated to GE 12SL on the 400 PTB-XL tuning records (not in fold 9); OSET per-beat median: every dominant beat delineated alone, each point the median over the beats; OSET wavedet: OSET's reimplementation of wavedet, its per-beat marks merged as medians; bias-corrected: the single method minus its per-point bias, estimated on the other folds (the run's analyses); ecg-kit wavedet: the original MATLAB code; ECGDeli: the PTB-XL+ annotations (read, not run); NeuroKit2 DWT: NeuroKit2's delineator, the variant chosen by the pre-registered rule. One color per method. Dot: mean error (filled: OSET; hollow: external; half-filled: OSET per-beat median on the cross-fitted records); thick bar: ± 1 SD; caps: 95 % CI of the mean; hollow marker on a dashed bar: a bias-corrected single method; dashed vertical line: zero error. Gray band, (a): two human annotators (QTDB q1c − q2c, 7 records), 0 ± the SD of their difference; (b): Uni-G − 12SL on the same records, mean ± SD.*

## Data: training, validation and unseen test

Training, validation and the unseen test set, per database, reported separately: the databases are never pooled, and an unseen test set shares no record with training or validation. **Training**: records used to fit or tune a method; **validation**: records the numbers on these pages come from; **unseen test set**: records held out of every fit, tuning and choice, scored once. A database without an unseen test set gives validation numbers only, never test numbers. Subjects are given where the database names them (PTB-XL: patients).

| Database | Reference | In the database | Training (fit or tuning) | Validation | Unseen test set |
|---|---|---|---|---|---|
| LUDB | human annotations, 12 leads | 200 records | 100 records, to fit the shipped cardiologist-trained fusion and develop OSET's delineators; 200 records in 5 folds, for the cross-fitted fusion, each fold scored by the calibration fitted on the other four | 100 records, seen during development | **none**: every record was seen during development |
| QTDB | human annotations (q1c), 2 leads | 105 records | 52 records, to develop OSET's delineators | 53 records, seen during development | **none**: every record was seen during development |
| PTB-XL | GE 12SL and Uni-G (PTB-XL+) | 21,799 records (18,869 subjects) | 400 records (399 subjects), to fit the shipped 12SL-trained fusion; 15,409 records (13,538 subjects), folds 1-8, for the benchmark-only refits (12SL refit, Uni-G fusion) | 1,420 records (1,318 subjects), fold 9, not seen during development | 1,341 records (1,233 subjects), fold 10, **scored once** |
| MIT-BIH arrhythmia | human beat labels | 48 records (47 subjects) | 22 records (22 subjects), DS1, to develop OSET's R-peak detectors | 22 records (22 subjects), DS1 again, not a separate validation set | 22 records (22 subjects), DS2; reported during development by ecg-diagnosis, so not untouched, **locked** |
| MIT-BIH noise stress test | beats of the clean records | 12 records (2 subjects) | none set aside | 12 records (2 subjects), every noisy record, seen during development; its two clean records are in MIT-BIH DS1 | **none**: every record was seen during development |
| European ST-T | human ST annotations | 90 records (79 subjects) | none set aside | 90 records (79 subjects), every record, seen during development | **none**: every record was seen during development |
| BUT PDB | human P-wave annotations | 50 records | none set aside | 50 records, every record, seen during development | **none**: every record was seen during development |
| PWAVE | human P-wave annotations | 12 records | none set aside | 12 records, every record, seen during development | **none**: every record was seen during development |

- LUDB: The tuning and validation halves are record-disjoint (the database does not name its subjects); the cross-fitted fusion is the only method fitted on validation records, by 5-fold cross-validation, never on the fold it scores.
- QTDB: The tuning and validation halves are record-disjoint (the database does not name its subjects).
- PTB-XL: Patient-disjoint: no patient has records in two of the training, validation and test lists, and every patient with a record used during development (the legacy and ecg-diagnosis lists) is left out of folds 9 and 10 (0 subjects shared between any two of its 4 lists, config/split_subjects.json).
- MIT-BIH arrhythmia: DS1 and DS2 are record-disjoint (de Chazal et al. 2004); records 201 and 202 come from the same subject, 201 in DS1 and 202 in DS2.

## The pages

- [R-peak detection](ecg-r-peak-detection/README.md): finding every beat (Se, PPV), and under noise.
- [ECG fiducial points](ecg-fiducial-points/README.md): where each wave starts and ends, against human annotations, GE 12SL and Uni-G.
- [12-lead measurements](ecg-12lead-measurements/README.md): the per-record values a report prints, against 12SL.
- [ST level](ecg-st-level/README.md): the ST deviation against the European ST-T database.
- [How to read these pages](HOW-TO-READ.md): the rules, colors, data use, who made the references, honesty notes and the protocol.
