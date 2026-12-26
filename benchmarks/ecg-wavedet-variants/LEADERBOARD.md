# Leaderboard: Wavedet variants

OSET's wavedet reimplementation against the original ecg-kit 1.0 wavedet on the same beats and references (paired, from a run of the fiducial-point benchmarks): accuracy and agreement.

*Robust bias: the median over records of each record's median error. Robust SD: 1.4826 × the median absolute deviation (MAD) of those record medians.*

Rankings are given per reference and never merged into one score. References in order: the cardiologists' annotations, then GE 12SL and the University of Glasgow Program (Uni-G; each apart); no other algorithm is used as a reference. Each entry links to the benchmark's report and states the data use of its numbers (tuning, validation on records seen during development, validation on records not seen, or test). Per item: the value with its 95 % record-bootstrap interval, the robust bias with its interval, the robust SD, the Se within the CSE tolerance and the records / reference beats; never the RMS alone. A value is bold only when the 95 % interval of its paired difference against the reference row excludes 0 (no minimal relevant difference; the floors are descriptive); the intervals are not adjusted for the number of comparisons, so among many comparisons a few bold values are expected by chance; ties and overlaps are not bold, and tuning data never is. The statistics are defined in benchmarks/PROTOCOL.md.

## Data: training, validation and unseen test

Training, validation and the unseen test set, per database, reported separately: the databases are never pooled, and an unseen test set shares no record with training or validation. **Training**: records used to fit or tune a method; **validation**: records the numbers on these pages come from; **unseen test set**: records held out of every fit, tuning and choice, scored once. A database without an unseen test set gives validation numbers only, never test numbers. Subjects are given where the database names them (PTB-XL: patients).

| Database | Reference | In the database | Training (fit or tuning) | Validation | Unseen test set |
|---|---|---|---|---|---|
| LUDB | human annotations, 12 leads | 200 records | 100 records, to fit the shipped cardiologist-trained fusion and develop OSET's delineators; 200 records in 5 folds, for the cross-fitted fusion, each fold scored by the calibration fitted on the other four | 100 records, seen during development | **none**: every record was seen during development |
| QTDB | human annotations (q1c), 2 leads | 105 records | 52 records, to develop OSET's delineators | 53 records, seen during development | **none**: every record was seen during development |
| PTB-XL | GE 12SL and Uni-G (PTB-XL+) | 21,799 records (18,869 subjects) | 400 records (399 subjects), to fit the shipped 12SL-trained fusion; 15,409 records (13,538 subjects), folds 1-8, for the benchmark-only refits (12SL refit, Uni-G fusion) | 1,420 records (1,318 subjects), fold 9, not seen during development | 1,341 records (1,233 subjects), fold 10, **scored once** |

- LUDB: The tuning and validation halves are record-disjoint (the database does not name its subjects); the cross-fitted fusion is the only method fitted on validation records, by 5-fold cross-validation, never on the fold it scores.
- QTDB: The tuning and validation halves are record-disjoint (the database does not name its subjects).
- PTB-XL: Patient-disjoint: no patient has records in two of the training, validation and test lists, and every patient with a record used during development (the legacy and ecg-diagnosis lists) is left out of folds 9 and 10 (0 subjects shared between any two of its 4 lists, config/split_subjects.json).

## Models

Every model is an OSET tool (marked "(OSET)") or an external comparison method (marked "external, not OSET", benchmark-only, never a reference); its function (an OSET one linked to its Python source and MATLAB twin) and keyword arguments are those of config/methods.json, as the benchmark code calls them (benchmarks/README.md, "Models and the functions they call").

| Method | OSET function | Keyword arguments | Used in |
|---|---|---|---|
| wavedet reimplementation (OSET) | [`ecg_delineate_12lead`](../../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)); points: [`ecg_delineate_wavedet`](../../python/src/oset/ecg/delineation/ecg_delineate_wavedet.py) ([MATLAB](../../matlab/tools/ecg/delineation/ecg_delineate_wavedet.m)) | `fiducial_source='wavedet'` | implementations |
| wavedet, ecg-kit 1.0 (original MATLAB code) | external, not OSET: `wavedet_interface (ecg-kit 1.0, MATLAB)` ([README](../common/external/README.md)) | its defaults; R peaks given (r_source 'pipeline'; 'reference' in wavedet_martinez); input: none (the signal as recorded); multilead: SLR (ecg-kit); requires ECGKIT_ROOT, MATLAB | implementations |
| wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | external, not OSET: `wavedet_interface (ecg-kit 1.0, MATLAB)` ([README](../common/external/README.md)) | its defaults; R peaks given (r_source 'pipeline'; 'reference' in wavedet_martinez); input: median baseline removed (baseline_sliding_window, 200 then 600 ms); multilead: SLR (ecg-kit); requires ECGKIT_ROOT, MATLAB | implementations |

## [OSET wavedet against the original ecg-kit wavedet](implementations/results/LATEST/report.md)

OSET e95f4c0, 2026-12-26.

Data use: validation (LUDB and QTDB seen during development; PTB-XL fold 9 not seen); test (PTB-XL fold 10).

- Against the original ecg-kit wavedet (as recorded), on validation, OSET's RMS is lower on 8, higher on 0 and unresolved (interval includes 0) on 18 of 26 measures; on the unseen test set, OSET's RMS is lower on 0, higher on 0 and unresolved (interval includes 0) on 8 of 8 measures.
