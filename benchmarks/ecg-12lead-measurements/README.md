# 12-lead ECG measurements: the numbers a report prints

The per-record clinical values computed from the fiducial points (durations, amplitudes in µV, ST levels and axes) against GE 12SL's measurement matrix. *How this differs:* these are **per-record values** derived from the [fiducial points](../ecg-fiducial-points/README.md) (times per beat).

> [!NOTE]
> Run `20261224T162447Z_93b9d5c` (OSET commit 93b9d5c, 2026-12-24T16:24:47+00:00; test set: validation_disclosed). The rules, colors, data-use labels and caveats are explained in [How to read these pages](../HOW-TO-READ.md).

## Data: training, validation and unseen test

Training, validation and the unseen test set, per database, reported separately: the databases are never pooled, and an unseen test set shares no record with training or validation. **Training**: records used to fit or tune a method; **validation**: records the numbers on these pages come from; **unseen test set**: records held out of every fit, tuning and choice, scored once. A database without an unseen test set gives validation numbers only, never test numbers. Subjects are given where the database names them (PTB-XL: patients).

| Database | Reference | In the database | Training (fit or tuning) | Validation | Unseen test set |
|---|---|---|---|---|---|
| PTB-XL | GE 12SL and the University of Glasgow Program (Uni-G; PTB-XL+) | 21,799 records (18,869 subjects) | 400 records (399 subjects), to fit the shipped 12SL-trained fusion; 15,409 records (13,538 subjects), folds 1-8, for the benchmark-only refits (12SL refit, Uni-G fusion) | 1,420 records (1,318 subjects), fold 9, not seen during development | 1,341 records (1,233 subjects), fold 10, **scored once** |

- PTB-XL: Patient-disjoint: no patient has records in two of the training, validation and test lists, and every patient with a record used during development (the legacy and ecg-diagnosis lists) is left out of folds 9 and 10 (0 subjects shared between any two of its 4 lists, config/split_subjects.json).

## 0. The answer

The reference here is GE 12SL, an algorithm, so every number is concordance, not accuracy. [`ecg_features_12lead`](../../python/src/oset/ecg/features/ecg_features_12lead.py) ([MATLAB](../../matlab/tools/ecg/features/ecg_features_12lead.m)) with its default delineation on PTB-XL fold 9: QT +1.7 ± 17.8 ms against 12SL (SD over records), ECGDeli +29.1 ± 48.6 ms. The default delineation was calibrated to 12SL on other patients, which favors it on this reference; against human annotations the [fiducial-point page](../ecg-fiducial-points/README.md#2-against-human-annotations) applies.

**Against GE 12SL**

*Robust bias: the median over records of each record's median error. Robust SD: 1.4826 × the median absolute deviation (MAD) of those record medians.*

| Situation | Reference | Method | Measured result (paired 95 % CI) | Data use | Caveat |
|---|---|---|---|---|---|
| The numbers a report prints | GE 12SL | OSET default (ECGDeli as the comparator) | QT: +1.7 ± 17.8 ms against ECGDeli +29.1 ± 48.6 ms (SD over records); ECGDeli − OSET, paired: paired abs. robust bias higher by 8.0 ms (95 % CI 6.0 to 10.0 ms); SD higher by 30.6 ms (95 % CI 27.3 to 34.1 ms) | [PTB-XL fold 9](ptbxl_12sl/results/LATEST/report.md), validation, not used for calibration, 1415 common records | concordance, not accuracy [1] |
| Intervals, 12 leads (G) | GE 12SL (G) | OSET fusion (12SL), the default | QT mean error +2.3 → +1.3 ms; paired abs. robust bias: no difference detected (Δ = 0.0 ms, 95 % CI -2.0 to 0.0 ms); paired SD lower by 1.7 ms (95 % CI 1.0 to 2.5 ms) | [PTB-XL fold 9](../ecg-fiducial-points/ptbxl_12sl/results/LATEST/report.md), validation, not used for calibration, 1420 records | concordance, not accuracy [2] |

1. Compared on the 10 entries both give; the other entries have no ECGDeli value.
2. QT RMS lower by 1.8 ms (95 % CI 1.1 to 2.6 ms) against OSET per-beat median, same records. Against the LUDB human annotations its QT mean error is -29.5 ms, a difference of convention: for that reference the human-annotation calibration applies.

**Practical**

| Situation | Reference | Method | Measured result (paired 95 % CI) | Data use | Caveat |
|---|---|---|---|---|---|
| MATLAB or Python | – | descriptive, no recommendation: either | every OSET method exists in both | – | the benchmarks ran Python [3] |

3. The MATLAB twins are checked against Python reference outputs ([test_python_reference.m](../../matlab/tests/unit/test_python_reference.m)).

## 1. The reference: GE 12SL's measurement matrix

12SL measures on its own median beat with its own conventions (G), and a second commercial program does not agree with it: on the same records Uni-G − 12SL has an SD of 17.3 ms on the QT and 8.6 ms on the QRS duration (the gray band in Figure 1). PTB-XL is used at 500 Hz only (records500).

| Database | fs (Hz) | Leads | Reference | Data use |
|---|---|---|---|---|
| [PTB-XL](ptbxl_12sl/results/LATEST/report.md) 1.0.3 + PTB-XL+ 1.0.1 | 500 | 12 | GE 12SL measurement matrix (G) | validation, not used for calibration |

## 2. Against GE 12SL

**Figure 1. Against 12SL, OSET default has a lower RMS than ECGDeli on 4 of the 4 central measures ECGDeli gives**

![Error of each method against 12SL, per central measurement](figures/forest_measurements.png)

Mean ± SD over records against 12SL, per measure: PR interval OSET (per-beat median) +1.7 ± 13.9, OSET (default: fusion 12SL) +0.3 ± 13.6, ECGDeli +3.5 ± 14.6 ms; P duration OSET (per-beat median) -2.5 ± 17.0, OSET (default: fusion 12SL) -0.7 ± 16.7, ECGDeli +29.2 ± 16.6 ms; QRS duration OSET (per-beat median) +1.0 ± 8.9, OSET (default: fusion 12SL) +0.0 ± 7.8, ECGDeli +28.0 ± 15.6 ms; QT interval OSET (per-beat median) +2.6 ± 19.2, OSET (default: fusion 12SL) +1.7 ± 17.8, ECGDeli +29.1 ± 48.6 ms; QTc (Bazett) OSET (per-beat median) +3.9 ± 20.8, OSET (default: fusion 12SL) +2.8 ± 19.2 ms. Error, method − GE 12SL, per central measure in its own unit (one panel each). PTB-XL fold 9: 1420 validation records, 500 Hz, not used for calibration; one value per record; SD over records. Reference: GE 12SL's measurement matrix (PTB-XL+). Methods: OSET default: `ecg_features_12lead` on the OSET fusion (12SL) delineation (the fusion calibrated to 12SL on the 400 PTB-XL tuning records); OSET per-beat median: the same on the OSET per-beat median delineation (untrained); ECGDeli: the PTB-XL+ values (read, not run). Dot: mean; thick bar: ± 1 SD; caps: 95 % CI of the mean; gray band: Uni-G − 12SL on the same records, mean ± SD; dashed line: zero error; "not given": the method does not report the measure. Measures are never compared with each other, only methods within a measure. Bias–SD planes: [the full method comparison](LEADERBOARD.md).

**Table 1. On 4 of the 5 central measures OSET default has the smallest SD against 12SL of the scored methods.** Mean ± SD over records of the error against 12SL in the measure's own unit (n records). Every other measure: [the full method comparison](LEADERBOARD.md).

| Measure (unit) | OSET features (per-beat median) | OSET features (default: fusion 12SL) | ECGDeli | Uni-G − 12SL |
|---|---|---|---|---|
| PR interval (ms) | +1.7 ± 13.9 (n 1276) | +0.3 ± 13.6 (n 1276) | +3.5 ± 14.6 (n 1298) | -3.6 ± 14.0 (n 1275) |
| P duration (ms) | -2.5 ± 17.0 (n 1270) | -0.7 ± 16.7 (n 1270) | +29.2 ± 16.6 (n 1278) | -0.1 ± 15.7 (n 1269) |
| QRS duration (ms) | +1.0 ± 8.9 (n 1420) | +0.0 ± 7.8 (n 1420) | +28.0 ± 15.6 (n 1420) | +1.8 ± 8.6 (n 1420) |
| QT interval (ms) | +2.6 ± 19.2 (n 1415) | +1.7 ± 17.8 (n 1415) | +29.1 ± 48.6 (n 1420) | +0.6 ± 17.3 (n 1420) |
| QTc (Bazett) (ms) | +3.9 ± 20.8 (n 1415) | +2.8 ± 19.2 (n 1415) | – | not in this run |

## 3. Agreement and where it breaks

The scatter shows alignment, bias and spread at once; the Bland–Altman plot beside it shows whether the error grows with the value.

**Figure 2. QT interval, method against 12SL and Bland–Altman**

![Scatter and Bland-Altman plots of the QT interval against 12SL](figures/agreement_qt.png)

*QT interval, PTB-XL fold 9, up to 1420 records per method (OSET features (default: fusion 12SL), OSET features (per-beat median), ECGDeli): per method the scatter against GE 12SL (identity line, the same range on both axes; top) and the Bland–Altman plot (method − 12SL; bottom) on shared axes, one translucent dot per record (the run's values table; denser regions read darker). OSET default: ecg_features_12lead on the OSET fusion (12SL) delineation; OSET per-beat median: the same on the OSET per-beat median delineation; ECGDeli: the PTB-XL+ values. Lines: the bias and 95 % limits of agreement of the records with a value (those of the points outside the axes included), each labeled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 40 of 4250 points on the scatter plots, 18 on the Bland–Altman plots, counted per panel.*

**Figure 3. QRS duration, method against 12SL and Bland–Altman**

![Scatter and Bland-Altman plots of the QRS duration against 12SL](figures/agreement_qrsdur.png)

*QRS duration, PTB-XL fold 9, up to 1420 records per method (OSET features (default: fusion 12SL), OSET features (per-beat median), ECGDeli): per method the scatter against GE 12SL (identity line, the same range on both axes; top) and the Bland–Altman plot (method − 12SL; bottom) on shared axes, one translucent dot per record (the run's values table; denser regions read darker). OSET default: ecg_features_12lead on the OSET fusion (12SL) delineation; OSET per-beat median: the same on the OSET per-beat median delineation; ECGDeli: the PTB-XL+ values. Lines: the bias and 95 % limits of agreement of the records with a value (those of the points outside the axes included), each labeled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 24 of 4260 points on the scatter plots, 21 on the Bland–Altman plots, counted per panel.*

## 4. Limits, and what each claim rests on

Concordance with an algorithm, on validation records not used for calibration; the PTB-XL test list (fold 10) was scored once for the fiducial points only ([fiducial page, Section 8](../ecg-fiducial-points/README.md#8-the-locked-test-pre-registered)), not for these measurements.

| Claim | Database | Records | Beats or values | Data use |
|---|---|---|---|---|
| Every measurement against GE 12SL (Figures 1 to 3, Table 1) | [PTB-XL fold 9](ptbxl_12sl/results/LATEST/report.md) | 1420 | one value per record and entry; QT given on 1415 (99.6 %) | validation, not used for calibration |
| OSET against ECGDeli (Figure 1, Table 1) | PTB-XL fold 9, the common entries | QT: 1415 records both give | 10 entries | validation, not used for calibration |

- ECGDeli is read from PTB-XL+, never run; some of its definitions differ from 12SL's (stated in the report).

**Methods.**

| Group | Short name | What it is |
|---|---|---|
| OSET default | OSET features (default: fusion 12SL) | `ecg_features_12lead` with the default delineation (OSET fusion (12SL)) |
| OSET component delineation | OSET features (per-beat median) | the same with OSET per-beat median |
| External comparator | ECGDeli | ECGDeli's measurements as precomputed by PTB-XL+ (read, never run) |

```python
from oset.ecg.features import ecg_features_12lead
f = ecg_features_12lead(ecg_uv, fs, leads)          # ecg_uv: leads x samples (uV)
qt_ms, st80_v2_uv = f["QT_interval_ms"], f["ST80_uV[V2]"]
```

```matlab
[f, info] = ecg_features_12lead(ecg_uv, fs, leads);  % ecg_uv: leads x samples (uV)
qt_ms = f.QT_interval_ms;  st80_v2_uv = f.ST80_uV_V2_;
```

Report: [ptbxl_12sl](ptbxl_12sl/results/LATEST/report.md); every measure: [the full method comparison](LEADERBOARD.md).
