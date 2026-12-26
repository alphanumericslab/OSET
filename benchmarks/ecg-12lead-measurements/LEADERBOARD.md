# 12-lead ECG measurements: every measure

> [!NOTE]
> Run `20261224T162447Z_93b9d5c` (OSET commit 93b9d5c, 2026-12-24T16:24:47+00:00; test set: validation_disclosed). The rules, colors, data-use labels and caveats are explained in [How to read these pages](../HOW-TO-READ.md).

## Data: training, validation and unseen test

Training, validation and the unseen test set, per database, reported separately: the databases are never pooled, and an unseen test set shares no record with training or validation. **Training**: records used to fit or tune a method; **validation**: records the numbers on these pages come from; **unseen test set**: records held out of every fit, tuning and choice, scored once. A database without an unseen test set gives validation numbers only, never test numbers. Subjects are given where the database names them (PTB-XL: patients).

| Database | Reference | In the database | Training (fit or tuning) | Validation | Unseen test set |
|---|---|---|---|---|---|
| PTB-XL | GE 12SL and the University of Glasgow Program (Uni-G; PTB-XL+) | 21,799 records (18,869 subjects) | 400 records (399 subjects), to fit the shipped 12SL-trained fusion; 15,409 records (13,538 subjects), folds 1-8, for the benchmark-only refits (12SL refit, Uni-G fusion) | 1,420 records (1,318 subjects), fold 9, not seen during development | 1,341 records (1,233 subjects), fold 10, **scored once** |

- PTB-XL: Patient-disjoint: no patient has records in two of the training, validation and test lists, and every patient with a record used during development (the legacy and ecg-diagnosis lists) is left out of folds 9 and 10 (0 subjects shared between any two of its 4 lists, config/split_subjects.json).

One row per measure, one column per method: mean ± SD over records of the error against GE 12SL in the measure's own unit, with the number of records; the last column is Uni-G − 12SL on the same records where both programs report the measure. Compare methods within a row only: the rows are different quantities.

![Bias-SD plane of each central measurement against 12SL](figures-leaderboard/bias_sd_planes.png)

*One bias–SD plane per central measure, each in its own unit; gray cross: Uni-G − 12SL; dotted: iso-RMS.*

| Measure (unit) | OSET features (per-beat median) | OSET features (default: fusion 12SL) | ECGDeli | Uni-G − 12SL |
|---|---|---|---|---|
| PR interval (ms) | +1.7 ± 13.9 (n 1276) | +0.3 ± 13.6 (n 1276) | +3.5 ± 14.6 (n 1298) | -3.6 ± 14.0 (n 1275) |
| P duration (ms) | -2.5 ± 17.0 (n 1270) | -0.7 ± 16.7 (n 1270) | +29.2 ± 16.6 (n 1278) | -0.1 ± 15.7 (n 1269) |
| QRS duration (ms) | +1.0 ± 8.9 (n 1420) | +0.0 ± 7.8 (n 1420) | +28.0 ± 15.6 (n 1420) | +1.8 ± 8.6 (n 1420) |
| QT interval (ms) | +2.6 ± 19.2 (n 1415) | +1.7 ± 17.8 (n 1415) | +29.1 ± 48.6 (n 1420) | +0.6 ± 17.3 (n 1420) |
| QTc (Bazett) (ms) | +3.9 ± 20.8 (n 1415) | +2.8 ± 19.2 (n 1415) | – | not in this run |
| QT_IntFridericia_Global (ms) | +3.3 ± 20.2 (n 1415) | +2.2 ± 18.6 (n 1415) | – | not in this run |
| QT_IntFramingham_Global (ms) | +2.1 ± 17.8 (n 1415) | +1.2 ± 16.4 (n 1415) | – | not in this run |
| P_DurFull (ms) | -12.7 ± 19.3 (n 1269) | -12.7 ± 19.3 (n 1269) | +31.0 ± 24.0 (n 1290) | not in this run |
| Q_Dur (ms) | +0.7 ± 16.4 (n 1420) | +0.7 ± 16.4 (n 1420) | – | not in this run |
| R_Dur (ms) | -1.1 ± 10.8 (n 1420) | -1.1 ± 10.8 (n 1420) | – | not in this run |
| S_Dur (ms) | -0.6 ± 15.3 (n 1420) | -0.6 ± 15.3 (n 1420) | – | not in this run |
| Rp_Dur (ms) | +0.0 ± 7.1 (n 1420) | +0.0 ± 7.1 (n 1420) | – | not in this run |
| P+_Amp (µV) | -5.6 ± 18.2 (n 1420) | -5.6 ± 18.2 (n 1420) | – | not in this run |
| P_Amp (µV) | – | – | -33.5 ± 101.9 (n 1420) | not in this run |
| Q_Amp (µV) | -0.6 ± 169.3 (n 1420) | -0.6 ± 169.3 (n 1420) | -35.0 ± 290.0 (n 1420) | not in this run |
| R_Amp (µV) | +2.4 ± 107.6 (n 1420) | +2.4 ± 107.6 (n 1420) | -157.1 ± 253.7 (n 1420) | not in this run |
| S_Amp (µV) | +6.6 ± 182.8 (n 1420) | +6.6 ± 182.8 (n 1420) | -293.1 ± 581.0 (n 1420) | not in this run |
| Rp_Amp (µV) | -0.1 ± 73.8 (n 1420) | -0.1 ± 73.8 (n 1420) | – | not in this run |
| Sp_Amp (µV) | -0.5 ± 33.6 (n 1420) | -0.5 ± 33.6 (n 1420) | – | not in this run |
| QRS_AmpPP (µV) | +8.1 ± 140.1 (n 1420) | +8.1 ± 140.1 (n 1420) | – | not in this run |
| T_Amp (µV) | +3.6 ± 47.8 (n 1419) | +3.6 ± 47.8 (n 1419) | -52.5 ± 145.1 (n 1420) | not in this run |
| ST_Amp (µV) | -3.7 ± 40.6 (n 1420) | -3.7 ± 40.6 (n 1420) | – | not in this run |
| ST_Amp116 (µV) | -3.9 ± 36.9 (n 1420) | -3.9 ± 36.9 (n 1420) | – | not in this run |
| ST_Amp18 (µV) | -16.0 ± 55.3 (n 1420) | -16.0 ± 55.3 (n 1420) | – | not in this run |
| R_AxisFrontal_Global (deg) | -1.1 ± 9.1 (n 1420) | -1.1 ± 9.1 (n 1420) | – | not in this run |
| P_AxisFront_Global (deg) | -8.9 ± 23.0 (n 1270) | -8.9 ± 23.0 (n 1270) | – | not in this run |
| HR_Ventr_Global (bpm) | 0.0 ± 1.0 (n 1420) | 0.0 ± 1.0 (n 1420) | – | not in this run |
| HR_Atrial_Global (bpm) | +0.8 ± 21.6 (n 1321) | +1.0 ± 21.3 (n 1320) | – | not in this run |
| RR_Mean_Global (ms) | +1.3 ± 11.6 (n 1420) | +1.3 ± 11.6 (n 1420) | +0.6 ± 22.4 (n 1420) | not in this run |
| QRS_Count_Global (count) | +0.0 ± 0.3 (n 1420) | +0.0 ± 0.3 (n 1420) | – | not in this run |
