# ST level: ischaemia-relevant ST deviation

The ST deviation (µV) against the European ST-T database annotations. *How this differs:* one **value per episode peak**, read from the average beat at a time set by the [fiducial points](../ecg-fiducial-points/README.md) (the J point).

> [!NOTE]
> Run `20261224T162447Z_93b9d5c` (OSET commit 93b9d5c, 2026-12-24T16:24:47+00:00; test set: validation_disclosed). The rules, colors, data-use labels and caveats are explained in [How to read these pages](../HOW-TO-READ.md).

## Data: training, validation and unseen test

Training, validation and the unseen test set, per database, reported separately: the databases are never pooled, and an unseen test set shares no record with training or validation. **Training**: records used to fit or tune a method; **validation**: records the numbers on these pages come from; **unseen test set**: records held out of every fit, tuning and choice, scored once. A database without an unseen test set gives validation numbers only, never test numbers. Subjects are given where the database names them (PTB-XL: patients).

| Database | Reference | In the database | Training (fit or tuning) | Validation | Unseen test set |
|---|---|---|---|---|---|
| European ST-T | human ST annotations | 90 records (79 subjects) | none set aside | 90 records (79 subjects), every record, seen during development | **none**: every record was seen during development |

## 0. The answer

The reference is the EDB human ST annotations. OSET average beat (for the delineators the paired ΔRMS interval against OSET per-beat median includes 0, so the direction is unresolved; the fastest in this run without an optional dependency is reported), at 368 episode peaks in 86 records with the EDB reading (J + 80 ms, J + 60 ms above 120 bpm): +13.3 ± 73.3 µV (SD over episode peaks). The choice of reading moves the SD more than the delineator does.

**Against human annotations**

*Robust bias: the median over records of each record's median error. Robust SD: 1.4826 × the median absolute deviation (MAD) of those record medians.*

| Situation | Reference | Method | Measured result (paired 95 % CI) | Data use | Caveat |
|---|---|---|---|---|---|
| ST deviation | EDB human ST annotations | OSET average beat (fastest eligible method) | SD 72.6 [58.3, 89.5] µV (OSET per-beat median); OSET average beat: RMS: no difference detected (Δ = +0.7 µV, 95 % CI -3.2 to +6.5 µV) against OSET per-beat median; paired abs. robust bias: no difference detected (Δ = +5.5 µV, 95 % CI 0.0 to +17.9 µV); SD: no difference detected (Δ = +0.7 µV, 95 % CI -3.1 to +6.2 µV) | [EDB](edb/results/LATEST/report.md), validation (seen), 86 records | the reading moves the SD more [1] |

1. The paired ΔRMS interval includes 0 for: OSET per-beat median, OSET average beat, OSET wavedet, OSET LSIM. Among those without an optional dependency, OSET average beat was the fastest in this run. The reference is read in 50 µV steps.

## 1. The reference: the EDB human ST annotations

"Two cardiologists worked independently to annotate each record beat-by-beat"; "Annotations made by the two cardiologists were compared, disagreements were resolved by the coordinating group in Pisa" ([PhysioNet](https://physionet.org/content/edb/1.0.0/); Taddei et al. 1992). The ST deviation is annotated at each episode peak in steps of 50 µV (a quantization of step / √12 = 14.4 µV, small against the CI widths below). Read as a line fitted over the ST segment, the ST level is a case in which a maximum-likelihood estimator reaches the Cramér–Rao bound ([Fattahi & Sameni 2022](https://doi.org/10.1109/TSP.2022.3182113)); the bound itself is not computed here. Database: European ST-T database 1.0.0, 2 leads, 250 Hz; data use: validation (seen).

## 2. Against human annotations

**Figure 1. Against the EDB human ST annotations every delineator's ST error has an SD of 71 to 87 µV over episode peaks and a mean of +13 to +18 µV**

![ST error of every delineator and reading](figures/forest_st.png)

The readings of OSET per-beat median span an SD of 71 to 94 µV, the delineators (EDB reading) 71 to 87 µV. ST deviation error, method − EDB human ST annotations (µV). European ST-T database: 86 records, 368 episode peaks, 2 leads, 250 Hz; SD over episode peaks. One row per delineator and reading (13 rows; OSET fusion (12SL) gives the ST values of OSET per-beat median and is merged into it). Delineators, read with the EDB reading (J + 80 ms, J + 60 ms above 120 bpm): OSET per-beat median: every dominant beat delineated alone, each point the median over the beats; OSET average beat: the delineation of the median beat; OSET wavedet: OSET's reimplementation of wavedet, its per-beat marks merged as medians; OSET LSIM: a latent structure influence model per lead (LSIM-Deli); none is trained on EDB. The other rows read OSET per-beat median's average beat with another time or baseline, or are the ST values of `ecg_features_12lead`. Color: the delineator (EDB-reading rows); gray: the other readings, told apart by marker and name. Dot: mean; thick bar: ± 1 SD; caps: 95 % CI of the mean; dashed line: zero error.

**Table 1. No row has a lower RMS than OSET per-beat median; 1 has a higher one (STJ_uV (J point): RMS higher by 23.0 µV (95 % CI 12.2 to 33.7 µV)); the reading moves the SD over 23 µV, the delineator over 16 µV.** Every delineator and reading; rows with identical outputs are merged. **Bold** indicates that the entire 95 % CI of the paired difference against the reference row favors the method: a lower error, or a higher sensitivity or positive predictive value. One rule for every statistic (ΔRMS, ΔSD, Δ|robust bias|, Δrobust SD, ΔSe). The intervals are not adjusted for the number of comparisons: each is a 95 % interval for its own difference, so among many comparisons a few marked differences are expected by chance (about one in twenty of the comparisons with no true difference).

| Method (reading) | Data use | Mean (µV) [95 % CI] | SD over peaks (µV) [95 % CI] | Robust bias (µV) [95 % CI] | Robust SD (µV) [95 % CI] | RMS over peaks (µV) | MAE (µV) | Peaks / records |
|---|---|---|---|---|---|---|---|---|
| OSET per-beat median: EDB reading (ref.) = OSET fusion (12SL) (identical outputs, merged) | val. (seen) | +13.2 [+5.1, +21.8] | 72.6 [58.3, 89.5] | +14.7 [+3.9, +30.0] | 44.1 [31.4, 58.0] | 73.8 | 52.5 | 368 / 86 |
| OSET average beat: EDB reading | val. (seen) | +13.3 [+4.6, +22.2] | 73.3 [58.8, 90.5] | +20.2 [+7.6, +38.9] | 49.1 [38.2, 61.2] | 74.5 | 52.5 | 368 / 86 |
| OSET wavedet: EDB reading | val. (seen) | +17.8 [+8.8, +27.0] | 71.2 [60.2, 82.9] | +19.0 [+6.8, +36.9] | 46.2 [33.1, 62.8] | 73.3 | 52.8 | 368 / 86 |
| OSET LSIM: EDB reading | val. (seen) | +14.0 [+5.1, +23.8] | 86.8 [59.2, 124.0] | +19.0 [+6.2, +34.0] | 48.2 [36.3, 60.3] | 87.9 | 53.8 | 368 / 86 |
| OSET per-beat median: J + 80/60 ms, line on the ST segment, 10 ms before the QRS onset | val. (seen) | +13.3 [+4.6, +22.4] | 73.9 [60.1, 90.4] | +14.0 [+5.3, +26.7] | 44.5 [33.1, 60.3] | 75.1 | 53.5 | 368 / 86 |
| OSET per-beat median: J + 80/60 ms, quadratic on the ST segment, 10 ms before the QRS onset | val. (seen) | +13.1 [+4.9, +21.6] | 73.3 [58.9, 90.5] | +17.7 [+3.2, +27.3] | 49.3 [37.7, 59.6] | 74.4 | 53.0 | 368 / 86 |
| OSET per-beat median: J + 80/60 ms, one sample, line on the PR segment | val. (seen) | +13.8 [+5.7, +22.2] | 71.3 [58.1, 86.6] | +12.3 [+7.0, +25.6] | 44.6 [31.4, 59.8] | 72.6 | 52.1 | 368 / 86 |
| OSET per-beat median: J + 80/60 ms, line on the ST segment, line on the PR segment | val. (seen) | +13.8 [+5.3, +22.7] | 72.6 [60.1, 87.2] | +18.4 [+3.6, +27.8] | 46.6 [33.1, 60.5] | 73.9 | 53.3 | 368 / 86 |
| OSET per-beat median: J + 80/60 ms, quadratic on the ST segment, line on the PR segment | val. (seen) | +13.6 [+5.4, +21.9] | 71.9 [58.6, 87.6] | +17.9 [+1.3, +28.8] | 49.5 [36.1, 60.3] | 73.2 | 52.6 | 368 / 86 |
| OSET per-beat median: ecg_features_12lead ST80_uV, J + 80 ms at every rate | val. (seen) | +14.5 [+6.6, +23.0] | 72.1 [58.5, 88.0] | +10.7 [+3.2, +27.3] | 44.4 [30.7, 58.4] | 73.5 | 52.8 | 368 / 86 |
| OSET per-beat median: ecg_features_12lead ST_J40_uV, J + 40 ms | val. (seen) | +20.0 [+10.1, +30.8] | 78.1 [66.8, 90.2] | +24.1 [+8.9, +44.2] | 62.0 [45.8, 82.8] | 80.6 | 60.5 | 368 / 86 |
| OSET per-beat median: ecg_features_12lead STJ_uV, J point | val. (seen) | +23.1 [+10.9, +36.4] | 93.9 [82.5, 105.8] | +28.6 [+4.3, +54.0] | 75.1 [57.6, 90.7] | 96.7 | 74.4 | 368 / 86 |
| OSET per-beat median: ecg_features_12lead STJ_iso_uV, J point, PQ and TP level | val. (seen) | +19.8 [+8.5, +32.8] | 89.9 [78.2, 102.1] | +26.5 [+4.8, +48.1] | 67.4 [52.8, 86.2] | 92.1 | 70.0 | 329 / 82 |

## 3. Agreement and where it breaks

**Figure 2. ST deviation, method against human annotations and Bland–Altman**

![Scatter and Bland-Altman plots of the ST deviation](figures/agreement_st.png)

*ST deviation (µV), European ST-T database, 368 episode peaks per delineator, EDB reading (OSET per-beat median, OSET average beat, OSET wavedet; the other rows are in Figure 1 and Table 1): per delineator the scatter against the EDB human ST annotations (identity line, the same range on both axes; top) and the Bland–Altman plot (method − human annotations, µV; bottom), on shared axes, one point per episode peak (the run's values table). Lines: the bias and 95 % limits of agreement of the scored peaks (those of the points outside the axes included). Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 7 of 1104 points on the scatter plots, 12 on the Bland–Altman plots, counted per panel.*

## 4. Limits, and what each claim rests on

Every EDB record was seen during development and no locked ST test set exists; two leads only.

| Claim | Database | Records | Beats or values | Data use |
|---|---|---|---|---|
| ST deviation (Figures 1 and 2, Table 1) | [EDB](edb/results/LATEST/report.md) | 86 | 368 episode peaks | validation (seen) |

**Methods.** The ST deviation is read by the benchmark from the average beat of each delineator (its J point), and by [`ecg_features_12lead`](../../python/src/oset/ecg/features/ecg_features_12lead.py) ([MATLAB](../../matlab/tools/ecg/features/ecg_features_12lead.m)) (`ST80_uV`, `STJ_uV`, ...). Report: [edb](edb/results/LATEST/report.md).
