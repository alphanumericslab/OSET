# ECG fiducial points: where each wave starts and ends

The timing (ms) of the P, QRS and T onsets, peaks and ends, beat by beat, against human annotations, GE 12SL or Uni-G. *How this differs:* fiducial points are **times per beat**; the [12-lead measurements](../ecg-12lead-measurements/README.md) are per-record values derived from them; [R-peak detection](../ecg-r-peak-detection/README.md) comes before both.

> [!NOTE]
> Run `20261224T162447Z_93b9d5c` (OSET commit 93b9d5c, 2026-12-24T16:24:47+00:00; test set: validation_disclosed). The rules, colours, data-use labels and caveats are on one page: [HOW-TO-READ.md](../HOW-TO-READ.md).

## Data: training, validation and unseen test

Training, validation and the unseen test set, per database, never mixed. **Training**: records used to fit or tune a method; **validation**: records the numbers on these pages come from; **unseen test set**: records held out of every fit, tuning and choice, scored once. A database without an unseen test set gives validation numbers only, never test numbers. Subjects are given where the database names them (PTB-XL: patients).

| Database | Reference | In the database | Training (fit or tuning) | Validation | Unseen test set |
|---|---|---|---|---|---|
| LUDB | human annotations, 12 leads | 200 records | 100 records, to fit the shipped cardiologist-trained fusion and develop OSET's delineators; 200 records in 5 folds, for the cross-fitted fusion, each fold scored by the calibration fitted on the other four | 100 records, seen during development | **none**: every record was seen during development |
| QTDB | human annotations (q1c), 2 leads | 105 records | 52 records, to develop OSET's delineators | 53 records, seen during development | **none**: every record was seen during development |
| PTB-XL | GE 12SL and Uni-G (PTB-XL+) | 21,799 records (18,869 subjects) | 400 records (399 subjects), to fit the shipped 12SL-trained fusion; 15,409 records (13,538 subjects), folds 1-8, for the benchmark-only refits (12SL refit, Uni-G fusion) | 1,420 records (1,318 subjects), fold 9, not seen during development | 1,341 records (1,233 subjects), fold 10, **scored once** |
| MIT-BIH noise stress test | beats of the clean records | 12 records (2 subjects) | none set aside | 12 records (2 subjects), every noisy record, seen during development; its two clean records are in MIT-BIH DS1 | **none**: every record was seen during development |
| BUT PDB | human P-wave annotations | 50 records | none set aside | 50 records, every record, seen during development | **none**: every record was seen during development |
| PWAVE | human P-wave annotations | 12 records | none set aside | 12 records, every record, seen during development | **none**: every record was seen during development |

- LUDB: The tuning and validation halves are record-disjoint (the database does not name its subjects); the cross-fitted fusion is the only method fitted on validation records, by 5-fold cross-validation, never on the fold it scores.
- QTDB: The tuning and validation halves are record-disjoint (the database does not name its subjects).
- PTB-XL: Patient-disjoint: no patient has records in two of the training, validation and test lists, and every patient with a record used during development (the legacy and ecg-diagnosis lists) is left out of folds 9 and 10 (0 subjects shared between any two of its 4 lists, config/split_subjects.json).

## 0. The answer

The references (the human annotations, GE 12SL, Uni-G) disagree with each other, so the results are given per reference and never pooled. **Against human annotations**, OSET fusion (human annotations) on 200 cross-fitted LUDB records: QT -10.8 ± 27.6 ms, RMS lower by 7.5 ms [-8.9, -6.1] against OSET per-beat median on the same records (mean error -25.1 → -10.8 ms). **Against GE 12SL**, OSET fusion (12SL), the default, on 1420 PTB-XL validation records not used for calibration: QT +1.3 ± 15.4 ms, RMS lower by 1.8 ms [-2.6, -1.1] against OSET per-beat median. **Against Uni-G**, OSET fusion (Uni-G), calibrated to Uni-G (benchmark-only): QT +1.6 ± 14.6 ms, RMS lower by 2.3 ms [-3.3, -1.5] against OSET per-beat median. No number here is a test number.

**Against human annotations**

| Situation | Reference | Method | Measured result (paired 95 % CI) | Data use | Caveat |
|---|---|---|---|---|---|
| QRS and T boundaries, 12 leads | human annotations (X) | OSET fusion (human annotations, cross-fitted): QT interval RMS lower by 7.5 ms [-8.9, -6.1] against OSET per-beat median, same records; not compared with OSET wavedet or ecg-kit wavedet | QT mean error -25.1 → -10.8 ms; paired abs. robust bias lower by 18.0 ms [-18.0, -15.0]; paired SD: no difference detected (+0.5 ms [-0.7, +1.7]) | [LUDB](ludb_crossfit/results/LATEST/report.md), cross-fitted validation (seen), 200 records | LUDB only [1] |
| P boundaries, 12 leads | human annotations (X) | OSET fusion (human annotations, cross-fitted): P onset RMS lower by 6.5 ms [-7.1, -5.9] against OSET per-beat median, same records; not compared with OSET wavedet or ecg-kit wavedet | P onset mean error +16.9 → +4.9 ms; paired abs. robust bias lower by 12.0 ms [-12.0, -10.0]; paired SD: no difference detected (-0.4 ms [-0.9, +0.0]) | [LUDB](ludb_crossfit/results/LATEST/report.md), cross-fitted validation (seen), 200 records | no P wave in AF or flutter [2] |
| Two-lead records (G) | one human annotator (q1c) | OSET per-beat median (tie, by the tie-break) | QT -9.7 ± 32.5 ms; tied (paired ΔRMS includes 0): OSET per-beat median, OSET LSIM, OSET wavedet, OSET fusion (12SL), ecg-kit wavedet; closest tied, OSET fusion (12SL): paired abs. robust bias: no difference detected (+4.0 ms [+0.0, +10.0]); SD: no difference detected (-1.9 ms [-5.1, +0.8]) | [QTDB](qtdb/results/LATEST/report.md), validation (seen), 52 records with a QT | tie [3] |

1. QRS onset: paired SD lower by 2.5 ms [-5.4, -0.5]; QRS end: paired SD higher by 0.4 ms [+0.1, +0.7]. Compared with OSET per-beat median on the same records; the fusion against each other method is in [LEADERBOARD.md](LEADERBOARD.md#the-fusion-against-each-method).
2. P duration: paired SD lower by 0.7 ms [-1.5, -0.0]. Non-conducted P waves are missed by construction.
3. Tie-break: the fastest tied method without an optional dependency. OSET average beat is not in the tie (RMS higher by 2.3 ms [+0.1, +4.8]). OSET fusion (human annotations): not available: no human-annotation calibration for 2-lead records (the one distributed with OSET is 12-lead, 500 Hz).

**Against GE 12SL**

| Situation | Reference | Method | Measured result (paired 95 % CI) | Data use | Caveat |
|---|---|---|---|---|---|
| Intervals, 12 leads (G) | GE 12SL (G) | OSET fusion (12SL), the default | QT mean error +2.3 → +1.3 ms; paired abs. robust bias: no difference detected (+0.0 ms [-2.0, +0.0]); paired SD lower by 1.7 ms [-2.5, -1.0] | [PTB-XL fold 9](ptbxl_12sl/results/LATEST/report.md), validation, not used for calibration, 1420 records | concordance, not accuracy [4] |

4. QT RMS lower by 1.8 ms [-2.6, -1.1] against OSET per-beat median, same records. Against the LUDB human annotations its QT mean error is -29.5 ms, a difference of convention: for that reference the human-annotation calibration applies.

**Against Uni-G**

| Situation | Reference | Method | Measured result (paired 95 % CI) | Data use | Caveat |
|---|---|---|---|---|---|
| Intervals, 12 leads (G) | Uni-G (G) | OSET fusion (Uni-G), calibrated to Uni-G (benchmark-only) | QT mean error +1.9 → +1.6 ms; paired abs. robust bias: no difference detected (-2.0 ms [-2.0, -0.0]); paired SD lower by 2.3 ms [-3.2, -1.5] | [PTB-XL fold 9](ptbxl_unig/results/LATEST/report.md), validation, not used for calibration, 1415 records | concordance, not accuracy [5] |
| Intervals, 12 leads (G) | Uni-G (G) | OSET fusion (12SL), the default | QT mean error +1.9 → +1.0 ms; paired abs. robust bias: no difference detected (+0.0 ms [+0.0, +2.0]); paired SD lower by 2.3 ms [-3.2, -1.5] | [PTB-XL fold 9](ptbxl_unig/results/LATEST/report.md), validation, not used for calibration, 1415 records | calibrated to another program [6] |

5. QT RMS lower by 2.3 ms [-3.3, -1.5] against OSET per-beat median, same records. Uni-G − 12SL on the same records, QT: +0.6 ± 17.3 ms. The Uni-G calibration is fitted on the PTB-XL v2 training pool and is not distributed with OSET.
6. QT RMS lower by 2.4 ms [-3.3, -1.6] against OSET per-beat median, same records.

The methods, their calls in Python and MATLAB and the fusion's calibrations: [METHODS.md](METHODS.md). Every method and statistic, the bias–SD planes and the paired ΔRMS charts: [LEADERBOARD.md](LEADERBOARD.md).

## 1. The references disagree

Two commercial programs disagree on the same records: on the QRS duration Uni-G and 12SL differ by an SD of 8.6 ms, on the QT by 17.3 ms (Table 1). Two QTDB human annotators differ by 21.0 and 38.4 ms, but the two are not like for like: the QTDB figure is per beat, on two leads, from 7 records (271 pairs), the Uni-G figure per record, on 12-lead global measurements, from 1420 records. The human annotations and 12SL differ again by their conventions: 12SL places the QRS onset 13 to 17 ms later than the LUDB human annotations (by the two inputs of the calibrations; per point in [LEADERBOARD.md](LEADERBOARD.md#where-the-references-lie-relative-to-each-other)).

**Table 1. Uni-G and 12SL, two commercial programs, disagree on every interval of the same records.** Uni-G − 12SL on the scored PTB-XL fold 9 records (ptbxl_unig, the PTB-XL+ feature tables; [report](ptbxl_unig/results/LATEST/report.md)); PTB-XL is used at 500 Hz only (records500).

| Measure | n (records) | Mean (ms) [95 % CI] | SD over records (ms) [95 % CI] | Median (ms) |
|---|---|---|---|---|
| P duration | 1269 | -0.1 [-1.0, +0.7] | 15.7 [14.6, 16.7] | +2.0 |
| PR interval | 1275 | -3.6 [-4.4, -2.8] | 14.0 [11.7, 17.0] | -2.0 |
| QRS duration | 1420 | +1.8 [+1.3, +2.2] | 8.6 [6.5, 11.4] | +2.0 |
| QT interval | 1420 | +0.6 [-0.3, +1.5] | 17.3 [13.9, 20.8] | +2.0 |

**Figure 1. The references mark different things, so every method is offset against one of them**

![One LUDB beat with each lead mark L, the human annotations X and a global point G](figures/conventions_ludb.png)

One LUDB beat (record 1; leads II, V1, V3 and V5 scaled to equal height; the excerpt and [make_ludb_beat.py](../common/reference/make_ludb_beat.py) in common/reference/). Each lead's human annotation L differs; X, the earliest onset and latest end over the 12 leads (-46 and +58 ms from the R peak), is what LUDB scores against; a method's global point G (drawn at the median of the lead marks) lies inside X. Every figure names its convention: LUDB across leads **G against the X of the human annotations**, LUDB lead by lead **L against the L of the human annotations**, QTDB **G against q1c's one mark per beat**, PTB-XL **G against 12SL G (12SL's global intervals on its median beat)**.

## 2. Against human annotations

**Figure 2. Against human annotations the fusion has the lowest |mean error| on 6 of 7 measures and removes more than half of the per-beat median's on 6; its SD stays within 2.5 ms of the per-beat median's**

![Error of each method against the LUDB human annotations, per measure](figures/forest_human.png)

Mean error, OSET per-beat median → OSET fusion (human annotations) on the same 200 cross-fitted records: P onset +16.9 → +4.9 ms; P end -13.1 → -2.7 ms; QRS onset +9.0 → +0.6 ms; QRS end -12.9 → -2.7 ms; QRS duration -22.0 → -3.3 ms; T end -16.2 → -10.3 ms; QT interval -25.1 → -10.8 ms. Paired ΔSD (fusion − per-beat median, over beats): lower at QRS onset by 2.5 ms [-5.4, -0.5]; higher at QRS end by 0.4 ms [+0.1, +0.7]; no difference detected at the other measures. Error, method − human annotations (ms), per measure. LUDB validation half: 100 records, 907 beats, 12 leads, 500 Hz; † the 200 cross-fitted records; SD over beats. Reference: the LUDB human annotations taken across the 12 leads (earliest onset, latest end). Methods: OSET fusion (human annotations) †: Bayesian fusion of OSET per-beat median, OSET wavedet and a third configuration per wave, calibrated to the LUDB human annotations on the other folds (5-fold cross-fitting); OSET per-beat median: every dominant beat delineated alone, each point the median over the beats; OSET wavedet: OSET's reimplementation of wavedet, its per-beat marks merged as medians; calibrated: the single method minus a per-point offset fitted on the other folds (the run's analyses); ecg-kit wavedet: the original MATLAB code; NeuroKit2 DWT: NeuroKit2's delineator, the variant chosen by the pre-registered rule. One colour per method. Dot: mean error (filled: OSET; hollow: external; half-filled: OSET per-beat median on the cross-fitted records); thick bar: ± 1 SD; caps: 95 % CI of the mean; hollow marker on a dashed bar: a calibrated single method; dashed vertical line: zero error; grey band: two human annotators (QTDB q1c − q2c), 0 ± the SD of their difference (none for the P wave). Convention: G against the X of the human annotations. The *calibrated* rows are the fair contrast for the fusion: the same single method minus a per-point offset fitted on the other folds (the run's analyses), so that a gain of the fusion over them is a gain of the fusion, not of the calibration. Bias–SD planes and every method: [LEADERBOARD.md](LEADERBOARD.md#bias-sd-planes).

**Figure 3. Against human annotations the fusion step lowers |mean error| on 7 of 7 measures (SD change -2.5 to +1.2 ms); the per-beat median alone has a larger |mean error| than wavedet on 6**

![Absolute mean error and SD at each OSET step, against human annotations](figures/slope_human.png)

|Mean error| (top) and SD over beats (bottom) of the error, method − LUDB human annotations (ms), per measure; LUDB, 12 leads, 500 Hz. Methods: OSET wavedet: OSET's reimplementation of wavedet, its per-beat marks merged as medians; OSET per-beat median: every dominant beat delineated alone, each point the median over the beats; OSET fusion (human annotations) †: Bayesian fusion of OSET per-beat median, OSET wavedet and a third configuration per wave, calibrated to the LUDB human annotations on the other folds (5-fold cross-fitting); calibrated: the single method minus a per-point offset fitted on the other folds (the run's analyses). OSET wavedet → OSET per-beat median on the 100 validation records, OSET per-beat median → OSET fusion (human annotations) on the 200 cross-fitted records (half-filled: the per-beat median on those). Dashed: the |mean error| of a calibrated single method (its SD is that of the calibrated errors). On QTDB (two leads, one human annotator) the methods tie (paired CIs include 0) and the tie-break gives OSET per-beat median.

**Figure 4. The share of beats within each absolute error, per method**

![ECDF of the absolute error per method](figures/ecdf_abs_error.png)

Share of beats (%) whose absolute error, |method − LUDB human annotations| (ms, log scale), is at most x, per point; LUDB, 100 validation records (200 cross-fitted for OSET fusion (human annotations) †), 12 leads, 500 Hz; the run's per-beat errors. Methods: OSET fusion (human annotations) †: Bayesian fusion of OSET per-beat median, OSET wavedet and a third configuration per wave, calibrated to the LUDB human annotations on the other folds (5-fold cross-fitting); OSET per-beat median: every dominant beat delineated alone, each point the median over the beats; OSET wavedet: OSET's reimplementation of wavedet, its per-beat marks merged as medians; ecg-kit wavedet: the original MATLAB code; NeuroKit2 DWT: NeuroKit2's delineator, the variant chosen by the pre-registered rule. Dashed: the CSE tolerance of the point, descriptive context only (the QT, an interval, has none). Table 2 gives the shares at the tolerance.

**Table 2. The share within the CSE tolerance and the found rate, per point.** Se within the CSE tolerance (%) / found rate (%) (n reference marks); the Records column says whether a row is on the 100 LUDB records or the 200 cross-fitted ones. Bold Se: the paired 95 % CI excludes 0 above. The OSET methods find at least 95.8 % of the human annotations on every point.

| Method | Data use | Records | QRS on | QRS end | T end | P on | P end |
|---|---|---|---|---|---|---|---|
| *LUDB, across leads — G against the X of the human annotations; CSE tolerance (ms): QRS on ±6.5 · QRS end ±11.6 · T end ±30.6 · P on ±10.2 · P end ±12.7* | | | | | | | |
| OSET wavedet | val. (seen) | 100 | **51** / 100 (n 907) | **63** / 100 (n 907) | 80 / 99 (n 812) | **67** / 96 (n 683) | 50 / 96 (n 683) |
| OSET LSIM | val. (seen) | 100 | 29 / 100 (n 907) | 49 / 100 (n 907) | 74 / 99 (n 812) | **49** / 99 (n 683) | 42 / 99 (n 683) |
| OSET per-beat median (ref.) | val. (seen) | 100 | 26 / 100 (n 907) | 46 / 100 (n 907) | 80 / 99 (n 812) | 37 / 98 (n 683) | 60 / 98 (n 683) |
| OSET average beat | val. (seen) | 100 | 18 / 100 (n 907) | 45 / 100 (n 907) | 83 / 99 (n 812) | 39 / 97 (n 683) | 59 / 97 (n 683) |
| OSET fusion (12SL) (cal. bd892a91) | val. (seen) | 100 | 8 / 100 (n 907) | **53** / 100 (n 907) | 82 / 99 (n 812) | 18 / 98 (n 683) | **74** / 98 (n 683) |
| OSET fusion (Uni-G) | val. (seen) | 100 | 11 / 100 (n 907) | **57** / 100 (n 907) | 82 / 99 (n 812) | 16 / 98 (n 683) | **82** / 98 (n 683) |
| OSET fusion (human annotations, cross-fitted) † (cal. per fold) | cross-fitted | 200 | **66** / 100 (n 1832) | **77** / 100 (n 1832) | **83** / 99 (n 1644) | **72** / 98 (n 1404) | **82** / 98 (n 1404) |
| OSET per-beat median, the cross-fitted records (ref. of †) | cross-fitted | 200 | 29 / 100 (n 1832) | 49 / 100 (n 1832) | 80 / 99 (n 1644) | 42 / 98 (n 1404) | 61 / 98 (n 1404) |
| ecg-kit wavedet | val. (seen) | 100 | **50** / 100 (n 907) | **62** / 100 (n 907) | 78 / 99 (n 812) | **67** / 93 (n 683) | 45 / 94 (n 683) |
| NeuroKit2 DWT | val. (seen) | 100 | 15 / 100 (n 907) | 43 / 100 (n 907) | 45 / 96 (n 812) | **44** / 100 (n 683) | 52 / 100 (n 683) |
| NeuroKit2 CWT | val. (seen) | 100 | **43** / 100 (n 907) | 4 / 100 (n 907) | 73 / 98 (n 812) | 37 / 55 (n 683) | 6 / 50 (n 683) |
| NeuroKit2 peak | val. (seen) | 100 | 0 / 0 (n 907) | 0 / 0 (n 907) | 43 / 97 (n 812) | 32 / 100 (n 683) | 0 / 0 (n 683) |
| *QTDB — G against q1c's one mark per beat; CSE tolerance (ms): QRS on ±6.5 · QRS end ±11.6 · T end ±30.6 · P on ±10.2 · P end ±12.7* | | | | | | | |
| OSET wavedet | val. (seen) | 53 | 38 / 100 (n 1761) | 59 / 100 (n 1761) | 77 / 99 (n 1711) | 50 / 99 (n 1673) | 69 / 99 (n 1673) |
| OSET LSIM | val. (seen) | 53 | 45 / 100 (n 1761) | 55 / 100 (n 1761) | 75 / 99 (n 1711) | 43 / 99 (n 1673) | 67 / 99 (n 1673) |
| OSET per-beat median (ref.) | val. (seen) | 53 | 52 / 100 (n 1761) | 57 / 100 (n 1761) | 81 / 99 (n 1711) | 51 / 98 (n 1673) | 74 / 98 (n 1673) |
| OSET average beat | val. (seen) | 53 | 53 / 100 (n 1761) | 57 / 100 (n 1761) | 79 / 98 (n 1711) | 50 / 96 (n 1673) | 72 / 96 (n 1673) |
| OSET fusion (12SL) (cal. bd892a91) | val. (seen) | 53 | 30 / 100 (n 1761) | 55 / 100 (n 1761) | 81 / 99 (n 1711) | 36 / 98 (n 1673) | 70 / 98 (n 1673) |
| OSET fusion (Uni-G) | val. (seen) | 53 | 33 / 100 (n 1761) | 56 / 100 (n 1761) | 82 / 99 (n 1711) | 34 / 99 (n 1673) | 62 / 99 (n 1673) |
| OSET fusion (human annotations) | val. (seen) | 53 | 50 / 100 (n 1761) | 32 / 100 (n 1761) | 80 / 99 (n 1711) | 54 / 98 (n 1673) | 63 / 98 (n 1673) |
| ecg-kit wavedet | val. (seen) | 53 | 37 / 100 (n 1761) | 58 / 100 (n 1761) | 76 / 98 (n 1711) | 48 / 92 (n 1673) | 64 / 94 (n 1673) |
| NeuroKit2 DWT | val. (seen) | 53 | 4 / 91 (n 1761) | 48 / 96 (n 1761) | 61 / 92 (n 1711) | 43 / 100 (n 1673) | 47 / 100 (n 1673) |
| NeuroKit2 CWT | val. (seen) | 49 | 9 / 62 (n 1761) | 40 / 81 (n 1761) | 63 / 79 (n 1711) | 5 / 31 (n 1673) | 10 / 25 (n 1673) |
| NeuroKit2 peak | val. (seen) | 51 | 0 / 0 (n 1761) | 0 / 0 (n 1761) | 48 / 88 (n 1711) | 31 / 94 (n 1673) | 0 / 0 (n 1673) |
| OSET fusion (human annotations) | – | – | not available: no human-annotation calibration for 2-lead records (the one distributed with OSET is 12-lead, 500 Hz) | | | | |

**Figure 5a. QT interval, method against reference and Bland–Altman, one point per record**

![Scatter and Bland-Altman plots of the QT interval, LUDB, across leads](figures/agreement_ludb_qt.png)

The QT interval limits of agreement are 108 to 122 ms wide for the methods shown, 11 or more times the 10 ms spread of their mean errors. QT interval, LUDB, across leads against human annotations; per method the scatter (method against human annotations, identity line, the same range on both axes; top) and the Bland–Altman plot (method − human annotations, ms, against the mean of the two; bottom), on shared axes, one translucent dot per record (the record's median values of the run's per-record table). Columns: the fusion calibrated to this reference (OSET fusion (human annotations, cross-fitted), 5-fold cross-fitted, n = 200 records); the external method with the lowest RMS, ecg-kit wavedet; the OSET component with the lowest RMS, OSET wavedet (n = 200 records in the first column). Lines: the bias and 95 % limits of agreement of the records drawn, each labelled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 1 of 400 points on the scatter plots, 1 on the Bland–Altman plots, counted per panel. Repeated-measures 95 % limits of agreement over beats (Bland and Altman 2007), with their 95 % CIs: OSET fusion (human annotations, cross-fitted) -67.6 [-82.0, -53.1] to +43.9 [+35.9, +51.1] ms (between-record SD 22.9, within-record SD 18.4 ms; 100 records); ecg-kit wavedet -80.6 [-93.3, -68.3] to +41.7 [+32.6, +50.9] ms (between-record SD 22.4, within-record SD 24.1 ms; 100 records); OSET wavedet -77.5 [-90.4, -64.7] to +35.6 [+25.5, +46.5] ms (between-record SD 24.5, within-record SD 17.5 ms; 100 records).

**Figure 5b. QRS duration, method against reference and Bland–Altman, one point per record**

![Scatter and Bland-Altman plots of the QRS duration, LUDB, across leads](figures/agreement_ludb_qrsdur.png)

The QRS duration limits of agreement are 62 to 66 ms wide for the methods shown, 5 or more times the 12 ms spread of their mean errors. QRS duration, LUDB, across leads, laid out as Figure 5a. Columns: the fusion calibrated to this reference (OSET fusion (human annotations, cross-fitted), 5-fold cross-fitted, n = 200 records); the external method with the lowest RMS, ecg-kit wavedet; the OSET component with the lowest RMS, OSET wavedet (n = 200 records in the first column). Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 1 of 400 points on the scatter plots, 0 on the Bland–Altman plots, counted per panel. Repeated-measures 95 % limits of agreement over beats (Bland and Altman 2007), with their 95 % CIs: OSET fusion (human annotations, cross-fitted) -35.1 [-40.1, -29.9] to +27.7 [+23.3, +31.9] ms (between-record SD 12.9, within-record SD 10.5 ms; 100 records); ecg-kit wavedet -47.3 [-52.3, -42.2] to +18.8 [+15.1, +22.3] ms (between-record SD 12.8, within-record SD 11.9 ms; 100 records); OSET wavedet -46.8 [-52.7, -41.2] to +16.4 [+12.5, +20.2] ms (between-record SD 13.3, within-record SD 10.0 ms; 100 records). Every method: [APPENDIX-agreement.md](APPENDIX-agreement.md).

## 3. Against GE 12SL and Uni-G

Against 12SL, the OSET fusion's SD over records is 15.4 ms on the QT and 7.8 ms on the QRS duration; Uni-G − 12SL on the same records has an SD of 17.3 and 8.6 ms (Table 1; no paired test between them). 12SL is an algorithm, so this measures concordance, not accuracy.

**Figure 6. Against 12SL the fusion has the lowest RMS of the methods shown on 3 of 4 intervals; on PR interval ecg-kit wavedet's is lower, on fewer records (n 1050 against 1277)**

![Error of each method against GE 12SL, per interval](figures/forest_12sl.png)

RMS (over records) of the fusion and of the next method, per interval: P duration 16.27 and 16.34 ms (ecg-kit wavedet, n 1046 against 1274); PR interval 11.80 and 11.10 ms (ecg-kit wavedet, n 1050 against 1277); QRS duration 7.76 and 8.99 ms (OSET per-beat median, n 1420 against 1420); QT interval 15.45 and 17.29 ms (OSET per-beat median, n 1413 against 1413). No paired test between the fusion and an external method is stored; the paired tests are against OSET per-beat median, the reference row (LEADERBOARD.md). Error, method − GE 12SL (ms), per interval. PTB-XL fold 9: 1420 validation records, 500 Hz, not used for calibration; one global value per record; SD over records. Reference: GE 12SL's global measurements (PTB-XL+). Methods: OSET fusion (12SL): the same fusion, calibrated to GE 12SL on the 400 PTB-XL tuning records (not in fold 9); OSET per-beat median: every dominant beat delineated alone, each point the median over the beats; OSET wavedet: OSET's reimplementation of wavedet, its per-beat marks merged as medians; calibrated: the single method minus a per-point offset fitted on the other folds (the run's analyses); ecg-kit wavedet: the original MATLAB code; ECGDeli: the PTB-XL+ annotations (read, not run); NeuroKit2 DWT: NeuroKit2's delineator, the variant chosen by the pre-registered rule. One colour per method. Dot: mean error (filled: OSET; hollow: external; half-filled: OSET per-beat median on the cross-fitted records); thick bar: ± 1 SD; caps: 95 % CI of the mean; hollow marker on a dashed bar: a calibrated single method; dashed vertical line: zero error; grey band: Uni-G − 12SL on the same records, mean ± SD. Convention: G against 12SL G (12SL's global intervals on its median beat); clipped at the edge, their mean ± SD written there: PR interval: NeuroKit2 DWT, QRS duration: NeuroKit2 DWT. The *calibrated* rows are the fair contrast for the fusion: the same single method minus a per-point offset fitted on the other folds (the run's analyses), so that a gain of the fusion over them is a gain of the fusion, not of the calibration.

**Figure 7. Against 12SL |mean error| and SD both fall at each step on 4 of 4 intervals**

![Absolute mean error and SD at each OSET step, against GE 12SL](figures/slope_12sl.png)

|Mean error| (top) and SD over records (bottom) of the error, method − GE 12SL (ms), per interval; PTB-XL fold 9, 1420 validation records, 500 Hz, not used for calibration. OSET wavedet → OSET per-beat median → OSET fusion (12SL) on the same records. Methods: OSET wavedet: OSET's reimplementation of wavedet, its per-beat marks merged as medians; OSET per-beat median: every dominant beat delineated alone, each point the median over the beats; OSET fusion (12SL): the same fusion, calibrated to GE 12SL on the 400 PTB-XL tuning records (not in fold 9); calibrated: the single method minus a per-point offset fitted on the other folds (the run's analyses); dashed: a calibrated single method.

**Figure 8a. QT interval, method against reference and Bland–Altman, one point per record**

![Scatter and Bland-Altman plots of the QT interval, PTB-XL validation](figures/agreement_ptbxl_qt.png)

The QT interval limits of agreement are 60 to 81 ms wide for the methods shown, 6 or more times the 11 ms spread of their mean errors. QT interval, PTB-XL validation against GE 12SL; per method the scatter (method against GE 12SL, identity line, the same range on both axes; top) and the Bland–Altman plot (method − GE 12SL, ms, against the mean of the two; bottom), on shared axes, one translucent dot per record (the record's median values of the run's per-record table). Columns: the fusion calibrated to this reference (OSET fusion (12SL)); the external method with the lowest RMS, ecg-kit wavedet; the OSET component with the lowest RMS, OSET per-beat median (n = 1415 records in the first column). Lines: the bias and 95 % limits of agreement of the records drawn, each labelled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 16 of 4247 points on the scatter plots, 17 on the Bland–Altman plots, counted per panel. Repeated-measures 95 % limits of agreement over beats (Bland and Altman 2007), with their 95 % CIs: OSET fusion (12SL) -28.9 [-32.7, -25.1] to +31.5 [+27.7, +35.5] ms (between-record SD 15.4, within-record SD – ms; 1413 records); ecg-kit wavedet -28.6 [-32.2, -25.0] to +52.9 [+48.5, +57.1] ms (between-record SD 20.8, within-record SD – ms; 1407 records); OSET per-beat median -31.3 [-35.3, -27.5] to +35.9 [+31.7, +40.2] ms (between-record SD 17.1, within-record SD – ms; 1413 records).

**Figure 8b. QRS duration, method against reference and Bland–Altman, one point per record**

![Scatter and Bland-Altman plots of the QRS duration, PTB-XL validation](figures/agreement_ptbxl_qrsdur.png)

The QRS duration limits of agreement are 30 to 36 ms wide for the methods shown, 2 or more times the 17 ms spread of their mean errors. QRS duration, PTB-XL validation, laid out as Figure 8a. Columns: the fusion calibrated to this reference (OSET fusion (12SL)); the external method with the lowest RMS, ecg-kit wavedet; the OSET component with the lowest RMS, OSET average beat (n = 1420 records in the first column). Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 19 of 4259 points on the scatter plots, 27 on the Bland–Altman plots, counted per panel. Repeated-measures 95 % limits of agreement over beats (Bland and Altman 2007), with their 95 % CIs: OSET fusion (12SL) -15.2 [-16.9, -13.4] to +15.3 [+13.5, +17.2] ms (between-record SD 7.8, within-record SD – ms; 1420 records); ecg-kit wavedet -1.0 [-3.3, +1.0] to +35.3 [+33.2, +37.6] ms (between-record SD 9.3, within-record SD – ms; 1419 records); OSET average beat -14.6 [-16.3, -13.0] to +15.6 [+13.9, +17.5] ms (between-record SD 7.7, within-record SD – ms; 1420 records).

### Against Uni-G

**Table 4. Every method against Uni-G, per interval.** PTB-XL fold 9, 1418 validation records not used for calibration; mean ± SD over records of the error, method − Uni-G (ms), and the paired RMS change against the reference row, OSET fusion (Uni-G), OSET per-beat median, on the same records. Convention: G against Uni-G's global measurements. [Report](ptbxl_unig/results/LATEST/report.md).

| Method | P duration: mean ± SD (ms); paired ΔRMS | PR interval: mean ± SD (ms); paired ΔRMS | QRS duration: mean ± SD (ms); paired ΔRMS | QT interval: mean ± SD (ms); paired ΔRMS |
|---|---|---|---|---|
| OSET wavedet | +6.4 ± 18.0 (n 1271); RMS higher by 1.5 ms [+0.4, +2.6] | +6.8 ± 15.8 (n 1270); RMS: no difference detected (+1.0 ms [-0.2, +2.2]) | +14.2 ± 8.9 (n 1419); RMS higher by 7.9 ms [+6.9, +9.0] | +11.5 ± 20.0 (n 1411); RMS higher by 6.4 ms [+4.2, +8.6] |
| OSET LSIM | +2.3 ± 19.7 (n 1284); RMS: no difference detected (+1.7 ms [-0.0, +3.3]) | +8.3 ± 18.8 (n 1283); RMS higher by 3.6 ms [+1.6, +5.4] | +0.1 ± 8.9 (n 1420); RMS: no difference detected (-0.6 ms [-1.8, +0.4]) | -5.9 ± 15.9 (n 1415); RMS: no difference detected (+0.4 ms [-1.2, +2.0]) |
| OSET per-beat median | -2.1 ± 17.7 (n 1267); reference row | +5.6 ± 15.0 (n 1267); reference row | -1.0 ± 8.7 (n 1418); reference row | +1.9 ± 16.5 (n 1414); reference row |
| OSET average beat | -1.3 ± 17.8 (n 1260); RMS: no difference detected (+0.6 ms [-0.4, +1.6]) | +6.1 ± 14.9 (n 1259); RMS: no difference detected (+0.3 ms [-0.8, +1.4]) | -1.4 ± 8.6 (n 1419); RMS lower by 0.4 ms [-0.8, -0.0] | +1.4 ± 17.8 (n 1412); RMS higher by 1.7 ms [+0.4, +3.2] |
| OSET fusion (12SL) | -0.3 ± 17.3 (n 1267); RMS lower by 0.5 ms [-0.8, -0.3] | +4.1 ± 14.6 (n 1267); RMS lower by 0.9 ms [-1.1, -0.6] | -1.8 ± 8.5 (n 1419); RMS lower by 0.4 ms [-0.8, -0.1] | +1.0 ± 14.6 (n 1415); RMS lower by 2.4 ms [-3.3, -1.6] |
| OSET fusion (12SL, refit) | -0.2 ± 17.3 (n 1267); RMS lower by 0.6 ms [-0.8, -0.3] | +5.4 ± 14.6 (n 1267); RMS lower by 0.5 ms [-0.8, -0.2] | -3.3 ± 8.3 (n 1419); RMS: no difference detected (-0.1 ms [-0.5, +0.3]) | -0.3 ± 14.6 (n 1415); RMS lower by 2.5 ms [-3.4, -1.6] |
| OSET fusion (Uni-G) | +2.6 ± 17.3 (n 1267); RMS: no paired value | +2.5 ± 14.7 (n 1267); RMS: no paired value | +0.7 ± 8.1 (n 1419); RMS: no paired value | +1.6 ± 14.6 (n 1415); RMS: no paired value |
| OSET fusion (human annotations) | +21.6 ± 16.9 (n 1266); RMS higher by 9.9 ms [+9.0, +10.9] | +6.8 ± 14.7 (n 1267); RMS: no difference detected (+0.1 ms [-0.7, +0.9]) | +20.3 ± 9.0 (n 1419); RMS higher by 13.3 ms [+12.3, +14.3] | +18.1 ± 16.2 (n 1414); RMS higher by 7.9 ms [+7.0, +8.9] |
| ecg-kit wavedet | +6.9 ± 15.7 (n 1045); RMS higher by 1.7 ms [+0.6, +2.8] | +7.9 ± 13.7 (n 1045); RMS higher by 1.6 ms [+0.7, +2.5] | +15.3 ± 8.8 (n 1418); RMS higher by 8.8 ms [+7.7, +9.9] | +11.9 ± 19.7 (n 1409); RMS higher by 6.7 ms [+4.5, +9.1] |
| ecg-kit wavedet (baseline removed) | +6.7 ± 15.5 (n 1032); RMS higher by 2.0 ms [+0.9, +3.1] | +7.6 ± 11.9 (n 1031); RMS higher by 2.1 ms [+1.1, +3.0] | +15.1 ± 9.2 (n 1418); RMS higher by 8.8 ms [+7.6, +10.2] | +11.9 ± 22.3 (n 1409); RMS higher by 9.0 ms [+6.6, +11.5] |
| ECGDeli | +29.4 ± 16.8 (n 1279); RMS higher by 15.4 ms [+13.6, +17.0] | +7.3 ± 15.0 (n 1292); RMS: no difference detected (-1.0 ms [-2.7, +0.6]) | +26.2 ± 14.9 (n 1419); RMS higher by 21.3 ms [+20.0, +22.5] | +26.0 ± 40.7 (n 1398); RMS higher by 32.2 ms [+29.6, +34.7] |
| NeuroKit2 DWT | -9.7 ± 19.6 (n 1292); RMS higher by 3.5 ms [+1.9, +5.2] | -65.7 ± 33.0 (n 1277); RMS higher by 57.7 ms [+55.1, +60.3] | +65.4 ± 34.1 (n 1399); RMS higher by 65.0 ms [+63.0, +67.0] | +35.2 ± 45.3 (n 1406); RMS higher by 40.8 ms [+38.5, +43.2] |
| NeuroKit2 CWT | +6.9 ± 40.4 (n 1274); RMS higher by 22.8 ms [+20.2, +25.5] | +27.5 ± 36.8 (n 822); RMS higher by 33.1 ms [+29.7, +36.4] | -9.6 ± 23.1 (n 1420); RMS higher by 16.1 ms [+14.7, +17.6] | +7.9 ± 25.7 (n 1401); RMS higher by 10.0 ms [+7.8, +12.1] |
| NeuroKit2 peak | – | – | – | – |
| OSET fusion (Uni-G) | +2.6 ± 17.3 (n 1267); RMS: no paired value | +2.5 ± 14.7 (n 1267); RMS: no paired value | +0.7 ± 8.1 (n 1419); RMS: no paired value | +1.6 ± 14.6 (n 1415); RMS: no paired value |

### Record and patient intervals

**Table 5. Record and patient intervals on PTB-XL.** Error, method − reference (ms), per interval; each statistic with its 95 % CI with the records as the resampled units (the suite's bootstrap) and with the patients as the resampled units. The highlight rule is the suite's, on the record bootstrap (bold: the record column); the patient-clustered interval (the patients resampled, every record of a drawn patient counting as often as it is drawn) is a sensitivity column beside it and decides nothing.

*Against GE 12SL (1414 records of 1314 patients); reference row of the paired ΔRMS: OSET fusion (12SL), OSET per-beat median.*

| Method | Measure | Mean (ms) | 95 % CI, records | 95 % CI, patients | SD (ms) | 95 % CI, records | 95 % CI, patients | ΔRMS vs ref. row (ms) | 95 % CI, records (bold rule) | 95 % CI, patients |
|---|---|---|---|---|---|---|---|---|---|---|
| OSET wavedet | P duration | +6.0 | [+5.0, +6.9] | [+5.0, +6.9] | 17.2 | [15.6, 18.8] | [15.6, 18.8] | +1.69 | [+0.34, +3.00] | [+0.31, +2.97] |
| OSET wavedet | PR interval | +2.9 | [+2.2, +3.6] | [+2.2, +3.6] | 12.8 | [11.2, 14.5] | [11.2, 14.5] | +1.15 | [-0.78, +2.86] | [-0.75, +2.89] |
| OSET wavedet | QRS duration | +16.1 | [+15.6, +16.5] | [+15.6, +16.6] | 9.5 | [8.6, 10.4] | [8.6, 10.4] | +9.66 | [+8.09, +11.04] | [+8.12, +11.05] |
| OSET wavedet | QT interval | +11.6 | [+10.5, +12.7] | [+10.4, +12.7] | 20.9 | [18.9, 22.7] | [18.9, 22.7] | +7.14 | [+4.73, +9.43] | [+4.81, +9.43] |
| OSET LSIM | P duration | +2.1 | [+1.0, +3.3] | [+1.0, +3.3] | 20.1 | [18.7, 21.6] | [18.8, 21.6] | +3.22 | [+1.38, +4.91] | [+1.37, +4.97] |
| OSET LSIM | PR interval | +4.7 | [+3.7, +5.6] | [+3.6, +5.6] | 17.5 | [15.9, 19.1] | [15.7, 19.4] | +5.49 | [+3.00, +7.92] | [+2.81, +7.96] |
| OSET LSIM | QRS duration | +1.8 | [+1.3, +2.3] | [+1.3, +2.3] | 9.9 | [8.9, 11.0] | [8.9, 11.0] | +1.07 | [-0.66, +2.68] | [-0.64, +2.70] |
| OSET LSIM | QT interval | -5.5 | [-6.4, -4.6] | [-6.6, -4.5] | 18.1 | [16.5, 19.6] | [16.4, 19.7] | +1.45 | [-0.47, +3.26] | [-0.48, +3.30] |
| OSET per-beat median (ref.) | P duration | -2.6 | [-3.5, -1.7] | [-3.5, -1.6] | 16.5 | [14.9, 18.4] | [14.8, 18.3] | reference row | – | – |
| OSET per-beat median (ref.) | PR interval | +1.4 | [+0.8, +2.1] | [+0.8, +2.1] | 12.1 | [10.1, 14.3] | [10.1, 14.3] | reference row | – | – |
| OSET per-beat median (ref.) | QRS duration | +1.0 | [+0.6, +1.5] | [+0.5, +1.5] | 8.9 | [7.6, 10.5] | [7.6, 10.4] | reference row | – | – |
| OSET per-beat median (ref.) | QT interval | +2.3 | [+1.4, +3.2] | [+1.4, +3.2] | 17.1 | [15.2, 19.2] | [15.1, 19.1] | reference row | – | – |
| OSET average beat | P duration | -1.6 | [-2.5, -0.7] | [-2.5, -0.6] | 16.7 | [15.0, 18.5] | [15.0, 18.5] | +0.57 | [-0.77, +1.81] | [-0.82, +1.77] |
| OSET average beat | PR interval | +2.2 | [+1.6, +2.8] | [+1.6, +2.8] | 11.2 | [9.3, 13.2] | [9.3, 13.2] | -0.28 | [-2.09, +1.17] | [-2.13, +1.21] |
| OSET average beat | QRS duration | +0.5 | [+0.1, +0.9] | [+0.1, +0.9] | 7.7 | [6.9, 8.6] | [6.9, 8.6] | **-1.27** | **[-2.56, -0.39]** | [-2.55, -0.39] |
| OSET average beat | QT interval | +1.8 | [+0.8, +2.8] | [+0.8, +2.7] | 18.1 | [16.2, 20.1] | [16.1, 20.0] | +0.87 | [+0.16, +1.61] | [+0.14, +1.61] |
| OSET fusion (12SL) (cal. bd892a91) | P duration | -0.8 | [-1.6, +0.1] | [-1.7, +0.2] | 16.3 | [14.6, 18.0] | [14.6, 18.0] | **-0.47** | **[-0.70, -0.24]** | [-0.69, -0.24] |
| OSET fusion (12SL) (cal. bd892a91) | PR interval | -0.0 | [-0.7, +0.6] | [-0.7, +0.7] | 11.8 | [9.8, 14.0] | [9.8, 13.9] | **-0.40** | **[-0.67, -0.14]** | [-0.66, -0.13] |
| OSET fusion (12SL) (cal. bd892a91) | QRS duration | +0.0 | [-0.3, +0.5] | [-0.4, +0.5] | 7.8 | [6.9, 8.7] | [6.9, 8.7] | **-1.23** | **[-2.45, -0.43]** | [-2.44, -0.41] |
| OSET fusion (12SL) (cal. bd892a91) | QT interval | +1.3 | [+0.5, +2.1] | [+0.5, +2.1] | 15.4 | [13.5, 17.4] | [13.5, 17.3] | **-1.83** | **[-2.60, -1.10]** | [-2.62, -1.06] |
| OSET fusion (12SL, refit) (cal. refit) | P duration | -0.7 | [-1.5, +0.2] | [-1.5, +0.3] | 16.2 | [14.5, 18.1] | [14.5, 18.1] | **-0.48** | **[-0.70, -0.25]** | [-0.70, -0.25] |
| OSET fusion (12SL, refit) (cal. refit) | PR interval | +1.3 | [+0.7, +2.0] | [+0.7, +2.0] | 11.7 | [9.6, 14.0] | [9.7, 13.9] | **-0.41** | **[-0.66, -0.17]** | [-0.66, -0.17] |
| OSET fusion (12SL, refit) (cal. refit) | QRS duration | -1.4 | [-1.8, -1.0] | [-1.8, -0.9] | 7.6 | [6.8, 8.5] | [6.8, 8.5] | **-1.23** | **[-2.57, -0.34]** | [-2.52, -0.31] |
| OSET fusion (12SL, refit) (cal. refit) | QT interval | +0.0 | [-0.8, +0.8] | [-0.8, +0.9] | 15.4 | [13.5, 17.3] | [13.5, 17.2] | **-1.91** | **[-2.67, -1.18]** | [-2.68, -1.13] |
| OSET fusion (Uni-G) | P duration | +2.1 | [+1.2, +3.0] | – | 16.3 | [14.6, 18.1] | – | +0.18 | [-0.05, +0.40] | – |
| OSET fusion (Uni-G) | PR interval | -1.6 | [-2.2, -0.9] | – | 11.8 | [9.7, 14.0] | – | +0.11 | [-0.02, +0.27] | – |
| OSET fusion (Uni-G) | QRS duration | +2.6 | [+2.2, +3.0] | – | 7.5 | [6.7, 8.3] | – | +0.20 | [-0.03, +0.43] | – |
| OSET fusion (Uni-G) | QT interval | +1.9 | [+1.1, +2.7] | – | 15.4 | [13.6, 17.3] | – | +0.06 | [-0.11, +0.23] | – |
| OSET fusion (human annotations) | P duration | +21.1 | [+20.2, +22.0] | [+20.2, +22.0] | 16.0 | [14.7, 17.4] | [14.7, 17.3] | +10.27 | [+8.98, +11.44] | [+9.03, +11.44] |
| OSET fusion (human annotations) | PR interval | +2.7 | [+2.0, +3.3] | [+2.0, +3.3] | 11.5 | [9.7, 13.3] | [9.7, 13.3] | -0.44 | [-2.09, +0.74] | [-2.06, +0.74] |
| OSET fusion (human annotations) | QRS duration | +22.1 | [+21.7, +22.6] | [+21.6, +22.6] | 9.0 | [8.2, 9.7] | [8.2, 9.7] | +14.87 | [+13.34, +16.22] | [+13.35, +16.22] |
| OSET fusion (human annotations) | QT interval | +18.3 | [+17.5, +19.2] | [+17.4, +19.2] | 16.7 | [15.1, 18.4] | [15.1, 18.4] | +8.00 | [+6.95, +9.08] | [+6.94, +9.10] |
| ecg-kit wavedet | P duration | +6.7 | [+5.8, +7.6] | [+5.8, +7.6] | 14.9 | [13.8, 16.0] | [13.8, 16.0] | +2.02 | [+1.03, +3.04] | [+1.02, +3.06] |
| ecg-kit wavedet | PR interval | +4.3 | [+3.7, +5.0] | [+3.7, +5.0] | 10.2 | [9.2, 11.4] | [9.2, 11.4] | +1.28 | [+0.26, +2.36] | [+0.22, +2.37] |
| ecg-kit wavedet | QRS duration | +17.1 | [+16.7, +17.6] | [+16.6, +17.6] | 9.3 | [8.2, 10.4] | [8.2, 10.4] | +10.49 | [+8.81, +11.96] | [+8.87, +11.95] |
| ecg-kit wavedet | QT interval | +12.2 | [+11.1, +13.2] | [+11.0, +13.2] | 20.8 | [18.8, 22.7] | [18.6, 22.7] | +7.37 | [+4.93, +9.77] | [+4.88, +9.79] |
| ecg-kit wavedet (baseline removed) | P duration | +6.5 | [+5.6, +7.4] | [+5.6, +7.4] | 14.5 | [13.5, 15.6] | [13.5, 15.6] | +2.26 | [+1.27, +3.32] | [+1.26, +3.33] |
| ecg-kit wavedet (baseline removed) | PR interval | +4.2 | [+3.5, +4.8] | [+3.5, +4.7] | 9.9 | [8.9, 10.9] | [8.9, 10.9] | +1.94 | [+1.01, +2.98] | [+1.01, +2.94] |
| ecg-kit wavedet (baseline removed) | QRS duration | +16.9 | [+16.4, +17.3] | [+16.4, +17.4] | 8.9 | [8.1, 9.9] | [8.1, 9.9] | +10.12 | [+8.48, +11.57] | [+8.48, +11.60] |
| ecg-kit wavedet (baseline removed) | QT interval | +12.1 | [+10.9, +13.3] | [+10.9, +13.3] | 23.2 | [21.2, 25.3] | [21.1, 25.2] | +9.43 | [+6.89, +11.94] | [+6.87, +11.97] |
| ECGDeli | P duration | +29.2 | [+28.3, +30.1] | [+28.3, +30.1] | 16.6 | [15.0, 18.3] | [15.0, 18.4] | +16.31 | [+14.50, +18.02] | [+14.47, +18.07] |
| ECGDeli | PR interval | +3.3 | [+2.6, +4.1] | [+2.5, +4.1] | 13.9 | [12.4, 15.5] | [12.4, 15.5] | +1.10 | [-1.22, +3.27] | [-1.21, +3.28] |
| ECGDeli | QRS duration | +28.0 | [+27.2, +28.8] | [+27.1, +28.9] | 15.6 | [14.8, 16.4] | [14.7, 16.5] | +23.06 | [+21.38, +24.66] | [+21.39, +24.62] |
| ECGDeli | QT interval | +25.8 | [+23.6, +28.1] | [+23.5, +28.2] | 42.1 | [40.5, 43.7] | [40.4, 43.8] | +32.58 | [+29.74, +35.24] | [+29.72, +35.30] |
| NeuroKit2 DWT | P duration | -9.9 | [-10.9, -8.8] | [-10.9, -8.8] | 18.7 | [17.7, 19.7] | [17.7, 19.7] | +4.35 | [+2.46, +6.12] | [+2.43, +6.19] |
| NeuroKit2 DWT | PR interval | -69.7 | [-71.4, -67.9] | [-71.4, -67.9] | 32.2 | [31.0, 33.4] | [30.9, 33.4] | +64.94 | [+62.23, +67.61] | [+62.21, +67.67] |
| NeuroKit2 DWT | QRS duration | +67.5 | [+65.7, +69.2] | [+65.6, +69.4] | 34.1 | [32.9, 35.3] | [32.8, 35.4] | +66.59 | [+64.36, +68.80] | [+64.23, +68.86] |
| NeuroKit2 DWT | QT interval | +35.5 | [+33.0, +38.0] | [+32.9, +38.1] | 47.0 | [44.6, 49.4] | [44.5, 49.5] | +41.88 | [+39.48, +44.37] | [+39.43, +44.40] |
| NeuroKit2 CWT | P duration | +6.9 | [+4.7, +9.0] | [+4.7, +9.1] | 39.1 | [37.0, 41.2] | [36.9, 41.3] | +22.71 | [+19.96, +25.38] | [+20.00, +25.29] |
| NeuroKit2 CWT | PR interval | +25.1 | [+22.6, +27.7] | [+22.5, +27.8] | 37.7 | [35.2, 40.2] | [35.0, 40.1] | +34.08 | [+30.12, +37.91] | [+30.15, +37.96] |
| NeuroKit2 CWT | QRS duration | -7.8 | [-9.1, -6.6] | [-9.2, -6.5] | 24.1 | [23.0, 25.1] | [23.0, 25.2] | +16.36 | [+14.52, +18.07] | [+14.53, +18.10] |
| NeuroKit2 CWT | QT interval | +8.4 | [+7.0, +9.8] | [+6.9, +9.9] | 27.3 | [25.3, 29.1] | [25.3, 29.3] | +11.29 | [+9.12, +13.55] | [+9.08, +13.42] |
| OSET fusion (Uni-G) | P duration | +2.1 | [+1.2, +3.0] | – | 16.3 | [14.6, 18.1] | – | +0.18 | [-0.05, +0.40] | – |
| OSET fusion (Uni-G) | PR interval | -1.6 | [-2.2, -0.9] | – | 11.8 | [9.7, 14.0] | – | +0.11 | [-0.02, +0.27] | – |
| OSET fusion (Uni-G) | QRS duration | +2.6 | [+2.2, +3.0] | – | 7.5 | [6.7, 8.3] | – | +0.20 | [-0.03, +0.43] | – |
| OSET fusion (Uni-G) | QT interval | +1.9 | [+1.1, +2.7] | – | 15.4 | [13.6, 17.3] | – | +0.06 | [-0.11, +0.23] | – |

*Against Uni-G (1415 records of 1315 patients); reference row of the paired ΔRMS: OSET fusion (Uni-G), OSET per-beat median.*

| Method | Measure | Mean (ms) | 95 % CI, records | 95 % CI, patients | SD (ms) | 95 % CI, records | 95 % CI, patients | ΔRMS vs ref. row (ms) | 95 % CI, records (bold rule) | 95 % CI, patients |
|---|---|---|---|---|---|---|---|---|---|---|
| OSET wavedet | P duration | +6.4 | [+5.4, +7.3] | [+5.3, +7.4] | 18.0 | [16.5, 19.5] | [16.5, 19.6] | +1.52 | [+0.44, +2.63] | [+0.45, +2.60] |
| OSET wavedet | PR interval | +6.8 | [+6.0, +7.7] | [+5.9, +7.8] | 15.8 | [14.1, 17.5] | [14.1, 17.6] | +1.01 | [-0.19, +2.21] | [-0.18, +2.23] |
| OSET wavedet | QRS duration | +14.2 | [+13.7, +14.7] | [+13.7, +14.7] | 8.9 | [8.2, 9.6] | [8.2, 9.7] | +7.95 | [+6.86, +8.99] | [+6.85, +8.96] |
| OSET wavedet | QT interval | +11.5 | [+10.5, +12.5] | [+10.4, +12.5] | 20.0 | [18.2, 21.7] | [18.1, 21.6] | +6.42 | [+4.19, +8.62] | [+4.21, +8.69] |
| OSET LSIM | P duration | +2.3 | [+1.2, +3.3] | [+1.1, +3.4] | 19.7 | [18.3, 21.2] | [18.2, 21.3] | +1.65 | [-0.04, +3.29] | [-0.10, +3.31] |
| OSET LSIM | PR interval | +8.3 | [+7.3, +9.4] | [+7.3, +9.5] | 18.8 | [17.1, 20.5] | [16.9, 20.8] | +3.57 | [+1.64, +5.38] | [+1.50, +5.58] |
| OSET LSIM | QRS duration | +0.1 | [-0.4, +0.5] | [-0.4, +0.6] | 8.9 | [7.7, 10.3] | [7.7, 10.3] | -0.63 | [-1.76, +0.43] | [-1.68, +0.42] |
| OSET LSIM | QT interval | -5.9 | [-6.8, -5.1] | [-6.8, -5.1] | 15.9 | [14.3, 17.3] | [14.3, 17.5] | +0.36 | [-1.24, +2.00] | [-1.23, +2.08] |
| OSET per-beat median (ref.) | P duration | -2.1 | [-3.1, -1.1] | [-3.2, -1.1] | 17.7 | [16.0, 19.5] | [16.0, 19.5] | reference row | – | – |
| OSET per-beat median (ref.) | PR interval | +5.6 | [+4.7, +6.4] | [+4.7, +6.4] | 15.0 | [13.2, 16.9] | [13.2, 17.0] | reference row | – | – |
| OSET per-beat median (ref.) | QRS duration | -1.0 | [-1.4, -0.5] | [-1.4, -0.5] | 8.7 | [7.7, 9.8] | [7.7, 9.8] | reference row | – | – |
| OSET per-beat median (ref.) | QT interval | +1.9 | [+1.0, +2.7] | [+1.0, +2.8] | 16.5 | [14.7, 18.2] | [14.6, 18.2] | reference row | – | – |
| OSET average beat | P duration | -1.3 | [-2.2, -0.2] | [-2.3, -0.2] | 17.8 | [16.1, 19.6] | [16.0, 19.6] | +0.60 | [-0.44, +1.60] | [-0.39, +1.58] |
| OSET average beat | PR interval | +6.1 | [+5.4, +7.0] | [+5.3, +7.0] | 14.9 | [12.9, 16.9] | [12.8, 16.9] | +0.34 | [-0.80, +1.44] | [-0.78, +1.40] |
| OSET average beat | QRS duration | -1.4 | [-1.8, -0.9] | [-1.8, -0.9] | 8.6 | [7.5, 9.7] | [7.5, 9.6] | -0.37 | [-0.78, -0.02] | [-0.76, -0.01] |
| OSET average beat | QT interval | +1.4 | [+0.5, +2.3] | [+0.5, +2.4] | 17.8 | [16.0, 19.6] | [16.0, 19.6] | +1.71 | [+0.43, +3.16] | [+0.48, +3.11] |
| OSET fusion (12SL) (cal. bd892a91) | P duration | -0.3 | [-1.3, +0.6] | [-1.3, +0.7] | 17.3 | [15.6, 19.0] | [15.6, 19.0] | **-0.55** | **[-0.82, -0.29]** | [-0.80, -0.30] |
| OSET fusion (12SL) (cal. bd892a91) | PR interval | +4.1 | [+3.3, +4.9] | [+3.3, +5.0] | 14.6 | [12.8, 16.4] | [12.8, 16.5] | **-0.86** | **[-1.12, -0.60]** | [-1.10, -0.61] |
| OSET fusion (12SL) (cal. bd892a91) | QRS duration | -1.8 | [-2.3, -1.4] | [-2.3, -1.4] | 8.5 | [7.3, 9.7] | [7.4, 9.6] | **-0.43** | **[-0.76, -0.13]** | [-0.77, -0.14] |
| OSET fusion (12SL) (cal. bd892a91) | QT interval | +1.0 | [+0.3, +1.8] | [+0.3, +1.8] | 14.6 | [12.8, 16.5] | [12.7, 16.4] | **-2.40** | **[-3.31, -1.60]** | [-3.29, -1.60] |
| OSET fusion (12SL, refit) (cal. refit) | P duration | -0.2 | [-1.2, +0.7] | [-1.2, +0.7] | 17.3 | [15.6, 19.0] | [15.6, 19.0] | **-0.59** | **[-0.84, -0.34]** | [-0.83, -0.34] |
| OSET fusion (12SL, refit) (cal. refit) | PR interval | +5.4 | [+4.6, +6.2] | [+4.6, +6.3] | 14.6 | [12.8, 16.4] | [12.7, 16.5] | **-0.48** | **[-0.75, -0.23]** | [-0.73, -0.24] |
| OSET fusion (12SL, refit) (cal. refit) | QRS duration | -3.3 | [-3.7, -2.8] | [-3.7, -2.8] | 8.3 | [7.3, 9.3] | [7.3, 9.3] | -0.10 | [-0.53, +0.28] | [-0.51, +0.28] |
| OSET fusion (12SL, refit) (cal. refit) | QT interval | -0.3 | [-1.0, +0.5] | [-1.0, +0.5] | 14.6 | [12.8, 16.5] | [12.7, 16.4] | **-2.46** | **[-3.36, -1.65]** | [-3.34, -1.64] |
| OSET fusion (Uni-G) | P duration | +2.6 | [+1.6, +3.5] | – | 17.3 | [15.6, 19.0] | – | – | – | – |
| OSET fusion (Uni-G) | PR interval | +2.5 | [+1.7, +3.4] | – | 14.7 | [12.9, 16.6] | – | – | – | – |
| OSET fusion (Uni-G) | QRS duration | +0.7 | [+0.3, +1.1] | – | 8.1 | [7.1, 9.0] | – | – | – | – |
| OSET fusion (Uni-G) | QT interval | +1.6 | [+0.8, +2.4] | – | 14.6 | [12.8, 16.4] | – | – | – | – |
| OSET fusion (human annotations) | P duration | +21.6 | [+20.7, +22.5] | [+20.6, +22.6] | 16.9 | [15.4, 18.4] | [15.3, 18.4] | +9.94 | [+8.99, +10.87] | [+8.96, +10.93] |
| OSET fusion (human annotations) | PR interval | +6.8 | [+6.0, +7.6] | [+5.9, +7.6] | 14.7 | [12.9, 16.5] | [12.8, 16.5] | +0.13 | [-0.70, +0.87] | [-0.67, +0.89] |
| OSET fusion (human annotations) | QRS duration | +20.3 | [+19.8, +20.7] | [+19.7, +20.7] | 9.0 | [8.3, 9.8] | [8.3, 9.8] | +13.33 | [+12.29, +14.29] | [+12.28, +14.32] |
| OSET fusion (human annotations) | QT interval | +18.1 | [+17.2, +18.9] | [+17.2, +18.9] | 16.2 | [14.5, 17.9] | [14.5, 17.9] | +7.94 | [+6.96, +8.93] | [+6.93, +8.97] |
| ecg-kit wavedet | P duration | +6.9 | [+5.9, +7.8] | [+5.9, +7.9] | 15.7 | [14.6, 16.9] | [14.5, 16.9] | +1.74 | [+0.64, +2.85] | [+0.63, +2.81] |
| ecg-kit wavedet | PR interval | +7.9 | [+7.0, +8.7] | [+7.0, +8.7] | 13.7 | [11.8, 15.7] | [11.7, 15.7] | +1.62 | [+0.65, +2.54] | [+0.64, +2.55] |
| ecg-kit wavedet | QRS duration | +15.3 | [+14.8, +15.7] | [+14.8, +15.8] | 8.8 | [7.9, 9.8] | [7.9, 9.8] | +8.75 | [+7.66, +9.88] | [+7.62, +9.89] |
| ecg-kit wavedet | QT interval | +11.9 | [+10.9, +13.0] | [+10.9, +13.0] | 19.7 | [17.9, 21.6] | [17.9, 21.5] | +6.73 | [+4.51, +9.09] | [+4.35, +9.15] |
| ecg-kit wavedet (baseline removed) | P duration | +6.7 | [+5.7, +7.6] | [+5.7, +7.7] | 15.5 | [14.3, 16.7] | [14.3, 16.8] | +1.97 | [+0.90, +3.09] | [+0.83, +3.07] |
| ecg-kit wavedet (baseline removed) | PR interval | +7.6 | [+6.9, +8.3] | [+6.9, +8.4] | 11.9 | [10.7, 13.1] | [10.7, 13.2] | +2.06 | [+1.13, +2.95] | [+1.13, +2.96] |
| ecg-kit wavedet (baseline removed) | QRS duration | +15.1 | [+14.6, +15.6] | [+14.6, +15.6] | 9.2 | [7.9, 10.9] | [7.9, 10.8] | +8.83 | [+7.56, +10.25] | [+7.54, +10.23] |
| ecg-kit wavedet (baseline removed) | QT interval | +11.9 | [+10.7, +13.1] | [+10.7, +13.1] | 22.3 | [20.4, 24.2] | [20.3, 24.3] | +9.04 | [+6.60, +11.47] | [+6.56, +11.60] |
| ECGDeli | P duration | +29.4 | [+28.5, +30.3] | [+28.4, +30.4] | 16.8 | [15.2, 18.5] | [15.2, 18.6] | +15.36 | [+13.60, +17.01] | [+13.64, +16.99] |
| ECGDeli | PR interval | +7.3 | [+6.5, +8.1] | [+6.4, +8.1] | 15.0 | [13.3, 16.8] | [13.2, 16.9] | -1.04 | [-2.67, +0.55] | [-2.79, +0.53] |
| ECGDeli | QRS duration | +26.2 | [+25.4, +26.9] | [+25.4, +27.0] | 14.9 | [14.2, 15.7] | [14.2, 15.7] | +21.29 | [+19.99, +22.54] | [+19.99, +22.57] |
| ECGDeli | QT interval | +26.0 | [+23.8, +28.2] | [+23.8, +28.3] | 40.7 | [39.1, 42.2] | [39.1, 42.3] | +32.19 | [+29.58, +34.73] | [+29.46, +34.83] |
| NeuroKit2 DWT | P duration | -9.7 | [-10.7, -8.6] | [-10.8, -8.6] | 19.6 | [18.5, 20.6] | [18.4, 20.7] | +3.53 | [+1.85, +5.24] | [+1.80, +5.22] |
| NeuroKit2 DWT | PR interval | -65.7 | [-67.5, -63.8] | [-67.6, -63.8] | 33.0 | [31.7, 34.2] | [31.7, 34.2] | +57.65 | [+55.05, +60.25] | [+55.00, +60.36] |
| NeuroKit2 DWT | QRS duration | +65.4 | [+63.6, +67.2] | [+63.6, +67.3] | 34.1 | [32.8, 35.3] | [32.8, 35.4] | +65.01 | [+63.01, +66.99] | [+63.05, +66.93] |
| NeuroKit2 DWT | QT interval | +35.2 | [+32.9, +37.5] | [+32.7, +37.8] | 45.3 | [43.1, 47.4] | [42.9, 47.6] | +40.85 | [+38.47, +43.16] | [+38.52, +43.22] |
| NeuroKit2 CWT | P duration | +6.9 | [+4.6, +9.2] | [+4.5, +9.1] | 40.4 | [38.1, 42.6] | [38.2, 42.7] | +22.78 | [+20.18, +25.50] | [+20.17, +25.44] |
| NeuroKit2 CWT | PR interval | +27.5 | [+25.0, +30.1] | [+24.9, +30.2] | 36.8 | [34.4, 39.3] | [34.3, 39.3] | +33.14 | [+29.68, +36.40] | [+29.79, +36.55] |
| NeuroKit2 CWT | QRS duration | -9.6 | [-10.8, -8.4] | [-10.9, -8.3] | 23.1 | [22.1, 24.1] | [22.1, 24.2] | +16.13 | [+14.68, +17.57] | [+14.69, +17.60] |
| NeuroKit2 CWT | QT interval | +7.9 | [+6.6, +9.2] | [+6.5, +9.4] | 25.7 | [23.8, 27.5] | [23.8, 27.5] | +9.97 | [+7.83, +12.10] | [+7.91, +12.17] |
| OSET fusion (Uni-G) | P duration | +2.6 | [+1.6, +3.5] | – | 17.3 | [15.6, 19.0] | – | – | – | – |
| OSET fusion (Uni-G) | PR interval | +2.5 | [+1.7, +3.4] | – | 14.7 | [12.9, 16.6] | – | – | – | – |
| OSET fusion (Uni-G) | QRS duration | +0.7 | [+0.3, +1.1] | – | 8.1 | [7.1, 9.0] | – | – | – | – |
| OSET fusion (Uni-G) | QT interval | +1.6 | [+0.8, +2.4] | – | 14.6 | [12.8, 16.4] | – | – | – | – |

## 4. The fusion follows its calibration

**Table 3. The QT error of each fusion calibration against each reference.** QT mean error, the fusion calibrated to 12SL against 12SL: +1.3 ms; the fusion calibrated to human annotations against human annotations: -10.8 ms; the fusion calibrated to Uni-G against Uni-G: +1.6 ms; the fusion calibrated to 12SL against human annotations: -29.5 ms.

| QT interval error, fusion − reference | Against GE 12SL (PTB-XL, the scored list) | Against Uni-G (PTB-XL, the scored list) | Against human annotations (LUDB) |
|---|---|---|---|
| OSET fusion, calibrated to GE 12SL | +1.3 ± 15.4 ms (SD over records; n 1413 records) | +1.0 ± 14.6 ms (SD over records; n 1415 records) | -29.5 ± 27.5 ms (SD over beats; n 100 records) |
| OSET fusion, calibrated to Uni-G | +1.9 ± 15.4 ms (SD over records; n 1413 records) | +1.6 ± 14.6 ms (SD over records; n 1415 records) | -28.6 ± 27.4 ms (SD over beats; n 100 records) |
| OSET fusion, calibrated to human annotations | +18.3 ± 16.7 ms (SD over records; n 1412 records) | +18.1 ± 16.2 ms (SD over records; n 1414 records) | -10.8 ± 27.6 ms (SD over beats; n 199 records), cross-fitted |

## 5. What estimation theory predicts

Estimation theory gives the pattern to expect. [Fattahi & Sameni 2022](https://doi.org/10.1109/TSP.2022.3182113) derive Cramér–Rao lower bounds for model-based ECG
parameter estimation; each row pairs a finding of the paper (paraphrased) with what these results show. Our side is
*consistent with* the theory, not a proof of it.

| What the paper finds | What our results show |
|---|---|
| Every ECG annotation, human or algorithmic, is (implicitly or explicitly) a model-based estimate whose accuracy bound depends on the data model and the estimation scheme, not on the algorithm. | The references are estimates too: this is why the results are split by reference and why the references disagree ([Section 1](#1-the-references-disagree)). |
| The error bound of a wave's centre and width scales with the wave's effective width: narrow waves (QRS) are estimated more accurately than wide ones (T). The QT error is dominated by the T end, and the paper recommends studying the Q onset and the T end separately. | Consistent: on LUDB the T-end SD is 1.9 to 3.1 times the QRS-onset SD for 9 of the 10 methods scored on both (OSET per-beat median: 25.9 against 11.2 ms; the exception: NeuroKit2 DWT, whose QRS-onset SD (38.3 ms) exceeds its T-end SD (31.8 ms); [Figure 2](#2-against-human-annotations)). The points are reported separately as well as the QT. |
| Synchronous use of K beats improves the bound by a factor K; in a recording of fixed length the number of beats, and so the bound, depends on the heart rate. | This motivates the multi-beat steps (OSET per-beat median, OSET average beat; [Figure 3](#2-against-human-annotations)) and the pre-registered heart-rate strata ([LEADERBOARD.md](LEADERBOARD.md#strata-and-failure-causes)). |
| The Fisher information grows linearly with the sampling rate: oversampling above the Nyquist rate improves the bound. | This is why PTB-XL is evaluated at 500 Hz only (records500; [Section 1](#1-the-references-disagree)). |
| Priors lower the Bayesian bound only when they are accurate; misspecified priors (for example many abnormal beats) can make a Bayesian estimator worse than maximum likelihood. | Consistent with the fusion helping most against the reference it was calibrated on ([Table 3](#4-the-fusion-follows-its-calibration)); the strata show the abnormal-beat behaviour ([LEADERBOARD.md](LEADERBOARD.md#strata-and-failure-causes)). |
| The channels are not independent, so the information of several leads does not simply add — | the gain of fusing the leads is therefore measured here, not assumed (Figure 3, Table 3). |
| ECG parameters should be reported with confidence intervals and are valid only within the model and estimation scheme used. | This is the reporting rule of these pages ([HOW-TO-READ.md](../HOW-TO-READ.md)). |

On QTDB, the SDs of published delineators compiled in the paper frame ours (context, not a comparison):
[LEADERBOARD.md](LEADERBOARD.md#qtdb).

## 6. Where it breaks

At 12 dB SNR the method with the lowest mean |error| to its own clean point differs between points (noise stress test, against each method's own clean point, so stability, not accuracy; [LEADERBOARD.md](LEADERBOARD.md#noise)). Where the methods fail by stratum (heart rate, wide QRS, paced, AF or flutter, LVH) and by cause: [LEADERBOARD.md](LEADERBOARD.md#strata-and-failure-causes).

## 7. Limits, and what each claim rests on

Every number above is a validation number: on records OSET was developed on, or on PTB-XL fold 9, which no calibration used; the locked test set is fold 10 (Section 8). The table gives the records behind each claim.

| Claim | Database | Records | Beats or values | Data use |
|---|---|---|---|---|
| Against human annotations (Figures 2 to 5) | [LUDB](ludb_across/results/LATEST/report.md) 1.0.1 | 100 | 907 beats (9.1 per record) | validation (seen) |
| The fusion calibrated to human annotations (Figures 2 and 3, Table 3) | [LUDB, all folds](ludb_crossfit/results/LATEST/report.md) | 200 | 1832 beats (9.2 per record) | cross-fitted validation (seen) |
| Two human annotators (the band of Figure 2; Section 1) | [QTDB](qtdb/results/LATEST/report.md) 1.0.0 | 53 | 1761 beats; second human annotator on 7 records / 271 pairs | validation (seen) |
| Against GE 12SL (Figures 6 to 8, Table 3) | [PTB-XL fold 9](ptbxl_12sl/results/LATEST/report.md) 1.0.3 | 1420 (1318 patients in fold 9) | one global value per record | validation, not used for calibration |
| Against Uni-G (Tables 1, 3 and 4) | [PTB-XL fold 9](ptbxl_unig/results/LATEST/report.md) | 1418 | one global value per record | validation, not used for calibration |
| Noise (LEADERBOARD) | [noise stress test](nstdb/results/LATEST/report.md) | 2 (12 noisy) | 6 SNR levels | validation (seen) |
| Run time (decision table) | [timing](timing/results/LATEST/report.md) | 30 | – | PTB-XL records, one machine |

- No unseen human-annotation test set exists; OSET's methods were tuned on LUDB and QTDB, the external methods were not.
- GE 12SL and Uni-G are algorithms: the PTB-XL numbers measure concordance, not accuracy.
- The paired comparisons are against the reference row of each table: OSET per-beat median against human annotations, OSET fusion (12SL), OSET per-beat median against GE 12SL and OSET fusion (Uni-G), OSET per-beat median against Uni-G (config/protocol.json, reference_method and reference_method_by_scenario); the fusion against each other method and the best against the second are in [LEADERBOARD.md](LEADERBOARD.md#paired-evidence).

## 8. The locked test (pre-registered)

**PTB-XL fold 10, 1341 records of 1233 patients: scored once, by the sealed run 20261225T052637Z_edffcce, after the plan below was fixed.** The numbers follow the plan; the full test reports: [12SL](ptbxl_12sl/results/TEST/report.md), [Uni-G](ptbxl_unig/results/TEST/report.md).

Pre-registered ([PROTOCOL.md](../PROTOCOL.md#the-locked-test-pre-registered)): references GE 12SL (G against 12SL G (12SL's global intervals on its median beat)) and Uni-G, each scored apart, never pooled; reference rows OSET fusion (12SL) against 12SL and OSET fusion (Uni-G) against Uni-G (config/protocol.json, reference_method_by_scenario); rows: the reference row, OSET per-beat median, OSET wavedet, OSET LSIM, OSET average beat, ecg-kit wavedet, ECGDeli (read from PTB-XL+) and both NeuroKit2 variants, DWT and CWT (the variant chosen by the rule below is the one the overview shows), no row added after scoring; measures P duration, PR interval, QRS duration, QT interval, then the global points; 95 % CIs from the record bootstrap (the suite's, which carries the bold rule) with the patient-clustered CIs beside them, against the same reference rows, as a sensitivity (archive_analyses; the highlight rule is the suite's, on the record bootstrap (bold: the record column); the patient-clustered interval (the patients resampled, every record of a drawn patient counting as often as it is drawn) is a sensitivity column beside it and decides nothing.); a crash or a timeout counts as a miss.

> **The rule (before fold 10 is scored, a precondition of the unlock).** *The NeuroKit2 variant of the PTB-XL test is chosen on the fold-9 scores of the validation run. Only variants whose found rate lies within 2 percentage points of the reference row's on every 12SL interval (QRS duration, QT interval, PR interval, P duration) are ranked; among those the variant with the smallest mean SD ratio to the reference row over those intervals is taken. If none qualifies, the variant with the highest minimum found rate is taken and the report says so. The chosen variant is recorded with the sha256 of the scores file it came from, both before fold 10 is scored.*

On this run's fold-9 scores: NeuroKit2 DWT: qualifies (minimum found rate 98.69 %; mean SD ratio 2.59); NeuroKit2 CWT: fails (minimum found rate 63.64 % on the PR interval; mean SD ratio 2.44); NeuroKit2 peak: fails (minimum found rate 0.00 %, no intervals given); chosen by the rule: **NeuroKit2 DWT**. On the SD ratio alone NeuroKit2 CWT would be chosen, which is why the found-rate gate comes first.

### Validation and the unseen test set, side by side

The pre-registered rows of the PTB-XL test, scored once on the unseen test set (fold 10), beside the same rows on the validation set (fold 9). The two sets are patient-disjoint and neither was used to fit or tune any method; the rows, measures and this presentation were fixed before the test was scored ([PROTOCOL.md](../PROTOCOL.md#the-locked-test-pre-registered)). A row whose test value lies close to its validation value generalises; a reader comparing methods should read the test columns.

**On the unseen test set, the SD of every row's error lies within 3.6 ms of its validation value, and the row of lowest SD is the same at 5 of 8 reference-measure pairs.**

![On the unseen test set, the SD of every row's error lies within 3.6 ms of its validation value, and the row of lowest SD is the same at 5 of 8 reference-measure pairs](figures/test_vs_validation_ptbxl.png)

*How to read it.* One panel per reference and measure; each row is one method, with two markers: half-filled for validation, the method's own marker (filled for OSET, hollow for the external methods) for the unseen test set, each with its 95 % interval. A small SD is better. If the validation numbers carried no optimism, each pair of markers would sit at about the same x; the test interval is the one to quote.

**Against GE 12SL: mean ± SD of the error in ms (found rate), validation and unseen test set.**

| Method | PR interval, validation | PR interval, unseen test | P duration, validation | P duration, unseen test | QRS duration, validation | QRS duration, unseen test | QT interval, validation | QT interval, unseen test |
|---|---|---|---|---|---|---|---|---|
| OSET fusion (12SL) (reference row) | -0.0 ± 11.8 (98.4 %) | -0.3 ± 11.0 (98.8 %) | -0.8 ± 16.3 (98.6 %) | -0.2 ± 17.3 (99.2 %) | +0.0 ± 7.8 (100.0 %) | -0.1 ± 8.1 (100.0 %) | +1.3 ± 15.4 (99.5 %) | +1.4 ± 13.6 (99.5 %) |
| OSET per-beat median | +1.4 ± 12.1 (98.4 %) | +0.9 ± 11.5 (98.8 %) | -2.6 ± 16.5 (98.6 %) | -2.0 ± 17.8 (99.2 %) | +1.0 ± 8.9 (100.0 %) | +0.9 ± 9.0 (100.0 %) | +2.3 ± 17.1 (99.5 %) | +2.4 ± 14.7 (99.5 %) |
| OSET wavedet | +2.9 ± 12.8 (98.6 %) | +3.0 ± 12.3 (98.5 %) | +6.0 ± 17.2 (98.7 %) | +6.5 ± 18.1 (98.7 %) | +16.1 ± 9.5 (100.0 %) | +16.3 ± 9.5 (100.0 %) | +11.6 ± 20.9 (99.2 %) | +10.9 ± 19.4 (99.2 %) |
| OSET LSIM | +4.7 ± 17.5 (99.4 %) | +4.5 ± 16.2 (99.4 %) | +2.1 ± 20.1 (99.5 %) | +2.4 ± 19.4 (99.6 %) | +1.8 ± 9.9 (100.0 %) | +2.1 ± 9.1 (100.0 %) | -5.5 ± 18.1 (99.6 %) | -5.2 ± 15.6 (99.6 %) |
| OSET average beat | +2.2 ± 11.2 (97.7 %) | +1.5 ± 10.8 (98.4 %) | -1.6 ± 16.7 (97.9 %) | -1.4 ± 17.1 (98.5 %) | +0.5 ± 7.7 (100.0 %) | +0.3 ± 8.3 (100.0 %) | +1.8 ± 18.1 (99.4 %) | +1.2 ± 15.3 (99.3 %) |
| ecg-kit wavedet | +4.3 ± 10.2 (80.9 %) | +4.3 ± 10.1 (81.9 %) | +6.7 ± 14.9 (81.0 %) | +6.8 ± 16.4 (81.9 %) | +17.1 ± 9.3 (99.9 %) | +17.0 ± 8.5 (99.9 %) | +12.2 ± 20.8 (99.1 %) | +11.2 ± 18.7 (99.2 %) |
| ECGDeli | +3.3 ± 13.9 (99.9 %) | +3.4 ± 13.0 (100.0 %) | +29.2 ± 16.6 (98.9 %) | +29.5 ± 17.4 (99.1 %) | +28.0 ± 15.6 (100.0 %) | +28.4 ± 14.9 (100.0 %) | +25.8 ± 42.1 (98.2 %) | +23.0 ± 40.2 (97.5 %) |
| NeuroKit2 DWT | -69.7 ± 32.2 (98.7 %) | -70.7 ± 34.1 (98.9 %) | -9.9 ± 18.7 (100.0 %) | -9.9 ± 17.7 (100.0 %) | +67.5 ± 34.1 (98.9 %) | +69.2 ± 35.5 (99.0 %) | +35.5 ± 47.0 (99.0 %) | +38.0 ± 43.5 (99.2 %) |
| NeuroKit2 CWT | +25.1 ± 37.7 (63.6 %) | +28.0 ± 39.5 (61.8 %) | +6.9 ± 39.1 (98.5 %) | +5.8 ± 41.3 (97.1 %) | -7.8 ± 24.1 (100.0 %) | -5.6 ± 23.5 (100.0 %) | +8.4 ± 27.3 (98.7 %) | +8.9 ± 25.7 (98.4 %) |

**Against Uni-G (PTB-XL+): mean ± SD of the error in ms (found rate), validation and unseen test set.**

| Method | PR interval, validation | PR interval, unseen test | P duration, validation | P duration, unseen test | QRS duration, validation | QRS duration, unseen test | QT interval, validation | QT interval, unseen test |
|---|---|---|---|---|---|---|---|---|
| OSET fusion (Uni-G) (reference row) | +2.5 ± 14.7 (98.1 %) | +1.3 ± 13.7 (98.9 %) | +2.6 ± 17.3 (98.1 %) | +1.3 ± 15.5 (98.9 %) | +0.7 ± 8.1 (99.9 %) | +0.7 ± 8.6 (100.0 %) | +1.6 ± 14.6 (99.7 %) | +0.9 ± 13.4 (99.6 %) |
| OSET per-beat median | +5.6 ± 15.0 (98.1 %) | +4.1 ± 13.9 (98.9 %) | -2.1 ± 17.7 (98.1 %) | -3.5 ± 16.0 (98.9 %) | -1.0 ± 8.7 (99.9 %) | -0.9 ± 9.6 (100.0 %) | +1.9 ± 16.5 (99.6 %) | +1.3 ± 14.5 (99.6 %) |
| OSET wavedet | +6.8 ± 15.8 (98.3 %) | +6.2 ± 15.2 (98.4 %) | +6.4 ± 18.0 (98.4 %) | +5.7 ± 17.9 (98.4 %) | +14.2 ± 8.9 (99.9 %) | +14.6 ± 9.4 (100.0 %) | +11.5 ± 20.0 (99.4 %) | +9.9 ± 18.7 (99.2 %) |
| OSET LSIM | +8.3 ± 18.8 (99.3 %) | +7.7 ± 17.8 (99.5 %) | +2.3 ± 19.7 (99.4 %) | +1.4 ± 18.1 (99.5 %) | +0.1 ± 8.9 (100.0 %) | +0.3 ± 8.1 (100.0 %) | -5.9 ± 15.9 (99.7 %) | -6.1 ± 14.3 (99.6 %) |
| OSET average beat | +6.1 ± 14.9 (97.5 %) | +4.7 ± 13.6 (98.3 %) | -1.3 ± 17.8 (97.5 %) | -2.4 ± 17.0 (98.3 %) | -1.4 ± 8.6 (99.9 %) | -1.5 ± 9.2 (100.0 %) | +1.4 ± 17.8 (99.4 %) | +0.3 ± 15.7 (99.5 %) |
| ecg-kit wavedet | +7.9 ± 13.7 (80.9 %) | +7.7 ± 11.5 (82.3 %) | +6.9 ± 15.7 (80.9 %) | +6.3 ± 15.6 (82.3 %) | +15.3 ± 8.8 (99.9 %) | +15.2 ± 8.7 (99.9 %) | +11.9 ± 19.7 (99.2 %) | +10.4 ± 18.0 (99.3 %) |
| ECGDeli | +7.3 ± 15.0 (100.0 %) | +6.6 ± 13.1 (100.0 %) | +29.4 ± 16.8 (99.0 %) | +28.5 ± 16.3 (99.0 %) | +26.2 ± 14.9 (99.9 %) | +26.7 ± 14.4 (100.0 %) | +26.0 ± 40.7 (98.5 %) | +23.5 ± 39.7 (98.4 %) |
| NeuroKit2 DWT | -65.7 ± 33.0 (98.8 %) | -67.4 ± 33.3 (98.9 %) | -9.7 ± 19.6 (100.0 %) | -10.7 ± 19.1 (100.0 %) | +65.4 ± 34.1 (98.5 %) | +67.6 ± 35.2 (99.2 %) | +35.2 ± 45.3 (99.0 %) | +37.2 ± 42.3 (99.4 %) |
| NeuroKit2 CWT | +27.5 ± 36.8 (63.6 %) | +28.9 ± 37.5 (61.7 %) | +6.9 ± 40.4 (98.6 %) | +4.6 ± 41.8 (97.1 %) | -9.6 ± 23.1 (100.0 %) | -7.3 ± 22.6 (100.0 %) | +7.9 ± 25.7 (98.7 %) | +8.0 ± 23.8 (98.3 %) |

**More:** [LEADERBOARD.md](LEADERBOARD.md) (every method and statistic, planes, paired evidence, noise, strata, run time), [APPENDIX-agreement.md](APPENDIX-agreement.md) (scatter and Bland–Altman), [METHODS.md](METHODS.md), and the reports: [LUDB](ludb_across/results/LATEST/report.md), [lead by lead](ludb_lead/results/LATEST/report.md), [cross-fitted](ludb_crossfit/results/LATEST/report.md), [QTDB](qtdb/results/LATEST/report.md), [PTB-XL, 12SL](ptbxl_12sl/results/LATEST/report.md), [PTB-XL, Uni-G](ptbxl_unig/results/LATEST/report.md), [noise](nstdb/results/LATEST/report.md), [timing](timing/results/LATEST/report.md), [wavedet against Martínez et al.](wavedet_martinez/results/LATEST/report.md).
