# ECG fiducial points: agreement of every method with every reference

> [!NOTE]
> Run `20261224T162447Z_93b9d5c` (OSET commit 93b9d5c, 2026-12-24T16:24:47+00:00; test set: validation_disclosed). The rules, colors, data-use labels and caveats are explained in [How to read these pages](../HOW-TO-READ.md).

## Data: training, validation and unseen test

Training, validation and the unseen test set, per database, reported separately: the databases are never pooled, and an unseen test set shares no record with training or validation. **Training**: records used to fit or tune a method; **validation**: records the numbers on these pages come from; **unseen test set**: records held out of every fit, tuning and choice, scored once. A database without an unseen test set gives validation numbers only, never test numbers. Subjects are given where the database names them (PTB-XL: patients).

| Database | Reference | In the database | Training (fit or tuning) | Validation | Unseen test set |
|---|---|---|---|---|---|
| LUDB | human annotations, 12 leads | 200 records | 100 records, to fit the shipped cardiologist-trained fusion and develop OSET's delineators; 200 records in 5 folds, for the cross-fitted fusion, each fold scored by the calibration fitted on the other four | 100 records, seen during development | **none**: every record was seen during development |
| QTDB | human annotations (q1c), 2 leads | 105 records | 52 records, to develop OSET's delineators | 53 records, seen during development | **none**: every record was seen during development |
| PTB-XL | GE 12SL and the University of Glasgow Program (Uni-G; PTB-XL+) | 21,799 records (18,869 subjects) | 400 records (399 subjects), to fit the shipped 12SL-trained fusion; 15,409 records (13,538 subjects), folds 1-8, for the benchmark-only refits (12SL refit, Uni-G fusion) | 1,420 records (1,318 subjects), fold 9, not seen during development | 1,341 records (1,233 subjects), fold 10, **scored once** |
| MIT-BIH noise stress test | beats of the clean records | 12 records (2 subjects) | none set aside | 12 records (2 subjects), every noisy record, seen during development; its two clean records are in MIT-BIH DS1 | **none**: every record was seen during development |
| BUT PDB | human P-wave annotations | 50 records | none set aside | 50 records, every record, seen during development | **none**: every record was seen during development |
| PWAVE | human P-wave annotations | 12 records | none set aside | 12 records, every record, seen during development | **none**: every record was seen during development |

- LUDB: The tuning and validation halves are record-disjoint (the database does not name its subjects); the cross-fitted fusion is the only method fitted on validation records, by 5-fold cross-validation, never on the fold it scores.
- QTDB: The tuning and validation halves are record-disjoint (the database does not name its subjects).
- PTB-XL: Patient-disjoint: no patient has records in two of the training, validation and test lists, and every patient with a record used during development (the legacy and ecg-diagnosis lists) is left out of folds 9 and 10 (0 subjects shared between any two of its 4 lists, config/split_subjects.json).

One column per method: the scatter of method against reference (identity line, the same range on both axes; top) and the Bland–Altman plot (method − reference against the mean of the two; bottom), the axes shared within each row, one point per record (the record's median values of the run's per-record table). The range covers the 0.5–99.5 percentiles of the values; points outside it are not drawn and are counted in each panel ("n outside") and in the caption. The lines are the bias and 95 % limits of agreement of the scored records (those of the points outside the axes included). The QTDB panels carry the band of two human annotators (QTDB q1c − q2c). LUDB human annotations first, then QTDB (annotator q1c), then GE 12SL; † OSET fusion (human annotations), cross-fitted.

## Every method

### LUDB, across leads (G against the X of the human annotations), QT interval

![Agreement, LUDB, across leads, QT interval](figures/appendix_ludb_QT_1.png)

*OSET wavedet (n 100), OSET LSIM (n 100), OSET per-beat median (n 100), OSET average beat (n 100). One point per scored record (the record's median value; n: the records of each method); per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the bias and the 95 % limits of agreement of the scored records (those of the points outside the axes included), each labeled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 0 of 400 points on the scatter plots, 0 on the Bland–Altman plots, counted per panel.*

![Agreement, LUDB, across leads, QT interval](figures/appendix_ludb_QT_2.png)

*OSET fusion (12SL) (n 100), OSET fusion (Uni-G) (n 100), OSET fusion (human annotations, cross-fitted) (n 199), ecg-kit wavedet (n 100); † cross-fitted, on its own records. One point per scored record (the record's median value; n: the records of each method); per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the bias and the 95 % limits of agreement of the scored records (those of the points outside the axes included), each labeled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 0 of 499 points on the scatter plots, 0 on the Bland–Altman plots, counted per panel.*

![Agreement, LUDB, across leads, QT interval](figures/appendix_ludb_QT_3.png)

*NeuroKit2 DWT (n 100), NeuroKit2 CWT (n 100). One point per scored record (the record's median value; n: the records of each method); per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the bias and the 95 % limits of agreement of the scored records (those of the points outside the axes included), each labeled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 2 of 200 points on the scatter plots, 0 on the Bland–Altman plots, counted per panel.*

### LUDB, across leads (G against the X of the human annotations), QRS duration

![Agreement, LUDB, across leads, QRS duration](figures/appendix_ludb_QRSdur_1.png)

*OSET wavedet (n 100), OSET LSIM (n 100), OSET per-beat median (n 100), OSET average beat (n 100). One point per scored record (the record's median value; n: the records of each method); per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the bias and the 95 % limits of agreement of the scored records (those of the points outside the axes included), each labeled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 1 of 400 points on the scatter plots, 1 on the Bland–Altman plots, counted per panel.*

![Agreement, LUDB, across leads, QRS duration](figures/appendix_ludb_QRSdur_2.png)

*OSET fusion (12SL) (n 100), OSET fusion (Uni-G) (n 100), OSET fusion (human annotations, cross-fitted) (n 200), ecg-kit wavedet (n 100); † cross-fitted, on its own records. One point per scored record (the record's median value; n: the records of each method); per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the bias and the 95 % limits of agreement of the scored records (those of the points outside the axes included), each labeled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 1 of 500 points on the scatter plots, 0 on the Bland–Altman plots, counted per panel.*

![Agreement, LUDB, across leads, QRS duration](figures/appendix_ludb_QRSdur_3.png)

*NeuroKit2 DWT (n 100), NeuroKit2 CWT (n 100). One point per scored record (the record's median value; n: the records of each method); per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the bias and the 95 % limits of agreement of the scored records (those of the points outside the axes included), each labeled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 2 of 200 points on the scatter plots, 0 on the Bland–Altman plots, counted per panel.*

### QTDB (G against q1c's one mark per beat), QT interval

OSET fusion (human annotations) on QTDB is the calibration distributed with OSET (fitted on 12-lead records at 500 Hz) applied to these 2-lead, 250 Hz records.

![Agreement, QTDB, QT interval](figures/appendix_qtdb_QT_1.png)

*OSET wavedet (n 52), OSET LSIM (n 52), OSET per-beat median (n 52), OSET average beat (n 52). One point per scored record (the record's median value; n: the records of each method); per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the bias and the 95 % limits of agreement of the scored records (those of the points outside the axes included), each labeled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 0 of 208 points on the scatter plots, 0 on the Bland–Altman plots, counted per panel.*

![Agreement, QTDB, QT interval](figures/appendix_qtdb_QT_2.png)

*OSET fusion (12SL) (n 52), OSET fusion (Uni-G) (n 52), OSET fusion (human annotations) (n 52), ecg-kit wavedet (n 52). One point per scored record (the record's median value; n: the records of each method); per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the bias and the 95 % limits of agreement of the scored records (those of the points outside the axes included), each labeled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 0 of 208 points on the scatter plots, 1 on the Bland–Altman plots, counted per panel.*

![Agreement, QTDB, QT interval](figures/appendix_qtdb_QT_3.png)

*NeuroKit2 DWT (n 52), NeuroKit2 CWT (n 39). One point per scored record (the record's median value; n: the records of each method); per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the bias and the 95 % limits of agreement of the scored records (those of the points outside the axes included), each labeled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 2 of 91 points on the scatter plots, 1 on the Bland–Altman plots, counted per panel.*

### QTDB (G against q1c's one mark per beat), QRS duration

OSET fusion (human annotations) on QTDB is the calibration distributed with OSET (fitted on 12-lead records at 500 Hz) applied to these 2-lead, 250 Hz records.

![Agreement, QTDB, QRS duration](figures/appendix_qtdb_QRSdur_1.png)

*OSET wavedet (n 53), OSET LSIM (n 53), OSET per-beat median (n 53), OSET average beat (n 53). One point per scored record (the record's median value; n: the records of each method); per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the bias and the 95 % limits of agreement of the scored records (those of the points outside the axes included), each labeled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 0 of 212 points on the scatter plots, 0 on the Bland–Altman plots, counted per panel.*

![Agreement, QTDB, QRS duration](figures/appendix_qtdb_QRSdur_2.png)

*OSET fusion (12SL) (n 53), OSET fusion (Uni-G) (n 53), OSET fusion (human annotations) (n 53), ecg-kit wavedet (n 53). One point per scored record (the record's median value; n: the records of each method); per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the bias and the 95 % limits of agreement of the scored records (those of the points outside the axes included), each labeled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 1 of 212 points on the scatter plots, 0 on the Bland–Altman plots, counted per panel.*

![Agreement, QTDB, QRS duration](figures/appendix_qtdb_QRSdur_3.png)

*NeuroKit2 DWT (n 52), NeuroKit2 CWT (n 40). One point per scored record (the record's median value; n: the records of each method); per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the bias and the 95 % limits of agreement of the scored records (those of the points outside the axes included), each labeled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 0 of 92 points on the scatter plots, 0 on the Bland–Altman plots, counted per panel.*

### PTB-XL validation (G against 12SL G (12SL's global intervals on its median beat)), QT interval

![Agreement, PTB-XL validation, QT interval](figures/appendix_ptbxl_QT_1.png)

*OSET wavedet (n 1408), OSET LSIM (n 1414), OSET per-beat median (n 1413), OSET average beat (n 1411). One point per scored record (the record's median value; n: the records of each method); per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the bias and the 95 % limits of agreement of the scored records (those of the points outside the axes included), each labeled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 34 of 5646 points on the scatter plots, 40 on the Bland–Altman plots, counted per panel.*

![Agreement, PTB-XL validation, QT interval](figures/appendix_ptbxl_QT_2.png)

*OSET fusion (12SL) (n 1413), OSET fusion (12SL, refit) (n 1413), OSET fusion (Uni-G) (n 1413), OSET fusion (human annotations) (n 1412). One point per scored record (the record's median value; n: the records of each method); per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the bias and the 95 % limits of agreement of the scored records (those of the points outside the axes included), each labeled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 27 of 5651 points on the scatter plots, 29 on the Bland–Altman plots, counted per panel.*

![Agreement, PTB-XL validation, QT interval](figures/appendix_ptbxl_QT_3.png)

*ecg-kit wavedet (n 1407), ECGDeli (n 1394), NeuroKit2 DWT (n 1406), NeuroKit2 CWT (n 1402). One point per scored record (the record's median value; n: the records of each method); per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the bias and the 95 % limits of agreement of the scored records (those of the points outside the axes included), each labeled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 35 of 5609 points on the scatter plots, 9 on the Bland–Altman plots, counted per panel. Panel notes that found no free place inside their panel: g: 4 outside; h: 1 outside.*

### PTB-XL validation (G against 12SL G (12SL's global intervals on its median beat)), QRS duration

![Agreement, PTB-XL validation, QRS duration](figures/appendix_ptbxl_QRSdur_1.png)

*OSET wavedet (n 1420), OSET LSIM (n 1420), OSET per-beat median (n 1420), OSET average beat (n 1420). One point per scored record (the record's median value; n: the records of each method); per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the bias and the 95 % limits of agreement of the scored records (those of the points outside the axes included), each labeled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 30 of 5680 points on the scatter plots, 64 on the Bland–Altman plots, counted per panel. Panel notes that found no free place inside their panel: e: 16 outside.*

![Agreement, PTB-XL validation, QRS duration](figures/appendix_ptbxl_QRSdur_2.png)

*OSET fusion (12SL) (n 1420), OSET fusion (12SL, refit) (n 1420), OSET fusion (Uni-G) (n 1420), OSET fusion (human annotations) (n 1420). One point per scored record (the record's median value; n: the records of each method); per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the bias and the 95 % limits of agreement of the scored records (those of the points outside the axes included), each labeled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 24 of 5680 points on the scatter plots, 31 on the Bland–Altman plots, counted per panel.*

![Agreement, PTB-XL validation, QRS duration](figures/appendix_ptbxl_QRSdur_3.png)

*ecg-kit wavedet (n 1419), ECGDeli (n 1420), NeuroKit2 DWT (n 1404), NeuroKit2 CWT (n 1420). One point per scored record (the record's median value; n: the records of each method); per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the bias and the 95 % limits of agreement of the scored records (those of the points outside the axes included), each labeled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 9 of 5663 points on the scatter plots, 0 on the Bland–Altman plots, counted per panel.*
