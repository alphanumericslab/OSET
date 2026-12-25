# ECG fiducial points: agreement of every method with every reference

> [!NOTE]
> Run `20261224T162447Z_93b9d5c` (OSET commit 93b9d5c, 2026-12-24T16:24:47+00:00; test set: validation_disclosed). The rules, colours, data-use labels and caveats are on one page: [HOW-TO-READ.md](../HOW-TO-READ.md).

One column per method: the scatter of method against reference (identity line, the same range on both axes; top) and the Bland–Altman plot (method − reference against the mean of the two; bottom), the axes shared within each row, one point per record (the record's median values of the run's per-record table). The range covers the 0.5–99.5 percentiles of the values; points outside it are not drawn and are counted in each panel ("n outside") and in the caption. The lines are the bias and 95 % limits of agreement of the records drawn. The QTDB panels carry the band of two human annotators (QTDB q1c − q2c). LUDB human annotations first, then QTDB (annotator q1c), then GE 12SL; † OSET fusion (human annotations), cross-fitted.

## Every method

### LUDB, across leads (G against the X of the human annotations), QT interval

![Agreement, LUDB, across leads, QT interval](figures/appendix_ludb_QT_1.png)

*OSET wavedet, OSET LSIM, OSET per-beat median, OSET average beat. One point per record (the record's median value), n = 100 records; per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the scored bias and limits of agreement, each labelled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 0 of 400 points on the scatter plots, 0 on the Bland–Altman plots, counted per panel.*

![Agreement, LUDB, across leads, QT interval](figures/appendix_ludb_QT_2.png)

*OSET fusion (12SL), OSET fusion (Uni-G), OSET fusion (human annotations, cross-fitted), ecg-kit wavedet; † cross-fitted, on its own records. One point per record (the record's median value), n = 100 records; per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the scored bias and limits of agreement, each labelled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 1 of 500 points on the scatter plots, 1 on the Bland–Altman plots, counted per panel.*

![Agreement, LUDB, across leads, QT interval](figures/appendix_ludb_QT_3.png)

*NeuroKit2 DWT, NeuroKit2 CWT. One point per record (the record's median value), n = 100 records; per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the scored bias and limits of agreement, each labelled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 2 of 200 points on the scatter plots, 0 on the Bland–Altman plots, counted per panel.*

### LUDB, across leads (G against the X of the human annotations), QRS duration

![Agreement, LUDB, across leads, QRS duration](figures/appendix_ludb_QRSdur_1.png)

*OSET wavedet, OSET LSIM, OSET per-beat median, OSET average beat. One point per record (the record's median value), n = 100 records; per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the scored bias and limits of agreement, each labelled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 1 of 400 points on the scatter plots, 1 on the Bland–Altman plots, counted per panel.*

![Agreement, LUDB, across leads, QRS duration](figures/appendix_ludb_QRSdur_2.png)

*OSET fusion (12SL), OSET fusion (Uni-G), OSET fusion (human annotations, cross-fitted), ecg-kit wavedet; † cross-fitted, on its own records. One point per record (the record's median value), n = 100 records; per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the scored bias and limits of agreement, each labelled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 1 of 500 points on the scatter plots, 0 on the Bland–Altman plots, counted per panel.*

![Agreement, LUDB, across leads, QRS duration](figures/appendix_ludb_QRSdur_3.png)

*NeuroKit2 DWT, NeuroKit2 CWT. One point per record (the record's median value), n = 100 records; per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the scored bias and limits of agreement, each labelled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 2 of 200 points on the scatter plots, 0 on the Bland–Altman plots, counted per panel.*

### QTDB (G against q1c's one mark per beat), QT interval

OSET fusion (human annotations): not available: no human-annotation calibration for 2-lead records (the one distributed with OSET is 12-lead, 500 Hz).

![Agreement, QTDB, QT interval](figures/appendix_qtdb_QT_1.png)

*OSET wavedet, OSET LSIM, OSET per-beat median, OSET average beat. One point per record (the record's median value), n = 52 records; per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the scored bias and limits of agreement, each labelled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 0 of 208 points on the scatter plots, 0 on the Bland–Altman plots, counted per panel.*

![Agreement, QTDB, QT interval](figures/appendix_qtdb_QT_2.png)

*OSET fusion (12SL), OSET fusion (Uni-G), OSET fusion (human annotations), ecg-kit wavedet. One point per record (the record's median value), n = 52 records; per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the scored bias and limits of agreement, each labelled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 0 of 208 points on the scatter plots, 1 on the Bland–Altman plots, counted per panel.*

![Agreement, QTDB, QT interval](figures/appendix_qtdb_QT_3.png)

*NeuroKit2 DWT, NeuroKit2 CWT. One point per record (the record's median value), n = 52 records; per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the scored bias and limits of agreement, each labelled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 1 of 92 points on the scatter plots, 1 on the Bland–Altman plots, counted per panel.*

### QTDB (G against q1c's one mark per beat), QRS duration

OSET fusion (human annotations): not available: no human-annotation calibration for 2-lead records (the one distributed with OSET is 12-lead, 500 Hz).

![Agreement, QTDB, QRS duration](figures/appendix_qtdb_QRSdur_1.png)

*OSET wavedet, OSET LSIM, OSET per-beat median, OSET average beat. One point per record (the record's median value), n = 53 records; per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the scored bias and limits of agreement, each labelled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 0 of 212 points on the scatter plots, 0 on the Bland–Altman plots, counted per panel.*

![Agreement, QTDB, QRS duration](figures/appendix_qtdb_QRSdur_2.png)

*OSET fusion (12SL), OSET fusion (Uni-G), OSET fusion (human annotations), ecg-kit wavedet. One point per record (the record's median value), n = 53 records; per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the scored bias and limits of agreement, each labelled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 1 of 212 points on the scatter plots, 0 on the Bland–Altman plots, counted per panel.*

![Agreement, QTDB, QRS duration](figures/appendix_qtdb_QRSdur_3.png)

*NeuroKit2 DWT, NeuroKit2 CWT. One point per record (the record's median value), n = 53 records; per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the scored bias and limits of agreement, each labelled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 1 of 93 points on the scatter plots, 1 on the Bland–Altman plots, counted per panel.*

### PTB-XL validation (G against 12SL G (12SL's global intervals on its median beat)), QT interval

![Agreement, PTB-XL validation, QT interval](figures/appendix_ptbxl_QT_1.png)

*OSET wavedet, OSET LSIM, OSET per-beat median, OSET average beat. One point per record (the record's median value), n = 1415 records; per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the scored bias and limits of agreement, each labelled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 23 of 5659 points on the scatter plots, 17 on the Bland–Altman plots, counted per panel.*

![Agreement, PTB-XL validation, QT interval](figures/appendix_ptbxl_QT_2.png)

*OSET fusion (12SL), OSET fusion (12SL, refit), OSET fusion (Uni-G), OSET fusion (human annotations). One point per record (the record's median value), n = 1415 records; per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the scored bias and limits of agreement, each labelled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 35 of 5660 points on the scatter plots, 38 on the Bland–Altman plots, counted per panel.*

![Agreement, PTB-XL validation, QT interval](figures/appendix_ptbxl_QT_3.png)

*ecg-kit wavedet, ECGDeli, NeuroKit2 DWT, NeuroKit2 CWT. One point per record (the record's median value), n = 1417 records; per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the scored bias and limits of agreement, each labelled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 53 of 5676 points on the scatter plots, 22 on the Bland–Altman plots, counted per panel.*

### PTB-XL validation (G against 12SL G (12SL's global intervals on its median beat)), QRS duration

![Agreement, PTB-XL validation, QRS duration](figures/appendix_ptbxl_QRSdur_1.png)

*OSET wavedet, OSET LSIM, OSET per-beat median, OSET average beat. One point per record (the record's median value), n = 1420 records; per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the scored bias and limits of agreement, each labelled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 30 of 5680 points on the scatter plots, 64 on the Bland–Altman plots, counted per panel. Panel notes that found no free place inside their panel: e: 16 outside.*

![Agreement, PTB-XL validation, QRS duration](figures/appendix_ptbxl_QRSdur_2.png)

*OSET fusion (12SL), OSET fusion (12SL, refit), OSET fusion (Uni-G), OSET fusion (human annotations). One point per record (the record's median value), n = 1420 records; per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the scored bias and limits of agreement, each labelled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 24 of 5680 points on the scatter plots, 31 on the Bland–Altman plots, counted per panel.*

![Agreement, PTB-XL validation, QRS duration](figures/appendix_ptbxl_QRSdur_3.png)

*ecg-kit wavedet, ECGDeli, NeuroKit2 DWT, NeuroKit2 CWT. One point per record (the record's median value), n = 1419 records; per method the scatter against the reference (top) and the Bland–Altman plot (bottom), on shared axes; the lines give the scored bias and limits of agreement, each labelled with its value. Outside the axes and not drawn (the range covers the 0.5–99.5 percentiles): 19 of 5678 points on the scatter plots, 15 on the Bland–Altman plots, counted per panel.*
