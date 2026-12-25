# 12-lead measurements: PTB-XL against GE 12SL: appendix

Every entry and method: the errors in the entry's unit (µV, ms, deg, bpm or count), MAE / SD(12SL) and the paired difference with the reference row (Δ = row − reference row on the keys both give). Back to the [report](report.md).

## Exact entries (the family scores)

| Entry | Unit | Method | Values / records | Coverage % | Bias [95 % CI] | Robust bias [95 % CI] | SD [95 % CI] | MAE | Median absolute error | MAE/SD(12SL) [95 % CI] | r | ΔMAE/SD vs default [95 % CI] | p Holm | q BH |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| PR_Int_Global | ms | ecg_features_12lead, default delineation (OSET) | 1276 / 1276 | 98.3 | +0.3 [-0.4, +1.0] | +0.0 [+0.0, +0.0] | 13.6 [10.6, 16.6] | 7.2 | 4.0 | 0.26 [0.24, 0.29] | 0.878 | – | – | – |
| PR_Int_Global | ms | ecg_features_12lead, per-beat median delineation (OSET) | 1276 / 1276 | 98.3 | +1.7 [+1.0, +2.5] | +2.0 [+0.0, +2.0] | 13.9 [10.9, 16.8] | 7.5 | 6.0 | 0.27 [0.25, 0.30] | 0.873 | +0.01 [+0.00, +0.02] | 0.0097 | 0.0006 |
| PR_Int_Global | ms | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1298 / 1298 | 100.0 | +3.5 [+2.7, +4.3] | +4.0 [+2.0, +4.0] | 14.6 [12.7, 16.8] | 9.9 | 7.5 | 0.35 [0.33, 0.38] | 0.856 | +0.08 [+0.05, +0.10] | 0.0097 | 0.0006 |
| P_Dur_Global | ms | ecg_features_12lead, default delineation (OSET) | 1270 / 1270 | 98.3 | -0.7 [-1.6, +0.3] | -2.0 [-2.0, +0.0] | 16.7 [14.7, 18.8] | 10.5 | 7.0 | 0.71 [0.66, 0.76] | 0.366 | – | – | – |
| P_Dur_Global | ms | ecg_features_12lead, per-beat median delineation (OSET) | 1270 / 1270 | 98.3 | -2.5 [-3.4, -1.5] | -4.0 [-4.0, -2.0] | 17.0 [14.9, 19.1] | 11.1 | 8.0 | 0.75 [0.70, 0.80] | 0.341 | +0.04 [+0.03, +0.05] | 0.0097 | 0.0006 |
| P_Dur_Global | ms | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1278 / 1278 | 98.9 | +29.2 [+28.3, +30.1] | +28.0 [+28.0, +30.0] | 16.6 [15.0, 18.3] | 30.1 | 28.0 | 1.99 [1.89, 2.10] | 0.278 | +1.31 [+1.21, +1.41] | 0.0097 | 0.0006 |
| QRS_Dur_Global | ms | ecg_features_12lead, default delineation (OSET) | 1420 / 1420 | 100.0 | +0.0 [-0.3, +0.5] | +0.0 [+0.0, +0.0] | 7.8 [6.9, 8.7] | 5.0 | 4.0 | 0.26 [0.24, 0.28] | 0.921 | – | – | – |
| QRS_Dur_Global | ms | ecg_features_12lead, per-beat median delineation (OSET) | 1420 / 1420 | 100.0 | +1.0 [+0.6, +1.5] | +0.0 [+0.0, +2.0] | 8.9 [7.6, 10.5] | 5.3 | 4.0 | 0.28 [0.26, 0.31] | 0.903 | +0.02 [+0.01, +0.03] | 0.0097 | 0.0006 |
| QRS_Dur_Global | ms | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1420 / 1420 | 100.0 | +28.0 [+27.2, +28.8] | +28.0 [+28.0, +30.0] | 15.6 [14.8, 16.4] | 29.3 | 28.0 | 1.53 [1.42, 1.67] | 0.606 | +1.27 [+1.17, +1.39] | 0.0097 | 0.0006 |
| QT_Int_Global | ms | ecg_features_12lead, default delineation (OSET) | 1415 / 1415 | 99.6 | +1.7 [+0.7, +2.6] | +0.0 [+0.0, +0.0] | 17.8 [14.4, 21.6] | 9.4 | 6.0 | 0.23 [0.21, 0.25] | 0.903 | – | – | – |
| QT_Int_Global | ms | ecg_features_12lead, per-beat median delineation (OSET) | 1415 / 1415 | 99.6 | +2.6 [+1.6, +3.7] | +0.0 [+0.0, +2.0] | 19.2 [16.0, 22.8] | 10.6 | 6.0 | 0.26 [0.24, 0.28] | 0.888 | +0.03 [+0.02, +0.04] | 0.0097 | 0.0006 |
| QT_Int_Global | ms | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1420 / 1420 | 100.0 | +29.1 [+26.6, +31.6] | +8.0 [+6.0, +10.0] | 48.6 [45.7, 51.5] | 35.9 | 14.0 | 0.86 [0.80, 0.93] | 0.727 | +0.64 [+0.58, +0.70] | 0.0097 | 0.0006 |
| QT_IntBazett_Global | ms | ecg_features_12lead, default delineation (OSET) | 1415 / 1415 | 99.6 | +2.8 [+1.8, +3.8] | +0.8 [+0.2, +1.4] | 19.2 [16.5, 21.9] | 10.6 | 6.5 | 0.31 [0.29, 0.34] | 0.836 | – | – | – |
| QT_IntBazett_Global | ms | ecg_features_12lead, per-beat median delineation (OSET) | 1415 / 1415 | 99.6 | +3.9 [+2.8, +5.0] | +1.3 [+0.3, +2.1] | 20.8 [18.1, 23.5] | 12.0 | 7.3 | 0.35 [0.33, 0.38] | 0.820 | +0.04 [+0.03, +0.05] | 0.0097 | 0.0006 |
| QT_IntFridericia_Global | ms | ecg_features_12lead, default delineation (OSET) | 1415 / 1415 | 99.6 | +2.2 [+1.2, +3.2] | +0.3 [-0.1, +0.8] | 18.6 [15.7, 21.6] | 10.2 | 6.3 | 0.34 [0.32, 0.37] | 0.798 | – | – | – |
| QT_IntFridericia_Global | ms | ecg_features_12lead, per-beat median delineation (OSET) | 1415 / 1415 | 99.6 | +3.3 [+2.2, +4.3] | +0.7 [+0.2, +1.4] | 20.2 [17.4, 23.1] | 11.5 | 7.1 | 0.38 [0.36, 0.41] | 0.777 | +0.04 [+0.03, +0.06] | 0.0097 | 0.0006 |
| QT_IntFramingham_Global | ms | ecg_features_12lead, default delineation (OSET) | 1415 / 1415 | 99.6 | +1.2 [+0.3, +2.0] | -0.3 [-0.6, +0.5] | 16.4 [13.7, 19.2] | 9.1 | 5.8 | 0.33 [0.30, 0.35] | 0.823 | – | – | – |
| QT_IntFramingham_Global | ms | ecg_features_12lead, per-beat median delineation (OSET) | 1415 / 1415 | 99.6 | +2.1 [+1.2, +3.1] | +0.3 [-0.4, +1.3] | 17.8 [15.3, 20.5] | 10.3 | 6.8 | 0.37 [0.34, 0.40] | 0.803 | +0.04 [+0.03, +0.06] | 0.0097 | 0.0006 |
| P_DurFull (per lead) | ms | ecg_features_12lead, default delineation (OSET) | 14806 / 1269 | 98.5 | -12.7 [-13.4, -12.0] | -10.0 [-10.0, -9.0] | 19.3 [18.7, 20.0] | 17.6 | 14.0 | 0.96 [0.92, 0.99] | 0.316 | – | – | – |
| P_DurFull (per lead) | ms | ecg_features_12lead, per-beat median delineation (OSET) | 14806 / 1269 | 98.5 | -12.7 [-13.4, -12.0] | -10.0 [-10.0, -9.0] | 19.3 [18.7, 20.0] | 17.6 | 14.0 | 0.96 [0.92, 0.99] | 0.316 | +0.00 [+0.00, +0.00] | 1.0000 | 1.0000 |
| P_DurFull (per lead) | ms | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 15027 / 1290 | 100.0 | +31.0 [+30.2, +31.8] | +28.0 [+27.0, +28.0] | 24.0 [23.4, 24.6] | 32.3 | 28.0 | 1.73 [1.67, 1.79] | 0.109 | +0.78 [+0.72, +0.85] | 0.0097 | 0.0006 |
| Q_Dur (per lead) | ms | ecg_features_12lead, default delineation (OSET) | 17040 / 1420 | 100.0 | +0.7 [+0.3, +1.1] | +0.0 [+0.0, +0.0] | 16.4 [14.7, 18.3] | 4.7 | 0.0 | 0.20 [0.18, 0.22] | 0.779 | – | – | – |
| Q_Dur (per lead) | ms | ecg_features_12lead, per-beat median delineation (OSET) | 17040 / 1420 | 100.0 | +0.7 [+0.3, +1.1] | +0.0 [+0.0, +0.0] | 16.4 [14.7, 18.3] | 4.7 | 0.0 | 0.20 [0.18, 0.22] | 0.779 | +0.00 [+0.00, +0.00] | 1.0000 | 1.0000 |
| R_Dur (per lead) | ms | ecg_features_12lead, default delineation (OSET) | 17040 / 1420 | 100.0 | -1.1 [-1.3, -0.9] | +0.1 [+0.0, +0.2] | 10.8 [10.0, 11.6] | 6.2 | 3.7 | 0.25 [0.24, 0.26] | 0.902 | – | – | – |
| R_Dur (per lead) | ms | ecg_features_12lead, per-beat median delineation (OSET) | 17040 / 1420 | 100.0 | -1.1 [-1.3, -0.9] | +0.1 [+0.0, +0.2] | 10.8 [10.0, 11.6] | 6.2 | 3.7 | 0.25 [0.24, 0.26] | 0.902 | +0.00 [+0.00, +0.00] | 1.0000 | 1.0000 |
| S_Dur (per lead) | ms | ecg_features_12lead, default delineation (OSET) | 17040 / 1420 | 100.0 | -0.6 [-1.1, -0.3] | -0.0 [-0.1, +0.0] | 15.3 [13.7, 16.9] | 6.1 | 2.2 | 0.22 [0.21, 0.23] | 0.851 | – | – | – |
| S_Dur (per lead) | ms | ecg_features_12lead, per-beat median delineation (OSET) | 17040 / 1420 | 100.0 | -0.6 [-1.1, -0.3] | -0.0 [-0.1, +0.0] | 15.3 [13.7, 16.9] | 6.1 | 2.2 | 0.22 [0.21, 0.23] | 0.851 | +0.00 [+0.00, +0.00] | 1.0000 | 1.0000 |
| Rp_Dur (per lead) | ms | ecg_features_12lead, default delineation (OSET) | 17040 / 1420 | 100.0 | +0.0 [-0.1, +0.2] | +0.0 [+0.0, +0.0] | 7.1 [6.1, 8.1] | 1.1 | 0.0 | 0.11 [0.10, 0.12] | 0.756 | – | – | – |
| Rp_Dur (per lead) | ms | ecg_features_12lead, per-beat median delineation (OSET) | 17040 / 1420 | 100.0 | +0.0 [-0.1, +0.2] | +0.0 [+0.0, +0.0] | 7.1 [6.1, 8.1] | 1.1 | 0.0 | 0.11 [0.10, 0.12] | 0.756 | +0.00 [+0.00, +0.00] | 1.0000 | 1.0000 |
| P+_Amp (per lead) | µV | ecg_features_12lead, default delineation (OSET) | 17040 / 1420 | 100.0 | -5.6 [-6.1, -5.1] | -4.6 [-5.0, -3.9] | 18.2 [17.2, 19.2] | 12.2 | 8.1 | 0.29 [0.28, 0.30] | 0.902 | – | – | – |
| P+_Amp (per lead) | µV | ecg_features_12lead, per-beat median delineation (OSET) | 17040 / 1420 | 100.0 | -5.6 [-6.1, -5.1] | -4.6 [-5.0, -3.9] | 18.2 [17.2, 19.2] | 12.2 | 8.1 | 0.29 [0.28, 0.30] | 0.902 | +0.00 [+0.00, +0.00] | 1.0000 | 1.0000 |
| P_Amp (per lead) | µV | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 17040 / 1420 | 100.0 | -33.5 [-35.5, -31.7] | -37.5 [-39.5, -35.5] | 101.9 [66.1, 148.0] | 55.7 | 43.0 | 0.94 [0.91, 0.97] | 0.314 | – | – | – |
| Q_Amp (per lead) | µV | ecg_features_12lead, default delineation (OSET) | 17040 / 1420 | 100.0 | -0.6 [-4.0, +3.1] | +0.0 [+0.0, +0.0] | 169.3 [145.8, 194.5] | 28.4 | 0.0 | 0.11 [0.09, 0.12] | 0.809 | – | – | – |
| Q_Amp (per lead) | µV | ecg_features_12lead, per-beat median delineation (OSET) | 17040 / 1420 | 100.0 | -0.6 [-4.0, +3.1] | +0.0 [+0.0, +0.0] | 169.3 [145.8, 194.5] | 28.4 | 0.0 | 0.11 [0.09, 0.12] | 0.809 | +0.00 [+0.00, +0.00] | 1.0000 | 1.0000 |
| Q_Amp (per lead) | µV | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 17040 / 1420 | 100.0 | -35.0 [-41.0, -29.1] | +21.2 [+20.0, +25.0] | 290.0 [266.0, 317.8] | 111.1 | 40.0 | 0.41 [0.39, 0.43] | 0.025 | +0.31 [+0.29, +0.33] | 0.0097 | 0.0006 |
| R_Amp (per lead) | µV | ecg_features_12lead, default delineation (OSET) | 17040 / 1420 | 100.0 | +2.4 [-2.1, +5.6] | +7.0 [+6.5, +7.4] | 107.6 [60.5, 154.7] | 24.0 | 12.1 | 0.04 [0.04, 0.05] | 0.984 | – | – | – |
| R_Amp (per lead) | µV | ecg_features_12lead, per-beat median delineation (OSET) | 17040 / 1420 | 100.0 | +2.4 [-2.1, +5.6] | +7.0 [+6.5, +7.4] | 107.6 [60.5, 154.7] | 24.0 | 12.1 | 0.04 [0.04, 0.05] | 0.984 | +0.00 [+0.00, +0.00] | 1.0000 | 1.0000 |
| R_Amp (per lead) | µV | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 17040 / 1420 | 100.0 | -157.1 [-162.8, -152.0] | -86.0 [-88.5, -84.0] | 253.7 [238.8, 273.6] | 168.8 | 87.0 | 0.28 [0.27, 0.29] | 0.911 | +0.24 [+0.23, +0.25] | 0.0097 | 0.0006 |
| S_Amp (per lead) | µV | ecg_features_12lead, default delineation (OSET) | 17040 / 1420 | 100.0 | +6.6 [+1.8, +10.7] | +0.2 [+0.0, +0.5] | 182.8 [154.1, 212.7] | 36.1 | 6.8 | 0.06 [0.06, 0.07] | 0.947 | – | – | – |
| S_Amp (per lead) | µV | ecg_features_12lead, per-beat median delineation (OSET) | 17040 / 1420 | 100.0 | +6.6 [+1.8, +10.7] | +0.2 [+0.0, +0.5] | 182.8 [154.1, 212.7] | 36.1 | 6.8 | 0.06 [0.06, 0.07] | 0.947 | +0.00 [+0.00, +0.00] | 1.0000 | 1.0000 |
| S_Amp (per lead) | µV | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 17040 / 1420 | 100.0 | -293.1 [-303.7, -282.7] | +0.0 [+0.0, +0.0] | 581.0 [562.4, 600.6] | 353.0 | 80.0 | 0.62 [0.61, 0.64] | 0.123 | +0.56 [+0.54, +0.58] | 0.0097 | 0.0006 |
| Rp_Amp (per lead) | µV | ecg_features_12lead, default delineation (OSET) | 17040 / 1420 | 100.0 | -0.1 [-2.6, +1.6] | +0.0 [+0.0, +0.0] | 73.8 [43.6, 108.0] | 6.4 | 0.0 | 0.07 [0.06, 0.08] | 0.603 | – | – | – |
| Rp_Amp (per lead) | µV | ecg_features_12lead, per-beat median delineation (OSET) | 17040 / 1420 | 100.0 | -0.1 [-2.6, +1.6] | +0.0 [+0.0, +0.0] | 73.8 [43.6, 108.0] | 6.4 | 0.0 | 0.07 [0.06, 0.08] | 0.603 | +0.00 [+0.00, +0.00] | 1.0000 | 1.0000 |
| Sp_Amp (per lead) | µV | ecg_features_12lead, default delineation (OSET) | 17040 / 1420 | 100.0 | -0.5 [-1.4, +0.2] | +0.0 [+0.0, +0.0] | 33.6 [22.5, 44.6] | 1.9 | 0.0 | 0.05 [0.04, 0.06] | 0.521 | – | – | – |
| Sp_Amp (per lead) | µV | ecg_features_12lead, per-beat median delineation (OSET) | 17040 / 1420 | 100.0 | -0.5 [-1.4, +0.2] | +0.0 [+0.0, +0.0] | 33.6 [22.5, 44.6] | 1.9 | 0.0 | 0.05 [0.04, 0.06] | 0.521 | +0.00 [+0.00, +0.00] | 1.0000 | 1.0000 |
| QRS_AmpPP (per lead) | µV | ecg_features_12lead, default delineation (OSET) | 17040 / 1420 | 100.0 | +8.1 [+0.9, +13.2] | +13.3 [+12.7, +13.8] | 140.1 [48.5, 216.1] | 28.7 | 16.3 | 0.04 [0.03, 0.05] | 0.981 | – | – | – |
| QRS_AmpPP (per lead) | µV | ecg_features_12lead, per-beat median delineation (OSET) | 17040 / 1420 | 100.0 | +8.1 [+0.9, +13.2] | +13.3 [+12.7, +13.8] | 140.1 [48.5, 216.1] | 28.7 | 16.3 | 0.04 [0.03, 0.05] | 0.981 | +0.00 [+0.00, +0.00] | 1.0000 | 1.0000 |
| T_Amp (per lead) | µV | ecg_features_12lead, default delineation (OSET) | 15367 / 1419 | 90.2 | +3.6 [+2.6, +4.5] | +3.3 [+2.9, +3.6] | 47.8 [40.8, 55.0] | 19.9 | 10.2 | 0.07 [0.07, 0.08] | 0.985 | – | – | – |
| T_Amp (per lead) | µV | ecg_features_12lead, per-beat median delineation (OSET) | 15367 / 1419 | 90.2 | +3.6 [+2.6, +4.5] | +3.3 [+2.9, +3.6] | 47.8 [40.8, 55.0] | 19.9 | 10.2 | 0.07 [0.07, 0.08] | 0.985 | +0.00 [+0.00, +0.00] | 1.0000 | 1.0000 |
| T_Amp (per lead) | µV | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 17040 / 1420 | 100.0 | -52.5 [-56.1, -49.1] | -49.8 [-52.0, -48.0] | 145.1 [118.7, 182.3] | 85.0 | 60.0 | 0.33 [0.31, 0.34] | 0.833 | +0.25 [+0.23, +0.26] | 0.0097 | 0.0006 |
| ST_Amp (per lead) | µV | ecg_features_12lead, default delineation (OSET) | 17040 / 1420 | 100.0 | -3.7 [-4.5, -2.9] | -2.3 [-2.8, -1.9] | 40.6 [32.4, 48.8] | 18.1 | 11.5 | 0.30 [0.28, 0.32] | 0.820 | – | – | – |
| ST_Amp (per lead) | µV | ecg_features_12lead, per-beat median delineation (OSET) | 17040 / 1420 | 100.0 | -3.7 [-4.5, -2.9] | -2.3 [-2.8, -1.9] | 40.6 [32.4, 48.8] | 18.1 | 11.5 | 0.30 [0.28, 0.32] | 0.820 | +0.00 [+0.00, +0.00] | 1.0000 | 1.0000 |
| R_AxisFrontal_Global | deg | ecg_features_12lead, default delineation (OSET) | 1420 / 1420 | 100.0 | -1.1 [-1.6, -0.6] | -0.8 [-1.0, -0.5] | 9.1 [7.0, 11.3] | 4.8 | 3.2 | 0.11 [0.10, 0.12] | 0.981 | – | – | – |
| R_AxisFrontal_Global | deg | ecg_features_12lead, per-beat median delineation (OSET) | 1420 / 1420 | 100.0 | -1.1 [-1.6, -0.6] | -0.8 [-1.0, -0.5] | 9.1 [7.0, 11.3] | 4.8 | 3.2 | 0.11 [0.10, 0.12] | 0.981 | +0.00 [+0.00, +0.00] | 1.0000 | 1.0000 |
| P_AxisFront_Global | deg | ecg_features_12lead, default delineation (OSET) | 1270 / 1270 | 97.8 | -8.9 [-10.2, -7.7] | -5.8 [-6.8, -4.7] | 23.0 [20.5, 25.7] | 15.0 | 9.3 | 0.69 [0.64, 0.74] | 0.671 | – | – | – |
| P_AxisFront_Global | deg | ecg_features_12lead, per-beat median delineation (OSET) | 1270 / 1270 | 97.8 | -8.9 [-10.2, -7.7] | -5.8 [-6.8, -4.7] | 23.0 [20.5, 25.7] | 15.0 | 9.3 | 0.69 [0.64, 0.74] | 0.671 | +0.00 [+0.00, +0.00] | 1.0000 | 1.0000 |
| HR_Ventr_Global | bpm | ecg_features_12lead, default delineation (OSET) | 1420 / 1420 | 100.0 | -0.0 [-0.1, +0.0] | +0.0 [-0.0, +0.0] | 1.0 [0.3, 1.6] | 0.3 | 0.2 | 0.02 [0.01, 0.02] | 0.998 | – | – | – |
| HR_Ventr_Global | bpm | ecg_features_12lead, per-beat median delineation (OSET) | 1420 / 1420 | 100.0 | -0.0 [-0.1, +0.0] | +0.0 [-0.0, +0.0] | 1.0 [0.3, 1.6] | 0.3 | 0.2 | 0.02 [0.01, 0.02] | 0.998 | +0.00 [+0.00, +0.00] | 1.0000 | 1.0000 |
| HR_Atrial_Global | bpm | ecg_features_12lead, default delineation (OSET) | 1320 / 1320 | 99.3 | +1.0 [-0.1, +2.2] | -0.0 [-0.0, +0.0] | 21.3 [15.3, 26.7] | 3.2 | 0.3 | 0.12 [0.08, 0.17] | 0.707 | – | – | – |
| HR_Atrial_Global | bpm | ecg_features_12lead, per-beat median delineation (OSET) | 1321 / 1321 | 99.4 | +0.8 [-0.3, +2.0] | -0.0 [-0.0, +0.0] | 21.6 [15.7, 27.3] | 3.3 | 0.3 | 0.12 [0.09, 0.17] | 0.702 | +0.00 [-0.01, +0.01] | 1.0000 | 1.0000 |
| RR_Mean_Global | ms | ecg_features_12lead, default delineation (OSET) | 1420 / 1420 | 100.0 | +1.3 [+0.9, +2.0] | +0.9 [+0.9, +1.0] | 11.6 [1.6, 19.7] | 1.6 | 1.0 | 0.01 [0.01, 0.01] | 0.998 | – | – | – |
| RR_Mean_Global | ms | ecg_features_12lead, per-beat median delineation (OSET) | 1420 / 1420 | 100.0 | +1.3 [+0.9, +2.0] | +0.9 [+0.9, +1.0] | 11.6 [1.6, 19.7] | 1.6 | 1.0 | 0.01 [0.01, 0.01] | 0.998 | +0.00 [+0.00, +0.00] | 1.0000 | 1.0000 |
| RR_Mean_Global | ms | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1420 / 1420 | 100.0 | +0.6 [-0.5, +1.8] | +1.0 [+0.0, +2.0] | 22.4 [16.8, 28.4] | 9.1 | 4.0 | 0.05 [0.04, 0.06] | 0.993 | +0.04 [+0.04, +0.05] | 0.0097 | 0.0006 |
| QRS_Count_Global | count | ecg_features_12lead, default delineation (OSET) | 1420 / 1420 | 100.0 | +0.0 [+0.0, +0.0] | +0.0 [+0.0, +0.0] | 0.3 [0.2, 0.4] | 0.1 | 0.0 | 0.02 [0.02, 0.03] | 0.995 | – | – | – |
| QRS_Count_Global | count | ecg_features_12lead, per-beat median delineation (OSET) | 1420 / 1420 | 100.0 | +0.0 [+0.0, +0.0] | +0.0 [+0.0, +0.0] | 0.3 [0.2, 0.4] | 0.1 | 0.0 | 0.02 [0.02, 0.03] | 0.995 | +0.00 [+0.00, +0.00] | 1.0000 | 1.0000 |

## Approximate entries (not in the family scores)

| Entry | Unit | Method | Values / records | Coverage % | Bias [95 % CI] | Robust bias [95 % CI] | SD [95 % CI] | MAE | Median absolute error | MAE/SD(12SL) [95 % CI] | r | ΔMAE/SD vs default [95 % CI] | p Holm | q BH |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ST_Amp116 (per lead) | µV | ecg_features_12lead, default delineation (OSET) | 17040 / 1420 | 100.0 | -3.9 [-4.7, -3.2] | -2.0 [-2.4, -1.6] | 36.9 [28.5, 45.2] | 15.5 | 9.8 | 0.19 [0.18, 0.21] | 0.897 | – | – | – |
| ST_Amp116 (per lead) | µV | ecg_features_12lead, per-beat median delineation (OSET) | 17040 / 1420 | 100.0 | -3.9 [-4.7, -3.2] | -2.0 [-2.4, -1.6] | 36.9 [28.5, 45.2] | 15.5 | 9.8 | 0.19 [0.18, 0.21] | 0.897 | +0.00 [+0.00, +0.00] | 1.0000 | 1.0000 |
| ST_Amp18 (per lead) | µV | ecg_features_12lead, default delineation (OSET) | 17040 / 1420 | 100.0 | -16.0 [-17.4, -14.6] | -8.8 [-10.2, -7.9] | 55.3 [49.5, 61.4] | 30.2 | 16.8 | 0.25 [0.23, 0.26] | 0.895 | – | – | – |
| ST_Amp18 (per lead) | µV | ecg_features_12lead, per-beat median delineation (OSET) | 17040 / 1420 | 100.0 | -16.0 [-17.4, -14.6] | -8.8 [-10.2, -7.9] | 55.3 [49.5, 61.4] | 30.2 | 16.8 | 0.25 [0.23, 0.26] | 0.895 | +0.00 [+0.00, +0.00] | 1.0000 | 1.0000 |

## Entry definitions

Transforms: id (the entry's unit as given), uv (µV as given), mv (signed mV × 1000), mv_size (max(0, value) × 1000), mv_depth (max(0, −value) × 1000). 12SL measurements that OSET's ecg_features_12lead does not give, besides those marked '–' below: the P, P', QRS and T areas, P' and T' amplitudes and durations, S' duration, the per-lead P onset amplitude, the STM and STE levels (QRS offset + RR/16 and + RR/8), the T axis and the vectorcardiographic loops' 12SL entries.

| Entry (12SL id) | Family | Unit | OSET | ECGDeli | Transforms | Exact | Note |
|---|---|---|---|---|---|---|---|
| `PR_Int_Global` | Global intervals (ms) | ms | `PR_interval_ms` | global points: PR (`common/external/ecgdeli.py`) | 12SL id, ECGDeli id | yes | P onset to QRS onset |
| `P_Dur_Global` | Global intervals (ms) | ms | `P_dur_ms` | global points: Pdur (`common/external/ecgdeli.py`) | 12SL id, ECGDeli id | yes |  |
| `QRS_Dur_Global` | Global intervals (ms) | ms | `QRS_dur_ms` | global points: QRSdur (`common/external/ecgdeli.py`) | 12SL id, ECGDeli id | yes |  |
| `QT_Int_Global` | Global intervals (ms) | ms | `QT_interval_ms` | global points: QT (`common/external/ecgdeli.py`) | 12SL id, ECGDeli id | yes |  |
| `QT_IntBazett_Global` | Global intervals (ms) | ms | `QTc_bazett_ms` | – | 12SL id, ECGDeli – | yes |  |
| `QT_IntFridericia_Global` | Global intervals (ms) | ms | `QTc_fridericia_ms` | – | 12SL id, ECGDeli – | yes |  |
| `QT_IntFramingham_Global` | Global intervals (ms) | ms | `QTc_framingham_ms` | – | 12SL id, ECGDeli – | yes | ECGDeli: none (PTB-XL+'s column corrects the maximum over the leads, QTi_max) |
| `P_DurFull_<lead>` | Wave durations per lead (ms) | ms | `P_lead_dur_ms[<lead>]` | P_DurFull | 12SL id, ECGDeli id | yes | P and P' together (12SL P_Dur + Pp_Dur) |
| `Q_Dur_<lead>` | Wave durations per lead (ms) | ms | `Q_dur_ms + QS_dur_ms[<lead>]` | – | 12SL id, ECGDeli – | yes | OSET: Q or QS |
| `R_Dur_<lead>` | Wave durations per lead (ms) | ms | `R_dur_ms[<lead>]` | – | 12SL id, ECGDeli – | yes |  |
| `S_Dur_<lead>` | Wave durations per lead (ms) | ms | `S_dur_ms[<lead>]` | – | 12SL id, ECGDeli – | yes |  |
| `Rp_Dur_<lead>` | Wave durations per lead (ms) | ms | `Rp_dur_ms[<lead>]` | – | 12SL id, ECGDeli – | yes |  |
| `P+_Amp_<lead>` | Wave amplitudes per lead (µV) | µV | `P_amp_uV[<lead>]` | – | 12SL mv_size, ECGDeli – | yes | the positive P component (12SL P_Amp if positive, else Pp_Amp); OSET the largest upright component |
| `P_Amp_<lead>` | Wave amplitudes per lead (µV) | µV | `– (not given)` | P_Amp | 12SL mv, ECGDeli mv | yes | signed first P component; OSET gives no signed P amplitude |
| `Q_Amp_<lead>` | Wave amplitudes per lead (µV) | µV | `Q_amp_uV + QS_amp_uV[<lead>]` | Q_Amp | 12SL mv_depth, ECGDeli mv_depth | yes | depth; OSET: Q or QS |
| `R_Amp_<lead>` | Wave amplitudes per lead (µV) | µV | `R_amp_uV[<lead>]` | R_Amp | 12SL mv_size, ECGDeli mv_size | yes |  |
| `S_Amp_<lead>` | Wave amplitudes per lead (µV) | µV | `S_amp_uV[<lead>]` | S_Amp | 12SL mv_depth, ECGDeli mv_depth | yes | depth |
| `Rp_Amp_<lead>` | Wave amplitudes per lead (µV) | µV | `Rp_amp_uV[<lead>]` | – | 12SL mv_size, ECGDeli – | yes |  |
| `Sp_Amp_<lead>` | Wave amplitudes per lead (µV) | µV | `Sp_amp_uV[<lead>]` | – | 12SL mv_depth, ECGDeli – | yes | depth |
| `QRS_AmpPP_<lead>` | Wave amplitudes per lead (µV) | µV | `QRS_pp_uV[<lead>]` | – | 12SL mv, ECGDeli – | yes | R minus S (peak to peak) |
| `T_Amp_<lead>` | Wave amplitudes per lead (µV) | µV | `T_amp_uV[<lead>]` | T_Amp | 12SL mv, ECGDeli mv | yes | signed |
| `ST_Amp_<lead>` | ST levels per lead (µV) | µV | `STJ_uV[<lead>]` | – | 12SL mv, ECGDeli – | yes | at the J point (12SL STJ) |
| `ST_Amp116_<lead>` | ST levels per lead (µV) | µV | `ST_J40_uV[<lead>]` | – | 12SL uv, ECGDeli – | approximate | 12SL STM at the QRS offset + RR/16 (62.5 ms at 60 bpm); OSET at J + 40 ms: approximate |
| `ST_Amp18_<lead>` | ST levels per lead (µV) | µV | `ST80_uV[<lead>]` | – | 12SL uv, ECGDeli – | approximate | 12SL STE at the QRS offset + RR/8 (125 ms at 60 bpm); OSET at J + 80 ms: approximate |
| `R_AxisFrontal_Global` | Frontal axes (deg) | deg | `QRS_axis_deg` | – | 12SL id, ECGDeli – | yes | 12SL RAxis, the QRS axis |
| `P_AxisFront_Global` | Frontal axes (deg) | deg | `P_axis_deg` | – | 12SL id, ECGDeli – | yes |  |
| `T_AxisFront_Global` | Frontal axes (deg) | deg | `– (not given)` | – | 12SL id, ECGDeli – | yes | OSET gives no T axis |
| `HR_Ventr_Global` | Rates and RR (bpm, ms, count) | bpm | `ventricular_rate_bpm` | – | 12SL id, ECGDeli – | yes |  |
| `HR_Atrial_Global` | Rates and RR (bpm, ms, count) | bpm | `atrial_rate_bpm` | – | 12SL id, ECGDeli – | yes |  |
| `RR_Mean_Global` | Rates and RR (bpm, ms, count) | ms | `RR_mean_ms` | RR_Mean_Global | 12SL id, ECGDeli id | yes | ECGDeli: the maximum over the leads |
| `QRS_Count_Global` | Rates and RR (bpm, ms, count) | count | `R_peaks_count` | – | 12SL id, ECGDeli – | yes | QRS complexes in the 10 s record |
| P_Found_Global | P wave presence | flag | `P_waves` | – | – | yes | 12SL: P waves found (1/0); OSET: P_waves not 'none' (a label; None, undecided, is a miss) |

## ECGDeli definitions check (never bold, not a choice)

How ECGDeli's global intervals are read changes their agreement with 12SL. The scored definition (its own global points, the median over the beats; `benchmarks/common/external/ecgdeli.py`) was chosen on 300 records of the PTB-XL v2 training pool, never on a scored record (the same definition as ecg-fiducial-points/ptbxl_12sl). The table shows it beside the other definitions and PTB-XL+ columns on the scored records, for transparency only: the median difference ECGDeli − 12SL, its robust SD (1.4826 × MAD) and r, in ms, on the records both give. PTB-XL+'s "Global" columns (ptbxl_plus_global) are the maxima over the leads, and its PR columns need not end at the QRS onset (its PQ columns are the P onset to QRS onset interval of 12SL's PR).

| 12SL | ECGDeli definition or column | Definition | Records | Median d (ms) | Robust SD (ms) | r |
|---|---|---|---|---|---|---|
| PR_Int_Global | global_file (scored) | ECGDeli's own global (multilead) points of each beat (per beat, the median over the leads); the median over the beats (the definition scored) | 1298 | +4.0 | 10.4 | 0.856 |
| PR_Int_Global | extremes | per beat, the earliest onset and the latest end over the 12 leads' own points; the median over the beats | 1298 | +38.0 | 29.7 | 0.425 |
| PR_Int_Global | ptbxl_plus_global | the PTB-XL+ 'Global' feature (the largest per-lead interval over the 12 leads: PRi_max, PWd_max, QRSd_max, QTi_max) | 1298 | +102.0 | 23.7 | 0.608 |
| PR_Int_Global | PQ_Int_Global | PTB-XL+ PQi_max | 1298 | +46.0 | 20.8 | 0.622 |
| PR_Int_Global | PR_Int_II | PTB-XL+ PRi of lead II | 1298 | +60.0 | 11.9 | 0.777 |
| PR_Int_Global | PQ_Int_II | PTB-XL+ PQi of lead II | 1298 | +0.0 | 13.3 | 0.765 |
| P_Dur_Global | global_file (scored) | ECGDeli's own global (multilead) points of each beat (per beat, the median over the leads); the median over the beats (the definition scored) | 1278 | +28.0 | 11.9 | 0.278 |
| P_Dur_Global | extremes | per beat, the earliest onset and the latest end over the 12 leads' own points; the median over the beats | 1292 | +98.0 | 31.1 | -0.052 |
| P_Dur_Global | ptbxl_plus_global | the PTB-XL+ 'Global' feature (the largest per-lead interval over the 12 leads: PRi_max, PWd_max, QRSd_max, QTi_max) | 1292 | +80.0 | 29.7 | 0.001 |
| QRS_Dur_Global | global_file (scored) | ECGDeli's own global (multilead) points of each beat (per beat, the median over the leads); the median over the beats (the definition scored) | 1420 | +28.0 | 11.9 | 0.606 |
| QRS_Dur_Global | extremes | per beat, the earliest onset and the latest end over the 12 leads' own points; the median over the beats | 1420 | +85.0 | 16.3 | 0.648 |
| QRS_Dur_Global | ptbxl_plus_global | the PTB-XL+ 'Global' feature (the largest per-lead interval over the 12 leads: PRi_max, PWd_max, QRSd_max, QTi_max) | 1420 | +66.0 | 13.3 | 0.676 |
| QRS_Dur_Global | QRS_Dur_II | PTB-XL+ QRSd of lead II | 1420 | +27.0 | 14.8 | 0.449 |
| QT_Int_Global | global_file (scored) | ECGDeli's own global (multilead) points of each beat (per beat, the median over the leads); the median over the beats (the definition scored) | 1420 | +8.0 | 26.7 | 0.727 |
| QT_Int_Global | extremes | per beat, the earliest onset and the latest end over the 12 leads' own points; the median over the beats | 1420 | +153.0 | 60.8 | 0.747 |
| QT_Int_Global | ptbxl_plus_global | the PTB-XL+ 'Global' feature (the largest per-lead interval over the 12 leads: PRi_max, PWd_max, QRSd_max, QTi_max) | 1420 | +108.0 | 62.3 | 0.731 |
| QT_Int_Global | QT_Int_II | PTB-XL+ QTi of lead II | 1420 | +16.0 | 35.6 | 0.668 |
