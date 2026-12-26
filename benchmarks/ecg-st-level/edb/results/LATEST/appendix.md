# ST level: European ST-T database against the cardiologists: appendix

The full statistics of every row (µV), per baseline, and the paired differences with the reference row (Δ = row − reference row on the peaks both give; Δ abs. robust bias compares magnitudes). Back to the [report](report.md).

## Baseline: the record's first 30 s (the database's reference interval)

| Method | Mean (µV) [95 % CI] | RMS (µV) [95 % CI] | MAE (µV) [95 % CI] | Median absolute error (µV) | Δ absolute robust bias (µV) [95 % CI] | Δrobust SD (µV) [95 % CI] | ΔSD (µV) [95 % CI] | ΔRMS (µV) [95 % CI] |
|---|---|---|---|---|---|---|---|---|
| Bayesian fusion, 12SL-trained: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) (identical to Per-beat median: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET)) | +13.2 [+5.1, +21.8] | 73.8 [60.2, 90.2] | 52.5 [46.3, 59.7] | 39.7 | – | – | – | – |
| Per-beat median: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | +13.2 [+5.1, +21.8] | 73.8 [60.2, 90.2] | 52.5 [46.3, 59.7] | 39.7 | – | – | – | – |
| Average beat: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | +13.3 [+4.6, +22.2] | 74.5 [60.8, 91.1] | 52.5 [46.5, 59.8] | 38.7 | +5.5 [0.0, +17.9] | +5.0 [-6.0, +15.2] | +0.7 [-3.1, +6.2] | +0.7 [-3.2, +6.5] |
| wavedet reimplementation: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | +17.8 [+8.8, +27.0] | 73.3 [62.5, 85.2] | 52.8 [46.5, 59.9] | 39.3 | +4.3 [-3.7, +15.6] | +2.1 [-10.7, +17.4] | -1.4 [-19.4, +14.2] | -0.4 [-17.6, +14.4] |
| LSIM: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | +14.0 [+5.1, +23.8] | 87.9 [60.5, 125.5] | 53.8 [45.8, 64.2] | 42.7 | +4.3 [-4.6, +15.6] | +4.0 [-8.5, +14.4] | +14.2 [-18.5, +53.7] | +14.2 [-18.1, +54.0] |
| Per-beat median: J + 80/60 ms, line on the ST segment, 10 ms before the QRS onset (OSET) | +13.3 [+4.6, +22.4] | 75.1 [62.2, 91.0] | 53.5 [47.3, 60.7] | 40.0 | -0.7 [-8.8, +7.5] | +0.4 [-9.6, +10.3] | +1.3 [-0.8, +3.7] | +1.3 [-0.7, +3.6] |
| Per-beat median: J + 80/60 ms, quadratic on the ST segment, 10 ms before the QRS onset (OSET) | +13.1 [+4.9, +21.6] | 74.4 [60.9, 91.2] | 53.0 [47.0, 60.2] | 41.3 | +3.0 [-5.0, +9.7] | +5.2 [-4.2, +12.4] | +0.7 [-0.2, +1.6] | +0.7 [-0.2, +1.5] |
| Per-beat median: J + 80/60 ms, one sample, line on the PR segment (OSET) | +13.8 [+5.7, +22.2] | 72.6 [60.2, 87.3] | 52.1 [45.9, 59.0] | 43.3 | -2.4 [-7.0, +6.2] | +0.5 [-7.8, +10.5] | -1.2 [-3.4, +0.7] | -1.1 [-3.3, +0.7] |
| Per-beat median: J + 80/60 ms, line on the ST segment, line on the PR segment (OSET) | +13.8 [+5.3, +22.7] | 73.9 [62.0, 88.2] | 53.3 [47.1, 60.2] | 39.7 | +3.7 [-5.8, +11.6] | +2.5 [-10.3, +12.9] | +0.1 [-3.2, +3.5] | +0.2 [-3.1, +3.5] |
| Per-beat median: J + 80/60 ms, quadratic on the ST segment, line on the PR segment (OSET) | +13.6 [+5.4, +21.9] | 73.2 [60.6, 88.3] | 52.6 [46.5, 59.6] | 42.9 | +3.2 [-5.6, +12.0] | +5.4 [-5.9, +12.3] | -0.6 [-2.6, +1.3] | -0.6 [-2.5, +1.4] |
| Per-beat median: ecg_features_12lead ST80_uV, J + 80 ms at every rate (OSET) | +14.5 [+6.6, +23.0] | 73.5 [60.9, 88.9] | 52.8 [46.8, 59.6] | 40.6 | -4.0 [-8.5, +4.0] | +0.3 [-8.7, +7.6] | -0.5 [-2.4, +1.7] | -0.3 [-2.3, +2.1] |
| Per-beat median: ecg_features_12lead ST_J40_uV, J + 40 ms (OSET) | +20.0 [+10.1, +30.8] | 80.6 [70.0, 92.5] | 60.5 [54.1, 67.5] | 51.6 | +9.4 [-1.6, +24.8] | +17.9 [+1.8, +36.2] | +5.5 [-2.0, +12.5] | +6.8 [-0.9, +14.0] |
| Per-beat median: ecg_features_12lead STJ_uV, J point (OSET) | +23.1 [+10.9, +36.4] | 96.7 [85.3, 109.1] | 74.4 [67.2, 82.4] | 61.4 | +13.9 [-5.5, +35.0] | +30.9 [+12.6, +48.8] | +21.4 [+10.8, +31.5] | +23.0 [+12.2, +33.7] |
| Per-beat median: ecg_features_12lead STJ_iso_uV, J point, PQ and TP level (OSET) | +19.8 [+8.5, +32.8] | 92.1 [80.7, 104.9] | 70.0 [62.9, 78.8] | 56.7 | +7.9 [-10.8, +27.6] | +26.0 [+9.4, +46.9] | +17.9 [-2.5, +34.7] | +19.1 [-0.2, +35.7] |

## Baseline: the record's first 10 s (the ecg-diagnosis test)

| Method | Mean (µV) [95 % CI] | RMS (µV) [95 % CI] | MAE (µV) [95 % CI] | Median absolute error (µV) | Δ absolute robust bias (µV) [95 % CI] | Δrobust SD (µV) [95 % CI] | ΔSD (µV) [95 % CI] | ΔRMS (µV) [95 % CI] |
|---|---|---|---|---|---|---|---|---|
| Bayesian fusion, 12SL-trained: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) (identical to Per-beat median: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET)) | +12.9 [+4.8, +21.5] | 74.5 [61.2, 90.5] | 53.2 [46.8, 60.4] | 41.9 | – | – | – | – |
| Per-beat median: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | +12.9 [+4.8, +21.5] | 74.5 [61.2, 90.5] | 53.2 [46.8, 60.4] | 41.9 | – | – | – | – |
| Average beat: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | +10.5 [+1.3, +20.0] | 77.1 [63.8, 93.1] | 54.7 [48.5, 62.1] | 41.5 | +7.3 [-7.1, +17.4] | +1.6 [-7.0, +16.8] | +3.0 [-0.8, +8.7] | +2.6 [-1.1, +8.3] |
| wavedet reimplementation: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | +17.5 [+8.5, +26.6] | 73.4 [63.1, 84.5] | 53.3 [46.8, 60.6] | 39.7 | +9.6 [-5.9, +16.2] | -4.5 [-14.9, +11.6] | -2.0 [-19.4, +12.9] | -1.0 [-17.6, +13.4] |
| LSIM: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | +14.4 [+5.4, +24.2] | 88.5 [61.8, 125.0] | 55.3 [47.0, 65.6] | 41.0 | +10.3 [-5.5, +18.7] | -6.2 [-16.0, +8.7] | +14.0 [-17.2, +52.3] | +14.0 [-16.8, +52.6] |
| Per-beat median: J + 80/60 ms, line on the ST segment, 10 ms before the QRS onset (OSET) | +13.3 [+5.0, +22.3] | 74.9 [62.2, 90.6] | 53.6 [47.5, 60.7] | 40.9 | +4.1 [-6.9, +14.8] | -4.2 [-14.7, +8.6] | +0.4 [-1.6, +2.6] | +0.4 [-1.5, +2.6] |
| Per-beat median: J + 80/60 ms, quadratic on the ST segment, 10 ms before the QRS onset (OSET) | +12.8 [+4.7, +21.4] | 74.7 [61.3, 91.0] | 53.2 [47.0, 60.3] | 44.5 | +0.5 [-6.8, +7.1] | +2.6 [-7.8, +10.1] | +0.2 [-0.8, +1.2] | +0.2 [-0.8, +1.2] |
| Per-beat median: J + 80/60 ms, one sample, line on the PR segment (OSET) | +13.8 [+5.8, +22.3] | 73.5 [61.4, 88.2] | 53.1 [46.7, 60.1] | 42.5 | +3.2 [-4.7, +11.5] | -3.3 [-9.4, +8.5] | -1.1 [-3.1, +0.7] | -0.9 [-2.9, +0.9] |
| Per-beat median: J + 80/60 ms, line on the ST segment, line on the PR segment (OSET) | +14.2 [+6.1, +22.8] | 73.9 [62.2, 88.0] | 53.7 [47.6, 60.5] | 41.7 | +8.4 [-5.2, +17.0] | +0.5 [-14.4, +11.5] | -0.8 [-3.7, +2.3] | -0.6 [-3.5, +2.5] |
| Per-beat median: J + 80/60 ms, quadratic on the ST segment, line on the PR segment (OSET) | +13.7 [+5.7, +22.0] | 73.6 [61.3, 88.4] | 53.2 [47.0, 60.0] | 43.6 | +5.1 [-6.3, +13.5] | -2.0 [-10.4, +9.4] | -1.0 [-2.9, +1.0] | -0.9 [-2.7, +1.1] |
| Per-beat median: ecg_features_12lead ST80_uV, J + 80 ms at every rate (OSET) | +14.4 [+6.3, +23.0] | 74.6 [62.1, 89.7] | 54.2 [48.2, 60.8] | 42.8 | +2.0 [-6.9, +13.4] | -1.4 [-8.4, +10.1] | -0.2 [-2.0, +1.9] | +0.1 [-1.8, +2.3] |
| Per-beat median: ecg_features_12lead ST_J40_uV, J + 40 ms (OSET) | +19.0 [+8.7, +30.1] | 80.9 [70.3, 92.6] | 60.9 [54.6, 67.6] | 54.8 | +10.3 [-3.4, +28.1] | +15.1 [-2.9, +30.5] | +5.3 [-1.7, +12.2] | +6.5 [-0.9, +13.5] |
| Per-beat median: ecg_features_12lead STJ_uV, J point (OSET) | +22.7 [+9.5, +36.8] | 97.9 [86.0, 110.6] | 75.0 [67.6, 82.8] | 63.3 | +20.8 [-7.6, +33.3] | +27.0 [+6.6, +45.0] | +21.9 [+10.9, +32.2] | +23.4 [+12.2, +34.2] |
| Per-beat median: ecg_features_12lead STJ_iso_uV, J point, PQ and TP level (OSET) | +22.9 [+9.7, +37.0] | 94.0 [82.8, 106.2] | 72.2 [64.4, 80.3] | 61.1 | +12.1 [-13.7, +28.3] | +24.4 [+6.5, +45.2] | +19.3 [-0.9, +34.5] | +20.9 [+1.6, +36.3] |
