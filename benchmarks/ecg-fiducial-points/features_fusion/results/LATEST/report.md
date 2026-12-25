# Delineation: fused features against features from fused points

OSET 93b9d5c, 2026-12-24. Protocol: benchmarks/PROTOCOL.md (protocol_version 2); the benchmark review of 2026-12-20 (OSET development records); this benchmark's protocol is in the module docstring of `benchmarks/ecg-fiducial-points/features_fusion/benchmark.py`.

## Summary

The global intervals of `ecg_features_12lead` read from the fused global points (the default, the reference row here) and fused directly across the delineators (`fuse_features=True`), against the cardiologists (LUDB and QTDB validation lists, records seen during development) and GE 12SL (the PTB-XL validation list, records not seen during development). One value per record: every RMS is over records. A negative difference means the method is closer to the reference than the fused points; bold only when its paired 95 % interval excludes 0 after Holm adjustment within the table (the methods compared, one statistic at a time).

**Cardiologists, LUDB, QRS duration** (one value per record; RMS over records).

| Method | RMS over records (ms) [95 % CI] | Robust bias (ms) [95 % CI] | Robust SD (ms) | Records |
|---|---|---|---|---|
| Fused points (OSET) (reference row) | 14.89 [11.89, 17.98] | -4.00 [-6.00, -2.00] | 10.38 | 100 |
| Fused features (OSET) | 14.96 [12.02, 18.04] | -5.06 [-7.99, -1.59] | 11.95 | 100 |
| Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET) | 26.77 [24.17, 29.38] | -22.00 [-24.00, -20.00] | 11.86 | 100 |

**Cardiologists, LUDB, QT** (one value per record; RMS over records).

| Method | RMS over records (ms) [95 % CI] | Robust bias (ms) [95 % CI] | Robust SD (ms) | Records |
|---|---|---|---|---|
| Fused points (OSET) (reference row) | 26.96 [18.87, 34.64] | -4.00 [-6.00, +0.00] | 11.86 | 100 |
| Fused features (OSET) | 26.32 [17.87, 34.41] | -3.36 [-6.18, -0.82] | 10.65 | 100 |
| Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET) | 35.12 [27.94, 42.52] | -20.00 [-22.00, -17.00] | 13.34 | 100 |

**Cardiologists, QTDB, QRS duration** (one value per record; RMS over records).

| Method | RMS over records (ms) [95 % CI] | Robust bias (ms) [95 % CI] | Robust SD (ms) | Records |
|---|---|---|---|---|
| Fused points (OSET) (reference row) | 17.55 [15.25, 19.68] | +16.00 [+12.00, +16.00] | 11.86 | 53 |
| Fused features (OSET) | 18.15 [14.12, 22.53] | +11.83 [+7.60, +14.40] | 9.30 | 53 |
| Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET) | 13.96 [9.66, 17.89] | **+0.00 [+0.00, +4.00]** | 8.90 | 53 |

**Cardiologists, QTDB, QT** (one value per record; RMS over records).

| Method | RMS over records (ms) [95 % CI] | Robust bias (ms) [95 % CI] | Robust SD (ms) | Records |
|---|---|---|---|---|
| Fused points (OSET) (reference row) | 30.04 [19.35, 39.87] | +4.00 [-4.00, +8.00] | 14.83 | 52 |
| Fused features (OSET) | 32.33 [21.25, 42.10] | +4.61 [-0.60, +8.86] | 15.89 | 52 |
| Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET) | 32.95 [21.38, 43.11] | -6.00 [-12.00, -2.00] | 17.79 | 52 |

**12SL, PTB-XL, QRS duration** (one value per record; RMS over records).

| Method | RMS over records (ms) [95 % CI] | Robust bias (ms) [95 % CI] | Robust SD (ms) | Records |
|---|---|---|---|---|
| Fused points (OSET) (reference row) | 7.76 [6.88, 8.69] | +0.00 [+0.00, +0.00] | 5.93 | 1420 |
| Fused features (OSET) | 8.18 [6.87, 9.76] | +0.14 [-0.19, +0.41] | **5.10** | 1420 |
| Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET) | 8.99 [7.61, 10.55] | +0.00 [+0.00, +2.00] | 5.93 | 1420 |

**12SL, PTB-XL, QT** (one value per record; RMS over records).

| Method | RMS over records (ms) [95 % CI] | Robust bias (ms) [95 % CI] | Robust SD (ms) | Records |
|---|---|---|---|---|
| Fused points (OSET) (reference row) | 17.85 [14.45, 21.73] | +0.00 [+0.00, +0.00] | 8.90 | 1415 |
| Fused features (OSET) | 18.07 [14.74, 21.89] | -1.20 [-1.98, -0.80] | 9.13 | 1415 |
| Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET) | 19.40 [16.21, 23.00] | +0.00 [+0.00, +2.00] | 8.90 | 1415 |


## Records

- cardiologists: `ludb` / validation, 100 records listed, 100 scored. Data use: validation (records seen during development) (split history: used in ecg-diagnosis to choose and tune methods: the R98 default was chosen on all records; rounds R99-R107 were judged on this list (review item A1)).
- cardiologists: `qtdb` / validation, 53 records listed, 53 scored. Data use: validation (records seen during development) (split history: used in ecg-diagnosis to choose and tune methods: the R98 default was chosen on all records; rounds R99-R107 were judged on this list (review item A1)).
- 12sl: `ptbxl_patient_v2` / validation, 1420 records listed, 1420 scored. Data use: validation (records not seen during development; fold 9) (split history: built 2026-12-23 for this split; no score before).
- **Nominal gain**: 6 of the 53 scored QTDB (validation list) records have uncalibrated signals (ADC gain 0 in the header), which WFDB-x does not convert to physical units; they are read as digital samples and converted with WFDB's default gain, 200 ADC units per mV (DEFGAIN), and the header baseline (common/data.physical_samples). Their amplitudes are nominal; their timings, and so every fiducial point and interval scored here, are unaffected.

## Methods

Per reference `<ref>` (`12sl` or `cardiologists`), each interval read from the method's global points by `oset.ecg.features.ecg_features_12lead.method_intervals` (config/methods.json, feature_fusion_methods; the code: `benchmarks/ecg-fiducial-points/features_calibrate.py` runs the delineations, `fused` in this benchmark the feature fusion). The calibrations are the shipped ones, as shipped (their sha256 in metadata.json).

| Method | OSET function | Keyword arguments | Training |
|---|---|---|---|
| Fused points (OSET) | [`ecg_delineate_12lead`](../../../../../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../../../../../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)) | `bayes_reference='<ref>'`; the default features: fiducial_source left at its default (the Bayesian fusion), the intervals read from the fused global points | point fusion calibrated to the reference on its tuning records (`python/src/oset/data/ecg_delineate_fusion_bayes_<ref>.json`) |
| Fused features (OSET) | [`fusion_blue`](../../../../../python/src/oset/generic/statistics/fusion_blue.py) ([MATLAB](../../../../../matlab/tools/generic/statistics/fusion_blue.m)) | `gate=40.0`; every method of the point-fusion calibration run by oset.ecg.delineation.ecg_delineate_12lead with its stored parameters, each interval fused across them where the per-beat median gives it, as oset.ecg.features.ecg_features_12lead computes with fuse_features=True | feature fusion fitted by `benchmarks/ecg-fiducial-points/features_calibrate.py` on the tuning records (`python/src/oset/data/ecg_features_12lead_fusion_<ref>.json`) |
| Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET) | [`ecg_delineate_12lead`](../../../../../python/src/oset/ecg/delineation/ecg_delineate_12lead.py) ([MATLAB](../../../../../matlab/tools/ecg/delineation/ecg_delineate_12lead.m)) | `fiducial_source='per_beat_median', delineator={'t_end_rule': 'fusion', 'p_end_edge_rule': 'knee'}`; the per-beat median entry of the point-fusion calibration (its stored parameters, equal to the ecg_delineate_avg_beat defaults), without any fusion; context only | – |

## Results

Per reference, database and interval: each method's robust bias (the median error over records) and robust SD (1.4826 × MAD over records), its mean, SD and RMS over records, each with its 95 % record-bootstrap interval, and its paired differences with the fused points on the records both give (Δ = method − fused points; Δ abs. robust bias compares magnitudes). Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET) (no fusion) is a context row.

### Cardiologists, LUDB

| Interval | Method | Records | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | Mean over records (ms) [95 % CI] | SD over records (ms) [95 % CI] | RMS over records (ms) [95 % CI] | ΔRMS vs fused points (ms) [95 % CI] | Δ abs. robust bias vs fused points (ms) [95 % CI] | Δrobust SD vs fused points (ms) [95 % CI] | Misses |
|---|---|---|---|---|---|---|---|---|---|---|---|
| PR | Fused points (OSET) | 85 | +0.00 [-2.00, +2.00] | 8.90 [5.93, 10.38] | -2.80 [-5.92, -0.20] | 13.25 [8.47, 18.47] | 13.54 [8.58, 19.30] | – | – | – | 1 |
| PR | Fused features (OSET) | 85 | +1.17 [-1.41, +3.58] | 7.15 [5.17, 9.76] | -1.84 [-4.93, +0.67] | 12.94 [8.18, 18.20] | 13.07 [8.21, 18.80] | **-0.47 [-0.92, -0.02]** | +1.17 [-1.78, +1.64] | -1.75 [-2.72, +1.10] | 1 |
| PR | Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET) | 85 | -2.00 [-4.00, +0.00] | 8.90 [5.93, 11.86] | -6.21 [-9.48, -3.53] | 13.81 [9.21, 18.94] | 15.15 [10.03, 21.21] | +1.61 [+0.67, +2.80] | +2.00 [-2.00, +4.00] | +0.00 [-1.48, +2.97] | 1 |
| P duration | Fused points (OSET) | 85 | -3.00 [-7.00, -1.00] | 10.38 [8.90, 14.83] | -7.88 [-12.19, -4.15] | 18.94 [11.22, 25.30] | 20.52 [12.36, 27.96] | – | – | – | 1 |
| P duration | Fused features (OSET) | 85 | -6.60 [-8.69, -1.88] | 13.07 [8.85, 16.33] | -10.20 [-14.58, -6.34] | 19.26 [12.07, 25.47] | 21.79 [14.12, 29.09] | +1.27 [+0.53, +2.10] | +3.60 [-0.02, +4.61] | +2.69 [-1.18, +4.24] | 1 |
| P duration | Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET) | 85 | -26.00 [-30.00, -21.00] | 11.86 [10.38, 17.79] | -30.26 [-34.64, -26.29] | 19.93 [13.02, 26.26] | 36.24 [29.93, 43.09] | +15.72 [+13.92, +18.37] | +23.00 [+19.00, +25.00] | +1.48 [-1.48, +5.93] | 1 |
| QRS duration | Fused points (OSET) | 100 | -4.00 [-6.00, -2.00] | 10.38 [8.90, 13.34] | -4.31 [-7.09, -1.53] | 14.25 [11.35, 17.04] | 14.89 [11.89, 17.98] | – | – | – | 0 |
| QRS duration | Fused features (OSET) | 100 | -5.06 [-7.99, -1.59] | 11.95 [8.78, 13.63] | -5.77 [-8.48, -3.14] | 13.81 [11.03, 16.59] | 14.96 [12.02, 18.04] | +0.08 [-1.31, +1.28] | +1.06 [-0.80, +2.95] | +1.57 [-1.44, +3.21] | 0 |
| QRS duration | Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET) | 100 | -22.00 [-24.00, -20.00] | 11.86 [7.41, 11.86] | -22.09 [-24.93, -19.17] | 15.12 [11.91, 18.03] | 26.77 [24.17, 29.38] | +11.88 [+9.90, +13.88] | +18.00 [+16.00, +20.00] | +1.48 [-2.97, +2.97] | 0 |
| QT | Fused points (OSET) | 100 | -4.00 [-6.00, +0.00] | 11.86 [7.41, 14.83] | -10.47 [-15.60, -5.76] | 24.84 [17.39, 31.40] | 26.96 [18.87, 34.64] | – | – | – | 0 |
| QT | Fused features (OSET) | 100 | -3.36 [-6.18, -0.82] | 10.65 [7.34, 15.19] | -9.95 [-15.09, -5.31] | 24.37 [16.49, 31.31] | 26.32 [17.87, 34.41] | -0.64 [-2.24, +0.33] | -0.64 [-1.37, +1.60] | -1.21 [-3.04, +2.54] | 0 |
| QT | Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET) | 100 | -20.00 [-22.00, -17.00] | 13.34 [8.90, 17.79] | -24.23 [-29.52, -19.35] | 25.42 [18.74, 31.63] | 35.12 [27.94, 42.52] | +8.16 [+6.26, +10.36] | +16.00 [+14.00, +18.00] | +1.48 [-2.97, +5.93] | 0 |

### Cardiologists, QTDB

| Interval | Method | Records | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | Mean over records (ms) [95 % CI] | SD over records (ms) [95 % CI] | RMS over records (ms) [95 % CI] | ΔRMS vs fused points (ms) [95 % CI] | Δ abs. robust bias vs fused points (ms) [95 % CI] | Δrobust SD vs fused points (ms) [95 % CI] | Misses |
|---|---|---|---|---|---|---|---|---|---|---|---|
| PR | Fused points (OSET) | 51 | +0.00 [+0.00, +4.00] | 5.93 [5.93, 8.90] | +1.33 [-2.90, +5.49] | 15.28 [8.03, 21.36] | 15.33 [8.28, 21.65] | – | – | – | 0 |
| PR | Fused features (OSET) | 50 | -0.04 [-2.85, +3.77] | 8.14 [4.74, 10.66] | -1.90 [-5.86, +1.55] | 13.67 [7.56, 18.72] | 13.80 [7.66, 19.43] | +1.23 [-0.59, +4.06] | +0.04 [-3.60, +2.73] | +2.21 [-2.23, +4.23] | 1 |
| PR | Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET) | 51 | -4.00 [-6.00, +0.00] | 5.93 [5.93, 11.86] | -6.43 [-10.31, -3.02] | 13.24 [7.71, 18.10] | 14.72 [8.67, 20.54] | -0.62 [-7.18, +4.65] | +4.00 [-2.00, +6.00] | +0.00 [-2.97, +5.93] | 0 |
| P duration | Fused points (OSET) | 51 | +12.00 [+8.00, +16.00] | 11.86 [5.93, 14.83] | +11.18 [+7.14, +15.33] | 15.13 [10.15, 19.70] | 18.81 [14.19, 23.91] | – | – | – | 0 |
| P duration | Fused features (OSET) | 51 | +9.36 [+5.17, +13.09] | 9.58 [7.10, 13.34] | +9.34 [+5.43, +13.34] | 14.45 [9.76, 18.59] | 17.21 [12.89, 21.89] | **-1.60 [-2.73, -0.35]** | -2.64 [-5.16, +1.74] | -2.28 [-4.17, +3.79] | 0 |
| P duration | Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET) | 51 | -8.00 [-12.00, -4.00] | 8.90 [5.93, 14.83] | -7.29 [-11.41, -3.18] | 15.40 [10.36, 20.02] | 17.04 [12.46, 21.27] | -1.77 [-8.65, +4.39] | -4.00 [-12.00, +4.00] | -2.97 [-5.93, +5.93] | 0 |
| QRS duration | Fused points (OSET) | 53 | +16.00 [+12.00, +16.00] | 11.86 [5.93, 14.83] | +12.42 [+8.94, +15.55] | 12.40 [8.62, 15.85] | 17.55 [15.25, 19.68] | – | – | – | 0 |
| QRS duration | Fused features (OSET) | 53 | +11.83 [+7.60, +14.40] | 9.30 [6.65, 14.40] | +10.08 [+5.80, +14.05] | 15.10 [9.87, 19.59] | 18.15 [14.12, 22.53] | +0.61 [-3.14, +5.28] | -4.17 [-5.84, +1.35] | -2.56 [-4.25, +4.49] | 0 |
| QRS duration | Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET) | 53 | +0.00 [+0.00, +4.00] | 8.90 [5.93, 14.83] | +2.53 [-1.32, +6.11] | 13.73 [9.22, 17.58] | 13.96 [9.66, 17.89] | -3.58 [-7.30, +0.32] | **-16.00 [-16.00, -10.00]** | -2.97 [-5.93, +5.93] | 0 |
| QT | Fused points (OSET) | 52 | +4.00 [-4.00, +8.00] | 14.83 [8.90, 23.72] | -2.04 [-10.46, +5.65] | 29.97 [18.83, 38.88] | 30.04 [19.35, 39.87] | – | – | – | 0 |
| QT | Fused features (OSET) | 52 | +4.61 [-0.60, +8.86] | 15.89 [8.06, 20.71] | -0.50 [-9.50, +7.45] | 32.33 [20.53, 41.55] | 32.33 [21.25, 42.10] | +2.29 [-1.34, +6.88] | +0.61 [-2.39, +4.36] | +1.07 [-6.53, +4.26] | 0 |
| QT | Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET) | 52 | -6.00 [-12.00, -2.00] | 17.79 [11.86, 23.72] | -9.27 [-18.15, -1.31] | 31.62 [20.93, 40.23] | 32.95 [21.38, 43.11] | +2.91 [-0.17, +6.45] | +2.00 [-6.00, +12.00] | +2.97 [-5.93, +8.90] | 0 |

### 12SL, PTB-XL

| Interval | Method | Records | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | Mean over records (ms) [95 % CI] | SD over records (ms) [95 % CI] | RMS over records (ms) [95 % CI] | ΔRMS vs fused points (ms) [95 % CI] | Δ abs. robust bias vs fused points (ms) [95 % CI] | Δrobust SD vs fused points (ms) [95 % CI] | Misses |
|---|---|---|---|---|---|---|---|---|---|---|---|
| PR | Fused points (OSET) | 1279 | +0.00 [+0.00, +0.00] | 5.93 [5.93, 8.90] | +0.24 [-0.48, +1.00] | 13.63 [10.65, 16.56] | 13.63 [10.67, 16.58] | – | – | – | 19 |
| PR | Fused features (OSET) | 1279 | +0.15 [-0.23, +0.59] | 6.94 [6.42, 7.34] | +0.56 [-0.15, +1.32] | 13.52 [10.69, 16.30] | 13.53 [10.70, 16.34] | -0.10 [-0.40, +0.23] | +0.15 [+0.02, +0.59] | +1.01 [-1.93, +1.34] | 19 |
| PR | Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET) | 1279 | +2.00 [+0.00, +2.00] | 5.93 [5.93, 8.90] | +1.68 [+0.95, +2.46] | 13.89 [11.00, 16.78] | 13.99 [11.05, 16.93] | +0.36 [+0.09, +0.64] | +2.00 [+0.00, +2.00] | +0.00 [+0.00, +2.97] | 19 |
| P duration | Fused points (OSET) | 1275 | -2.00 [-2.00, +0.00] | 8.90 [8.90, 11.86] | -0.66 [-1.55, +0.32] | 16.83 [14.91, 18.87] | 16.84 [14.95, 18.87] | – | – | – | 17 |
| P duration | Fused features (OSET) | 1275 | +0.46 [-0.23, +0.96] | 10.35 [9.67, 11.13] | +1.67 [+0.78, +2.65] | 17.05 [15.08, 19.12] | 17.14 [15.13, 19.27] | +0.29 [-0.05, +0.67] | -1.54 [-1.97, +0.95] | +1.46 [-1.73, +1.85] | 17 |
| P duration | Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET) | 1275 | -4.00 [-4.00, -2.00] | 8.90 [8.90, 11.86] | -2.47 [-3.36, -1.48] | 17.13 [15.15, 19.20] | 17.31 [15.42, 19.30] | +0.47 [+0.24, +0.69] | +2.00 [+0.00, +4.00] | +0.00 [-2.97, +2.97] | 17 |
| QRS duration | Fused points (OSET) | 1420 | +0.00 [+0.00, +0.00] | 5.93 [5.93, 5.93] | +0.05 [-0.35, +0.45] | 7.76 [6.88, 8.68] | 7.76 [6.88, 8.69] | – | – | – | 0 |
| QRS duration | Fused features (OSET) | 1420 | +0.14 [-0.19, +0.41] | 5.10 [4.80, 5.47] | +0.09 [-0.32, +0.51] | 8.18 [6.86, 9.76] | 8.18 [6.87, 9.76] | +0.41 [-0.39, +1.72] | +0.14 [+0.00, +0.41] | **-0.83 [-1.13, -0.46]** | 0 |
| QRS duration | Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET) | 1420 | +0.00 [+0.00, +2.00] | 5.93 [5.93, 5.93] | +1.03 [+0.58, +1.48] | 8.94 [7.56, 10.48] | 8.99 [7.61, 10.55] | +1.23 [+0.43, +2.45] | +0.00 [+0.00, +2.00] | +0.00 [+0.00, +0.00] | 0 |
| QT | Fused points (OSET) | 1415 | +0.00 [+0.00, +0.00] | 8.90 [8.90, 8.90] | +1.65 [+0.74, +2.59] | 17.78 [14.39, 21.61] | 17.85 [14.45, 21.73] | – | – | – | 5 |
| QT | Fused features (OSET) | 1415 | -1.20 [-1.98, -0.80] | 9.13 [8.44, 9.59] | +0.57 [-0.36, +1.52] | 18.06 [14.74, 21.84] | 18.07 [14.74, 21.89] | +0.21 [-0.18, +0.68] | +1.20 [+0.80, +1.98] | +0.23 [-0.46, +0.70] | 5 |
| QT | Per-beat median, delineator t_end_rule fusion and p_end_edge_rule knee (OSET) | 1415 | +0.00 [+0.00, +2.00] | 8.90 [8.90, 11.86] | +2.61 [+1.61, +3.66] | 19.23 [16.05, 22.78] | 19.40 [16.21, 23.00] | +1.55 [+0.82, +2.37] | +0.00 [+0.00, +2.00] | +0.00 [+0.00, +2.97] | 5 |

## Limitations

- The cardiologists' lists are validation lists on records seen during development (no fresh LUDB or QTDB records exist); the cardiologists' calibrations are the shipped ones, fitted on the tuning halves; the point fusion is cross-fitted in ludb_crossfit, the feature fusion is not.
- The cardiologists' feature calibration pools LUDB (500 Hz, the across-lead convention) and QTDB (250 Hz, two leads, annotator q1c); with 152 training records it is univariate (the methods' error covariance is not estimated), so its weights assume independent methods.
- On QTDB the fused features fuse each method's median over the record's windows (the values the calibration was fitted on), not the fusion of each window.
- 12SL is an algorithm: concordance with it, not accuracy.

## References

1. Kalyakulina AI, et al. LUDB: a new open-access validation tool for electrocardiogram delineation algorithms. IEEE Access. 2020;8:186181-186190. https://physionet.org/content/ludb/1.0.1/
2. Laguna P, Mark RG, Goldberger A, Moody GB. A database for evaluation of algorithms for measurement of QT and other waveform intervals in the ECG. Comput Cardiol. 1997;24:673-676. https://physionet.org/content/qtdb/1.0.0/
3. Wagner P, et al. PTB-XL, a large publicly available electrocardiography dataset. Sci Data. 2020;7:154. https://physionet.org/content/ptb-xl/1.0.3/
4. Strodthoff N, et al. PTB-XL+, a comprehensive electrocardiographic feature dataset. Sci Data. 2023;10:279. https://physionet.org/content/ptb-xl-plus/1.0.1/
5. Benchmark review: 2026-12-20 (OSET development records), items 68-77 and 123-140.
6. Efron B, Tibshirani RJ. An Introduction to the Bootstrap. New York: Chapman & Hall; 1993 (percentile intervals).
7. Holm S. A simple sequentially rejective multiple test procedure. Scand J Stat. 1979;6:65-70.
8. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc B. 1995;57:289-300.
9. Bland JM, Altman DG. Statistical methods for assessing agreement between two methods of clinical measurement. Lancet. 1986;1:307-310.
10. Goldberger AL, et al. PhysioBank, PhysioToolkit, and PhysioNet. Circulation. 2000;101:e215-e220.

## How to reproduce

From the repository root, with oset importable (`PYTHONPATH=python/src`) and the databases under `$OSET_DATA_ROOT` (PhysioNet folder names; see `datasets/test-data/README.md`):

```
OSET_DATA_ROOT=<physionet.org/files> python -m benchmarks.ecg_fiducial_points.features_fusion --workers 11
```

Databases: ludb, qtdb, ptbxl, ptbxl_plus. This run took 5.3 min on Apple M2 Max (12 logical CPUs; delineations are cached in `$OSET_BENCH_CACHE`, so a rerun that changes only the scoring takes a fraction of it). Every parameter is in `benchmarks/config/`; the vector PDFs of the figures are written by the same command. Every measurement of this run is archived as `$OSET_BENCH_ARCHIVE/20261224T162447Z_93b9d5c/` (benchmarks/PROTOCOL.md, Stored results); `python -m benchmarks.run_all --from-archive <run folder>` regenerates this report from it without running a method.
