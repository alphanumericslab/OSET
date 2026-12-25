# ST level: European ST-T database against the cardiologists

OSET 93b9d5c, 2026-12-24. Protocol: benchmarks/PROTOCOL.md (protocol_version 2); the benchmark review of 2026-12-20 (OSET development records); this benchmark's protocol is in the module docstring of `benchmarks/ecg-st-level/edb/benchmark.py`.

## Summary

The ST deviation at the peak of every ST episode of the European ST-T database (368 peaks in 86 of 90 records), as OSET reads it from the average beats of its delineators, against the cardiologists' manual measurements (µV). The error is the method's deviation (peak window minus the record's first 30 s) minus the cardiologists'. Reference row: Per-beat median: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET). Data use: validation (records seen during development).

**Cardiologists, EDB, ST deviation at the episode peaks** (µV; baseline the first 30 s; one value per peak, the record the bootstrap unit).

| Method | Peaks / records | Robust bias (µV) [95 % CI] | Robust SD (µV) [95 % CI] | r [95 % CI] | Coverage % [95 % CI] |
|---|---|---|---|---|---|
| Per-beat median: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) (reference row) | 368 / 86 | +14.7 [+3.3, +26.6] | 44.1 [30.7, 57.8] | 0.960 [0.933, 0.976] | 100.0 [100.0, 100.0] |
| Average beat: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | 368 / 86 | +20.2 [+7.0, +37.5] | 49.1 [37.7, 60.8] | 0.959 [0.934, 0.975] | 100.0 [100.0, 100.0] |
| wavedet reimplementation: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | 368 / 86 | +19.0 [+6.2, +36.9] | 46.2 [32.2, 61.6] | 0.963 [0.943, 0.975] | 100.0 [100.0, 100.0] |
| LSIM: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | 368 / 86 | +19.0 [+3.6, +32.6] | 48.2 [35.6, 61.3] | 0.942 [0.900, 0.973] | 100.0 [100.0, 100.0] |
| Per-beat median: J + 80/60 ms, line on the ST segment, 10 ms before the QRS onset (OSET) | 368 / 86 | +14.0 [+5.0, +26.6] | 44.5 [32.4, 60.0] | 0.959 [0.932, 0.975] | 100.0 [100.0, 100.0] |
| Per-beat median: J + 80/60 ms, quadratic on the ST segment, 10 ms before the QRS onset (OSET) | 368 / 86 | +17.7 [+0.3, +27.3] | 49.3 [36.6, 58.9] | 0.959 [0.932, 0.976] | 100.0 [100.0, 100.0] |
| Per-beat median: J + 80/60 ms, one sample, line on the PR segment (OSET) | 368 / 86 | +12.3 [+6.5, +25.4] | 44.6 [30.4, 59.3] | 0.961 [0.938, 0.976] | 100.0 [100.0, 100.0] |
| Per-beat median: J + 80/60 ms, line on the ST segment, line on the PR segment (OSET) | 368 / 86 | +18.4 [+1.5, +26.8] | 46.6 [32.3, 60.4] | 0.960 [0.936, 0.975] | 100.0 [100.0, 100.0] |
| Per-beat median: J + 80/60 ms, quadratic on the ST segment, line on the PR segment (OSET) | 368 / 86 | +17.9 [-0.1, +28.2] | 49.5 [35.2, 59.4] | 0.961 [0.937, 0.976] | 100.0 [100.0, 100.0] |
| Per-beat median: ecg_features_12lead ST80_uV, J + 80 ms at every rate (OSET) | 368 / 86 | +10.7 [+2.7, +27.1] | 44.4 [29.9, 58.0] | 0.961 [0.936, 0.976] | 100.0 [100.0, 100.0] |
| Per-beat median: ecg_features_12lead ST_J40_uV, J + 40 ms (OSET) | 368 / 86 | +24.1 [+6.8, +44.2] | 62.0 [44.9, 82.8] | 0.954 [0.930, 0.969] | 100.0 [100.0, 100.0] |
| Per-beat median: ecg_features_12lead STJ_uV, J point (OSET) | 368 / 86 | +28.6 [+2.5, +50.1] | 75.1 [56.5, 89.4] | 0.932 [0.903, 0.952] | 100.0 [100.0, 100.0] |
| Per-beat median: ecg_features_12lead STJ_iso_uV, J point, PQ and TP level (OSET) | 329 / 82 | +26.5 [+4.7, +44.6] | 67.4 [51.2, 85.4] | 0.936 [0.902, 0.957] | 89.4 [81.7, 95.1] |

Identical outputs, reported once: Bayesian fusion, 12SL-trained: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) = Per-beat median: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET).

## Data

**European ST-T database** 1.0.0 (ODC-By 1.0; https://physionet.org/content/edb/1.0.0/; doi:10.13026/C2D59Z; Taddei et al. 1992): 90 two-hour ambulatory records of 79 subjects, two leads (of V1-V5, MLI and MLIII/D3) at 250 Hz, 12-bit, 200 ADC units per mV. Scored list: `config/splits/edb.json` / validation (90 records); history: ecg-diagnosis scored the ST deviation at every ST-episode peak (368) during development and chose its baseline filter and ST reading on them (its delineation results, Section 4.6, Table 11)

| Count | Value |
|---|---|
| records scored | 90 |
| records with an ST-episode peak | 86 |
| ST-episode peaks (AST annotations), the reference values | 368 |
| axis-shift peaks (ast comment annotations), not scored | 11 |
| reference values not a multiple of 50 µV | 0 |
| distinct reference magnitudes (µV) | 100, 150, 200, 250, 300, 350, 400, 450, 500, 600, 700, 800 … |

## Reference standard

**The cardiologists' peak ST deviations** (EDB `annotations.shtml`, "Definition of ST and T episodes"; first in the reference order). Each ST episode of each signal has three ST-change annotations (mnemonic `s`) with the auxiliary texts `(ST<s><±>` (beginning), `AST<s><±><µV>` (peak) and `ST<s><±>)` (end). The peak annotation is placed before the beat with the greatest deviation and holds the annotators' manual measurement of it: the signed deviation in µV, measured 80 ms after the J point (60 ms after it above 120 bpm), against the record's reference waveform, usually from its first 30 s. Episodes need at least 30 s with |deviation| ≥ 100 µV, so every reference value has a magnitude of 100 µV or more; the values are multiples of 50 µV (the floor of its rounding: 14.4 µV SD). Two cardiologists annotated each record independently and a third resolved their differences. The six records with axis shifts carry lower-case comment annotations (`ast...`): positional changes, not ST changes; they are not scored. The reference has values only at the episode peaks (no negatives: a method's false ST episodes are not measured here).

## Methods

Every row: an OSET delineator run by `ecg_delineate_12lead` on both leads of each window (`benchmarks/ecg-fiducial-points/methods.py`, `delineate`), and an ST reading of the annotated lead's average beat (`benchmarks/ecg-st-level/raw.py`): `st_level_model` at the lead's J point (its QRS end) or a per-lead feature of `ecg_features_12lead` on the same delineation. The rows are compared methods against the cardiologists; there is no other reference. OSET's delineators only: the external delineators of the delineation section give points, not the average beat an ST reading needs.

| Method | OSET function | Delineator and reading | Note |
|---|---|---|---|
| Bayesian fusion, 12SL-trained: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | [`st_level_model`](../../../../../python/src/oset/ecg/features/st_level_model.py) ([MATLAB](../../../../../matlab/tools/ecg/features/st_level_model.m)); points: [`ecg_delineate_fusion_bayes`](../../../../../python/src/oset/ecg/delineation/ecg_delineate_fusion_bayes.py) ([MATLAB](../../../../../matlab/tools/ecg/delineation/ecg_delineate_fusion_bayes.m)) | delineator `fiducial_source='bayes', bayes_reference='12sl'`; reading `model='sample', reference='mean', ref_ms=10.0`, at_ms 80 (60 above 120 bpm) | the EDB reading rule; the delineator's J point and QRS onset |
| Per-beat median: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | [`st_level_model`](../../../../../python/src/oset/ecg/features/st_level_model.py) ([MATLAB](../../../../../matlab/tools/ecg/features/st_level_model.m)); points: [`ecg_delineate_per_beat_median`](../../../../../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../../../../../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | delineator `fiducial_source='per_beat_median'`; reading `model='sample', reference='mean', ref_ms=10.0`, at_ms 80 (60 above 120 bpm) | the EDB reading rule; the reference row |
| Average beat: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | [`st_level_model`](../../../../../python/src/oset/ecg/features/st_level_model.py) ([MATLAB](../../../../../matlab/tools/ecg/features/st_level_model.m)); points: [`ecg_delineate_avg_beat`](../../../../../python/src/oset/ecg/delineation/ecg_delineate_avg_beat.py) ([MATLAB](../../../../../matlab/tools/ecg/delineation/ecg_delineate_avg_beat.m)) | delineator `fiducial_source='average'`; reading `model='sample', reference='mean', ref_ms=10.0`, at_ms 80 (60 above 120 bpm) | the EDB reading rule; the delineator's J point and QRS onset |
| wavedet reimplementation: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | [`st_level_model`](../../../../../python/src/oset/ecg/features/st_level_model.py) ([MATLAB](../../../../../matlab/tools/ecg/features/st_level_model.m)); points: [`ecg_delineate_wavedet`](../../../../../python/src/oset/ecg/delineation/ecg_delineate_wavedet.py) ([MATLAB](../../../../../matlab/tools/ecg/delineation/ecg_delineate_wavedet.m)) | delineator `fiducial_source='wavedet'`; reading `model='sample', reference='mean', ref_ms=10.0`, at_ms 80 (60 above 120 bpm) | the EDB reading rule; the delineator's J point and QRS onset |
| LSIM: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | [`st_level_model`](../../../../../python/src/oset/ecg/features/st_level_model.py) ([MATLAB](../../../../../matlab/tools/ecg/features/st_level_model.m)); points: [`ecg_delineate_lsim`](../../../../../python/src/oset/ecg/delineation/ecg_delineate_lsim.py) ([MATLAB](../../../../../matlab/tools/ecg/delineation/ecg_delineate_lsim.m)) | delineator `fiducial_source='lsim'`; reading `model='sample', reference='mean', ref_ms=10.0`, at_ms 80 (60 above 120 bpm) | the EDB reading rule; the delineator's J point and QRS onset |
| Per-beat median: J + 80/60 ms, line on the ST segment, 10 ms before the QRS onset (OSET) | [`st_level_model`](../../../../../python/src/oset/ecg/features/st_level_model.py) ([MATLAB](../../../../../matlab/tools/ecg/features/st_level_model.m)); points: [`ecg_delineate_per_beat_median`](../../../../../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../../../../../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | delineator `fiducial_source='per_beat_median'`; reading `model='line', reference='mean', ref_ms=10.0`, at_ms 80 (60 above 120 bpm) | a reading variant of st_level_model |
| Per-beat median: J + 80/60 ms, quadratic on the ST segment, 10 ms before the QRS onset (OSET) | [`st_level_model`](../../../../../python/src/oset/ecg/features/st_level_model.py) ([MATLAB](../../../../../matlab/tools/ecg/features/st_level_model.m)); points: [`ecg_delineate_per_beat_median`](../../../../../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../../../../../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | delineator `fiducial_source='per_beat_median'`; reading `model='quad', reference='mean', ref_ms=10.0`, at_ms 80 (60 above 120 bpm) | a reading variant of st_level_model |
| Per-beat median: J + 80/60 ms, one sample, line on the PR segment (OSET) | [`st_level_model`](../../../../../python/src/oset/ecg/features/st_level_model.py) ([MATLAB](../../../../../matlab/tools/ecg/features/st_level_model.m)); points: [`ecg_delineate_per_beat_median`](../../../../../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../../../../../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | delineator `fiducial_source='per_beat_median'`; reading `model='sample', reference='pr_line', ref_ms=10.0`, at_ms 80 (60 above 120 bpm) | a reading variant of st_level_model |
| Per-beat median: J + 80/60 ms, line on the ST segment, line on the PR segment (OSET) | [`st_level_model`](../../../../../python/src/oset/ecg/features/st_level_model.py) ([MATLAB](../../../../../matlab/tools/ecg/features/st_level_model.m)); points: [`ecg_delineate_per_beat_median`](../../../../../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../../../../../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | delineator `fiducial_source='per_beat_median'`; reading `model='line', reference='pr_line', ref_ms=10.0`, at_ms 80 (60 above 120 bpm) | a reading variant of st_level_model |
| Per-beat median: J + 80/60 ms, quadratic on the ST segment, line on the PR segment (OSET) | [`st_level_model`](../../../../../python/src/oset/ecg/features/st_level_model.py) ([MATLAB](../../../../../matlab/tools/ecg/features/st_level_model.m)); points: [`ecg_delineate_per_beat_median`](../../../../../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../../../../../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | delineator `fiducial_source='per_beat_median'`; reading `model='quad', reference='pr_line', ref_ms=10.0`, at_ms 80 (60 above 120 bpm) | a reading variant of st_level_model |
| Per-beat median: ecg_features_12lead ST80_uV, J + 80 ms at every rate (OSET) | [`ecg_features_12lead`](../../../../../python/src/oset/ecg/features/ecg_features_12lead.py) ([MATLAB](../../../../../matlab/tools/ecg/features/ecg_features_12lead.m)); points: [`ecg_delineate_per_beat_median`](../../../../../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../../../../../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | delineator `fiducial_source='per_beat_median'`; reading `ST80_uV[<lead>]` | the feature as ecg_features_12lead gives it |
| Per-beat median: ecg_features_12lead ST_J40_uV, J + 40 ms (OSET) | [`ecg_features_12lead`](../../../../../python/src/oset/ecg/features/ecg_features_12lead.py) ([MATLAB](../../../../../matlab/tools/ecg/features/ecg_features_12lead.m)); points: [`ecg_delineate_per_beat_median`](../../../../../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../../../../../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | delineator `fiducial_source='per_beat_median'`; reading `ST_J40_uV[<lead>]` | context: another instant than the reference's |
| Per-beat median: ecg_features_12lead STJ_uV, J point (OSET) | [`ecg_features_12lead`](../../../../../python/src/oset/ecg/features/ecg_features_12lead.py) ([MATLAB](../../../../../matlab/tools/ecg/features/ecg_features_12lead.m)); points: [`ecg_delineate_per_beat_median`](../../../../../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../../../../../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | delineator `fiducial_source='per_beat_median'`; reading `STJ_uV[<lead>]` | context: another instant than the reference's |
| Per-beat median: ecg_features_12lead STJ_iso_uV, J point, PQ and TP level (OSET) | [`ecg_features_12lead`](../../../../../python/src/oset/ecg/features/ecg_features_12lead.py) ([MATLAB](../../../../../matlab/tools/ecg/features/ecg_features_12lead.m)); points: [`ecg_delineate_per_beat_median`](../../../../../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../../../../../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | delineator `fiducial_source='per_beat_median'`; reading `STJ_iso_uV[<lead>]` | context: another instant and level than the reference's |

## Results

Errors: method − cardiologists (µV), one per peak; the record is the bootstrap unit (B = 4000, seed 0). Paired comparisons with Per-beat median: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) on the peaks both give; Holm within each table, Benjamini-Hochberg across the two baseline tables (24 tests, 1.2 expected below α = 0.05 by chance). Bold: the paired 95 % interval excludes 0 after Holm adjustment within its table (Δ abs. robust bias, Δrobust SD, ΔSD pooled). LaTeX: [tables/headline.tex](tables/headline.tex).

### Baseline: the record's first 30 s (the database's reference interval)

| Method | Peaks / records | Robust bias (µV) [95 % CI] | Robust SD (µV) [95 % CI] | SD pooled (µV) [95 % CI] | Trimmed SD 90 % (µV) | r [95 % CI] | Coverage % [95 % CI] |
|---|---|---|---|---|---|---|---|
| Per-beat median: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) (reference row) | 368 / 86 | +14.7 [+3.3, +26.6] | 44.1 [30.7, 57.8] | 72.6 [58.3, 89.5] | 46.9 | 0.960 [0.933, 0.976] | 100.0 [100.0, 100.0] |
| Average beat: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | 368 / 86 | +20.2 [+7.0, +37.5] | 49.1 [37.7, 60.8] | 73.3 [58.8, 90.5] | 46.3 | 0.959 [0.934, 0.975] | 100.0 [100.0, 100.0] |
| wavedet reimplementation: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | 368 / 86 | +19.0 [+6.2, +36.9] | 46.2 [32.2, 61.6] | 71.2 [60.2, 82.9] | 46.1 | 0.963 [0.943, 0.975] | 100.0 [100.0, 100.0] |
| LSIM: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | 368 / 86 | +19.0 [+3.6, +32.6] | 48.2 [35.6, 61.3] | 86.8 [59.2, 124.0] | 47.9 | 0.942 [0.900, 0.973] | 100.0 [100.0, 100.0] |
| Per-beat median: J + 80/60 ms, line on the ST segment, 10 ms before the QRS onset (OSET) | 368 / 86 | +14.0 [+5.0, +26.6] | 44.5 [32.4, 60.0] | 73.9 [60.1, 90.4] | 47.7 | 0.959 [0.932, 0.975] | 100.0 [100.0, 100.0] |
| Per-beat median: J + 80/60 ms, quadratic on the ST segment, 10 ms before the QRS onset (OSET) | 368 / 86 | +17.7 [+0.3, +27.3] | 49.3 [36.6, 58.9] | 73.3 [58.9, 90.5] | 47.2 | 0.959 [0.932, 0.976] | 100.0 [100.0, 100.0] |
| Per-beat median: J + 80/60 ms, one sample, line on the PR segment (OSET) | 368 / 86 | +12.3 [+6.5, +25.4] | 44.6 [30.4, 59.3] | 71.3 [58.1, 86.6] | 46.6 | 0.961 [0.938, 0.976] | 100.0 [100.0, 100.0] |
| Per-beat median: J + 80/60 ms, line on the ST segment, line on the PR segment (OSET) | 368 / 86 | +18.4 [+1.5, +26.8] | 46.6 [32.3, 60.4] | 72.6 [60.1, 87.2] | 47.4 | 0.960 [0.936, 0.975] | 100.0 [100.0, 100.0] |
| Per-beat median: J + 80/60 ms, quadratic on the ST segment, line on the PR segment (OSET) | 368 / 86 | +17.9 [-0.1, +28.2] | 49.5 [35.2, 59.4] | 71.9 [58.6, 87.6] | 47.0 | 0.961 [0.937, 0.976] | 100.0 [100.0, 100.0] |
| Per-beat median: ecg_features_12lead ST80_uV, J + 80 ms at every rate (OSET) | 368 / 86 | +10.7 [+2.7, +27.1] | 44.4 [29.9, 58.0] | 72.1 [58.5, 88.0] | 47.3 | 0.961 [0.936, 0.976] | 100.0 [100.0, 100.0] |
| Per-beat median: ecg_features_12lead ST_J40_uV, J + 40 ms (OSET) | 368 / 86 | +24.1 [+6.8, +44.2] | 62.0 [44.9, 82.8] | 78.1 [66.8, 90.2] | 55.7 | 0.954 [0.930, 0.969] | 100.0 [100.0, 100.0] |
| Per-beat median: ecg_features_12lead STJ_uV, J point (OSET) | 368 / 86 | +28.6 [+2.5, +50.1] | 75.1 [56.5, 89.4] | 93.9 [82.5, 105.8] | 66.9 | 0.932 [0.903, 0.952] | 100.0 [100.0, 100.0] |
| Per-beat median: ecg_features_12lead STJ_iso_uV, J point, PQ and TP level (OSET) | 329 / 82 | +26.5 [+4.7, +44.6] | 67.4 [51.2, 85.4] | 89.9 [78.2, 102.1] | 63.9 | 0.936 [0.902, 0.957] | 89.4 [81.7, 95.1] |

### Baseline: the record's first 10 s (the ecg-diagnosis test)

| Method | Peaks / records | Robust bias (µV) [95 % CI] | Robust SD (µV) [95 % CI] | SD pooled (µV) [95 % CI] | Trimmed SD 90 % (µV) | r [95 % CI] | Coverage % [95 % CI] |
|---|---|---|---|---|---|---|---|
| Per-beat median: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) (reference row) | 368 / 86 | +12.3 [+2.8, +34.9] | 48.7 [35.3, 63.4] | 73.3 [59.3, 89.9] | 48.1 | 0.959 [0.933, 0.975] | 100.0 [100.0, 100.0] |
| Average beat: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | 368 / 86 | +19.6 [-0.2, +38.4] | 50.3 [40.3, 68.9] | 76.4 [62.3, 92.6] | 49.1 | 0.956 [0.930, 0.972] | 100.0 [100.0, 100.0] |
| wavedet reimplementation: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | 368 / 86 | +22.0 [+5.7, +34.6] | 44.2 [31.9, 60.6] | 71.3 [60.7, 82.5] | 47.3 | 0.962 [0.943, 0.975] | 100.0 [100.0, 100.0] |
| LSIM: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) | 368 / 86 | +22.7 [+12.1, +36.3] | 42.6 [33.0, 59.7] | 87.3 [60.4, 123.2] | 48.7 | 0.942 [0.900, 0.972] | 100.0 [100.0, 100.0] |
| Per-beat median: J + 80/60 ms, line on the ST segment, 10 ms before the QRS onset (OSET) | 368 / 86 | +16.5 [+6.6, +28.5] | 44.5 [29.9, 61.3] | 73.7 [60.2, 89.7] | 48.2 | 0.959 [0.933, 0.975] | 100.0 [100.0, 100.0] |
| Per-beat median: J + 80/60 ms, quadratic on the ST segment, 10 ms before the QRS onset (OSET) | 368 / 86 | +12.9 [+5.2, +28.6] | 51.4 [34.8, 62.6] | 73.6 [59.5, 90.3] | 47.9 | 0.959 [0.933, 0.975] | 100.0 [100.0, 100.0] |
| Per-beat median: J + 80/60 ms, one sample, line on the PR segment (OSET) | 368 / 86 | +15.6 [+5.0, +36.3] | 45.4 [35.9, 62.8] | 72.2 [59.3, 87.2] | 48.0 | 0.960 [0.936, 0.975] | 100.0 [100.0, 100.0] |
| Per-beat median: J + 80/60 ms, line on the ST segment, line on the PR segment (OSET) | 368 / 86 | +20.8 [+4.3, +31.6] | 49.3 [31.1, 60.6] | 72.5 [60.0, 87.0] | 48.1 | 0.960 [0.937, 0.975] | 100.0 [100.0, 100.0] |
| Per-beat median: J + 80/60 ms, quadratic on the ST segment, line on the PR segment (OSET) | 368 / 86 | +17.5 [+1.4, +30.8] | 46.7 [34.8, 61.2] | 72.3 [59.3, 87.7] | 47.8 | 0.960 [0.936, 0.975] | 100.0 [100.0, 100.0] |
| Per-beat median: ecg_features_12lead ST80_uV, J + 80 ms at every rate (OSET) | 368 / 86 | +14.4 [+2.2, +31.4] | 47.3 [33.5, 64.3] | 73.2 [59.9, 88.9] | 48.7 | 0.959 [0.934, 0.975] | 100.0 [100.0, 100.0] |
| Per-beat median: ecg_features_12lead ST_J40_uV, J + 40 ms (OSET) | 368 / 86 | +22.6 [+7.7, +42.4] | 63.8 [43.6, 79.3] | 78.7 [67.4, 90.6] | 56.1 | 0.953 [0.929, 0.969] | 100.0 [100.0, 100.0] |
| Per-beat median: ecg_features_12lead STJ_uV, J point (OSET) | 368 / 86 | +33.2 [-2.4, +47.6] | 75.8 [55.6, 89.5] | 95.2 [83.1, 107.2] | 67.5 | 0.930 [0.900, 0.951] | 100.0 [100.0, 100.0] |
| Per-beat median: ecg_features_12lead STJ_iso_uV, J point, PQ and TP level (OSET) | 341 / 83 | +26.7 [+6.5, +51.3] | 70.6 [53.3, 89.2] | 91.1 [79.9, 102.7] | 65.2 | 0.933 [0.898, 0.955] | 92.7 [89.1, 95.7] |

**Identical outputs**: Bayesian fusion, 12SL-trained: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) = Per-beat median: EDB reading: J + 80 ms (60 ms above 120 bpm), one sample, 10 ms before the QRS onset (OSET) on every peak (reported once).

### The reference row by direction of the deviation (never bold)

| Episodes | Peaks / records | Robust bias (µV) [95 % CI] | Robust SD (µV) [95 % CI] | SD pooled (µV) [95 % CI] | r [95 % CI] |
|---|---|---|---|---|---|
| ST elevation (reference > 0) | 118 / 38 | -16.3 [-37.3, -9.6] | 34.4 [21.1, 48.5] | 54.6 [44.6, 64.6] | 0.958 [0.912, 0.978] |
| ST depression (reference < 0) | 250 / 80 | +36.6 [+23.9, +47.0] | 41.6 [29.1, 53.2] | 74.2 [53.8, 99.4] | 0.820 [0.743, 0.897] |

### Diagnostics

| Delineator | Windows | Windows failed | Peak windows read at J + 60 ms (rate > 120 bpm) | Records failed |
|---|---|---|---|---|
| Bayesian fusion, 12SL-trained (OSET) | 548 | 0 | 24 | 0 |
| Per-beat median (OSET) | 548 | 0 | 24 | 0 |
| Average beat (OSET) | 548 | 0 | 24 | 0 |
| wavedet reimplementation (OSET) | 548 | 0 | 24 | 0 |
| LSIM (OSET) | 548 | 0 | 24 | 0 |

The full tables (mean, RMS, MAE and every paired difference with its Holm and BH values): [appendix.md](appendix.md).

## Figures

![ST deviation at the peaks of the EDB ST episodes against the cardiologists' (baseline: the first 30 s): scatter (left) and Bland-Altman (right) per method; bias and 95 % limits of agreement with their record-bootstrap intervals; grey band ±1.96 × the reference resolution floor (14.4 µV).](figures/agreement.png)

ST deviation at the peaks of the EDB ST episodes against the cardiologists' (baseline: the first 30 s): scatter (left) and Bland-Altman (right) per method; bias and 95 % limits of agreement with their record-bootstrap intervals; grey band ±1.96 × the reference resolution floor (14.4 µV).

![Robust bias (median of the per-record median errors) and robust SD (1.4826 × MAD of the record medians) of every method, with their 95 % record-bootstrap intervals; colour: the delineator (the same in every section of the benchmarks).](figures/forest.png)

Robust bias (median of the per-record median errors) and robust SD (1.4826 × MAD of the record medians) of every method, with their 95 % record-bootstrap intervals; colour: the delineator (the same in every section of the benchmarks).

![Empirical distribution of the absolute error of the ST deviation (EDB reading: J + 80 ms, 60 ms above 120 bpm, one sample, against the 10 ms before the QRS onset), one curve per delineator.](figures/ecdf.png)

Empirical distribution of the absolute error of the ST deviation (EDB reading: J + 80 ms, 60 ms above 120 bpm, one sample, against the 10 ms before the QRS onset), one curve per delineator.

## Comparison with the ecg-diagnosis test

The ecg-diagnosis project scored the same 368 peaks (its delineation results, Section 4.6 and Table 11): its delineation tool, a 10 s window centred on each peak against the record's first 10 s, each window read at J + 80 ms (J + 60 ms above 120 bpm) by its own rate, reported as pooled mean ± SD, trimmed SD (central 90 %) and r (0.5 Hz high-pass, one sample against the 10 ms before the QRS onset: +13 ± 74 µV, trimmed SD 49 µV, r 0.958, n 368). Here the same test is the 'first 10 s' table above, with OSET's delineators, one reading instant for both windows (from the peak window's rate) and the protocol_version 2 statistics; the headline uses the first 30 s, the database's reference interval.

## Limitations

- Every EDB record was seen during development (the ecg-diagnosis test chose the baseline filter and the ST reading on these peaks): validation numbers, not test numbers.
- The reference holds only the episode peaks (|deviation| ≥ 100 µV): no agreement on small deviations or on records without episodes is measured, and no false episodes.
- The annotators' reference waveform is 'usually' from the first 30 s; its exact interval per record is not published, so the baseline window is an assumption (the 10 s variant shows its effect).
- The reference values are rounded to 50 µV (floor 14.4 µV SD).
- The method reads the average beat of a 10 s window, the annotators one beat: beat-to-beat changes near the peak add to the error.
- The delineators' calibrations (the Bayesian fusion) were fitted at 500 Hz on 12-lead records; EDB is at 250 Hz with two leads (the fusion warns; its lead points are the per-beat median's).

## References

1. Taddei A, Distante G, Emdin M, Pisani P, Moody GB, Zeelenberg C, Marchesi C. The European ST-T database: standard for evaluating systems for the analysis of ST-T changes in ambulatory electrocardiography. Eur Heart J. 1992;13(9):1164-1172. doi:10.1093/oxfordjournals.eurheartj.a060332. Database: doi:10.13026/C2D59Z. https://physionet.org/content/edb/1.0.0/
2. Benchmark review: 2026-12-20 (OSET development records), items 68-77 and 123-140.
3. Efron B, Tibshirani RJ. An Introduction to the Bootstrap. New York: Chapman & Hall; 1993 (percentile intervals).
4. Holm S. A simple sequentially rejective multiple test procedure. Scand J Stat. 1979;6:65-70.
5. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc B. 1995;57:289-300.
6. Bland JM, Altman DG. Statistical methods for assessing agreement between two methods of clinical measurement. Lancet. 1986;1:307-310.
7. Goldberger AL, et al. PhysioBank, PhysioToolkit, and PhysioNet. Circulation. 2000;101:e215-e220.

## How to reproduce

From the repository root, with oset importable (`PYTHONPATH=python/src`) and the databases under `$OSET_DATA_ROOT` (PhysioNet folder names; see `datasets/test-data/README.md`):

```
OSET_DATA_ROOT=<physionet.org/files> python -m benchmarks.ecg_st_level.edb --workers 11
```

Databases: edb. This run took 4.4 min on Apple M2 Max (12 logical CPUs; delineations are cached in `$OSET_BENCH_CACHE`, so a rerun that changes only the scoring takes a fraction of it). Every parameter is in `benchmarks/config/`; the vector PDFs of the figures are written by the same command. Every measurement of this run is archived as `$OSET_BENCH_ARCHIVE/20261224T162447Z_93b9d5c/` (benchmarks/PROTOCOL.md, Stored results); `python -m benchmarks.run_all --from-archive <run folder>` regenerates this report from it without running a method.
