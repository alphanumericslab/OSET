# 12-lead measurements: PTB-XL against GE 12SL

OSET 93b9d5c, 2026-12-24. Protocol: benchmarks/PROTOCOL.md (protocol_version 2); the benchmark review of 2026-12-20 (OSET development records); this benchmark's protocol is in the module docstring of `benchmarks/ecg-12lead-measurements/ptbxl_12sl/benchmark.py`.

## Summary

OSET's 12-lead measurements (`ecg_features_12lead`) against GE 12SL's on the PTB-XL validation list (1420 records), with ECGDeli's precomputed measurements as a compared method. Each entry is a 12SL measurement under one definition and unit; the per-lead entries pool their twelve leads. The headline is one score per family: the median over its entries of MAE / SD(12SL). Reference row: ecg_features_12lead, default delineation (OSET). Data use: validation (records not seen during development; fold 9).

**GE 12SL, PTB-XL validation list, measurement families** (MAE / SD(12SL): the mean absolute error over the SD of 12SL's values, median over the family's entries; lower is a smaller error; the record the bootstrap unit). Data use: validation (records not seen during development; fold 9).

| Family | Entries (OSET / ECGDeli) | OSET default: MAE/SD(12SL) [95 % CI] | OSET per-beat median [95 % CI] | ECGDeli (its entries) [95 % CI] | Δ per-beat median − default [95 % CI] | Δ ECGDeli − default (common entries) [95 % CI] |
|---|---|---|---|---|---|---|
| Global intervals (ms) | 7 / 4 | 0.31 [0.29, 0.34] | 0.35 [0.33, 0.38] | 1.20 [1.13, 1.28] | +0.04 [+0.03, +0.05] | +0.94 [+0.87, +1.02] (4) |
| Wave durations per lead (ms) | 5 / 1 | 0.22 [0.21, 0.23] | 0.22 [0.21, 0.23] | 1.73 [1.67, 1.79] | +0.00 [+0.00, +0.00] | +0.78 [+0.72, +0.85] (1) |
| Wave amplitudes per lead (µV) | 8 / 5 | 0.07 [0.06, 0.07] | 0.07 [0.06, 0.07] | 0.41 [0.39, 0.43] | +0.00 [+0.00, +0.00] | +0.30 [+0.28, +0.31] (4) |
| ST levels per lead (µV) | 1 / 0 | 0.30 [0.28, 0.32] | 0.30 [0.28, 0.32] | – | +0.00 [+0.00, +0.00] | – |
| Frontal axes (deg) | 2 / 0 | 0.40 [0.37, 0.43] | 0.40 [0.37, 0.43] | – | +0.00 [+0.00, +0.00] | – |
| Rates and RR (bpm, ms, count) | 4 / 1 | 0.02 [0.02, 0.02] | 0.02 [0.02, 0.02] | 0.05 [0.04, 0.06] | +0.00 [+0.00, +0.00] | +0.04 [+0.04, +0.05] (1) |

### P wave presence (agreement with 12SL's P_Found_Global; never bold)

| Method | Records / 12SL records | Coverage % | Agreement % [95 % CI] | Cohen's kappa [95 % CI] | P found %: method / 12SL |
|---|---|---|---|---|---|
| ecg_features_12lead, default delineation (OSET) | 1407 / 1420 | 99.1 | 97.0 [96.1, 97.9] | 0.817 [0.759, 0.866] | 91.3 / 90.8 |
| ecg_features_12lead, per-beat median delineation (OSET) | 1408 / 1420 | 99.2 | 97.0 [96.1, 97.9] | 0.818 [0.762, 0.869] | 91.2 / 90.8 |

## Data

**PTB-XL** 1.0.3 (CC BY 4.0; https://physionet.org/content/ptb-xl/1.0.3/): 12-lead records of 10 s at 500 Hz (`records500`), read in µV. **PTB-XL+** 1.0.1 (CC BY 4.0; https://physionet.org/content/ptb-xl-plus/1.0.1/): `features/12sl_features.csv` (GE 12SL), `features/ecgdeli_features.csv`, `fiducial_points/ecgdeli/` (ECGDeli: its per-lead features and its global points) and `features/feature_description.csv` (the harmonized ids and units). Scored list: `config/splits/ptbxl_patient_v2.json` / validation (1420 records; 12SL rows 1420, ECGDeli rows 1420). History: built 2026-12-23 for this split; no score before

## Reference standard

**GE 12SL's measurements** (second in the reference order: concordance with a commercial program, not truth; there is no cardiologist measurement of these quantities on PTB-XL). 12SL measures each lead on its own median beat; the global intervals are 12SL's global ones. Units, as PTB-XL+ harmonized them: amplitudes mV (Q, S and S' negative), durations ms, axes degrees (−89 to 269), rates bpm; ST_Amp116 (STM), ST_Amp18 (STE) and Tp_Amp are µV in the file although feature_description.csv names mV (their consistent_units_12sl is 1): the unit check below shows their medians beside those of the mV entries. A 12SL value 0 of PR_Int_Global, P_Dur_Global, QRS_Dur_Global, QT_Int_Global, P_DurFull means "not measured" and is no reference value; elsewhere 0 is the size of an absent wave and is scored.

### Unit check (validation rows, non-zero values)

| Entry | 12SL column | PTB-XL+ unit | consistent_units_12sl | Median absolute value | Read as |
|---|---|---|---|---|---|
| PR_Int_Global | PR_Int_Global | ms | 1 | 160 | ms as given |
| P_Dur_Global | P_Dur_Global | ms | 1 | 112 | ms as given |
| QRS_Dur_Global | QRS_Dur_Global | ms | 1 | 92 | ms as given |
| QT_Int_Global | QT_Int_Global | ms | 1 | 394 | ms as given |
| QT_IntBazett_Global | QT_IntBazett_Global | ms | 1 | 429 | ms as given |
| QT_IntFridericia_Global | QT_IntFridericia_Global | ms | 1 | 416 | ms as given |
| QT_IntFramingham_Global | QT_IntFramingham_Global | ms | 1 | 416 | ms as given |
| P_DurFull | P_DurFull_V2 | ms | 1 | 106 | ms as given |
| Q_Dur | Q_Dur_V2 | ms | 1 | 79 | ms as given |
| R_Dur | R_Dur_V2 | ms | 1 | 33 | ms as given |
| S_Dur | S_Dur_V2 | ms | 1 | 55 | ms as given |
| Rp_Dur | Rp_Dur_V2 | ms | 1 | 34 | ms as given |
| P+_Amp | P+_Amp_V2 | mV | 0.001 | 0.048 | mV, size × 1000 → µV |
| P_Amp | P_Amp_V2 | mV | 0.001 | 0.048 | mV, × 1000 → µV |
| Q_Amp | Q_Amp_V2 | mV | -0.001 | 0.996 | mV, depth × 1000 → µV |
| R_Amp | R_Amp_V2 | mV | 0.001 | 0.429 | mV, size × 1000 → µV |
| S_Amp | S_Amp_V2 | mV | -0.001 | 1.142 | mV, depth × 1000 → µV |
| Rp_Amp | Rp_Amp_V2 | mV | 0.001 | 0.239 | mV, size × 1000 → µV |
| Sp_Amp | Sp_Amp_V2 | mV | -0.001 | 0.18 | mV, depth × 1000 → µV |
| QRS_AmpPP | QRS_AmpPP_V2 | mV | 0.001 | 1.61 | mV, × 1000 → µV |
| T_Amp | T_Amp_V2 | mV | 0.001 | 0.356 | mV, × 1000 → µV |
| ST_Amp | ST_Amp_V2 | mV | 0.001 | 0.04 | mV, × 1000 → µV |
| ST_Amp116 | ST_Amp116_V2 | mV | 1 | 87 | µV as given |
| ST_Amp18 | ST_Amp18_V2 | mV | 1 | 136 | µV as given |
| R_AxisFrontal_Global | R_AxisFrontal_Global | degrees | 1 | 36 | deg as given |
| P_AxisFront_Global | P_AxisFront_Global | degrees | 1 | 50 | deg as given |
| T_AxisFront_Global | T_AxisFront_Global | degrees | 1 | 47 | deg as given |
| HR_Ventr_Global | HR_Ventr_Global | bpm | 1 | 72 | bpm as given |
| HR_Atrial_Global | HR_Atrial_Global | bpm | 1 | 71 | bpm as given |
| RR_Mean_Global | RR_Mean_Global | ms | 1 | 836 | ms as given |
| QRS_Count_Global | QRS_Count_Global | integer | 1 | 12 | count as given |

## Methods

Every OSET row: `ecg_features_12lead` on each 500 Hz PTB-XL record (µV, its twelve leads), numpy's random state reset first (`benchmarks/ecg-12lead-measurements/raw.py`). Measurements OSET does not give are listed in the appendix (entry definitions).

**ECGDeli** is a compared method (external, not OSET, never a reference), precomputed by the PTB-XL+ authors and read, never run. It is read in the way that matches 12SL's definitions best, the choice made on training records only: (1) its four global intervals (PR, P duration, QRS duration, QT) come from ECGDeli's own global (multilead) points, `fiducial_points/ecgdeli/<id>_points_global.atr`, the record's interval the median over its beats, with the same loader and definition as ecg-fiducial-points/ptbxl_12sl (`benchmarks/common/external/ecgdeli.py`; chosen on 300 records of the PTB-XL v2 training pool, never on a scored record). 12SL's global intervals are multilead measurements, and ECGDeli's global points are their counterpart; PTB-XL+'s "Global" feature columns of ECGDeli (PRi_max, PWd_max, QRSd_max, QTi_max) are the largest per-lead interval over the leads, a different definition that agreed far worse with 12SL on the training pool, and are not scored. (2) Its per-lead entries (amplitudes, the per-lead P duration) and its RR come from `features/ecgdeli_features.csv` through the ids of `feature_description.csv`, where PTB-XL+ gives ECGDeli the same definition as 12SL (`benchmarks/ecg-12lead-measurements/entries.py`). ECGDeli gives no Framingham-corrected QT from its global points. The other definitions, against 12SL on the scored records: the appendix, "ECGDeli definitions check" (never bold, not a choice).

| Method | Function | Call | Note |
|---|---|---|---|
| ecg_features_12lead, default delineation (OSET) | [`ecg_features_12lead`](../../../../../python/src/oset/ecg/features/ecg_features_12lead.py) ([MATLAB](../../../../../matlab/tools/ecg/features/ecg_features_12lead.m)); points: [`ecg_delineate_fusion_bayes`](../../../../../python/src/oset/ecg/delineation/ecg_delineate_fusion_bayes.py) ([MATLAB](../../../../../matlab/tools/ecg/delineation/ecg_delineate_fusion_bayes.m)) | `ecg_features_12lead(x, fs, leads, defaults)` | every default: the delineation of ecg_delineate_12lead (the 12SL-trained Bayesian fusion), the detectors run; the reference row; training: its default delineation, the Bayesian fusion trained against GE 12SL on the 400 PTB-XL legacy tuning records (no patient of the scored list) |
| ecg_features_12lead, per-beat median delineation (OSET) | [`ecg_features_12lead`](../../../../../python/src/oset/ecg/features/ecg_features_12lead.py) ([MATLAB](../../../../../matlab/tools/ecg/features/ecg_features_12lead.m)); points: [`ecg_delineate_per_beat_median`](../../../../../python/src/oset/ecg/delineation/ecg_delineate_per_beat_median.py) ([MATLAB](../../../../../matlab/tools/ecg/delineation/ecg_delineate_per_beat_median.m)) | `ecg_features_12lead(x, fs, leads, delineate_params={'fiducial_source': 'per_beat_median'})` | untrained delineation (the delineation benchmarks' reference row), every other default |
| ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | ECGDeli (KIT, MATLAB; fiducial points and features precomputed by PTB-XL+ 1.0.1) | outputs precomputed by others, read, never run; source: `ptb-xl-plus fiducial_points/ecgdeli/<id>_points_global.atr (the global intervals) and features/ecgdeli_features.csv (the per-lead entries and RR)`; global: the global intervals from ECGDeli's own global (multilead) points of each beat, the record's interval the median over the beats: the definition of ecg-fiducial-points/ptbxl_12sl (common/external/ecgdeli.py, chosen on the PTB-XL v2 training pool), not PTB-XL+'s Global columns (the maxima over the leads); the per-lead entries and RR through the ids of feature_description.csv, where the definition matches 12SL's; requires PTB-XL+ fiducial_points/ecgdeli, PTB-XL+ features/ecgdeli_features.csv | external, not OSET: a compared method, never a reference |

## Results

Errors: method − 12SL in the entry's unit; the record is the bootstrap unit (B = 4000, seed 0). Paired comparisons with ecg_features_12lead, default delineation (OSET): per entry ΔMAE / SD(12SL) on the keys both give, per family Δ family score on the entries both give; Holm within each table, Benjamini-Hochberg across both (49 tests, 2.5 expected below α = 0.05 by chance). Bold: the paired 95 % interval excludes 0 after Holm adjustment within its table. Per-entry tables: [appendix.md](appendix.md); LaTeX: [tables/headline.tex](tables/headline.tex).

**Identical outputs**: ecg_features_12lead, per-beat median delineation (OSET) = ecg_features_12lead, default delineation (OSET) on P_DurFull, Q_Dur, R_Dur, S_Dur, Rp_Dur, P+_Amp, Q_Amp, R_Amp, S_Amp, Rp_Amp, Sp_Amp, QRS_AmpPP, T_Amp, ST_Amp, ST_Amp116, ST_Amp18, R_AxisFrontal_Global, P_AxisFront_Global, HR_Ventr_Global, RR_Mean_Global, QRS_Count_Global. The default delineation fuses the global points only; its per-lead points are the per-beat median's, so the per-lead entries of the two OSET rows agree exactly.

### Diagnostics

| Method | Records failed | Mean run time per record (s) |
|---|---|---|
| ecg_features_12lead, default delineation (OSET) | 0 | 1.31 |
| ecg_features_12lead, per-beat median delineation (OSET) | 0 | 0.51 |
| ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 0 | – |

## Figures

![Family score (the median over the family's entries of MAE / SD(12SL), the mean absolute error over the spread of 12SL's values: 0 identical, 1 an error as large as the spread) per method, with its 95 % record-bootstrap interval; colour: the method (the same in every section).](figures/family.png)

Family score (the median over the family's entries of MAE / SD(12SL), the mean absolute error over the spread of 12SL's values: 0 identical, 1 an error as large as the spread) per method, with its 95 % record-bootstrap interval; colour: the method (the same in every section).

![MAE / SD(12SL) of the global entries per method, with its 95 % record-bootstrap interval; (≈): an approximate correspondence, not in the family scores.](figures/entries_global.png)

MAE / SD(12SL) of the global entries per method, with its 95 % record-bootstrap interval; (≈): an approximate correspondence, not in the family scores.

![MAE / SD(12SL) of the per-lead entries (pooled) per method, with its 95 % record-bootstrap interval; (≈): an approximate correspondence, not in the family scores.](figures/entries_lead.png)

MAE / SD(12SL) of the per-lead entries (pooled) per method, with its 95 % record-bootstrap interval; (≈): an approximate correspondence, not in the family scores.

![QT interval against GE 12SL: scatter (left) and Bland-Altman (right) per method; bias and 95 % limits of agreement with their record-bootstrap intervals.](figures/agreement_qt_int_global.png)

QT interval against GE 12SL: scatter (left) and Bland-Altman (right) per method; bias and 95 % limits of agreement with their record-bootstrap intervals.

![ST level at the J point against GE 12SL: scatter (left) and Bland-Altman (right) per method; bias and 95 % limits of agreement with their record-bootstrap intervals; the twelve leads pooled.](figures/agreement_st_amp.png)

ST level at the J point against GE 12SL: scatter (left) and Bland-Altman (right) per method; bias and 95 % limits of agreement with their record-bootstrap intervals; the twelve leads pooled.

## Comparison with the ecg-diagnosis test

The ecg-diagnosis project compared its GE measurement dictionary, computed from its own delineation, with the 12SL export (its tools/ptbxl_review_analyze.py, section b): per entry n, bias, SD of the difference, MAE, median |d|, MAE / SD of the reference and r, the per-lead entries pooled, on a sample of PTB-XL records, entries with at least 30 pairs ranked by MAE / SD. Here the same statistics per entry (the appendix) on the frozen by-patient validation list, with the record bootstrap, the coverage (misses counted), paired comparisons and the family scores of protocol_version 2. Its STM and STE entries (QRS offset + RR/16 and + RR/8) have no OSET feature; the nearest ones (J + 40 and J + 80 ms) are the approximate entries.

## Limitations

- 12SL is an algorithm: these numbers are concordance with it, not accuracy.
- The definitions differ in details the entries cannot remove: 12SL's waves are cut at its own baseline on its median beat, OSET's at the level of its QRS onset on its average beat (amplitudes), 12SL's global intervals are its own combination of the leads, ECGDeli's those of its own global points (the median over the beats).
- ECGDeli's features are the PTB-XL+ authors' run, not reproduced here; their ids carry PTB-XL+'s mapping, which can join quantities measured differently (its amplitudes are the signed levels of its fiducial points).
- MAE / SD(12SL) depends on the spread of 12SL's values on the scored keys: a quantity with little spread (a rate, a QRS count) scores poorly for a small error; read the per-entry errors in their units beside it.
- The default delineation (the 12SL-trained Bayesian fusion) was fitted on PTB-XL records against 12SL (no patient of the scored list): its agreement with 12SL is not independent of 12SL.

## References

1. Wagner P, et al. PTB-XL, a large publicly available electrocardiography dataset. Sci Data. 2020;7:154. https://physionet.org/content/ptb-xl/1.0.3/
2. Strodthoff N, et al. PTB-XL+, a comprehensive electrocardiographic feature dataset. Sci Data. 2023;10:279. https://physionet.org/content/ptb-xl-plus/1.0.1/
3. PTB-XL+ 1.0.1 (PhysioNet): doi:10.13026/g6h6-7g88; the article: Strodthoff N, Mehari T, Nagel C, et al. Sci Data. 2023;10:279. doi:10.1038/s41597-023-02153-8.
4. Pilia N, Nagel C, Lenis G, Becker S, Dössel O, Loewe A. ECGdeli - An open source ECG delineation toolbox for MATLAB. SoftwareX. 2021;13:100639. doi:10.1016/j.softx.2020.100639.
5. Benchmark review: 2026-12-20 (OSET development records), items 68-77 and 123-140.
6. Efron B, Tibshirani RJ. An Introduction to the Bootstrap. New York: Chapman & Hall; 1993 (percentile intervals).
7. Holm S. A simple sequentially rejective multiple test procedure. Scand J Stat. 1979;6:65-70.
8. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc B. 1995;57:289-300.
9. Bland JM, Altman DG. Statistical methods for assessing agreement between two methods of clinical measurement. Lancet. 1986;1:307-310.
10. Goldberger AL, et al. PhysioBank, PhysioToolkit, and PhysioNet. Circulation. 2000;101:e215-e220.

## How to reproduce

From the repository root, with oset importable (`PYTHONPATH=python/src`) and the databases under `$OSET_DATA_ROOT` (PhysioNet folder names; see `datasets/test-data/README.md`):

```
OSET_DATA_ROOT=<physionet.org/files> python -m benchmarks.ecg_12lead_measurements.ptbxl_12sl --workers 11
```

Databases: ptbxl, ptbxl_plus. This run took 6.6 min on Apple M2 Max (12 logical CPUs; delineations are cached in `$OSET_BENCH_CACHE`, so a rerun that changes only the scoring takes a fraction of it). Every parameter is in `benchmarks/config/`; the vector PDFs of the figures are written by the same command. Every measurement of this run is archived as `$OSET_BENCH_ARCHIVE/20261224T162447Z_93b9d5c/` (benchmarks/PROTOCOL.md, Stored results); `python -m benchmarks.run_all --from-archive <run folder>` regenerates this report from it without running a method.
