# Sensitivity analysis: the merge of the per-beat points

The per-beat median delineates every beat of the dominant cluster and merges the beats' points by their median. This analysis merges the same points by the mean and by the 20 % trimmed mean (the mean without the floor(0.2 n) lowest and floor(0.2 n) highest of n values). It is not a comparison of new methods; the method and its default are the median.

## Summary

*Uni-G: the University of Glasgow Program, whose measurements PTB-XL+ provides.*

**Merging the same beats by the mean or the 20 % trimmed mean instead of the median changes the RMS error of T end and QT by at most 1.6 ms on every validation list.** Where the 95 % CI excludes 0: the 20 % trimmed mean has a QT interval RMS lower by 0.37 ms (95 % CI 0.05 to 0.73 ms) on PTB-XL (12SL); the 20 % trimmed mean has a QT interval RMS lower by 0.48 ms (95 % CI 0.12 to 0.84 ms) on PTB-XL (Uni-G).

| List (reference) | Measure | Records | Median: RMS (ms) | Mean: ΔRMS (ms) [95 % CI] | 20 % trimmed mean: ΔRMS (ms) [95 % CI] |
|---|---|---|---|---|---|
| LUDB, across leads (cardiologists) | T end | 100 | 31.0 | +0.42 [-0.45, +1.67] | +0.08 [-0.38, +0.76] |
| LUDB, across leads (cardiologists) | QT interval | 100 | 38.3 | -0.13 [-1.38, +1.35] | +0.19 [-0.69, +1.43] |
| LUDB, per lead (cardiologists) | T end | 100 | 22.0 | +0.17 [-0.29, +0.62] | -0.10 [-0.49, +0.29] |
| LUDB, per lead (cardiologists) | QT interval | 100 | 26.0 | +0.04 [-0.46, +0.55] | -0.16 [-0.51, +0.17] |
| QTDB (cardiologist) | T end | 52 | 32.4 | -1.04 [-2.96, +0.60] | -0.27 [-1.22, +0.59] |
| QTDB (cardiologist) | QT interval | 52 | 34.0 | -1.62 [-4.32, +0.32] | -0.80 [-1.95, +0.25] |
| PTB-XL (12SL) | QT interval | 1413 | 17.3 | -0.22 [-0.76, +0.29] | -0.37 [-0.73, -0.05] |
| PTB-XL (Uni-G) | QT interval | 1414 | 16.6 | -0.30 [-0.94, +0.33] | -0.48 [-0.84, -0.12] |

ΔRMS: the merge minus the median, paired on the same beats; negative: the merge has the lower RMS. The intervals resample records (PTB-XL: patients) and are not adjusted for the number of comparisons.

Over every point and interval of the five lists, for the mean the interval lies above 0 in 7 and below 0 in 1 of 41 comparisons, and the largest ΔRMS is +3.43 [+0.47, +7.36] ms (P onset, LUDB, per lead (cardiologists)); for the 20 % trimmed mean the interval lies above 0 in 0 and below 0 in 2 of 41 comparisons, and the largest ΔRMS is +1.37 [-1.10, +5.04] ms (P end, LUDB, across leads (cardiologists)).

## Method

- Outputs: run 20261224T162447Z_93b9d5c, `ecg_delineate_12lead(fiducial_source='per_beat_median')`. Beats cut by the start or the end of the record are included in the clustering (`cluster_exclude_incomplete=False`).
- The archived run holds merged points only; the points of every beat were computed again. The median of these points equals the archived output of the run on 53 of 53 QTDB records, 200 of 200 LUDB records, 1420 of 1420 PTB-XL records.
- The three merges share the majority rule (a wave is merged when at least half of the beats have all its points, else the average beat's wave stands), the rounding to a sample, the order check and every later step: the P-synchrony check, the paced-onset clamp and the matching of beats to the merged points.
- Scores: protocol version 3, 4000 bootstrap resamples of the records (PTB-XL: of the patients). PTB-XL is the validation fold; its test fold is not used.
- ΔRMS uses the beats that both merges score; the RMS of a row uses every beat its merge scores, so ΔRMS can differ from the difference of two rows.

## Beats

The delineated beats of the dominant cluster. A merge is one analyzed window; a QTDB record has several windows, a LUDB or PTB-XL record has one.

| Database | Records | Beats per record: median [IQR], range | Beats per merge: median [IQR], range |
|---|---|---|---|
| QTDB | 53 | 38 [36, 41], 33 to 355 | 10 [9, 12], 3 to 23 |
| LUDB | 200 | 9 [8, 11], 4 to 19 | 9 [8, 11], 4 to 19 |
| PTB-XL | 1420 | 10 [9, 12], 2 to 31 | 10 [9, 12], 2 to 31 |

## QTDB (cardiologist), validation list

| Measure | Merge | Records / n | Bias (ms) | SD (ms) | Robust bias (ms) | Robust SD (ms) | RMS (ms) | ΔRMS from the median (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|---|
| P onset | Median (the method) | 51 / 1646 | +7.2 | 14.7 | +6.0 | 5.9 | 16.4 | reference |
| P onset | Mean | 51 / 1648 | +5.6 | 18.2 | +4.0 | 5.9 | 19.1 | +2.60 [+0.43, +5.26] |
| P onset | 20 % trimmed mean | 51 / 1650 | +6.5 | 15.8 | +8.0 | 5.9 | 17.1 | +0.58 [-0.13, +1.71] |
| P peak | Median (the method) | 51 / 1636 | +8.8 | 16.2 | +4.0 | 5.9 | 18.4 | reference |
| P peak | Mean | 51 / 1641 | +8.1 | 17.8 | +4.0 | 5.9 | 19.5 | -0.31 [-2.02, +1.83] |
| P peak | 20 % trimmed mean | 51 / 1640 | +8.5 | 16.1 | +4.0 | 5.9 | 18.3 | -0.56 [-1.47, +0.45] |
| P end | Median (the method) | 51 / 1646 | -0.9 | 17.3 | +0.0 | 5.9 | 17.4 | reference |
| P end | Mean | 51 / 1648 | -1.5 | 17.0 | +0.0 | 5.9 | 17.1 | -0.36 [-1.56, +0.82] |
| P end | 20 % trimmed mean | 51 / 1650 | -0.9 | 17.4 | +0.0 | 5.9 | 17.4 | -0.02 [-0.19, +0.18] |
| QRS onset | Median (the method) | 53 / 1760 | +1.7 | 10.2 | +4.0 | 5.9 | 10.3 | reference |
| QRS onset | Mean | 53 / 1760 | +0.5 | 10.7 | +2.0 | 3.0 | 10.7 | +0.41 [-0.21, +1.06] |
| QRS onset | 20 % trimmed mean | 53 / 1760 | +1.3 | 10.3 | +4.0 | 5.9 | 10.4 | +0.06 [-0.29, +0.42] |
| QRS end | Median (the method) | 53 / 1760 | +4.1 | 14.1 | +4.0 | 5.9 | 14.7 | reference |
| QRS end | Mean | 53 / 1760 | +4.7 | 14.1 | +8.0 | 8.9 | 14.8 | +0.14 [-0.17, +0.54] |
| QRS end | 20 % trimmed mean | 53 / 1760 | +4.4 | 14.0 | +4.0 | 5.9 | 14.6 | -0.07 [-0.24, +0.10] |
| T peak | Median (the method) | 52 / 1695 | -3.7 | 27.7 | +4.0 | 5.9 | 28.0 | reference |
| T peak | Mean | 52 / 1696 | -3.3 | 26.8 | +4.0 | 5.9 | 27.0 | -1.19 [-3.47, +0.85] |
| T peak | 20 % trimmed mean | 52 / 1696 | -3.8 | 27.9 | +4.0 | 5.9 | 28.2 | -0.02 [-0.25, +0.37] |
| T end | Median (the method) | 52 / 1699 | -7.8 | 31.4 | +0.0 | 13.3 | 32.4 | reference |
| T end | Mean | 52 / 1699 | -7.3 | 30.5 | +0.0 | 14.8 | 31.3 | -1.04 [-2.96, +0.60] |
| T end | 20 % trimmed mean | 52 / 1699 | -7.7 | 31.2 | +0.0 | 14.8 | 32.1 | -0.27 [-1.22, +0.59] |
| PR interval | Median (the method) | 51 / 1646 | -5.4 | 17.3 | -4.0 | 8.9 | 18.1 | reference |
| PR interval | Mean | 51 / 1648 | -4.7 | 19.8 | -4.0 | 11.9 | 20.4 | +2.19 [+0.12, +4.51] |
| PR interval | 20 % trimmed mean | 51 / 1650 | -4.9 | 18.3 | -4.0 | 8.9 | 18.9 | +0.72 [-0.12, +1.95] |
| P duration | Median (the method) | 51 / 1646 | -8.1 | 21.0 | -8.0 | 8.9 | 22.5 | reference |
| P duration | Mean | 51 / 1648 | -7.1 | 21.8 | -8.0 | 11.9 | 22.9 | +0.44 [-0.91, +1.99] |
| P duration | 20 % trimmed mean | 51 / 1650 | -7.3 | 21.4 | -6.0 | 8.9 | 22.6 | +0.17 [-0.37, +0.87] |
| QRS duration | Median (the method) | 53 / 1760 | +2.4 | 17.3 | +4.0 | 11.9 | 17.5 | reference |
| QRS duration | Mean | 53 / 1760 | +4.2 | 18.0 | +4.0 | 11.9 | 18.5 | +1.01 [0.00, +2.19] |
| QRS duration | 20 % trimmed mean | 53 / 1760 | +3.0 | 17.4 | +4.0 | 11.9 | 17.6 | +0.17 [-0.29, +0.70] |
| QT interval | Median (the method) | 52 / 1699 | -9.7 | 32.5 | -6.0 | 14.8 | 34.0 | reference |
| QT interval | Mean | 52 / 1700 | -8.2 | 31.4 | -4.0 | 17.8 | 32.5 | -1.62 [-4.32, +0.32] |
| QT interval | 20 % trimmed mean | 52 / 1700 | -9.4 | 32.0 | -5.0 | 16.3 | 33.3 | -0.80 [-1.95, +0.25] |

## LUDB, across leads (cardiologists), validation list

| Measure | Merge | Records / n | Bias (ms) | SD (ms) | Robust bias (ms) | Robust SD (ms) | RMS (ms) | ΔRMS from the median (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|---|
| P onset | Median (the method) | 85 / 668 | +18.2 | 17.4 | +12.0 | 5.9 | 25.2 | reference |
| P onset | Mean | 85 / 669 | +15.5 | 21.5 | +12.0 | 5.9 | 26.5 | +0.64 [-1.08, +3.27] |
| P onset | 20 % trimmed mean | 85 / 668 | +17.1 | 19.2 | +12.0 | 5.9 | 25.7 | +0.50 [-0.42, +2.09] |
| P peak | Median (the method) | 85 / 670 | +8.1 | 9.8 | +6.0 | 3.0 | 12.7 | reference |
| P peak | Mean | 85 / 670 | +5.9 | 13.6 | +6.0 | 4.4 | 14.8 | +2.07 [-1.68, +7.63] |
| P peak | 20 % trimmed mean | 85 / 670 | +7.0 | 11.9 | +6.0 | 3.0 | 13.8 | +1.02 [-1.53, +5.00] |
| P end | Median (the method) | 85 / 670 | -13.7 | 14.5 | -10.0 | 7.4 | 19.9 | reference |
| P end | Mean | 85 / 670 | -15.7 | 16.3 | -11.0 | 7.4 | 22.7 | +2.71 [-0.61, +7.56] |
| P end | 20 % trimmed mean | 85 / 670 | -14.6 | 15.5 | -10.0 | 8.9 | 21.3 | +1.37 [-1.10, +5.04] |
| QRS onset | Median (the method) | 100 / 907 | +9.4 | 11.2 | +10.0 | 5.9 | 14.7 | reference |
| QRS onset | Mean | 100 / 907 | +7.5 | 12.7 | +9.0 | 5.9 | 14.7 | +0.05 [-1.22, +1.98] |
| QRS onset | 20 % trimmed mean | 100 / 907 | +8.6 | 12.5 | +10.0 | 5.9 | 15.2 | +0.52 [-0.51, +2.29] |
| QRS end | Median (the method) | 100 / 907 | -13.3 | 10.2 | -11.5 | 6.7 | 16.8 | reference |
| QRS end | Mean | 100 / 907 | -12.8 | 10.3 | -10.0 | 5.9 | 16.4 | -0.33 [-0.61, -0.08] |
| QRS end | 20 % trimmed mean | 100 / 907 | -13.2 | 10.3 | -11.5 | 6.7 | 16.7 | -0.05 [-0.27, +0.14] |
| T peak | Median (the method) | 100 / 810 | -3.4 | 10.1 | -1.5 | 3.7 | 10.6 | reference |
| T peak | Mean | 100 / 810 | -3.9 | 10.4 | -2.0 | 3.0 | 11.2 | +0.52 [-1.26, +2.79] |
| T peak | 20 % trimmed mean | 100 / 810 | -3.7 | 9.7 | -2.0 | 4.4 | 10.4 | -0.26 [-1.46, +0.95] |
| T end | Median (the method) | 100 / 805 | -17.0 | 25.9 | -9.0 | 8.2 | 31.0 | reference |
| T end | Mean | 100 / 805 | -16.7 | 26.6 | -10.0 | 8.9 | 31.4 | +0.42 [-0.45, +1.67] |
| T end | 20 % trimmed mean | 100 / 805 | -17.0 | 26.0 | -9.0 | 9.6 | 31.1 | +0.08 [-0.38, +0.76] |
| PR interval | Median (the method) | 85 / 669 | -7.6 | 19.1 | -2.0 | 8.9 | 20.5 | reference |
| PR interval | Mean | 85 / 669 | -6.5 | 19.9 | -2.0 | 8.9 | 20.9 | +0.37 [-0.55, +1.31] |
| PR interval | 20 % trimmed mean | 85 / 669 | -7.3 | 19.3 | -2.0 | 8.9 | 20.6 | +0.12 [-0.27, +0.46] |
| P duration | Median (the method) | 85 / 666 | -31.6 | 22.5 | -26.0 | 11.9 | 38.8 | reference |
| P duration | Mean | 85 / 666 | -30.6 | 23.0 | -24.0 | 14.8 | 38.3 | -0.46 [-1.48, +0.53] |
| P duration | 20 % trimmed mean | 85 / 666 | -31.4 | 22.4 | -25.0 | 13.3 | 38.5 | -0.23 [-1.11, +0.53] |
| QRS duration | Median (the method) | 100 / 907 | -22.7 | 16.7 | -22.0 | 11.9 | 28.2 | reference |
| QRS duration | Mean | 100 / 907 | -20.4 | 18.2 | -19.5 | 9.6 | 27.3 | -0.83 [-1.85, +0.49] |
| QRS duration | 20 % trimmed mean | 100 / 907 | -21.8 | 18.1 | -20.5 | 9.6 | 28.3 | +0.11 [-0.61, +1.34] |
| QT interval | Median (the method) | 100 / 803 | -26.2 | 28.0 | -20.0 | 11.9 | 38.3 | reference |
| QT interval | Mean | 100 / 803 | -23.9 | 29.7 | -18.0 | 11.9 | 38.2 | -0.13 [-1.38, +1.35] |
| QT interval | 20 % trimmed mean | 100 / 803 | -25.2 | 29.1 | -19.0 | 10.4 | 38.5 | +0.19 [-0.69, +1.43] |

## LUDB, across leads (cardiologists), every record (development included)

| Measure | Merge | Records / n | Bias (ms) | SD (ms) | Robust bias (ms) | Robust SD (ms) | RMS (ms) | ΔRMS from the median (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|---|
| P onset | Median (the method) | 174 / 1377 | +16.9 | 17.6 | +12.0 | 5.9 | 24.4 | reference |
| P onset | Mean | 174 / 1377 | +14.4 | 19.7 | +12.0 | 6.7 | 24.4 | -0.10 [-1.09, +1.32] |
| P onset | 20 % trimmed mean | 174 / 1377 | +16.1 | 18.4 | +12.0 | 5.9 | 24.4 | +0.08 [-0.46, +0.94] |
| P peak | Median (the method) | 174 / 1380 | +7.0 | 11.1 | +5.0 | 4.4 | 13.2 | reference |
| P peak | Mean | 174 / 1379 | +5.5 | 13.0 | +5.0 | 4.4 | 14.1 | +0.95 [-1.36, +4.10] |
| P peak | 20 % trimmed mean | 174 / 1380 | +6.6 | 11.6 | +5.5 | 5.2 | 13.3 | +0.14 [-1.34, +2.23] |
| P end | Median (the method) | 174 / 1379 | -13.1 | 13.6 | -10.0 | 8.9 | 18.8 | reference |
| P end | Mean | 174 / 1378 | -14.5 | 15.0 | -10.5 | 9.6 | 20.9 | +2.07 [+0.14, +4.76] |
| P end | 20 % trimmed mean | 174 / 1379 | -13.5 | 14.0 | -10.0 | 8.9 | 19.4 | +0.61 [-0.69, +2.48] |
| QRS onset | Median (the method) | 200 / 1832 | +9.0 | 12.0 | +10.0 | 5.9 | 15.0 | reference |
| QRS onset | Mean | 200 / 1832 | +7.5 | 12.2 | +8.0 | 5.9 | 14.4 | -0.63 [-1.44, +0.43] |
| QRS onset | 20 % trimmed mean | 200 / 1832 | +8.5 | 12.0 | +10.0 | 5.9 | 14.7 | -0.24 [-1.04, +0.81] |
| QRS end | Median (the method) | 200 / 1832 | -12.9 | 10.2 | -11.0 | 7.4 | 16.5 | reference |
| QRS end | Mean | 200 / 1832 | -12.5 | 10.2 | -10.0 | 5.9 | 16.1 | -0.36 [-0.55, -0.19] |
| QRS end | 20 % trimmed mean | 200 / 1832 | -12.8 | 10.2 | -11.0 | 7.4 | 16.4 | -0.11 [-0.24, +0.00] |
| T peak | Median (the method) | 199 / 1629 | -3.0 | 10.4 | -1.0 | 4.4 | 10.8 | reference |
| T peak | Mean | 199 / 1631 | -3.2 | 11.4 | -2.0 | 4.4 | 11.8 | +0.83 [-0.29, +2.07] |
| T peak | 20 % trimmed mean | 199 / 1630 | -3.1 | 10.2 | -2.0 | 5.9 | 10.7 | -0.17 [-0.82, +0.42] |
| T end | Median (the method) | 199 / 1622 | -16.2 | 24.4 | -8.0 | 10.4 | 29.4 | reference |
| T end | Mean | 199 / 1624 | -16.1 | 25.5 | -8.0 | 10.4 | 30.2 | +0.70 [+0.04, +1.51] |
| T end | 20 % trimmed mean | 199 / 1624 | -16.3 | 25.0 | -8.0 | 10.4 | 29.8 | +0.27 [-0.11, +0.70] |
| PR interval | Median (the method) | 174 / 1378 | -7.0 | 18.8 | -4.0 | 10.4 | 20.0 | reference |
| PR interval | Mean | 174 / 1377 | -6.0 | 18.9 | -2.5 | 9.6 | 19.8 | -0.07 [-0.72, +0.56] |
| PR interval | 20 % trimmed mean | 174 / 1378 | -6.8 | 18.8 | -4.0 | 8.9 | 20.0 | -0.04 [-0.48, +0.31] |
| P duration | Median (the method) | 174 / 1375 | -29.9 | 22.0 | -25.0 | 13.3 | 37.1 | reference |
| P duration | Mean | 174 / 1374 | -28.8 | 22.0 | -22.5 | 14.1 | 36.2 | -0.72 [-1.40, -0.05] |
| P duration | 20 % trimmed mean | 174 / 1375 | -29.5 | 21.9 | -24.0 | 13.3 | 36.7 | -0.36 [-0.89, +0.10] |
| QRS duration | Median (the method) | 200 / 1832 | -22.0 | 17.0 | -20.5 | 10.4 | 27.8 | reference |
| QRS duration | Mean | 200 / 1832 | -20.0 | 17.4 | -19.0 | 10.4 | 26.6 | -1.18 [-1.79, -0.51] |
| QRS duration | 20 % trimmed mean | 200 / 1832 | -21.3 | 17.3 | -20.0 | 8.9 | 27.5 | -0.30 [-0.77, +0.34] |
| QT interval | Median (the method) | 199 / 1619 | -25.1 | 26.5 | -20.0 | 14.8 | 36.4 | reference |
| QT interval | Mean | 199 / 1622 | -23.6 | 27.9 | -18.0 | 14.8 | 36.5 | -0.20 [-1.01, +0.65] |
| QT interval | 20 % trimmed mean | 199 / 1620 | -24.6 | 27.0 | -19.0 | 13.3 | 36.5 | +0.08 [-0.46, +0.73] |

## LUDB, per lead (cardiologists), validation list

| Measure | Merge | Records / n | Bias (ms) | SD (ms) | Robust bias (ms) | Robust SD (ms) | RMS (ms) | ΔRMS from the median (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|---|
| P onset | Median (the method) | 85 / 7944 | +0.4 | 16.2 | +0.0 | 3.0 | 16.2 | reference |
| P onset | Mean | 85 / 7944 | -2.1 | 19.5 | +0.0 | 5.9 | 19.6 | +3.43 [+0.47, +7.36] |
| P onset | 20 % trimmed mean | 85 / 7944 | -0.5 | 17.5 | +0.0 | 3.0 | 17.5 | +1.32 [-0.27, +3.97] |
| P peak | Median (the method) | 85 / 7947 | +1.9 | 12.9 | +2.0 | 0.0 | 13.0 | reference |
| P peak | Mean | 85 / 7947 | -0.4 | 15.7 | +2.0 | 0.0 | 15.7 | +2.69 [-0.41, +7.04] |
| P peak | 20 % trimmed mean | 85 / 7947 | +1.0 | 13.9 | +2.0 | 0.0 | 13.9 | +0.91 [-1.00, +3.97] |
| P end | Median (the method) | 85 / 7947 | +1.0 | 16.5 | +0.0 | 5.9 | 16.5 | reference |
| P end | Mean | 85 / 7947 | -0.9 | 17.6 | +0.0 | 5.9 | 17.6 | +1.14 [-1.56, +5.08] |
| P end | 20 % trimmed mean | 85 / 7947 | +0.4 | 17.2 | +0.0 | 5.9 | 17.2 | +0.70 [-0.80, +3.13] |
| QRS onset | Median (the method) | 100 / 10477 | +1.5 | 12.7 | +2.0 | 3.0 | 12.8 | reference |
| QRS onset | Mean | 100 / 10477 | +1.3 | 12.4 | +2.0 | 3.0 | 12.5 | -0.30 [-0.82, +0.13] |
| QRS onset | 20 % trimmed mean | 100 / 10477 | +1.4 | 12.4 | +2.0 | 3.0 | 12.5 | -0.23 [-0.53, +0.01] |
| QRS end | Median (the method) | 100 / 10476 | +0.2 | 11.6 | +0.0 | 3.0 | 11.6 | reference |
| QRS end | Mean | 100 / 10476 | +0.2 | 11.8 | +0.0 | 3.0 | 11.8 | +0.14 [-0.16, +0.53] |
| QRS end | 20 % trimmed mean | 100 / 10476 | +0.1 | 11.7 | +0.0 | 3.0 | 11.7 | +0.04 [-0.14, +0.31] |
| T peak | Median (the method) | 100 / 8852 | +0.3 | 19.5 | +0.5 | 2.2 | 19.5 | reference |
| T peak | Mean | 100 / 8869 | -0.7 | 20.0 | +0.0 | 3.0 | 20.0 | -0.23 [-0.87, +0.50] |
| T peak | 20 % trimmed mean | 100 / 8869 | -0.4 | 20.0 | +0.0 | 3.0 | 20.0 | -0.25 [-0.74, +0.32] |
| T end | Median (the method) | 100 / 8856 | -0.5 | 22.0 | +0.0 | 4.4 | 22.0 | reference |
| T end | Mean | 100 / 8863 | -0.9 | 22.4 | +0.0 | 4.4 | 22.4 | +0.17 [-0.29, +0.62] |
| T end | 20 % trimmed mean | 100 / 8865 | -0.8 | 22.2 | +0.0 | 5.9 | 22.3 | -0.10 [-0.49, +0.29] |
| PR interval | Median (the method) | 85 / 7944 | +2.4 | 17.9 | +2.0 | 4.4 | 18.1 | reference |
| PR interval | Mean | 85 / 7945 | +4.6 | 20.5 | +2.0 | 5.9 | 21.0 | +2.88 [+0.40, +5.98] |
| PR interval | 20 % trimmed mean | 85 / 7944 | +3.2 | 18.7 | +2.0 | 4.4 | 19.0 | +0.92 [-0.30, +2.92] |
| P duration | Median (the method) | 85 / 7944 | +0.7 | 20.6 | +0.0 | 8.9 | 20.6 | reference |
| P duration | Mean | 85 / 7944 | +1.2 | 20.3 | +0.0 | 8.9 | 20.3 | -0.28 [-1.27, +0.90] |
| P duration | 20 % trimmed mean | 85 / 7944 | +0.9 | 20.3 | +0.0 | 8.9 | 20.3 | -0.25 [-0.72, +0.31] |
| QRS duration | Median (the method) | 100 / 10477 | -1.2 | 17.9 | -4.0 | 5.9 | 17.9 | reference |
| QRS duration | Mean | 100 / 10477 | -1.1 | 17.7 | -2.0 | 5.9 | 17.7 | -0.22 [-0.85, +0.40] |
| QRS duration | 20 % trimmed mean | 100 / 10477 | -1.3 | 17.6 | -2.0 | 5.9 | 17.6 | -0.29 [-0.66, +0.06] |
| QT interval | Median (the method) | 100 / 8855 | -2.1 | 25.9 | -2.0 | 5.9 | 26.0 | reference |
| QT interval | Mean | 100 / 8864 | -2.3 | 26.2 | -2.0 | 5.9 | 26.3 | +0.04 [-0.46, +0.55] |
| QT interval | 20 % trimmed mean | 100 / 8865 | -2.3 | 26.0 | -2.0 | 5.9 | 26.1 | -0.16 [-0.51, +0.17] |

## LUDB, per lead (cardiologists), every record (development included)

| Measure | Merge | Records / n | Bias (ms) | SD (ms) | Robust bias (ms) | Robust SD (ms) | RMS (ms) | ΔRMS from the median (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|---|
| P onset | Median (the method) | 174 / 16405 | -0.4 | 17.0 | +0.0 | 3.0 | 17.0 | reference |
| P onset | Mean | 174 / 16405 | -2.3 | 19.1 | +0.0 | 5.9 | 19.2 | +2.27 [+0.64, +4.41] |
| P onset | 20 % trimmed mean | 174 / 16405 | -0.8 | 17.4 | +0.0 | 3.0 | 17.4 | +0.46 [-0.64, +1.99] |
| P peak | Median (the method) | 174 / 16409 | +1.6 | 13.3 | +2.0 | 0.0 | 13.4 | reference |
| P peak | Mean | 174 / 16409 | -0.5 | 15.5 | +2.0 | 0.7 | 15.5 | +2.04 [+0.29, +4.46] |
| P peak | 20 % trimmed mean | 174 / 16409 | +1.1 | 13.7 | +2.0 | 0.0 | 13.7 | +0.26 [-0.72, +1.89] |
| P end | Median (the method) | 174 / 16408 | +1.4 | 16.3 | +0.0 | 4.4 | 16.4 | reference |
| P end | Mean | 174 / 16408 | -0.2 | 17.0 | +0.0 | 5.9 | 17.0 | +0.63 [-0.88, +2.88] |
| P end | 20 % trimmed mean | 174 / 16408 | +1.1 | 16.5 | +0.0 | 4.4 | 16.5 | +0.08 [-0.71, +1.36] |
| QRS onset | Median (the method) | 200 / 21247 | +1.8 | 11.4 | +2.0 | 3.0 | 11.5 | reference |
| QRS onset | Mean | 200 / 21247 | +1.6 | 11.3 | +2.0 | 3.0 | 11.4 | -0.16 [-0.51, +0.20] |
| QRS onset | 20 % trimmed mean | 200 / 21247 | +1.7 | 11.3 | +2.0 | 3.0 | 11.4 | -0.12 [-0.37, +0.16] |
| QRS end | Median (the method) | 200 / 21246 | +0.6 | 11.5 | +0.0 | 3.0 | 11.5 | reference |
| QRS end | Mean | 200 / 21246 | +0.6 | 11.4 | +1.0 | 3.0 | 11.4 | -0.07 [-0.24, +0.16] |
| QRS end | 20 % trimmed mean | 200 / 21246 | +0.5 | 11.4 | +0.5 | 3.7 | 11.4 | -0.05 [-0.16, +0.11] |
| T peak | Median (the method) | 200 / 17820 | +0.4 | 20.2 | +2.0 | 3.0 | 20.2 | reference |
| T peak | Mean | 200 / 17844 | -0.2 | 20.0 | +1.0 | 1.5 | 20.0 | -0.62 [-1.31, +0.06] |
| T peak | 20 % trimmed mean | 200 / 17839 | -0.1 | 20.0 | +1.0 | 1.5 | 20.0 | -0.61 [-1.08, -0.14] |
| T end | Median (the method) | 200 / 17818 | +0.0 | 21.6 | +0.0 | 5.9 | 21.6 | reference |
| T end | Mean | 200 / 17834 | -0.2 | 22.0 | +0.0 | 5.9 | 22.0 | +0.22 [-0.19, +0.62] |
| T end | 20 % trimmed mean | 200 / 17834 | -0.1 | 21.7 | +0.0 | 5.9 | 21.7 | -0.12 [-0.41, +0.16] |
| PR interval | Median (the method) | 174 / 16405 | +3.0 | 18.6 | +2.0 | 4.4 | 18.8 | reference |
| PR interval | Mean | 174 / 16406 | +4.7 | 20.3 | +2.0 | 5.9 | 20.9 | +2.04 [+0.64, +3.73] |
| PR interval | 20 % trimmed mean | 174 / 16405 | +3.4 | 18.8 | +2.0 | 4.4 | 19.1 | +0.31 [-0.51, +1.45] |
| P duration | Median (the method) | 174 / 16406 | +1.8 | 20.2 | +0.0 | 8.9 | 20.2 | reference |
| P duration | Mean | 174 / 16406 | +2.1 | 20.0 | +1.0 | 7.4 | 20.1 | -0.14 [-0.75, +0.54] |
| P duration | 20 % trimmed mean | 174 / 16406 | +1.9 | 19.8 | +1.0 | 7.4 | 19.9 | -0.31 [-0.62, +0.03] |
| QRS duration | Median (the method) | 200 / 21247 | -1.2 | 16.8 | -2.0 | 5.9 | 16.8 | reference |
| QRS duration | Mean | 200 / 21247 | -1.0 | 16.6 | -2.0 | 5.9 | 16.7 | -0.16 [-0.58, +0.23] |
| QRS duration | 20 % trimmed mean | 200 / 21247 | -1.2 | 16.6 | -2.0 | 5.9 | 16.7 | -0.14 [-0.41, +0.14] |
| QT interval | Median (the method) | 200 / 17813 | -1.8 | 24.6 | -2.0 | 5.9 | 24.7 | reference |
| QT interval | Mean | 200 / 17832 | -1.8 | 25.0 | -2.0 | 5.9 | 25.0 | +0.12 [-0.30, +0.51] |
| QT interval | 20 % trimmed mean | 200 / 17830 | -1.9 | 24.7 | -2.0 | 5.9 | 24.8 | -0.15 [-0.43, +0.11] |

## PTB-XL (12SL), validation list

| Measure | Merge | Records / n | Bias (ms) | SD (ms) | Robust bias (ms) | Robust SD (ms) | RMS (ms) | ΔRMS from the median (ms) [95 % CI] | ΔRMS from the fusion (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|---|---|
| PR interval | Median (the method) | 1277 / 1277 | +1.4 | 12.1 | +2.0 | 5.9 | 12.2 | reference | +0.40 [+0.13, +0.66] |
| PR interval | Mean | 1277 / 1277 | +2.7 | 12.8 | +2.0 | 8.9 | 13.1 | +0.90 [-0.36, +1.96] | +1.31 [+0.03, +2.40] |
| PR interval | 20 % trimmed mean | 1276 / 1276 | +1.9 | 11.9 | +2.0 | 5.9 | 12.1 | +0.05 [-0.89, +0.80] | +0.46 [-0.56, +1.31] |
| P duration | Median (the method) | 1274 / 1274 | -2.6 | 16.5 | -4.0 | 8.9 | 16.7 | reference | +0.47 [+0.24, +0.69] |
| P duration | Mean | 1274 / 1274 | -0.9 | 16.4 | -2.0 | 11.9 | 16.5 | -0.17 [-1.01, +0.62] | +0.31 [-0.59, +1.17] |
| P duration | 20 % trimmed mean | 1273 / 1273 | -2.0 | 16.0 | -4.0 | 8.9 | 16.2 | -0.43 [-1.05, +0.14] | +0.05 [-0.62, +0.67] |
| QRS duration | Median (the method) | 1420 / 1420 | +1.0 | 8.9 | +0.0 | 5.9 | 9.0 | reference | +1.23 [+0.41, +2.44] |
| QRS duration | Mean | 1420 / 1420 | +2.3 | 10.2 | +2.0 | 5.9 | 10.5 | +1.48 [+0.88, +2.07] | +2.71 [+1.94, +3.63] |
| QRS duration | 20 % trimmed mean | 1420 / 1420 | +1.3 | 9.1 | +0.0 | 5.9 | 9.2 | +0.20 [-0.15, +0.50] | +1.43 [+0.63, +2.55] |
| QT interval | Median (the method) | 1413 / 1413 | +2.3 | 17.1 | +0.0 | 8.9 | 17.3 | reference | +1.83 [+1.06, +2.62] |
| QT interval | Mean | 1413 / 1413 | +3.4 | 16.7 | +2.0 | 11.9 | 17.1 | -0.22 [-0.76, +0.29] | +1.61 [+0.71, +2.46] |
| QT interval | 20 % trimmed mean | 1413 / 1413 | +2.5 | 16.7 | +0.0 | 8.9 | 16.9 | -0.37 [-0.73, -0.05] | +1.46 [+0.65, +2.24] |

The fusion is the Bayesian fusion fitted to 12SL, the reference row of this list, from its archived outputs.

## PTB-XL (Uni-G), validation list

| Measure | Merge | Records / n | Bias (ms) | SD (ms) | Robust bias (ms) | Robust SD (ms) | RMS (ms) | ΔRMS from the median (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|---|
| PR interval | Median (the method) | 1267 / 1267 | +5.6 | 15.0 | +2.0 | 5.9 | 16.0 | reference |
| PR interval | Mean | 1267 / 1267 | +6.7 | 15.7 | +4.0 | 8.9 | 17.1 | +0.91 [+0.14, +1.65] |
| PR interval | 20 % trimmed mean | 1268 / 1268 | +6.0 | 15.4 | +2.0 | 5.9 | 16.5 | +0.32 [-0.26, +0.90] |
| P duration | Median (the method) | 1267 / 1267 | -2.1 | 17.7 | -6.0 | 8.9 | 17.9 | reference |
| P duration | Mean | 1268 / 1268 | -0.4 | 18.2 | -4.0 | 8.9 | 18.2 | -0.11 [-0.84, +0.58] |
| P duration | 20 % trimmed mean | 1268 / 1268 | -1.5 | 17.7 | -6.0 | 8.9 | 17.7 | -0.21 [-0.76, +0.33] |
| QRS duration | Median (the method) | 1418 / 1418 | -1.0 | 8.7 | -2.0 | 5.9 | 8.8 | reference |
| QRS duration | Mean | 1418 / 1418 | +0.3 | 9.9 | +0.0 | 5.9 | 9.9 | +1.13 [+0.71, +1.56] |
| QRS duration | 20 % trimmed mean | 1418 / 1418 | -0.7 | 8.8 | -2.0 | 5.9 | 8.8 | +0.07 [-0.28, +0.36] |
| QT interval | Median (the method) | 1414 / 1414 | +1.9 | 16.5 | -2.0 | 11.9 | 16.6 | reference |
| QT interval | Mean | 1414 / 1414 | +3.0 | 16.0 | +0.0 | 11.9 | 16.3 | -0.30 [-0.94, +0.33] |
| QT interval | 20 % trimmed mean | 1414 / 1414 | +2.1 | 16.0 | +0.0 | 11.9 | 16.1 | -0.48 [-0.84, -0.12] |

## Reproduce

```bash
python -m benchmarks.ecg_fiducial_points.per_beat_merge delineate --store STORE --run RUN_DIR
python -m benchmarks.ecg_fiducial_points.per_beat_merge verify --store STORE --run RUN_DIR
python -m benchmarks.ecg_fiducial_points.per_beat_merge score --store STORE --run RUN_DIR
```

`STORE` keeps the per-beat points, one file per record, outside the archived run `RUN_DIR`, which is only read.
