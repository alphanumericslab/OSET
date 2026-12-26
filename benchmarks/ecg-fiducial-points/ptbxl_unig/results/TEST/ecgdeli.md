# ECGDeli: the global interval definitions

Appendix of [the report](report.md).

How a global interval is derived from ECGDeli's points changes its agreement with the University of Glasgow Program (Uni-G). The definitions (benchmarks/common/external/ecgdeli.py):

- **global_file**: ECGDeli's own global (multilead) points of each beat (per beat, the median over the leads); the median over the beats (the definition scored).
- **extremes**: per beat, the earliest onset and the latest end over the 12 leads' own points; the median over the beats.
- **ptbxl_plus_global**: the PTB-XL+ 'Global' feature (the largest per-lead interval over the 12 leads: PRi_max, PWd_max, QRSd_max, QTi_max).

The scored definition, global_file, was chosen on 300 records of the PTB-XL v2 training pool (never on a scored record; `python -m benchmarks.common.external.ecgdeli`); the table shows the three on the scored list for transparency only: not ranked, never bold, and not a choice made on these records.

| Interval | Definition | Records with a value | Pairs with Uni-G | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|
| PR interval | global_file (scored) | 1341 / 1341 | 1212 | +6.0 [+4.0, +6.0] | 8.9 [7.4, 8.9] | 14.7 [13.5, 15.8] |
| PR interval | extremes | 1341 / 1341 | 1212 | +41.0 [+38.0, +42.0] | 28.2 [26.7, 29.7] | 54.9 [52.6, 57.3] |
| PR interval | ptbxl_plus_global | 1341 / 1341 | 1212 | +104.0 [+103.0, +106.0] | 20.8 [17.8, 22.2] | 112.7 [110.9, 114.7] |
| P duration | global_file (scored) | 1329 / 1341 | 1200 | +27.0 [+26.0, +28.0] | 10.4 [8.9, 11.9] | 32.8 [31.6, 34.0] |
| P duration | extremes | 1341 / 1341 | 1212 | +96.5 [+94.0, +99.0] | 27.4 [26.7, 29.7] | 109.5 [106.9, 112.2] |
| P duration | ptbxl_plus_global | 1341 / 1341 | 1212 | +80.0 [+79.0, +82.0] | 26.7 [25.2, 29.7] | 91.3 [88.9, 93.7] |
| QRS duration | global_file (scored) | 1341 / 1341 | 1341 | +26.0 [+26.0, +28.0] | 13.3 [11.9, 14.8] | 30.3 [29.6, 31.1] |
| QRS duration | extremes | 1341 / 1341 | 1341 | +82.0 [+82.0, +84.0] | 14.8 [14.8, 17.8] | 84.2 [83.3, 85.0] |
| QRS duration | ptbxl_plus_global | 1341 / 1341 | 1341 | +63.0 [+62.0, +64.0] | 13.3 [11.9, 13.3] | 64.5 [63.7, 65.3] |
| QT interval | global_file (scored) | 1341 / 1341 | 1341 | +6.0 [+5.0, +8.0] | 20.8 [20.8, 23.7] | 50.9 [48.0, 53.9] |
| QT interval | extremes | 1341 / 1341 | 1341 | +154.0 [+151.0, +158.0] | 56.3 [53.4, 60.8] | 170.2 [166.9, 173.6] |
| QT interval | ptbxl_plus_global | 1341 / 1341 | 1341 | +108.0 [+104.0, +112.0] | 56.3 [53.4, 60.8] | 125.9 [122.7, 129.2] |

LaTeX: [ecgdeli.tex](ecgdeli.tex).
