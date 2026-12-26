# ECGDeli: the global interval definitions

Appendix of [the report](report.md).

How a global interval is derived from ECGDeli's points changes its agreement with the University of Glasgow Program (Uni-G). The definitions (benchmarks/common/external/ecgdeli.py):

- **global_file**: ECGDeli's own global (multilead) points of each beat (per beat, the median over the leads); the median over the beats (the definition scored).
- **extremes**: per beat, the earliest onset and the latest end over the 12 leads' own points; the median over the beats.
- **ptbxl_plus_global**: the PTB-XL+ 'Global' feature (the largest per-lead interval over the 12 leads: PRi_max, PWd_max, QRSd_max, QTi_max).

The scored definition, global_file, was chosen on 300 records of the PTB-XL v2 training pool (never on a scored record; `python -m benchmarks.common.external.ecgdeli`); the table shows the three on the scored list for transparency only: not ranked, never bold, and not a choice made on these records.

| Interval | Definition | Records with a value | Pairs with Uni-G | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|
| PR interval | global_file (scored) | 1420 / 1420 | 1292 | +6.0 [+6.0, +6.0] | 8.9 [8.9, 8.9] | 16.7 [15.1, 18.3] |
| PR interval | extremes | 1420 / 1420 | 1292 | +41.0 [+39.0, +42.0] | 28.2 [26.7, 30.4] | 55.9 [53.6, 58.4] |
| PR interval | ptbxl_plus_global | 1420 / 1420 | 1292 | +105.5 [+104.0, +106.0] | 23.0 [20.8, 23.7] | 113.5 [111.7, 115.3] |
| P duration | global_file (scored) | 1406 / 1420 | 1279 | +27.0 [+26.0, +28.0] | 10.4 [10.4, 11.9] | 33.9 [32.7, 35.1] |
| P duration | extremes | 1420 / 1420 | 1292 | +98.0 [+96.0, +100.0] | 29.7 [26.7, 32.6] | 110.3 [107.7, 113.0] |
| P duration | ptbxl_plus_global | 1420 / 1420 | 1292 | +79.0 [+78.0, +80.0] | 28.2 [25.2, 29.7] | 91.1 [88.8, 93.3] |
| QRS duration | global_file (scored) | 1420 / 1420 | 1420 | +26.0 [+26.0, +28.0] | 11.9 [11.9, 14.8] | 30.4 [29.6, 31.2] |
| QRS duration | extremes | 1420 / 1420 | 1420 | +83.0 [+82.0, +84.0] | 16.3 [16.3, 17.8] | 84.5 [83.6, 85.4] |
| QRS duration | ptbxl_plus_global | 1420 / 1420 | 1420 | +64.0 [+63.0, +64.0] | 13.3 [11.9, 14.8] | 65.0 [64.2, 65.9] |
| QT interval | global_file (scored) | 1420 / 1420 | 1420 | +8.0 [+6.0, +11.0] | 25.2 [23.0, 29.7] | 53.5 [50.5, 56.3] |
| QT interval | extremes | 1420 / 1420 | 1420 | +153.0 [+148.0, +158.0] | 59.3 [56.3, 63.0] | 172.9 [169.0, 176.8] |
| QT interval | ptbxl_plus_global | 1420 / 1420 | 1420 | +108.0 [+104.0, +112.0] | 59.3 [56.3, 64.5] | 128.6 [125.0, 132.2] |

LaTeX: [ecgdeli.tex](ecgdeli.tex).
