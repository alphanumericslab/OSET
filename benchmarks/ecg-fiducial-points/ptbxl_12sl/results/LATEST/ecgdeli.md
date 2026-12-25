# ECGDeli: the global interval definitions

Appendix of [the report](report.md).

How a global interval is derived from ECGDeli's points changes its agreement with 12SL. The definitions (benchmarks/common/external/ecgdeli.py):

- **global_file**: ECGDeli's own global (multilead) points of each beat (per beat, the median over the leads); the median over the beats (the definition scored).
- **extremes**: per beat, the earliest onset and the latest end over the 12 leads' own points; the median over the beats.
- **ptbxl_plus_global**: the PTB-XL+ 'Global' feature (the largest per-lead interval over the 12 leads: PRi_max, PWd_max, QRSd_max, QTi_max).

The scored definition, global_file, was chosen on 300 records of the PTB-XL v2 training pool (never on a scored record; `python -m benchmarks.common.external.ecgdeli`); the table shows the three on the scored list for transparency only: not ranked, never bold, and not a choice made on these records.

| Interval | Definition | Records with a value | Pairs with 12SL | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|
| PR interval | global_file (scored) | 1420 / 1420 | 1298 | +4.0 [+2.0, +4.0] | 10.4 [8.9, 11.9] | 15.0 [13.2, 17.2] |
| PR interval | extremes | 1420 / 1420 | 1298 | +38.0 [+36.0, +40.0] | 29.7 [26.7, 31.1] | 53.3 [50.6, 56.0] |
| PR interval | ptbxl_plus_global | 1420 / 1420 | 1298 | +102.0 [+100.0, +103.0] | 23.7 [20.8, 23.7] | 109.9 [108.1, 111.8] |
| P duration | global_file (scored) | 1406 / 1420 | 1278 | +28.0 [+28.0, +30.0] | 11.9 [11.9, 13.3] | 33.6 [32.6, 34.6] |
| P duration | extremes | 1420 / 1420 | 1292 | +98.0 [+96.0, +100.0] | 31.1 [29.7, 32.6] | 109.2 [106.8, 111.4] |
| P duration | ptbxl_plus_global | 1420 / 1420 | 1292 | +80.0 [+78.0, +81.0] | 29.7 [26.7, 31.1] | 90.5 [88.3, 92.8] |
| QRS duration | global_file (scored) | 1420 / 1420 | 1420 | +28.0 [+28.0, +30.0] | 11.9 [11.9, 14.8] | 32.1 [31.4, 32.7] |
| QRS duration | extremes | 1420 / 1420 | 1420 | +85.0 [+84.0, +86.0] | 16.3 [14.8, 17.8] | 86.2 [85.3, 87.0] |
| QRS duration | ptbxl_plus_global | 1420 / 1420 | 1420 | +66.0 [+65.0, +67.0] | 13.3 [11.9, 14.8] | 66.7 [66.0, 67.4] |
| QT interval | global_file (scored) | 1420 / 1420 | 1420 | +8.0 [+6.0, +10.0] | 26.7 [23.7, 29.7] | 56.6 [53.1, 60.2] |
| QT interval | extremes | 1420 / 1420 | 1420 | +153.0 [+148.0, +158.0] | 60.8 [56.3, 65.2] | 174.8 [170.7, 179.0] |
| QT interval | ptbxl_plus_global | 1420 / 1420 | 1420 | +108.0 [+105.0, +110.0] | 62.3 [57.8, 65.2] | 130.7 [126.7, 134.8] |

LaTeX: [ecgdeli.tex](ecgdeli.tex).
