# ECGDeli: the global interval definitions

Appendix of [the report](report.md).

How a global interval is derived from ECGDeli's points changes its agreement with 12SL. The definitions (benchmarks/common/external/ecgdeli.py):

- **global_file**: ECGDeli's own global (multilead) points of each beat (per beat, the median over the leads); the median over the beats (the definition scored).
- **extremes**: per beat, the earliest onset and the latest end over the 12 leads' own points; the median over the beats.
- **ptbxl_plus_global**: the PTB-XL+ 'Global' feature (the largest per-lead interval over the 12 leads: PRi_max, PWd_max, QRSd_max, QTi_max).

The scored definition, global_file, was chosen on 300 records of the PTB-XL v2 training pool (never on a scored record; `python -m benchmarks.common.external.ecgdeli`); the table shows the three on the scored list for transparency only: not ranked, never bold, and not a choice made on these records.

| Interval | Definition | Records with a value | Pairs with 12SL | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|
| PR interval | global_file (scored) | 1341 / 1341 | 1229 | +4.0 [+2.0, +4.0] | 10.4 [8.9, 11.9] | 13.4 [12.1, 15.1] |
| PR interval | extremes | 1341 / 1341 | 1229 | +38.0 [+36.0, +40.0] | 26.7 [25.2, 29.7] | 52.7 [50.3, 55.3] |
| PR interval | ptbxl_plus_global | 1341 / 1341 | 1229 | +101.0 [+100.0, +103.0] | 19.3 [19.3, 22.2] | 110.2 [108.1, 112.3] |
| P duration | global_file (scored) | 1329 / 1341 | 1221 | +28.0 [+28.0, +30.0] | 11.9 [10.4, 13.3] | 34.3 [33.1, 35.4] |
| P duration | extremes | 1341 / 1341 | 1232 | +98.0 [+96.0, +100.0] | 29.7 [26.7, 31.1] | 111.3 [108.6, 113.9] |
| P duration | ptbxl_plus_global | 1341 / 1341 | 1232 | +82.0 [+79.0, +83.0] | 28.2 [26.7, 29.7] | 93.1 [90.7, 95.5] |
| QRS duration | global_file (scored) | 1341 / 1341 | 1341 | +30.0 [+28.0, +30.0] | 14.8 [11.9, 14.8] | 32.1 [31.4, 32.8] |
| QRS duration | extremes | 1341 / 1341 | 1341 | +84.0 [+84.0, +86.0] | 14.8 [14.8, 17.8] | 85.9 [85.1, 86.8] |
| QRS duration | ptbxl_plus_global | 1341 / 1341 | 1341 | +65.0 [+64.0, +66.0] | 13.3 [11.9, 14.8] | 66.3 [65.5, 67.0] |
| QT interval | global_file (scored) | 1341 / 1341 | 1341 | +6.0 [+6.0, +8.0] | 20.8 [20.8, 23.7] | 53.4 [50.3, 56.6] |
| QT interval | extremes | 1341 / 1341 | 1341 | +156.0 [+151.0, +159.0] | 59.3 [56.3, 65.2] | 172.0 [168.6, 175.5] |
| QT interval | ptbxl_plus_global | 1341 / 1341 | 1341 | +110.0 [+106.0, +114.0] | 59.3 [54.9, 62.3] | 127.8 [124.4, 131.3] |

LaTeX: [ecgdeli.tex](ecgdeli.tex).
