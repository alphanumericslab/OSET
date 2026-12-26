# Secondary metrics

Appendix of [the report](report.md).

Secondary metrics, for comparison with the ecg-diagnosis reports (never bold, never in a headline; benchmarks/PROTOCOL.md, Secondary metrics). On the pairs within the pairing tolerance: the trimmed SD (the SD of the central 90 % of the errors, with its 95 % record-bootstrap interval), Pearson's r of the (reference, method) values, the median absolute error, and for the global intervals the IEC 60601-2-25 tolerances (P duration |mean| ≤ 10 ms, SD ≤ 15 ms; PR interval |mean| ≤ 10 ms, SD ≤ 10 ms; QRS duration |mean| ≤ 10 ms, SD ≤ 10 ms; QT interval |mean| ≤ 25 ms, SD ≤ 30 ms; Table 201.105, biological ECGs; values unverified against the standard's text, PROTOCOL.md): the share of pairs whose |error| is within the SD tolerance, and the IEC-style check, the mean and SD after leaving out the 8 % of the deviations farthest from the mean (as ecg-diagnosis applied it). The reference here is not the CSE expert set: this is not a compliance test.

*Uni-G: the University of Glasgow Program, whose measurements PTB-XL+ provides.*

| Point | Method | Trimmed SD, central 90 % (ms) [95 % CI] | Pearson r | Median abs. error (ms) | Within the IEC SD tolerance (%) [95 % CI] | IEC-style check (8 %-trimmed mean, SD; ms) |
|---|---|---|---|---|---|---|
| PR interval | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 6.0 [5.6, 6.6] | 0.866 | 4.0 | 84.5 [82.4, 86.6] | pass (+0.1, 6.2) |
| PR interval | Per-beat median (OSET) | 6.5 [6.0, 7.1] | 0.861 | 4.0 | 80.3 [78.0, 82.5] | pass (+2.8, 6.7) |
| PR interval | Average beat (OSET) | 6.1 [5.6, 6.6] | 0.869 | 4.0 | 81.6 [79.4, 83.7] | pass (+3.1, 6.2) |
| PR interval | wavedet reimplementation (OSET) | 7.3 [6.7, 7.9] | 0.846 | 6.0 | 73.8 [71.2, 76.2] | pass (+4.8, 7.6) |
| PR interval | LSIM (OSET) | 9.0 [8.4, 9.6] | 0.778 | 8.0 | 60.9 [58.3, 63.7] | pass (+7.6, 9.5) |
| PR interval | wavedet, ecg-kit 1.0 (original MATLAB code) | 6.2 [5.7, 6.8] | 0.887 | 6.0 | 74.1 [71.4, 76.8] | pass (+6.1, 6.2) |
| PR interval | NeuroKit2 0.3.0 ecg_delineate, dwt | 27.1 [25.7, 28.4] | 0.430 | 70.0 | 6.9 [5.5, 8.3] | fail (-69.7, 27.8) |
| PR interval | NeuroKit2 0.3.0 ecg_delineate, cwt | 27.7 [25.1, 30.6] | 0.571 | 22.0 | 29.3 [25.9, 32.6] | fail (+21.7, 26.4) |
| PR interval | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 7.4 [7.0, 8.0] | 0.877 | 6.0 | 70.5 [67.9, 73.0] | pass (+5.5, 7.7) |
| P duration | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 8.6 [8.0, 9.3] | 0.438 | 6.0 | 82.6 [80.4, 84.7] | pass (+0.0, 9.0) |
| P duration | Per-beat median (OSET) | 9.2 [8.5, 9.9] | 0.405 | 8.0 | 77.1 [74.6, 79.4] | pass (-4.9, 9.5) |
| P duration | Average beat (OSET) | 8.9 [8.3, 9.7] | 0.385 | 8.0 | 78.9 [76.6, 81.2] | pass (-4.0, 9.4) |
| P duration | wavedet reimplementation (OSET) | 9.8 [9.2, 10.5] | 0.391 | 8.0 | 75.4 [72.8, 77.8] | pass (+4.4, 10.4) |
| P duration | LSIM (OSET) | 11.2 [10.5, 12.0] | 0.410 | 8.0 | 75.0 [72.5, 77.4] | pass (-0.8, 11.4) |
| P duration | wavedet, ecg-kit 1.0 (original MATLAB code) | 9.0 [8.4, 9.7] | 0.443 | 8.0 | 76.8 [74.1, 79.4] | pass (+5.5, 9.5) |
| P duration | NeuroKit2 0.3.0 ecg_delineate, dwt | 13.9 [13.1, 14.7] | 0.288 | 10.0 | 60.1 [57.3, 62.7] | pass (-9.3, 14.3) |
| P duration | NeuroKit2 0.3.0 ecg_delineate, cwt | 28.8 [27.1, 30.9] | 0.022 | 20.0 | 41.5 [38.7, 44.4] | fail (+7.7, 30.1) |
| P duration | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 9.4 [8.7, 10.0] | 0.356 | 27.5 | 12.0 [10.2, 13.9] | fail (+26.9, 9.6) |
| QRS duration | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 4.3 [4.1, 4.5] | 0.884 | 4.0 | 92.3 [90.8, 93.7] | pass (+0.5, 4.5) |
| QRS duration | Per-beat median (OSET) | 4.7 [4.4, 4.9] | 0.868 | 4.0 | 89.4 [87.7, 91.1] | pass (-1.4, 4.9) |
| QRS duration | Average beat (OSET) | 4.6 [4.3, 4.8] | 0.871 | 4.0 | 90.0 [88.4, 91.6] | pass (-1.7, 4.8) |
| QRS duration | wavedet reimplementation (OSET) | 5.4 [5.1, 5.7] | 0.860 | 16.0 | 25.7 [23.3, 28.0] | fail (+15.2, 5.6) |
| QRS duration | LSIM (OSET) | 5.3 [5.0, 5.6] | 0.874 | 4.0 | 88.8 [87.1, 90.5] | pass (+0.9, 5.5) |
| QRS duration | wavedet, ecg-kit 1.0 (original MATLAB code) | 5.3 [5.0, 5.5] | 0.886 | 16.0 | 24.8 [22.5, 27.1] | fail (+15.4, 5.5) |
| QRS duration | NeuroKit2 0.3.0 ecg_delineate, dwt | 28.6 [27.3, 29.8] | 0.194 | 72.0 | 5.9 [4.6, 7.1] | fail (+69.4, 29.5) |
| QRS duration | NeuroKit2 0.3.0 ecg_delineate, cwt | 16.5 [15.7, 17.3] | 0.149 | 12.0 | 46.5 [44.0, 49.2] | fail (-6.9, 17.3) |
| QRS duration | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 10.7 [10.2, 11.2] | 0.571 | 27.0 | 10.1 [8.6, 11.9] | fail (+27.2, 11.1) |
| QT interval | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 7.7 [7.3, 8.1] | 0.936 | 6.0 | 97.4 [96.5, 98.2] | pass (-0.5, 7.8) |
| QT interval | Per-beat median (OSET) | 8.9 [8.4, 9.4] | 0.926 | 8.0 | 96.3 [95.2, 97.2] | pass (-0.3, 8.9) |
| QT interval | Average beat (OSET) | 9.5 [9.1, 10.1] | 0.914 | 8.0 | 95.7 [94.6, 96.8] | pass (-1.2, 9.5) |
| QT interval | wavedet reimplementation (OSET) | 9.0 [8.3, 9.8] | 0.882 | 8.0 | 91.7 [90.2, 93.1] | pass (+7.9, 9.2) |
| QT interval | LSIM (OSET) | 7.3 [6.9, 7.8] | 0.927 | 8.0 | 95.5 [94.4, 96.6] | pass (-6.7, 7.8) |
| QT interval | wavedet, ecg-kit 1.0 (original MATLAB code) | 8.7 [8.1, 9.3] | 0.893 | 8.0 | 92.3 [90.9, 93.7] | pass (+8.1, 8.8) |
| QT interval | NeuroKit2 0.3.0 ecg_delineate, dwt | 32.0 [30.6, 33.3] | 0.699 | 48.0 | 31.8 [29.3, 34.3] | fail (+40.2, 32.8) |
| QT interval | NeuroKit2 0.3.0 ecg_delineate, cwt | 15.5 [14.5, 16.5] | 0.806 | 12.0 | 84.4 [82.3, 86.4] | pass (+6.1, 16.3) |
| QT interval | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 32.4 [30.6, 34.2] | 0.764 | 12.0 | 68.8 [66.4, 71.4] | pass (+15.6, 29.8) |

LaTeX: [secondary.tex](secondary.tex).
