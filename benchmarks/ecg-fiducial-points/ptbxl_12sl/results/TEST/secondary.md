# Secondary metrics

Appendix of [the report](report.md).

Secondary metrics, for comparison with the ecg-diagnosis reports (never bold, never in a headline; benchmarks/PROTOCOL.md, Secondary metrics). On the pairs within the pairing tolerance: the trimmed SD (the SD of the central 90 % of the errors, with its 95 % record-bootstrap interval), Pearson's r of the (reference, method) values, the median absolute error, and for the global intervals the IEC 60601-2-25 tolerances (P duration |mean| ≤ 10 ms, SD ≤ 15 ms; PR interval |mean| ≤ 10 ms, SD ≤ 10 ms; QRS duration |mean| ≤ 10 ms, SD ≤ 10 ms; QT interval |mean| ≤ 25 ms, SD ≤ 30 ms; Table 201.105, biological ECGs; values unverified against the standard's text, PROTOCOL.md): the share of pairs whose |error| is within the SD tolerance, and the IEC-style check, the mean and SD after leaving out the 8 % of the deviations farthest from the mean (as ecg-diagnosis applied it). The reference here is not the CSE expert set: this is not a compliance test.

| Point | Method | Trimmed SD, central 90 % (ms) [95 % CI] | Pearson r | Median abs. error (ms) | Within the IEC SD tolerance (%) [95 % CI] | IEC-style check (8 %-trimmed mean, SD; ms) |
|---|---|---|---|---|---|---|
| PR interval | Bayesian fusion, 12SL-trained (OSET) | 6.1 [5.8, 6.4] | 0.915 | 6.0 | 84.3 [82.1, 86.3] | pass (-0.3, 6.4) |
| PR interval | Per-beat median (OSET) | 6.5 [6.2, 6.9] | 0.907 | 6.0 | 80.7 [78.4, 82.9] | pass (+0.9, 6.8) |
| PR interval | Average beat (OSET) | 6.0 [5.7, 6.3] | 0.920 | 4.0 | 83.0 [80.7, 85.1] | pass (+1.3, 6.3) |
| PR interval | wavedet reimplementation (OSET) | 7.2 [6.8, 7.6] | 0.901 | 6.0 | 74.7 [72.3, 77.1] | pass (+2.8, 7.5) |
| PR interval | LSIM (OSET) | 8.9 [8.4, 9.4] | 0.819 | 8.0 | 63.9 [61.2, 66.6] | pass (+5.0, 9.4) |
| PR interval | wavedet, ecg-kit 1.0 (original MATLAB code) | 6.3 [6.0, 6.7] | 0.913 | 6.0 | 78.5 [75.9, 80.9] | pass (+4.0, 6.6) |
| PR interval | NeuroKit2 0.3.0 ecg_delineate, dwt | 27.6 [26.3, 29.0] | 0.420 | 74.0 | 6.7 [5.3, 8.2] | fail (-73.0, 28.4) |
| PR interval | NeuroKit2 0.3.0 ecg_delineate, cwt | 30.2 [27.0, 33.4] | 0.552 | 18.0 | 32.8 [29.4, 36.1] | fail (+19.8, 27.8) |
| PR interval | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 8.3 [7.9, 8.7] | 0.882 | 8.0 | 67.9 [65.2, 70.4] | pass (+3.2, 8.6) |
| P duration | Bayesian fusion, 12SL-trained (OSET) | 9.1 [8.5, 9.7] | 0.373 | 7.0 | 80.0 [77.8, 82.2] | pass (-1.3, 9.7) |
| P duration | Per-beat median (OSET) | 9.5 [8.9, 10.2] | 0.336 | 8.0 | 76.8 [74.5, 79.1] | pass (-3.3, 10.1) |
| P duration | Average beat (OSET) | 9.1 [8.6, 9.7] | 0.414 | 8.0 | 79.3 [77.0, 81.5] | pass (-2.5, 9.7) |
| P duration | wavedet reimplementation (OSET) | 10.3 [9.7, 10.9] | 0.377 | 10.0 | 70.7 [68.2, 73.3] | pass (+6.1, 10.8) |
| P duration | LSIM (OSET) | 12.1 [11.3, 13.0] | 0.339 | 8.0 | 72.0 [69.6, 74.7] | pass (+0.4, 12.5) |
| P duration | wavedet, ecg-kit 1.0 (original MATLAB code) | 9.9 [9.3, 10.5] | 0.369 | 10.0 | 70.2 [67.3, 73.0] | pass (+6.9, 10.4) |
| P duration | NeuroKit2 0.3.0 ecg_delineate, dwt | 13.4 [12.7, 14.0] | 0.380 | 10.0 | 61.9 [59.2, 64.5] | pass (-8.2, 13.6) |
| P duration | NeuroKit2 0.3.0 ecg_delineate, cwt | 28.0 [26.2, 30.0] | 0.042 | 20.0 | 42.4 [39.5, 45.2] | fail (+8.8, 29.3) |
| P duration | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 10.6 [9.9, 11.2] | 0.258 | 28.0 | 13.3 [11.4, 15.2] | fail (+28.5, 11.1) |
| QRS duration | Bayesian fusion, 12SL-trained (OSET) | 4.4 [4.2, 4.6] | 0.901 | 4.0 | 92.5 [91.1, 93.9] | pass (-0.1, 4.6) |
| QRS duration | Per-beat median (OSET) | 4.6 [4.4, 4.8] | 0.887 | 4.0 | 91.9 [90.4, 93.4] | pass (+0.4, 4.8) |
| QRS duration | Average beat (OSET) | 4.5 [4.2, 4.7] | 0.898 | 4.0 | 92.8 [91.3, 94.1] | pass (+0.2, 4.7) |
| QRS duration | wavedet reimplementation (OSET) | 5.8 [5.5, 6.1] | 0.863 | 18.0 | 20.1 [18.0, 22.3] | fail (+17.1, 6.0) |
| QRS duration | LSIM (OSET) | 5.7 [5.4, 6.0] | 0.859 | 6.0 | 84.7 [82.8, 86.6] | pass (+2.8, 5.9) |
| QRS duration | wavedet, ecg-kit 1.0 (original MATLAB code) | 5.6 [5.4, 5.9] | 0.894 | 18.0 | 19.4 [17.4, 21.5] | fail (+17.1, 5.9) |
| QRS duration | NeuroKit2 0.3.0 ecg_delineate, dwt | 28.6 [27.3, 29.9] | 0.193 | 74.0 | 6.2 [5.0, 7.5] | fail (+71.8, 29.4) |
| QRS duration | NeuroKit2 0.3.0 ecg_delineate, cwt | 17.3 [16.4, 18.2] | 0.143 | 14.0 | 45.6 [43.0, 48.3] | fail (-5.0, 18.2) |
| QRS duration | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 11.1 [10.6, 11.7] | 0.590 | 30.0 | 9.0 [7.5, 10.7] | fail (+29.5, 11.6) |
| QT interval | Bayesian fusion, 12SL-trained (OSET) | 7.1 [6.7, 7.6] | 0.932 | 6.0 | 96.1 [95.1, 97.1] | pass (+0.2, 7.3) |
| QT interval | Per-beat median (OSET) | 8.2 [7.7, 8.8] | 0.922 | 6.0 | 95.6 [94.5, 96.6] | pass (+0.5, 8.3) |
| QT interval | Average beat (OSET) | 8.9 [8.3, 9.5] | 0.916 | 6.0 | 95.3 [94.1, 96.4] | pass (-0.4, 8.9) |
| QT interval | wavedet reimplementation (OSET) | 9.2 [8.5, 10.2] | 0.872 | 10.0 | 91.1 [89.5, 92.6] | pass (+9.0, 9.7) |
| QT interval | LSIM (OSET) | 8.5 [8.0, 9.0] | 0.910 | 8.0 | 94.0 [92.7, 95.2] | pass (-5.5, 9.0) |
| QT interval | wavedet, ecg-kit 1.0 (original MATLAB code) | 9.0 [8.3, 9.8] | 0.883 | 10.0 | 91.4 [89.9, 92.9] | pass (+9.4, 9.4) |
| QT interval | NeuroKit2 0.3.0 ecg_delineate, dwt | 33.0 [31.6, 34.4] | 0.675 | 48.0 | 31.4 [28.9, 33.8] | fail (+41.4, 33.9) |
| QT interval | NeuroKit2 0.3.0 ecg_delineate, cwt | 16.8 [15.8, 17.8] | 0.771 | 14.0 | 83.3 [81.2, 85.2] | pass (+7.2, 17.6) |
| QT interval | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 32.0 [30.2, 33.8] | 0.731 | 12.0 | 68.2 [65.7, 70.8] | fail (+16.1, 30.3) |

LaTeX: [secondary.tex](secondary.tex).
