# Secondary metrics

Appendix of [the report](report.md).

Secondary metrics, for comparison with the ecg-diagnosis reports (never bold, never in a headline; benchmarks/PROTOCOL.md, Secondary metrics). On the pairs within the pairing tolerance: the trimmed SD (the SD of the central 90 % of the errors, with its 95 % record-bootstrap interval), Pearson's r of the (reference, method) values, the median absolute error, and for the global intervals the IEC 60601-2-25 tolerances (P duration |mean| ≤ 10 ms, SD ≤ 15 ms; PR interval |mean| ≤ 10 ms, SD ≤ 10 ms; QRS duration |mean| ≤ 10 ms, SD ≤ 10 ms; QT interval |mean| ≤ 25 ms, SD ≤ 30 ms; Table 201.105, biological ECGs; values unverified against the standard's text, PROTOCOL.md): the share of pairs whose |error| is within the SD tolerance, and the IEC-style check, the mean and SD after leaving out the 8 % of the deviations farthest from the mean (as ecg-diagnosis applied it). The reference here is not the CSE expert set: this is not a compliance test.

*Uni-G: the University of Glasgow Program, whose measurements PTB-XL+ provides.*

| Point | Method | Trimmed SD, central 90 % (ms) [95 % CI] | Pearson r | Median abs. error (ms) | Within the IEC SD tolerance (%) [95 % CI] | IEC-style check (8 %-trimmed mean, SD; ms) |
|---|---|---|---|---|---|---|
| PR interval | Bayesian fusion, 12SL-trained (OSET) | 7.0 [6.4, 7.7] | 0.853 | 4.0 | 81.5 [79.4, 83.6] | pass (+1.9, 6.9) |
| PR interval | Bayesian fusion, 12SL-trained, refit on the PTB-XL v2 training pool (OSET) | 7.0 [6.4, 7.6] | 0.852 | 4.0 | 79.6 [77.3, 81.8] | pass (+3.2, 6.8) |
| PR interval | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 7.0 [6.4, 7.7] | 0.850 | 4.0 | 82.7 [80.7, 84.7] | pass (+0.4, 6.9) |
| PR interval | Bayesian fusion, cardiologist-trained (OSET) | 6.9 [6.4, 7.6] | 0.852 | 6.0 | 76.4 [74.0, 78.7] | pass (+4.6, 6.9) |
| PR interval | Per-beat median (OSET) | 7.5 [6.9, 8.1] | 0.843 | 4.0 | 77.7 [75.4, 80.0] | pass (+3.3, 7.3) |
| PR interval | Average beat (OSET) | 7.1 [6.6, 7.7] | 0.847 | 4.0 | 77.4 [75.0, 79.6] | pass (+4.0, 6.9) |
| PR interval | wavedet reimplementation (OSET) | 7.9 [7.2, 8.6] | 0.836 | 6.0 | 71.5 [69.0, 74.0] | pass (+5.0, 8.1) |
| PR interval | LSIM (OSET) | 9.8 [9.3, 10.5] | 0.762 | 10.0 | 57.4 [54.8, 60.0] | fail (+8.7, 10.5) |
| PR interval | wavedet, ecg-kit 1.0 (original MATLAB code) | 6.7 [6.1, 7.3] | 0.846 | 6.0 | 71.3 [68.6, 74.0] | pass (+6.7, 6.8) |
| PR interval | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 6.2 [5.6, 6.9] | 0.877 | 6.0 | 74.0 [71.3, 76.6] | pass (+6.3, 6.3) |
| PR interval | NeuroKit2 0.3.0 ecg_delineate, dwt | 26.8 [25.6, 28.1] | 0.429 | 70.0 | 7.4 [6.0, 8.9] | fail (-68.1, 27.4) |
| PR interval | NeuroKit2 0.3.0 ecg_delineate, cwt | 26.2 [23.4, 29.3] | 0.588 | 22.0 | 29.4 [26.4, 32.6] | fail (+20.2, 24.9) |
| PR interval | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 8.2 [7.7, 8.8] | 0.851 | 8.0 | 65.2 [62.5, 67.8] | pass (+6.2, 8.4) |
| P duration | Bayesian fusion, 12SL-trained (OSET) | 9.4 [8.7, 10.2] | 0.344 | 8.0 | 80.1 [77.8, 82.2] | pass (-2.8, 9.4) |
| P duration | Bayesian fusion, 12SL-trained, refit on the PTB-XL v2 training pool (OSET) | 9.3 [8.6, 10.2] | 0.344 | 8.0 | 80.7 [78.5, 82.7] | pass (-2.7, 9.4) |
| P duration | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 9.4 [8.7, 10.2] | 0.347 | 6.0 | 80.5 [78.2, 82.6] | pass (+0.3, 9.6) |
| P duration | Bayesian fusion, cardiologist-trained (OSET) | 9.1 [8.3, 9.9] | 0.399 | 18.0 | 30.9 [28.4, 33.5] | fail (+19.2, 9.1) |
| P duration | Per-beat median (OSET) | 9.7 [9.0, 10.6] | 0.310 | 8.0 | 76.6 [74.3, 79.0] | pass (-4.9, 9.7) |
| P duration | Average beat (OSET) | 9.5 [8.8, 10.3] | 0.332 | 8.0 | 78.7 [76.4, 81.0] | pass (-3.6, 9.6) |
| P duration | wavedet reimplementation (OSET) | 10.5 [9.8, 11.3] | 0.373 | 8.0 | 73.3 [70.9, 75.8] | pass (+5.0, 11.1) |
| P duration | LSIM (OSET) | 12.5 [11.7, 13.5] | 0.321 | 10.0 | 71.3 [68.8, 73.8] | pass (+0.1, 12.7) |
| P duration | wavedet, ecg-kit 1.0 (original MATLAB code) | 9.5 [8.9, 10.3] | 0.437 | 8.0 | 74.3 [71.6, 76.9] | pass (+5.9, 10.1) |
| P duration | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 9.4 [8.8, 10.2] | 0.425 | 8.0 | 74.3 [71.5, 76.9] | pass (+5.7, 10.0) |
| P duration | NeuroKit2 0.3.0 ecg_delineate, dwt | 14.0 [13.2, 14.7] | 0.261 | 10.0 | 62.3 [59.6, 65.0] | pass (-8.4, 14.5) |
| P duration | NeuroKit2 0.3.0 ecg_delineate, cwt | 27.0 [25.4, 28.8] | -0.033 | 18.0 | 44.6 [41.8, 47.3] | fail (+7.5, 28.7) |
| P duration | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 10.4 [9.7, 11.1] | 0.332 | 27.0 | 11.2 [9.5, 12.9] | fail (+27.4, 10.4) |
| QRS duration | Bayesian fusion, 12SL-trained (OSET) | 4.6 [4.4, 4.9] | 0.902 | 4.0 | 90.3 [88.8, 91.9] | pass (-2.0, 4.9) |
| QRS duration | Bayesian fusion, 12SL-trained, refit on the PTB-XL v2 training pool (OSET) | 4.6 [4.4, 4.9] | 0.906 | 4.0 | 88.1 [86.5, 89.8] | pass (-3.5, 4.9) |
| QRS duration | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 4.6 [4.4, 4.8] | 0.910 | 4.0 | 91.6 [90.2, 93.0] | pass (+0.5, 4.8) |
| QRS duration | Bayesian fusion, cardiologist-trained (OSET) | 5.3 [4.9, 5.6] | 0.884 | 22.0 | 7.8 [6.3, 9.2] | fail (+21.3, 5.4) |
| QRS duration | Per-beat median (OSET) | 4.9 [4.7, 5.2] | 0.901 | 4.0 | 89.5 [87.9, 91.0] | pass (-1.2, 5.1) |
| QRS duration | Average beat (OSET) | 4.7 [4.5, 5.0] | 0.902 | 4.0 | 90.2 [88.7, 91.8] | pass (-1.6, 4.9) |
| QRS duration | wavedet reimplementation (OSET) | 5.5 [5.2, 5.8] | 0.882 | 16.0 | 25.4 [23.3, 27.7] | fail (+15.0, 5.7) |
| QRS duration | LSIM (OSET) | 5.1 [4.9, 5.4] | 0.868 | 4.0 | 90.0 [88.5, 91.6] | pass (+0.9, 5.3) |
| QRS duration | wavedet, ecg-kit 1.0 (original MATLAB code) | 5.2 [5.0, 5.5] | 0.898 | 16.0 | 23.8 [21.5, 26.0] | fail (+15.4, 5.5) |
| QRS duration | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 5.2 [5.0, 5.5] | 0.891 | 16.0 | 25.2 [22.8, 27.4] | fail (+15.3, 5.5) |
| QRS duration | NeuroKit2 0.3.0 ecg_delineate, dwt | 27.7 [26.5, 28.8] | 0.194 | 70.0 | 6.0 [4.8, 7.3] | fail (+68.1, 28.3) |
| QRS duration | NeuroKit2 0.3.0 ecg_delineate, cwt | 17.2 [16.4, 18.0] | 0.182 | 12.0 | 45.0 [42.5, 47.7] | fail (-9.1, 18.0) |
| QRS duration | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 10.8 [10.4, 11.4] | 0.594 | 26.0 | 10.8 [9.2, 12.5] | fail (+27.1, 11.2) |
| QT interval | Bayesian fusion, 12SL-trained (OSET) | 8.2 [7.8, 8.7] | 0.934 | 6.0 | 97.0 [96.0, 97.8] | pass (-0.2, 8.4) |
| QT interval | Bayesian fusion, 12SL-trained, refit on the PTB-XL v2 training pool (OSET) | 8.2 [7.8, 8.7] | 0.934 | 8.0 | 97.2 [96.3, 98.0] | pass (-1.7, 8.4) |
| QT interval | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 8.2 [7.8, 8.7] | 0.934 | 6.0 | 97.0 [96.1, 97.9] | pass (+0.2, 8.4) |
| QT interval | Bayesian fusion, cardiologist-trained (OSET) | 9.6 [9.2, 10.1] | 0.918 | 16.0 | 84.3 [82.4, 86.1] | pass (+16.6, 9.8) |
| QT interval | Per-beat median (OSET) | 9.7 [9.2, 10.2] | 0.917 | 8.0 | 95.6 [94.6, 96.7] | pass (+0.2, 9.8) |
| QT interval | Average beat (OSET) | 10.6 [10.1, 11.2] | 0.905 | 8.0 | 94.2 [92.9, 95.4] | pass (-0.2, 10.7) |
| QT interval | wavedet reimplementation (OSET) | 10.3 [9.4, 11.3] | 0.885 | 8.0 | 90.2 [88.7, 91.8] | pass (+8.3, 10.1) |
| QT interval | LSIM (OSET) | 8.2 [7.7, 8.8] | 0.921 | 8.0 | 94.1 [92.9, 95.3] | pass (-7.2, 8.7) |
| QT interval | wavedet, ecg-kit 1.0 (original MATLAB code) | 10.5 [9.8, 11.5] | 0.885 | 8.0 | 89.0 [87.3, 90.6] | pass (+8.8, 10.2) |
| QT interval | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 11.8 [10.7, 13.2] | 0.855 | 8.0 | 88.9 [87.2, 90.4] | pass (+7.8, 11.1) |
| QT interval | NeuroKit2 0.3.0 ecg_delineate, dwt | 33.2 [31.5, 35.0] | 0.658 | 48.0 | 29.7 [27.2, 31.9] | fail (+41.8, 33.2) |
| QT interval | NeuroKit2 0.3.0 ecg_delineate, cwt | 16.1 [15.1, 17.1] | 0.796 | 12.0 | 84.0 [82.1, 85.9] | pass (+5.6, 16.8) |
| QT interval | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 33.7 [32.0, 35.3] | 0.777 | 14.0 | 65.7 [63.1, 68.2] | fail (+18.6, 31.6) |

LaTeX: [secondary.tex](secondary.tex).
