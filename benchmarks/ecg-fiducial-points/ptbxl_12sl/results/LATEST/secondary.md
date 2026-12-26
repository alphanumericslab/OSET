# Secondary metrics

Appendix of [the report](report.md).

Secondary metrics, for comparison with the ecg-diagnosis reports (never bold, never in a headline; benchmarks/PROTOCOL.md, Secondary metrics). On the pairs within the pairing tolerance: the trimmed SD (the SD of the central 90 % of the errors, with its 95 % record-bootstrap interval), Pearson's r of the (reference, method) values, the median absolute error, and for the global intervals the IEC 60601-2-25 tolerances (P duration |mean| ≤ 10 ms, SD ≤ 15 ms; PR interval |mean| ≤ 10 ms, SD ≤ 10 ms; QRS duration |mean| ≤ 10 ms, SD ≤ 10 ms; QT interval |mean| ≤ 25 ms, SD ≤ 30 ms; Table 201.105, biological ECGs; values unverified against the standard's text, PROTOCOL.md): the share of pairs whose |error| is within the SD tolerance, and the IEC-style check, the mean and SD after leaving out the 8 % of the deviations farthest from the mean (as ecg-diagnosis applied it). The reference here is not the CSE expert set: this is not a compliance test.

*Uni-G: the University of Glasgow Program, whose measurements PTB-XL+ provides.*

| Point | Method | Trimmed SD, central 90 % (ms) [95 % CI] | Pearson r | Median abs. error (ms) | Within the IEC SD tolerance (%) [95 % CI] | IEC-style check (8 %-trimmed mean, SD; ms) |
|---|---|---|---|---|---|---|
| PR interval | Bayesian fusion, 12SL-trained (OSET) | 6.0 [5.7, 6.3] | 0.908 | 4.0 | 84.2 [82.2, 86.2] | pass (-0.3, 6.3) |
| PR interval | Bayesian fusion, 12SL-trained, refit on the PTB-XL v2 training pool (OSET) | 6.0 [5.6, 6.3] | 0.909 | 4.0 | 83.6 [81.5, 85.7] | pass (+1.2, 6.3) |
| PR interval | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 6.0 [5.7, 6.3] | 0.908 | 6.0 | 83.2 [81.0, 85.2] | pass (-1.7, 6.3) |
| PR interval | Bayesian fusion, cardiologist-trained (OSET) | 6.1 [5.8, 6.4] | 0.914 | 6.0 | 81.4 [79.3, 83.6] | pass (+2.5, 6.4) |
| PR interval | Per-beat median (OSET) | 6.3 [5.9, 6.6] | 0.902 | 6.0 | 81.9 [79.8, 84.0] | pass (+1.1, 6.6) |
| PR interval | Average beat (OSET) | 5.8 [5.5, 6.2] | 0.913 | 4.0 | 84.2 [82.1, 86.2] | pass (+2.0, 6.2) |
| PR interval | wavedet reimplementation (OSET) | 7.3 [7.0, 7.7] | 0.893 | 6.0 | 75.4 [72.9, 77.7] | pass (+2.4, 7.7) |
| PR interval | LSIM (OSET) | 9.4 [8.9, 10.0] | 0.792 | 8.0 | 62.6 [59.8, 65.3] | fail (+5.4, 10.0) |
| PR interval | wavedet, ecg-kit 1.0 (original MATLAB code) | 6.6 [6.2, 7.0] | 0.911 | 6.0 | 75.7 [73.1, 78.3] | pass (+4.3, 6.9) |
| PR interval | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 6.2 [5.8, 6.6] | 0.915 | 6.0 | 78.2 [75.6, 80.7] | pass (+4.4, 6.5) |
| PR interval | NeuroKit2 0.3.0 ecg_delineate, dwt | 26.1 [24.9, 27.4] | 0.448 | 74.0 | 5.3 [4.1, 6.6] | fail (-72.2, 26.8) |
| PR interval | NeuroKit2 0.3.0 ecg_delineate, cwt | 26.9 [24.0, 30.0] | 0.552 | 20.0 | 29.4 [26.4, 32.6] | fail (+17.8, 25.5) |
| PR interval | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 8.5 [8.0, 8.9] | 0.870 | 7.0 | 68.3 [65.8, 70.9] | pass (+3.5, 8.9) |
| P duration | Bayesian fusion, 12SL-trained (OSET) | 9.1 [8.6, 9.6] | 0.371 | 8.0 | 79.7 [77.5, 81.9] | pass (-1.5, 9.6) |
| P duration | Bayesian fusion, 12SL-trained, refit on the PTB-XL v2 training pool (OSET) | 9.0 [8.5, 9.6] | 0.370 | 6.0 | 80.4 [78.1, 82.5] | pass (-1.5, 9.6) |
| P duration | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 9.1 [8.6, 9.7] | 0.371 | 8.0 | 79.7 [77.5, 81.9] | pass (+1.5, 9.7) |
| P duration | Bayesian fusion, cardiologist-trained (OSET) | 9.4 [8.9, 10.0] | 0.428 | 20.0 | 28.8 [26.5, 31.3] | fail (+20.4, 9.9) |
| P duration | Per-beat median (OSET) | 9.3 [8.8, 9.9] | 0.345 | 8.0 | 77.5 [75.2, 79.7] | pass (-3.5, 9.8) |
| P duration | Average beat (OSET) | 9.1 [8.6, 9.6] | 0.365 | 8.0 | 79.9 [77.7, 82.1] | pass (-2.3, 9.6) |
| P duration | wavedet reimplementation (OSET) | 10.1 [9.6, 10.6] | 0.394 | 10.0 | 71.5 [69.1, 74.0] | pass (+5.6, 10.6) |
| P duration | LSIM (OSET) | 12.8 [12.1, 13.6] | 0.248 | 10.0 | 66.5 [64.0, 69.0] | pass (+0.9, 13.4) |
| P duration | wavedet, ecg-kit 1.0 (original MATLAB code) | 9.9 [9.4, 10.5] | 0.460 | 10.0 | 69.4 [66.5, 72.2] | pass (+6.8, 10.4) |
| P duration | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 9.8 [9.3, 10.5] | 0.444 | 10.0 | 70.7 [67.9, 73.4] | pass (+6.7, 10.3) |
| P duration | NeuroKit2 0.3.0 ecg_delineate, dwt | 13.8 [13.1, 14.5] | 0.271 | 10.0 | 61.4 [58.7, 64.0] | pass (-8.2, 14.1) |
| P duration | NeuroKit2 0.3.0 ecg_delineate, cwt | 26.0 [24.5, 27.6] | 0.022 | 16.0 | 46.2 [43.4, 49.0] | fail (+7.9, 27.6) |
| P duration | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 10.6 [10.0, 11.2] | 0.278 | 28.0 | 13.0 [11.2, 14.9] | fail (+28.7, 11.1) |
| QRS duration | Bayesian fusion, 12SL-trained (OSET) | 4.5 [4.3, 4.7] | 0.921 | 4.0 | 91.5 [90.0, 92.9] | pass (+0.1, 4.7) |
| QRS duration | Bayesian fusion, 12SL-trained, refit on the PTB-XL v2 training pool (OSET) | 4.5 [4.3, 4.8] | 0.923 | 4.0 | 90.3 [88.7, 91.8] | pass (-1.5, 4.7) |
| QRS duration | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 4.5 [4.3, 4.8] | 0.925 | 4.0 | 90.8 [89.2, 92.2] | pass (+2.7, 4.7) |
| QRS duration | Bayesian fusion, cardiologist-trained (OSET) | 5.3 [5.0, 5.7] | 0.891 | 24.0 | 6.9 [5.6, 8.2] | fail (+23.0, 5.5) |
| QRS duration | Per-beat median (OSET) | 4.7 [4.4, 4.9] | 0.903 | 4.0 | 90.1 [88.5, 91.5] | pass (+0.7, 4.9) |
| QRS duration | Average beat (OSET) | 4.5 [4.3, 4.8] | 0.923 | 4.0 | 91.5 [90.1, 93.0] | pass (+0.4, 4.7) |
| QRS duration | wavedet reimplementation (OSET) | 5.8 [5.5, 6.1] | 0.876 | 18.0 | 20.2 [18.2, 22.3] | fail (+16.9, 6.0) |
| QRS duration | LSIM (OSET) | 5.7 [5.4, 6.0] | 0.856 | 6.0 | 84.4 [82.5, 86.3] | pass (+2.7, 5.9) |
| QRS duration | wavedet, ecg-kit 1.0 (original MATLAB code) | 5.6 [5.4, 5.9] | 0.890 | 18.0 | 18.0 [16.1, 19.9] | fail (+17.5, 5.8) |
| QRS duration | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 5.6 [5.4, 5.9] | 0.898 | 18.0 | 18.7 [16.7, 20.7] | fail (+16.9, 5.8) |
| QRS duration | NeuroKit2 0.3.0 ecg_delineate, dwt | 27.6 [26.5, 28.8] | 0.241 | 72.0 | 5.8 [4.6, 7.0] | fail (+70.1, 28.3) |
| QRS duration | NeuroKit2 0.3.0 ecg_delineate, cwt | 18.0 [17.1, 18.8] | 0.172 | 14.0 | 43.0 [40.5, 45.6] | fail (-7.0, 18.8) |
| QRS duration | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 11.2 [10.7, 11.8] | 0.606 | 28.0 | 8.9 [7.5, 10.5] | fail (+29.0, 11.6) |
| QT interval | Bayesian fusion, 12SL-trained (OSET) | 7.8 [7.3, 8.3] | 0.926 | 6.0 | 96.0 [94.9, 97.0] | pass (+0.4, 8.0) |
| QT interval | Bayesian fusion, 12SL-trained, refit on the PTB-XL v2 training pool (OSET) | 7.8 [7.3, 8.3] | 0.926 | 6.0 | 96.1 [95.0, 97.1] | pass (-1.0, 8.0) |
| QT interval | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 7.9 [7.4, 8.4] | 0.926 | 6.0 | 95.8 [94.8, 96.8] | pass (+0.7, 8.1) |
| QT interval | Bayesian fusion, cardiologist-trained (OSET) | 8.9 [8.3, 9.5] | 0.912 | 18.0 | 85.9 [84.1, 87.7] | pass (+17.4, 9.2) |
| QT interval | Per-beat median (OSET) | 8.8 [8.3, 9.4] | 0.910 | 6.0 | 94.6 [93.4, 95.8] | pass (+0.8, 9.0) |
| QT interval | Average beat (OSET) | 9.8 [9.2, 10.4] | 0.901 | 8.0 | 94.3 [93.0, 95.5] | pass (+0.2, 10.0) |
| QT interval | wavedet reimplementation (OSET) | 10.0 [9.2, 11.1] | 0.872 | 10.0 | 89.3 [87.6, 90.9] | pass (+9.3, 10.3) |
| QT interval | LSIM (OSET) | 9.2 [8.6, 9.9] | 0.896 | 8.0 | 92.3 [90.9, 93.7] | pass (-6.5, 9.8) |
| QT interval | wavedet, ecg-kit 1.0 (original MATLAB code) | 10.2 [9.4, 11.1] | 0.872 | 10.0 | 89.2 [87.6, 90.8] | pass (+9.6, 10.2) |
| QT interval | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 11.4 [10.3, 12.7] | 0.842 | 10.0 | 87.8 [86.0, 89.5] | pass (+9.0, 11.3) |
| QT interval | NeuroKit2 0.3.0 ecg_delineate, dwt | 33.7 [32.1, 35.5] | 0.628 | 50.0 | 30.3 [28.0, 32.7] | fail (+41.9, 34.0) |
| QT interval | NeuroKit2 0.3.0 ecg_delineate, cwt | 16.8 [15.9, 17.8] | 0.772 | 14.0 | 82.5 [80.5, 84.4] | pass (+6.9, 17.8) |
| QT interval | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 34.3 [32.6, 36.1] | 0.745 | 14.0 | 64.3 [61.8, 66.9] | fail (+18.6, 32.7) |

LaTeX: [secondary.tex](secondary.tex).
