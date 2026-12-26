# Secondary metrics

Appendix of [the report](report.md).

Secondary metrics, for comparison with the ecg-diagnosis reports (never bold, never in a headline; benchmarks/PROTOCOL.md, Secondary metrics). On the pairs within the pairing tolerance: the trimmed SD (the SD of the central 90 % of the errors, with its 95 % record-bootstrap interval), Pearson's r of the (reference, method) values, the median absolute error, and for the global intervals the IEC 60601-2-25 tolerances (P duration |mean| ≤ 10 ms, SD ≤ 15 ms; PR interval |mean| ≤ 10 ms, SD ≤ 10 ms; QRS duration |mean| ≤ 10 ms, SD ≤ 10 ms; QT interval |mean| ≤ 25 ms, SD ≤ 30 ms; Table 201.105, biological ECGs; values unverified against the standard's text, PROTOCOL.md): the share of pairs whose |error| is within the SD tolerance, and the IEC-style check, the mean and SD after leaving out the 8 % of the deviations farthest from the mean (as ecg-diagnosis applied it). The reference here is not the CSE expert set: this is not a compliance test.

*Uni-G: the University of Glasgow Program, whose measurements PTB-XL+ provides.*

| Point | Method | Trimmed SD, central 90 % (ms) [95 % CI] | Pearson r | Median abs. error (ms) | Within the IEC SD tolerance (%) [95 % CI] | IEC-style check (8 %-trimmed mean, SD; ms) |
|---|---|---|---|---|---|---|
| P onset | Bayesian fusion, 12SL-trained (OSET) | 9.8 [8.3, 11.6] | 0.851 | 18.0 | – | – |
| P onset | Per-beat median (OSET) | 9.7 [8.3, 11.7] | 0.850 | 14.0 | – | – |
| P onset | Average beat (OSET) | 9.3 [8.0, 11.0] | 0.857 | 14.0 | – | – |
| P onset | wavedet reimplementation (OSET) | 10.4 [8.9, 12.3] | 0.838 | 6.0 | – | – |
| P onset | LSIM (OSET) | 10.9 [9.1, 12.9] | 0.827 | 12.0 | – | – |
| P onset | wavedet, ecg-kit 1.0 (original MATLAB code) | 10.0 [8.5, 11.7] | 0.794 | 6.0 | – | – |
| P onset | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 9.7 [8.3, 11.5] | 0.799 | 6.0 | – | – |
| P onset | NeuroKit2 0.3.0 ecg_delineate, dwt | 12.2 [10.3, 14.5] | 0.780 | 12.0 | – | – |
| P onset | NeuroKit2 0.3.0 ecg_delineate, cwt | 17.9 [9.2, 29.3] | 0.653 | 8.0 | – | – |
| P onset | NeuroKit2 0.3.0 ecg_delineate, peak | 10.8 [9.0, 12.6] | 0.817 | 14.0 | – | – |
| P onset | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 9.7 [8.3, 11.5] | 0.853 | 18.0 | – | – |
| P peak | Bayesian fusion, 12SL-trained (OSET) | 6.2 [4.0, 9.1] | 0.917 | 6.0 | – | – |
| P peak | Per-beat median (OSET) | 6.3 [4.0, 9.2] | 0.917 | 6.0 | – | – |
| P peak | Average beat (OSET) | 5.5 [3.6, 8.8] | 0.923 | 6.0 | – | – |
| P peak | wavedet reimplementation (OSET) | 3.9 [3.3, 4.6] | 0.962 | 4.0 | – | – |
| P peak | LSIM (OSET) | 2.9 [2.6, 3.4] | 0.981 | 2.0 | – | – |
| P peak | wavedet, ecg-kit 1.0 (original MATLAB code) | 5.3 [3.9, 8.9] | 0.824 | 4.0 | – | – |
| P peak | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 7.0 [4.6, 11.8] | 0.809 | 4.0 | – | – |
| P peak | NeuroKit2 0.3.0 ecg_delineate, dwt | 3.6 [3.0, 4.5] | 0.938 | 2.0 | – | – |
| P peak | NeuroKit2 0.3.0 ecg_delineate, cwt | 21.4 [12.5, 29.2] | 0.635 | 6.0 | – | – |
| P peak | NeuroKit2 0.3.0 ecg_delineate, peak | 3.5 [2.9, 4.4] | 0.923 | 2.0 | – | – |
| P peak | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 6.2 [4.0, 9.1] | 0.918 | 6.0 | – | – |
| P end | Bayesian fusion, 12SL-trained (OSET) | 8.6 [7.1, 11.3] | 0.759 | 6.0 | – | – |
| P end | Per-beat median (OSET) | 8.7 [7.2, 11.3] | 0.762 | 10.0 | – | – |
| P end | Average beat (OSET) | 8.4 [7.0, 10.8] | 0.763 | 10.0 | – | – |
| P end | wavedet reimplementation (OSET) | 8.9 [7.0, 12.0] | 0.716 | 12.0 | – | – |
| P end | LSIM (OSET) | 7.3 [6.1, 8.6] | 0.816 | 14.0 | – | – |
| P end | wavedet, ecg-kit 1.0 (original MATLAB code) | 10.2 [7.8, 13.7] | 0.623 | 14.0 | – | – |
| P end | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 10.7 [8.3, 13.9] | 0.612 | 14.0 | – | – |
| P end | NeuroKit2 0.3.0 ecg_delineate, dwt | 14.6 [11.9, 18.2] | 0.552 | 12.0 | – | – |
| P end | NeuroKit2 0.3.0 ecg_delineate, cwt | 20.8 [15.6, 26.2] | 0.448 | 28.0 | – | – |
| P end | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 8.0 [6.6, 10.7] | 0.757 | 6.0 | – | – |
| QRS onset | Bayesian fusion, 12SL-trained (OSET) | 6.6 [5.6, 8.5] | 0.701 | 16.0 | – | – |
| QRS onset | Per-beat median (OSET) | 6.9 [5.7, 9.3] | 0.701 | 12.0 | – | – |
| QRS onset | Average beat (OSET) | 6.6 [5.5, 8.8] | 0.690 | 12.0 | – | – |
| QRS onset | wavedet reimplementation (OSET) | 6.5 [5.7, 7.7] | 0.656 | 6.0 | – | – |
| QRS onset | LSIM (OSET) | 6.4 [5.6, 7.7] | 0.573 | 12.0 | – | – |
| QRS onset | wavedet, ecg-kit 1.0 (original MATLAB code) | 7.0 [6.1, 8.1] | 0.644 | 8.0 | – | – |
| QRS onset | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 7.0 [6.2, 8.1] | 0.639 | 8.0 | – | – |
| QRS onset | NeuroKit2 0.3.0 ecg_delineate, dwt | 32.4 [29.3, 35.3] | 0.099 | 48.0 | – | – |
| QRS onset | NeuroKit2 0.3.0 ecg_delineate, cwt | 11.3 [9.7, 13.6] | 0.185 | 8.0 | – | – |
| QRS onset | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 6.4 [5.4, 8.3] | 0.709 | 14.0 | – | – |
| QRS end | Bayesian fusion, 12SL-trained (OSET) | 7.4 [6.6, 8.3] | 0.838 | 10.0 | – | – |
| QRS end | Per-beat median (OSET) | 7.2 [6.5, 8.1] | 0.839 | 12.0 | – | – |
| QRS end | Average beat (OSET) | 7.4 [6.7, 8.4] | 0.836 | 12.0 | – | – |
| QRS end | wavedet reimplementation (OSET) | 8.1 [7.3, 9.0] | 0.819 | 8.0 | – | – |
| QRS end | LSIM (OSET) | 7.9 [7.0, 9.1] | 0.786 | 12.0 | – | – |
| QRS end | wavedet, ecg-kit 1.0 (original MATLAB code) | 8.5 [7.6, 9.4] | 0.808 | 8.0 | – | – |
| QRS end | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 8.3 [7.5, 9.3] | 0.803 | 8.0 | – | – |
| QRS end | NeuroKit2 0.3.0 ecg_delineate, dwt | 9.2 [8.2, 10.5] | 0.646 | 14.0 | – | – |
| QRS end | NeuroKit2 0.3.0 ecg_delineate, cwt | 10.6 [9.3, 12.0] | 0.613 | 28.0 | – | – |
| QRS end | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 7.5 [6.8, 8.4] | 0.835 | 10.0 | – | – |
| T peak | Bayesian fusion, 12SL-trained (OSET) | 5.3 [4.0, 7.2] | 0.941 | 4.0 | – | – |
| T peak | Per-beat median (OSET) | 5.3 [4.0, 7.1] | 0.941 | 4.0 | – | – |
| T peak | Average beat (OSET) | 5.2 [4.0, 7.2] | 0.935 | 4.0 | – | – |
| T peak | wavedet reimplementation (OSET) | 3.2 [2.7, 4.5] | 0.975 | 2.0 | – | – |
| T peak | LSIM (OSET) | 3.1 [2.7, 4.4] | 0.974 | 2.0 | – | – |
| T peak | wavedet, ecg-kit 1.0 (original MATLAB code) | 3.0 [2.2, 4.5] | 0.955 | 2.0 | – | – |
| T peak | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 3.3 [2.3, 4.8] | 0.936 | 2.0 | – | – |
| T peak | NeuroKit2 0.3.0 ecg_delineate, dwt | 16.1 [8.0, 26.2] | 0.678 | 4.0 | – | – |
| T peak | NeuroKit2 0.3.0 ecg_delineate, cwt | 6.9 [3.5, 19.8] | 0.742 | 4.0 | – | – |
| T peak | NeuroKit2 0.3.0 ecg_delineate, peak | 11.8 [5.8, 21.3] | 0.724 | 4.0 | – | – |
| T peak | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 5.3 [4.0, 7.2] | 0.941 | 4.0 | – | – |
| T end | Bayesian fusion, 12SL-trained (OSET) | 17.3 [13.2, 22.2] | 0.836 | 10.0 | – | – |
| T end | Per-beat median (OSET) | 16.7 [13.0, 21.5] | 0.836 | 12.0 | – | – |
| T end | Average beat (OSET) | 15.7 [12.3, 20.9] | 0.845 | 12.0 | – | – |
| T end | wavedet reimplementation (OSET) | 17.5 [12.9, 22.9] | 0.773 | 10.0 | – | – |
| T end | LSIM (OSET) | 18.6 [14.6, 23.2] | 0.819 | 14.0 | – | – |
| T end | wavedet, ecg-kit 1.0 (original MATLAB code) | 18.1 [13.9, 23.4] | 0.752 | 10.0 | – | – |
| T end | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 18.0 [14.0, 23.5] | 0.732 | 10.0 | – | – |
| T end | NeuroKit2 0.3.0 ecg_delineate, dwt | 25.7 [20.7, 30.0] | 0.704 | 32.0 | – | – |
| T end | NeuroKit2 0.3.0 ecg_delineate, cwt | 22.6 [16.1, 29.5] | 0.703 | 12.0 | – | – |
| T end | NeuroKit2 0.3.0 ecg_delineate, peak | 21.0 [16.9, 26.2] | 0.749 | 32.0 | – | – |
| T end | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 17.2 [13.1, 22.2] | 0.836 | 10.0 | – | – |
| PR interval | Bayesian fusion, 12SL-trained (OSET) | 10.3 [8.9, 12.3] | 0.828 | 6.0 | 67.6 [62.4, 72.6] | fail (-2.8, 10.1) |
| PR interval | Per-beat median (OSET) | 11.3 [9.9, 13.1] | 0.820 | 8.0 | 64.0 [57.8, 70.0] | fail (-4.2, 11.0) |
| PR interval | Average beat (OSET) | 10.0 [8.6, 11.9] | 0.832 | 6.0 | 69.1 [63.5, 74.3] | pass (-1.6, 9.9) |
| PR interval | wavedet reimplementation (OSET) | 11.0 [9.4, 12.8] | 0.815 | 8.0 | 63.1 [57.8, 68.0] | fail (+2.6, 10.4) |
| PR interval | LSIM (OSET) | 12.3 [10.2, 14.7] | 0.798 | 8.0 | 61.2 [55.0, 67.1] | fail (-1.4, 12.0) |
| PR interval | wavedet, ecg-kit 1.0 (original MATLAB code) | 11.3 [9.8, 13.1] | 0.765 | 8.0 | 60.7 [56.3, 65.3] | fail (+2.6, 11.5) |
| PR interval | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 10.8 [9.4, 12.6] | 0.761 | 8.0 | 61.4 [57.0, 66.0] | fail (+2.8, 11.1) |
| PR interval | NeuroKit2 0.3.0 ecg_delineate, dwt | 32.1 [28.6, 35.3] | 0.446 | 66.0 | 11.2 [6.7, 16.5] | fail (-60.4, 32.9) |
| PR interval | NeuroKit2 0.3.0 ecg_delineate, cwt | 20.7 [15.2, 29.8] | 0.639 | 13.0 | 44.7 [37.1, 52.6] | fail (+2.6, 20.3) |
| PR interval | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 10.5 [9.1, 12.3] | 0.830 | 8.0 | 66.7 [61.5, 71.8] | fail (-4.5, 10.2) |
| P duration | Bayesian fusion, 12SL-trained (OSET) | 15.5 [13.2, 18.8] | 0.544 | 24.0 | 26.5 [20.6, 32.7] | fail (-24.9, 14.5) |
| P duration | Per-beat median (OSET) | 15.3 [13.1, 18.4] | 0.555 | 26.0 | 19.8 [14.5, 25.5] | fail (-27.0, 14.5) |
| P duration | Average beat (OSET) | 14.9 [12.8, 17.8] | 0.571 | 26.0 | 21.9 [16.3, 28.2] | fail (-25.9, 14.1) |
| P duration | wavedet reimplementation (OSET) | 16.5 [13.2, 20.7] | 0.500 | 18.0 | 42.8 [35.5, 50.3] | fail (-19.0, 15.0) |
| P duration | LSIM (OSET) | 15.1 [12.7, 18.3] | 0.593 | 28.0 | 18.3 [13.2, 23.8] | fail (-27.9, 14.5) |
| P duration | wavedet, ecg-kit 1.0 (original MATLAB code) | 15.5 [13.0, 19.3] | 0.462 | 18.0 | 44.7 [37.3, 51.8] | fail (-18.4, 14.9) |
| P duration | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 15.5 [13.0, 19.0] | 0.463 | 16.0 | 44.1 [36.8, 51.0] | fail (-18.2, 15.0) |
| P duration | NeuroKit2 0.3.0 ecg_delineate, dwt | 21.6 [17.8, 25.6] | 0.233 | 30.0 | 24.1 [17.7, 30.6] | fail (-30.8, 20.3) |
| P duration | NeuroKit2 0.3.0 ecg_delineate, cwt | 29.8 [25.5, 34.0] | 0.042 | 28.0 | 23.4 [18.8, 28.2] | fail (-15.3, 31.1) |
| P duration | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 15.3 [13.0, 18.8] | 0.559 | 20.0 | 33.9 [27.4, 40.5] | fail (-22.5, 14.3) |
| QRS duration | Bayesian fusion, 12SL-trained (OSET) | 11.2 [9.8, 13.4] | 0.771 | 26.0 | 9.9 [6.3, 13.8] | fail (-26.5, 11.9) |
| QRS duration | Per-beat median (OSET) | 11.0 [9.5, 13.5] | 0.785 | 22.0 | 12.6 [9.0, 16.3] | fail (-23.0, 11.8) |
| QRS duration | Average beat (OSET) | 11.3 [9.9, 13.7] | 0.763 | 26.0 | 10.7 [7.5, 14.1] | fail (-25.4, 12.0) |
| QRS duration | wavedet reimplementation (OSET) | 11.6 [10.3, 13.6] | 0.753 | 14.0 | 40.4 [34.0, 46.8] | fail (-13.5, 11.9) |
| QRS duration | LSIM (OSET) | 11.4 [9.9, 13.7] | 0.695 | 22.0 | 17.6 [13.6, 22.0] | fail (-22.0, 12.1) |
| QRS duration | wavedet, ecg-kit 1.0 (original MATLAB code) | 12.1 [10.8, 13.8] | 0.738 | 14.0 | 40.9 [34.9, 46.9] | fail (-12.8, 12.5) |
| QRS duration | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 12.1 [10.8, 13.8] | 0.735 | 14.0 | 41.1 [35.2, 47.2] | fail (-12.8, 12.4) |
| QRS duration | NeuroKit2 0.3.0 ecg_delineate, dwt | 34.9 [31.8, 38.1] | 0.164 | 36.0 | 17.4 [13.4, 21.7] | fail (+29.9, 36.0) |
| QRS duration | NeuroKit2 0.3.0 ecg_delineate, cwt | 17.2 [15.1, 19.6] | 0.297 | 30.0 | 12.4 [8.6, 16.5] | fail (-31.6, 17.9) |
| QRS duration | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 11.1 [9.7, 13.3] | 0.775 | 24.0 | 13.0 [9.2, 17.3] | fail (-24.0, 11.7) |
| QT interval | Bayesian fusion, 12SL-trained (OSET) | 18.8 [15.4, 23.2] | 0.823 | 22.0 | 64.0 [57.5, 70.5] | pass (-24.8, 18.3) |
| QT interval | Per-beat median (OSET) | 18.6 [15.2, 23.0] | 0.817 | 22.0 | 68.1 [61.8, 74.1] | pass (-22.3, 18.8) |
| QT interval | Average beat (OSET) | 18.0 [14.8, 22.6] | 0.827 | 22.0 | 65.8 [59.0, 72.2] | pass (-23.8, 17.8) |
| QT interval | wavedet reimplementation (OSET) | 18.4 [14.8, 22.6] | 0.801 | 16.0 | 74.9 [68.6, 81.1] | pass (-17.3, 18.0) |
| QT interval | LSIM (OSET) | 20.0 [16.0, 24.5] | 0.808 | 26.0 | 60.8 [53.6, 67.9] | fail (-26.6, 18.1) |
| QT interval | wavedet, ecg-kit 1.0 (original MATLAB code) | 19.2 [15.4, 23.3] | 0.771 | 16.0 | 73.3 [67.2, 79.1] | pass (-15.8, 19.1) |
| QT interval | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 19.8 [15.8, 24.2] | 0.743 | 16.0 | 72.2 [66.3, 77.8] | pass (-16.9, 19.9) |
| QT interval | NeuroKit2 0.3.0 ecg_delineate, dwt | 39.7 [33.6, 45.8] | 0.530 | 32.0 | 49.0 [42.9, 55.2] | fail (+5.2, 40.3) |
| QT interval | NeuroKit2 0.3.0 ecg_delineate, cwt | 26.5 [21.2, 32.1] | 0.648 | 20.0 | 64.9 [58.1, 71.5] | pass (-17.5, 26.7) |
| QT interval | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 18.7 [15.2, 23.1] | 0.825 | 22.0 | 66.4 [59.9, 72.8] | pass (-23.9, 18.1) |

LaTeX: [secondary.tex](secondary.tex).
