# Secondary metrics

Appendix of [the report](report.md).

Secondary metrics, for comparison with the ecg-diagnosis reports (never bold, never in a headline; benchmarks/PROTOCOL.md, Secondary metrics). On the pairs within the pairing tolerance: the trimmed SD (the SD of the central 90 % of the errors, with its 95 % record-bootstrap interval), Pearson's r of the (reference, method) values, the median absolute error, and for the global intervals the IEC 60601-2-25 tolerances (P duration |mean| ≤ 10 ms, SD ≤ 15 ms; PR interval |mean| ≤ 10 ms, SD ≤ 10 ms; QRS duration |mean| ≤ 10 ms, SD ≤ 10 ms; QT interval |mean| ≤ 25 ms, SD ≤ 30 ms; Table 201.105, biological ECGs; values unverified against the standard's text, PROTOCOL.md): the share of pairs whose |error| is within the SD tolerance, and the IEC-style check, the mean and SD after leaving out the 8 % of the deviations farthest from the mean (as ecg-diagnosis applied it). The reference here is not the CSE expert set: this is not a compliance test.

*Uni-G: the University of Glasgow Program, whose measurements PTB-XL+ provides.*

| Point | Method | Trimmed SD, central 90 % (ms) [95 % CI] | Pearson r | Median abs. error (ms) | Within the IEC SD tolerance (%) [95 % CI] | IEC-style check (8 %-trimmed mean, SD; ms) |
|---|---|---|---|---|---|---|
| P onset | Bayesian fusion, 12SL-trained (OSET) | 10.5 [9.4, 11.8] | 0.941 | 12.0 | – | – |
| P onset | Per-beat median (OSET) | 10.5 [9.3, 12.0] | 0.944 | 8.0 | – | – |
| P onset | Average beat (OSET) | 10.3 [9.1, 11.7] | 0.946 | 8.0 | – | – |
| P onset | wavedet reimplementation (OSET) | 16.4 [11.1, 30.1] | 0.729 | 8.0 | – | – |
| P onset | LSIM (OSET) | 15.3 [12.8, 19.3] | 0.850 | 12.0 | – | – |
| P onset | wavedet, ecg-kit 1.0 (original MATLAB code) | 21.2 [13.2, 30.9] | 0.681 | 8.0 | – | – |
| P onset | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 22.8 [14.3, 31.5] | 0.666 | 12.0 | – | – |
| P onset | NeuroKit2 0.3.0 ecg_delineate, dwt | 15.1 [12.7, 19.0] | 0.843 | 12.0 | – | – |
| P onset | NeuroKit2 0.3.0 ecg_delineate, cwt | 12.2 [10.4, 14.3] | 0.927 | 24.0 | – | – |
| P onset | NeuroKit2 0.3.0 ecg_delineate, peak | 14.6 [12.1, 19.4] | 0.835 | 16.0 | – | – |
| P onset | Bayesian fusion, cardiologist-trained (OSET) | 10.8 [9.4, 12.8] | 0.928 | 8.0 | – | – |
| P onset | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 10.6 [9.5, 12.0] | 0.940 | 16.0 | – | – |
| P peak | Bayesian fusion, 12SL-trained (OSET) | 9.4 [6.2, 14.3] | 0.892 | 8.0 | – | – |
| P peak | Per-beat median (OSET) | 9.4 [6.2, 14.3] | 0.893 | 8.0 | – | – |
| P peak | Average beat (OSET) | 8.6 [6.2, 12.9] | 0.916 | 8.0 | – | – |
| P peak | wavedet reimplementation (OSET) | 13.5 [7.6, 24.2] | 0.780 | 8.0 | – | – |
| P peak | LSIM (OSET) | 10.8 [8.7, 13.1] | 0.904 | 8.0 | – | – |
| P peak | wavedet, ecg-kit 1.0 (original MATLAB code) | 20.3 [11.3, 28.9] | 0.698 | 8.0 | – | – |
| P peak | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 22.2 [12.5, 30.5] | 0.690 | 8.0 | – | – |
| P peak | NeuroKit2 0.3.0 ecg_delineate, dwt | 12.2 [9.4, 17.2] | 0.845 | 8.0 | – | – |
| P peak | NeuroKit2 0.3.0 ecg_delineate, cwt | 59.6 [38.9, 65.9] | 0.089 | 16.0 | – | – |
| P peak | NeuroKit2 0.3.0 ecg_delineate, peak | 11.2 [8.6, 16.5] | 0.831 | 8.0 | – | – |
| P peak | Bayesian fusion, cardiologist-trained (OSET) | 9.5 [6.2, 14.3] | 0.892 | 8.0 | – | – |
| P peak | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 9.4 [6.2, 14.2] | 0.892 | 8.0 | – | – |
| P end | Bayesian fusion, 12SL-trained (OSET) | 9.7 [8.4, 11.9] | 0.858 | 8.0 | – | – |
| P end | Per-beat median (OSET) | 9.8 [8.4, 12.0] | 0.857 | 8.0 | – | – |
| P end | Average beat (OSET) | 10.1 [8.7, 12.6] | 0.901 | 8.0 | – | – |
| P end | wavedet reimplementation (OSET) | 10.4 [9.0, 12.6] | 0.859 | 8.0 | – | – |
| P end | LSIM (OSET) | 11.8 [9.8, 14.4] | 0.791 | 8.0 | – | – |
| P end | wavedet, ecg-kit 1.0 (original MATLAB code) | 12.2 [9.7, 15.3] | 0.784 | 8.0 | – | – |
| P end | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 12.0 [9.6, 15.1] | 0.790 | 8.0 | – | – |
| P end | NeuroKit2 0.3.0 ecg_delineate, dwt | 19.6 [16.3, 23.0] | 0.758 | 16.0 | – | – |
| P end | NeuroKit2 0.3.0 ecg_delineate, cwt | 48.3 [25.7, 57.9] | 0.141 | 16.0 | – | – |
| P end | Bayesian fusion, cardiologist-trained (OSET) | 10.0 [8.8, 12.2] | 0.878 | 12.0 | – | – |
| P end | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 9.6 [8.4, 11.7] | 0.861 | 12.0 | – | – |
| QRS onset | Bayesian fusion, 12SL-trained (OSET) | 6.7 [6.1, 7.4] | 0.789 | 8.0 | – | – |
| QRS onset | Per-beat median (OSET) | 6.9 [6.1, 7.7] | 0.786 | 4.0 | – | – |
| QRS onset | Average beat (OSET) | 6.6 [6.0, 7.4] | 0.791 | 4.0 | – | – |
| QRS onset | wavedet reimplementation (OSET) | 9.0 [7.6, 11.0] | 0.593 | 8.0 | – | – |
| QRS onset | LSIM (OSET) | 8.2 [7.3, 9.1] | 0.698 | 8.0 | – | – |
| QRS onset | wavedet, ecg-kit 1.0 (original MATLAB code) | 9.6 [8.2, 11.9] | 0.463 | 8.0 | – | – |
| QRS onset | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 9.6 [8.2, 11.9] | 0.466 | 8.0 | – | – |
| QRS onset | NeuroKit2 0.3.0 ecg_delineate, dwt | 32.7 [26.9, 38.7] | 0.165 | 76.0 | – | – |
| QRS onset | NeuroKit2 0.3.0 ecg_delineate, cwt | 21.6 [15.4, 28.4] | -0.039 | 20.0 | – | – |
| QRS onset | Bayesian fusion, cardiologist-trained (OSET) | 7.4 [6.6, 8.7] | 0.645 | 8.0 | – | – |
| QRS onset | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 6.8 [6.1, 7.6] | 0.786 | 8.0 | – | – |
| QRS end | Bayesian fusion, 12SL-trained (OSET) | 9.5 [7.8, 12.8] | 0.673 | 8.0 | – | – |
| QRS end | Per-beat median (OSET) | 9.4 [7.7, 12.6] | 0.678 | 8.0 | – | – |
| QRS end | Average beat (OSET) | 9.8 [7.9, 13.1] | 0.647 | 8.0 | – | – |
| QRS end | wavedet reimplementation (OSET) | 10.4 [8.2, 13.6] | 0.646 | 8.0 | – | – |
| QRS end | LSIM (OSET) | 9.2 [7.8, 11.3] | 0.689 | 8.0 | – | – |
| QRS end | wavedet, ecg-kit 1.0 (original MATLAB code) | 10.9 [8.7, 14.0] | 0.612 | 8.0 | – | – |
| QRS end | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 10.9 [8.6, 13.9] | 0.618 | 8.0 | – | – |
| QRS end | NeuroKit2 0.3.0 ecg_delineate, dwt | 15.1 [11.5, 19.6] | 0.350 | 12.0 | – | – |
| QRS end | NeuroKit2 0.3.0 ecg_delineate, cwt | 11.3 [9.5, 13.0] | 0.481 | 12.0 | – | – |
| QRS end | Bayesian fusion, cardiologist-trained (OSET) | 9.5 [7.7, 12.8] | 0.670 | 14.0 | – | – |
| QRS end | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 9.3 [7.6, 12.6] | 0.685 | 8.0 | – | – |
| T peak | Bayesian fusion, 12SL-trained (OSET) | 15.4 [8.0, 28.8] | 0.858 | 8.0 | – | – |
| T peak | Per-beat median (OSET) | 15.3 [8.0, 28.7] | 0.861 | 8.0 | – | – |
| T peak | Average beat (OSET) | 17.4 [8.3, 30.6] | 0.818 | 8.0 | – | – |
| T peak | wavedet reimplementation (OSET) | 14.0 [9.4, 26.4] | 0.802 | 8.0 | – | – |
| T peak | LSIM (OSET) | 13.6 [10.8, 17.9] | 0.840 | 8.0 | – | – |
| T peak | wavedet, ecg-kit 1.0 (original MATLAB code) | 14.7 [9.5, 27.8] | 0.793 | 8.0 | – | – |
| T peak | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 14.0 [9.2, 27.3] | 0.794 | 8.0 | – | – |
| T peak | NeuroKit2 0.3.0 ecg_delineate, dwt | 23.4 [14.1, 32.6] | 0.719 | 12.0 | – | – |
| T peak | NeuroKit2 0.3.0 ecg_delineate, cwt | 20.8 [11.5, 36.8] | 0.675 | 8.0 | – | – |
| T peak | NeuroKit2 0.3.0 ecg_delineate, peak | 26.7 [17.0, 37.6] | 0.612 | 16.0 | – | – |
| T peak | Bayesian fusion, cardiologist-trained (OSET) | 15.2 [8.0, 28.6] | 0.861 | 8.0 | – | – |
| T peak | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 15.4 [8.0, 28.8] | 0.858 | 8.0 | – | – |
| T end | Bayesian fusion, 12SL-trained (OSET) | 18.4 [14.0, 26.1] | 0.886 | 12.0 | – | – |
| T end | Per-beat median (OSET) | 19.8 [14.2, 28.7] | 0.866 | 12.0 | – | – |
| T end | Average beat (OSET) | 19.5 [14.2, 28.6] | 0.845 | 12.0 | – | – |
| T end | wavedet reimplementation (OSET) | 20.0 [15.2, 29.3] | 0.838 | 12.0 | – | – |
| T end | LSIM (OSET) | 20.5 [16.4, 28.2] | 0.823 | 16.0 | – | – |
| T end | wavedet, ecg-kit 1.0 (original MATLAB code) | 19.8 [15.1, 28.4] | 0.825 | 12.0 | – | – |
| T end | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 20.8 [16.1, 29.8] | 0.806 | 12.0 | – | – |
| T end | NeuroKit2 0.3.0 ecg_delineate, dwt | 26.5 [19.7, 33.3] | 0.738 | 20.0 | – | – |
| T end | NeuroKit2 0.3.0 ecg_delineate, cwt | 18.5 [14.8, 24.4] | 0.755 | 16.0 | – | – |
| T end | NeuroKit2 0.3.0 ecg_delineate, peak | 33.0 [26.0, 40.8] | 0.713 | 28.0 | – | – |
| T end | Bayesian fusion, cardiologist-trained (OSET) | 19.1 [14.3, 27.1] | 0.868 | 12.0 | – | – |
| T end | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 18.1 [13.9, 25.9] | 0.886 | 12.0 | – | – |
| PR interval | Bayesian fusion, 12SL-trained (OSET) | 12.2 [11.0, 13.5] | 0.904 | 12.0 | 47.5 [42.6, 52.3] | fail (-4.1, 12.6) |
| PR interval | Per-beat median (OSET) | 12.3 [11.1, 13.7] | 0.908 | 12.0 | 47.6 [42.5, 52.2] | fail (-4.5, 12.7) |
| PR interval | Average beat (OSET) | 12.3 [11.0, 13.8] | 0.909 | 12.0 | 48.7 [43.7, 53.3] | fail (-4.1, 12.7) |
| PR interval | wavedet reimplementation (OSET) | 19.9 [14.0, 31.0] | 0.646 | 12.0 | 41.1 [35.0, 46.7] | fail (+5.0, 19.7) |
| PR interval | LSIM (OSET) | 17.2 [14.7, 21.0] | 0.793 | 12.0 | 37.8 [32.5, 43.0] | fail (-1.0, 18.1) |
| PR interval | wavedet, ecg-kit 1.0 (original MATLAB code) | 21.4 [15.5, 29.2] | 0.635 | 12.0 | 40.5 [35.0, 45.8] | fail (+4.9, 21.0) |
| PR interval | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 23.5 [16.7, 31.0] | 0.610 | 12.0 | 40.1 [34.7, 45.5] | fail (+6.6, 23.1) |
| PR interval | NeuroKit2 0.3.0 ecg_delineate, dwt | 34.6 [28.3, 40.7] | 0.497 | 84.0 | 5.1 [2.1, 9.1] | fail (-84.3, 34.0) |
| PR interval | NeuroKit2 0.3.0 ecg_delineate, cwt | 27.6 [18.9, 32.3] | 0.670 | 28.0 | 15.3 [6.4, 25.2] | fail (+29.1, 28.5) |
| PR interval | Bayesian fusion, cardiologist-trained (OSET) | 13.0 [11.3, 16.1] | 0.866 | 12.0 | 48.2 [42.7, 53.4] | fail (+1.7, 13.7) |
| PR interval | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 12.3 [11.1, 13.7] | 0.901 | 12.0 | 45.9 [41.0, 50.6] | fail (-5.4, 12.7) |
| P duration | Bayesian fusion, 12SL-trained (OSET) | 15.0 [13.2, 17.0] | 0.562 | 12.0 | 52.8 [47.1, 58.3] | fail (-8.1, 15.6) |
| P duration | Per-beat median (OSET) | 15.1 [13.4, 17.1] | 0.557 | 12.0 | 53.8 [47.7, 59.5] | fail (-7.2, 15.7) |
| P duration | Average beat (OSET) | 15.1 [13.3, 17.1] | 0.517 | 12.0 | 53.1 [47.3, 58.7] | fail (-7.2, 15.6) |
| P duration | wavedet reimplementation (OSET) | 19.6 [14.5, 29.7] | 0.206 | 12.0 | 51.1 [44.3, 57.7] | fail (-5.2, 19.9) |
| P duration | LSIM (OSET) | 18.6 [15.6, 22.7] | 0.432 | 16.0 | 48.9 [42.6, 55.0] | fail (-4.5, 19.6) |
| P duration | wavedet, ecg-kit 1.0 (original MATLAB code) | 22.1 [16.4, 30.5] | 0.203 | 12.0 | 50.2 [43.9, 56.3] | fail (-5.7, 22.4) |
| P duration | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 24.6 [17.7, 33.5] | 0.172 | 16.0 | 47.6 [41.3, 53.9] | fail (-5.1, 24.6) |
| P duration | NeuroKit2 0.3.0 ecg_delineate, dwt | 21.3 [18.3, 24.2] | 0.317 | 20.0 | 36.9 [30.4, 43.3] | fail (-16.2, 21.5) |
| P duration | NeuroKit2 0.3.0 ecg_delineate, cwt | 34.4 [24.1, 51.4] | 0.177 | 52.0 | 13.2 [7.4, 19.7] | fail (+44.2, 30.8) |
| P duration | Bayesian fusion, cardiologist-trained (OSET) | 15.2 [13.3, 17.7] | 0.548 | 16.0 | 45.5 [39.5, 51.4] | fail (+11.5, 15.8) |
| P duration | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 14.8 [13.1, 16.7] | 0.577 | 12.0 | 56.5 [50.5, 62.0] | fail (-4.6, 15.4) |
| QRS duration | Bayesian fusion, 12SL-trained (OSET) | 12.3 [10.4, 15.2] | 0.766 | 8.0 | 52.0 [45.7, 57.9] | fail (-2.2, 12.8) |
| QRS duration | Per-beat median (OSET) | 12.0 [10.3, 14.7] | 0.776 | 8.0 | 51.5 [44.9, 58.0] | fail (+3.5, 12.5) |
| QRS duration | Average beat (OSET) | 12.6 [10.6, 15.4] | 0.759 | 8.0 | 51.4 [44.8, 57.6] | fail (+3.1, 13.4) |
| QRS duration | wavedet reimplementation (OSET) | 15.6 [12.5, 18.7] | 0.678 | 12.0 | 48.5 [41.6, 54.9] | fail (-5.5, 15.4) |
| QRS duration | LSIM (OSET) | 12.0 [10.3, 14.2] | 0.747 | 8.0 | 50.3 [44.4, 56.0] | fail (+3.5, 12.5) |
| QRS duration | wavedet, ecg-kit 1.0 (original MATLAB code) | 16.9 [13.9, 19.8] | 0.607 | 12.0 | 46.4 [40.1, 52.7] | fail (-5.9, 17.4) |
| QRS duration | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 16.7 [13.8, 19.7] | 0.616 | 12.0 | 45.7 [39.7, 51.6] | fail (-6.1, 17.2) |
| QRS duration | NeuroKit2 0.3.0 ecg_delineate, dwt | 32.4 [27.1, 38.7] | 0.277 | 80.0 | 3.6 [1.2, 6.7] | fail (+78.3, 32.8) |
| QRS duration | NeuroKit2 0.3.0 ecg_delineate, cwt | 27.4 [21.6, 33.9] | 0.246 | 24.0 | 15.6 [10.1, 21.6] | fail (-1.8, 28.3) |
| QRS duration | Bayesian fusion, cardiologist-trained (OSET) | 13.3 [10.9, 16.2] | 0.723 | 16.0 | 26.4 [21.0, 32.0] | fail (+14.2, 13.3) |
| QRS duration | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 12.2 [10.4, 14.9] | 0.772 | 8.0 | 50.9 [45.1, 56.4] | fail (-2.1, 12.7) |
| QT interval | Bayesian fusion, 12SL-trained (OSET) | 20.2 [16.3, 27.0] | 0.894 | 16.0 | 75.5 [68.4, 81.7] | pass (-9.5, 20.3) |
| QT interval | Per-beat median (OSET) | 21.4 [16.3, 29.3] | 0.878 | 16.0 | 76.5 [68.8, 83.4] | pass (-4.1, 21.1) |
| QT interval | Average beat (OSET) | 21.4 [16.6, 29.4] | 0.857 | 16.0 | 76.2 [68.3, 83.2] | pass (-4.6, 22.1) |
| QT interval | wavedet reimplementation (OSET) | 22.9 [17.9, 31.3] | 0.845 | 16.0 | 70.8 [62.0, 78.9] | pass (-10.4, 24.5) |
| QT interval | LSIM (OSET) | 23.1 [18.6, 30.1] | 0.829 | 16.0 | 71.7 [63.4, 79.3] | pass (-0.8, 24.6) |
| QT interval | wavedet, ecg-kit 1.0 (original MATLAB code) | 24.0 [19.3, 31.4] | 0.824 | 16.0 | 68.6 [60.5, 76.3] | pass (-10.2, 25.7) |
| QT interval | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 24.6 [19.7, 32.5] | 0.805 | 20.0 | 66.2 [58.0, 73.8] | pass (-12.7, 26.4) |
| QT interval | NeuroKit2 0.3.0 ecg_delineate, dwt | 47.0 [38.9, 55.2] | 0.610 | 64.0 | 22.6 [15.8, 29.7] | fail (+54.9, 46.1) |
| QT interval | NeuroKit2 0.3.0 ecg_delineate, cwt | 31.3 [24.1, 38.3] | 0.701 | 28.0 | 55.4 [43.7, 66.5] | fail (+11.6, 32.5) |
| QT interval | Bayesian fusion, cardiologist-trained (OSET) | 21.9 [17.0, 28.8] | 0.870 | 16.0 | 76.0 [68.8, 82.6] | pass (+3.1, 21.7) |
| QT interval | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 20.3 [16.3, 27.3] | 0.892 | 16.0 | 75.6 [68.5, 81.8] | pass (-9.0, 20.6) |

LaTeX: [secondary.tex](secondary.tex).
