# Secondary metrics

Appendix of [the report](report.md).

Secondary metrics, for comparison with the ecg-diagnosis reports (never bold, never in a headline; benchmarks/PROTOCOL.md, Secondary metrics). On the pairs within the pairing tolerance: the trimmed SD (the SD of the central 90 % of the errors, with its 95 % record-bootstrap interval), Pearson's r of the (reference, method) values, the median absolute error.

| Point | Method | Trimmed SD, central 90 % (ms) [95 % CI] | Pearson r | Median abs. error (ms) | Within the IEC SD tolerance (%) [95 % CI] | IEC-style check (8 %-trimmed mean, SD; ms) |
|---|---|---|---|---|---|---|
| P onset | Bayesian fusion, 12SL-trained (OSET) | 8.9 [8.2, 10.2] | 0.878 | 6.0 | – | – |
| P onset | Per-beat median (OSET) | 8.9 [8.2, 10.2] | 0.878 | 6.0 | – | – |
| P onset | Average beat (OSET) | 8.6 [8.0, 9.8] | 0.881 | 6.0 | – | – |
| P onset | wavedet reimplementation (OSET) | 14.8 [13.2, 17.1] | 0.740 | 8.0 | – | – |
| P onset | LSIM (OSET) | 14.0 [12.5, 16.3] | 0.721 | 8.0 | – | – |
| P onset | wavedet, ecg-kit 1.0 (original MATLAB code) | 17.6 [15.3, 20.4] | 0.654 | 8.0 | – | – |
| P onset | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 20.1 [17.6, 23.1] | 0.634 | 8.0 | – | – |
| P onset | NeuroKit2 0.3.0 ecg_delineate, dwt | 17.2 [15.6, 19.5] | 0.638 | 6.0 | – | – |
| P onset | NeuroKit2 0.3.0 ecg_delineate, cwt | 7.6 [7.2, 8.4] | 0.826 | 10.0 | – | – |
| P onset | NeuroKit2 0.3.0 ecg_delineate, peak | 20.7 [18.5, 23.5] | 0.615 | 8.0 | – | – |
| P onset | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 8.9 [8.2, 10.2] | 0.878 | 6.0 | – | – |
| P peak | Bayesian fusion, 12SL-trained (OSET) | 4.2 [3.8, 5.0] | 0.906 | 4.0 | – | – |
| P peak | Per-beat median (OSET) | 4.2 [3.8, 5.0] | 0.906 | 4.0 | – | – |
| P peak | Average beat (OSET) | 4.2 [3.8, 5.0] | 0.886 | 4.0 | – | – |
| P peak | wavedet reimplementation (OSET) | 13.3 [11.4, 16.1] | 0.742 | 4.0 | – | – |
| P peak | LSIM (OSET) | 5.1 [4.4, 6.5] | 0.849 | 4.0 | – | – |
| P peak | wavedet, ecg-kit 1.0 (original MATLAB code) | 18.1 [15.8, 21.0] | 0.641 | 4.0 | – | – |
| P peak | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 20.6 [18.1, 23.5] | 0.615 | 4.0 | – | – |
| P peak | NeuroKit2 0.3.0 ecg_delineate, dwt | 18.0 [16.6, 20.1] | 0.572 | 2.0 | – | – |
| P peak | NeuroKit2 0.3.0 ecg_delineate, cwt | 3.3 [2.3, 7.3] | 0.764 | 2.0 | – | – |
| P peak | NeuroKit2 0.3.0 ecg_delineate, peak | 16.6 [15.1, 18.8] | 0.606 | 4.0 | – | – |
| P peak | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 4.2 [3.8, 5.0] | 0.906 | 4.0 | – | – |
| P end | Bayesian fusion, 12SL-trained (OSET) | 9.9 [9.1, 11.3] | 0.816 | 6.0 | – | – |
| P end | Per-beat median (OSET) | 9.9 [9.1, 11.3] | 0.816 | 6.0 | – | – |
| P end | Average beat (OSET) | 10.1 [9.3, 11.5] | 0.809 | 6.0 | – | – |
| P end | wavedet reimplementation (OSET) | 9.7 [9.0, 11.0] | 0.764 | 8.0 | – | – |
| P end | LSIM (OSET) | 14.6 [13.5, 16.4] | 0.660 | 10.0 | – | – |
| P end | wavedet, ecg-kit 1.0 (original MATLAB code) | 10.1 [9.0, 12.1] | 0.689 | 8.0 | – | – |
| P end | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 10.9 [9.6, 13.3] | 0.658 | 8.0 | – | – |
| P end | NeuroKit2 0.3.0 ecg_delineate, dwt | 19.9 [18.8, 21.7] | 0.552 | 10.0 | – | – |
| P end | NeuroKit2 0.3.0 ecg_delineate, cwt | 8.5 [7.5, 11.3] | 0.697 | 6.0 | – | – |
| P end | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 9.9 [9.1, 11.3] | 0.816 | 6.0 | – | – |
| QRS onset | Bayesian fusion, 12SL-trained (OSET) | 7.4 [7.0, 8.7] | 0.772 | 6.0 | – | – |
| QRS onset | Per-beat median (OSET) | 7.4 [7.0, 8.7] | 0.771 | 6.0 | – | – |
| QRS onset | Average beat (OSET) | 7.2 [6.8, 8.3] | 0.753 | 6.0 | – | – |
| QRS onset | wavedet reimplementation (OSET) | 7.6 [7.4, 8.6] | 0.765 | 8.0 | – | – |
| QRS onset | LSIM (OSET) | 8.4 [7.9, 9.4] | 0.741 | 6.0 | – | – |
| QRS onset | wavedet, ecg-kit 1.0 (original MATLAB code) | 8.4 [7.9, 9.5] | 0.698 | 8.0 | – | – |
| QRS onset | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 8.4 [7.9, 9.6] | 0.699 | 8.0 | – | – |
| QRS onset | NeuroKit2 0.3.0 ecg_delineate, dwt | 42.9 [41.5, 44.9] | -0.042 | 56.0 | – | – |
| QRS onset | NeuroKit2 0.3.0 ecg_delineate, cwt | 18.9 [17.8, 20.9] | 0.630 | 16.0 | – | – |
| QRS onset | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 7.4 [7.0, 8.7] | 0.772 | 6.0 | – | – |
| QRS end | Bayesian fusion, 12SL-trained (OSET) | 7.4 [7.1, 8.3] | 0.860 | 6.0 | – | – |
| QRS end | Per-beat median (OSET) | 7.4 [7.1, 8.4] | 0.858 | 6.0 | – | – |
| QRS end | Average beat (OSET) | 7.5 [7.2, 8.5] | 0.858 | 6.0 | – | – |
| QRS end | wavedet reimplementation (OSET) | 9.5 [9.1, 10.5] | 0.818 | 6.0 | – | – |
| QRS end | LSIM (OSET) | 10.7 [9.9, 12.0] | 0.754 | 6.0 | – | – |
| QRS end | wavedet, ecg-kit 1.0 (original MATLAB code) | 9.8 [9.3, 10.7] | 0.793 | 6.0 | – | – |
| QRS end | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 9.8 [9.3, 10.7] | 0.790 | 6.0 | – | – |
| QRS end | NeuroKit2 0.3.0 ecg_delineate, dwt | 13.8 [12.9, 15.3] | 0.533 | 10.0 | – | – |
| QRS end | NeuroKit2 0.3.0 ecg_delineate, cwt | 13.3 [12.7, 14.3] | 0.598 | 16.0 | – | – |
| QRS end | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 7.4 [7.1, 8.3] | 0.860 | 6.0 | – | – |
| T peak | Bayesian fusion, 12SL-trained (OSET) | 4.5 [4.0, 5.6] | 0.844 | 2.0 | – | – |
| T peak | Per-beat median (OSET) | 4.5 [4.0, 5.6] | 0.843 | 2.0 | – | – |
| T peak | Average beat (OSET) | 4.7 [4.1, 5.8] | 0.840 | 2.0 | – | – |
| T peak | wavedet reimplementation (OSET) | 4.6 [4.1, 5.9] | 0.864 | 2.0 | – | – |
| T peak | LSIM (OSET) | 4.6 [4.1, 5.5] | 0.873 | 2.0 | – | – |
| T peak | wavedet, ecg-kit 1.0 (original MATLAB code) | 3.3 [2.5, 7.1] | 0.813 | 2.0 | – | – |
| T peak | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 4.2 [2.6, 8.7] | 0.801 | 2.0 | – | – |
| T peak | NeuroKit2 0.3.0 ecg_delineate, dwt | 26.2 [20.1, 32.8] | 0.563 | 2.0 | – | – |
| T peak | NeuroKit2 0.3.0 ecg_delineate, cwt | 19.9 [17.4, 25.6] | 0.613 | 2.0 | – | – |
| T peak | NeuroKit2 0.3.0 ecg_delineate, peak | 28.0 [22.8, 35.2] | 0.549 | 2.0 | – | – |
| T peak | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 4.5 [4.0, 5.6] | 0.844 | 2.0 | – | – |
| T end | Bayesian fusion, 12SL-trained (OSET) | 11.1 [10.2, 12.6] | 0.843 | 8.0 | – | – |
| T end | Per-beat median (OSET) | 11.1 [10.3, 12.6] | 0.842 | 8.0 | – | – |
| T end | Average beat (OSET) | 11.1 [10.3, 12.6] | 0.848 | 8.0 | – | – |
| T end | wavedet reimplementation (OSET) | 10.9 [10.1, 12.4] | 0.827 | 8.0 | – | – |
| T end | LSIM (OSET) | 11.5 [10.5, 13.2] | 0.813 | 10.0 | – | – |
| T end | wavedet, ecg-kit 1.0 (original MATLAB code) | 11.1 [9.7, 13.8] | 0.788 | 8.0 | – | – |
| T end | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 13.9 [11.6, 17.4] | 0.761 | 8.0 | – | – |
| T end | NeuroKit2 0.3.0 ecg_delineate, dwt | 22.9 [19.6, 27.0] | 0.681 | 12.0 | – | – |
| T end | NeuroKit2 0.3.0 ecg_delineate, cwt | 18.8 [16.8, 22.8] | 0.659 | 8.0 | – | – |
| T end | NeuroKit2 0.3.0 ecg_delineate, peak | 32.9 [29.0, 37.6] | 0.586 | 22.0 | – | – |
| T end | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 11.1 [10.2, 12.6] | 0.843 | 8.0 | – | – |
| PR interval | Bayesian fusion, 12SL-trained (OSET) | 11.3 [10.7, 12.6] | 0.810 | 8.0 | – | – |
| PR interval | Per-beat median (OSET) | 11.3 [10.7, 12.6] | 0.810 | 8.0 | – | – |
| PR interval | Average beat (OSET) | 11.0 [10.4, 12.0] | 0.824 | 8.0 | – | – |
| PR interval | wavedet reimplementation (OSET) | 15.2 [14.0, 17.2] | 0.665 | 14.0 | – | – |
| PR interval | LSIM (OSET) | 16.1 [14.9, 18.0] | 0.641 | 12.0 | – | – |
| PR interval | wavedet, ecg-kit 1.0 (original MATLAB code) | 17.6 [15.8, 20.2] | 0.579 | 14.0 | – | – |
| PR interval | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 19.7 [17.7, 22.4] | 0.564 | 14.0 | – | – |
| PR interval | NeuroKit2 0.3.0 ecg_delineate, dwt | 40.6 [38.9, 42.9] | 0.387 | 62.0 | – | – |
| PR interval | NeuroKit2 0.3.0 ecg_delineate, cwt | 22.2 [20.0, 25.4] | 0.696 | 18.0 | – | – |
| PR interval | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 11.3 [10.7, 12.6] | 0.810 | 8.0 | – | – |
| P duration | Bayesian fusion, 12SL-trained (OSET) | 13.7 [13.0, 15.2] | 0.455 | 10.0 | – | – |
| P duration | Per-beat median (OSET) | 13.7 [13.0, 15.2] | 0.455 | 10.0 | – | – |
| P duration | Average beat (OSET) | 13.9 [13.1, 15.2] | 0.482 | 10.0 | – | – |
| P duration | wavedet reimplementation (OSET) | 16.9 [15.8, 18.5] | 0.336 | 12.0 | – | – |
| P duration | LSIM (OSET) | 21.5 [19.8, 23.7] | 0.324 | 14.0 | – | – |
| P duration | wavedet, ecg-kit 1.0 (original MATLAB code) | 18.8 [17.6, 20.6] | 0.292 | 10.0 | – | – |
| P duration | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 20.3 [18.8, 22.4] | 0.272 | 12.0 | – | – |
| P duration | NeuroKit2 0.3.0 ecg_delineate, dwt | 18.4 [17.2, 20.1] | 0.468 | 12.0 | – | – |
| P duration | NeuroKit2 0.3.0 ecg_delineate, cwt | 27.2 [26.1, 28.9] | 0.048 | 22.0 | – | – |
| P duration | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 13.7 [13.0, 15.2] | 0.455 | 10.0 | – | – |
| QRS duration | Bayesian fusion, 12SL-trained (OSET) | 11.7 [10.9, 13.3] | 0.689 | 10.0 | – | – |
| QRS duration | Per-beat median (OSET) | 11.7 [10.9, 13.3] | 0.689 | 10.0 | – | – |
| QRS duration | Average beat (OSET) | 11.6 [10.9, 13.1] | 0.673 | 10.0 | – | – |
| QRS duration | wavedet reimplementation (OSET) | 13.2 [12.5, 14.6] | 0.649 | 12.0 | – | – |
| QRS duration | LSIM (OSET) | 15.2 [14.1, 16.8] | 0.515 | 12.0 | – | – |
| QRS duration | wavedet, ecg-kit 1.0 (original MATLAB code) | 14.2 [13.4, 15.7] | 0.606 | 12.0 | – | – |
| QRS duration | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 14.1 [13.3, 15.6] | 0.599 | 12.0 | – | – |
| QRS duration | NeuroKit2 0.3.0 ecg_delineate, dwt | 39.7 [38.1, 41.8] | 0.231 | 65.0 | – | – |
| QRS duration | NeuroKit2 0.3.0 ecg_delineate, cwt | 32.3 [30.5, 34.8] | 0.129 | 32.0 | – | – |
| QRS duration | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 11.7 [10.9, 13.3] | 0.689 | 10.0 | – | – |
| QT interval | Bayesian fusion, 12SL-trained (OSET) | 14.7 [13.6, 16.7] | 0.779 | 12.0 | – | – |
| QT interval | Per-beat median (OSET) | 14.7 [13.6, 16.7] | 0.779 | 12.0 | – | – |
| QT interval | Average beat (OSET) | 14.5 [13.4, 16.5] | 0.787 | 12.0 | – | – |
| QT interval | wavedet reimplementation (OSET) | 15.2 [14.0, 17.0] | 0.766 | 12.0 | – | – |
| QT interval | LSIM (OSET) | 16.0 [14.8, 18.1] | 0.739 | 12.0 | – | – |
| QT interval | wavedet, ecg-kit 1.0 (original MATLAB code) | 16.8 [15.1, 19.3] | 0.730 | 12.0 | – | – |
| QT interval | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 19.0 [16.9, 21.8] | 0.705 | 12.0 | – | – |
| QT interval | NeuroKit2 0.3.0 ecg_delineate, dwt | 47.7 [44.9, 51.6] | 0.505 | 52.0 | – | – |
| QT interval | NeuroKit2 0.3.0 ecg_delineate, cwt | 30.4 [28.5, 33.1] | 0.587 | 30.0 | – | – |
| QT interval | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 14.7 [13.6, 16.7] | 0.779 | 12.0 | – | – |

LaTeX: [secondary.tex](secondary.tex).
