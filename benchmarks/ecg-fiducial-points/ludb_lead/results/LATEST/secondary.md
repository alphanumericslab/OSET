# Secondary metrics

Appendix of [the report](report.md).

Secondary metrics, for comparison with the ecg-diagnosis reports (never bold, never in a headline; benchmarks/PROTOCOL.md, Secondary metrics). On the pairs within the pairing tolerance: the trimmed SD (the SD of the central 90 % of the errors, with its 95 % record-bootstrap interval), Pearson's r of the (reference, method) values, the median absolute error.

*Uni-G: the University of Glasgow Program, whose measurements PTB-XL+ provides.*

| Point | Method | Trimmed SD, central 90 % (ms) [95 % CI] | Pearson r | Median abs. error (ms) | Within the IEC SD tolerance (%) [95 % CI] | IEC-style check (8 %-trimmed mean, SD; ms) |
|---|---|---|---|---|---|---|
| P onset | Bayesian fusion, 12SL-trained (OSET) | 8.9 [8.0, 10.0] | 0.878 | 6.0 | – | – |
| P onset | Per-beat median (OSET) | 8.9 [8.0, 10.0] | 0.878 | 6.0 | – | – |
| P onset | Average beat (OSET) | 8.6 [7.8, 9.6] | 0.881 | 6.0 | – | – |
| P onset | wavedet reimplementation (OSET) | 14.8 [12.9, 16.8] | 0.740 | 8.0 | – | – |
| P onset | LSIM (OSET) | 14.0 [12.3, 16.1] | 0.721 | 8.0 | – | – |
| P onset | wavedet, ecg-kit 1.0 (original MATLAB code) | 17.6 [15.1, 20.2] | 0.654 | 8.0 | – | – |
| P onset | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 20.1 [17.4, 22.8] | 0.634 | 8.0 | – | – |
| P onset | NeuroKit2 0.3.0 ecg_delineate, dwt | 17.2 [15.4, 19.3] | 0.638 | 6.0 | – | – |
| P onset | NeuroKit2 0.3.0 ecg_delineate, cwt | 7.6 [7.0, 8.3] | 0.826 | 10.0 | – | – |
| P onset | NeuroKit2 0.3.0 ecg_delineate, peak | 20.7 [18.3, 23.2] | 0.615 | 8.0 | – | – |
| P onset | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 8.9 [8.0, 10.0] | 0.878 | 6.0 | – | – |
| P peak | Bayesian fusion, 12SL-trained (OSET) | 4.2 [3.7, 4.8] | 0.906 | 4.0 | – | – |
| P peak | Per-beat median (OSET) | 4.2 [3.7, 4.8] | 0.906 | 4.0 | – | – |
| P peak | Average beat (OSET) | 4.2 [3.7, 4.9] | 0.886 | 4.0 | – | – |
| P peak | wavedet reimplementation (OSET) | 13.3 [11.2, 15.8] | 0.742 | 4.0 | – | – |
| P peak | LSIM (OSET) | 5.1 [4.2, 6.3] | 0.849 | 4.0 | – | – |
| P peak | wavedet, ecg-kit 1.0 (original MATLAB code) | 18.1 [15.6, 20.8] | 0.641 | 4.0 | – | – |
| P peak | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 20.6 [17.9, 23.3] | 0.615 | 4.0 | – | – |
| P peak | NeuroKit2 0.3.0 ecg_delineate, dwt | 18.0 [16.4, 19.8] | 0.572 | 2.0 | – | – |
| P peak | NeuroKit2 0.3.0 ecg_delineate, cwt | 3.3 [2.2, 7.0] | 0.764 | 2.0 | – | – |
| P peak | NeuroKit2 0.3.0 ecg_delineate, peak | 16.6 [14.8, 18.5] | 0.606 | 4.0 | – | – |
| P peak | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 4.2 [3.7, 4.8] | 0.906 | 4.0 | – | – |
| P end | Bayesian fusion, 12SL-trained (OSET) | 9.9 [8.9, 11.0] | 0.816 | 6.0 | – | – |
| P end | Per-beat median (OSET) | 9.9 [8.9, 11.0] | 0.816 | 6.0 | – | – |
| P end | Average beat (OSET) | 10.1 [9.1, 11.2] | 0.809 | 6.0 | – | – |
| P end | wavedet reimplementation (OSET) | 9.7 [8.8, 10.9] | 0.764 | 8.0 | – | – |
| P end | LSIM (OSET) | 14.6 [13.3, 16.1] | 0.660 | 10.0 | – | – |
| P end | wavedet, ecg-kit 1.0 (original MATLAB code) | 10.1 [8.9, 11.9] | 0.689 | 8.0 | – | – |
| P end | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 10.9 [9.4, 13.0] | 0.658 | 8.0 | – | – |
| P end | NeuroKit2 0.3.0 ecg_delineate, dwt | 19.9 [18.5, 21.4] | 0.552 | 10.0 | – | – |
| P end | NeuroKit2 0.3.0 ecg_delineate, cwt | 8.5 [7.3, 11.0] | 0.697 | 6.0 | – | – |
| P end | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 9.9 [8.9, 11.0] | 0.816 | 6.0 | – | – |
| QRS onset | Bayesian fusion, 12SL-trained (OSET) | 7.4 [6.8, 8.5] | 0.772 | 6.0 | – | – |
| QRS onset | Per-beat median (OSET) | 7.4 [6.8, 8.5] | 0.771 | 6.0 | – | – |
| QRS onset | Average beat (OSET) | 7.2 [6.6, 8.1] | 0.753 | 6.0 | – | – |
| QRS onset | wavedet reimplementation (OSET) | 7.6 [7.2, 8.4] | 0.765 | 8.0 | – | – |
| QRS onset | LSIM (OSET) | 8.4 [7.7, 9.2] | 0.741 | 6.0 | – | – |
| QRS onset | wavedet, ecg-kit 1.0 (original MATLAB code) | 8.4 [7.7, 9.3] | 0.698 | 8.0 | – | – |
| QRS onset | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 8.4 [7.7, 9.3] | 0.699 | 8.0 | – | – |
| QRS onset | NeuroKit2 0.3.0 ecg_delineate, dwt | 42.9 [41.2, 44.6] | -0.042 | 56.0 | – | – |
| QRS onset | NeuroKit2 0.3.0 ecg_delineate, cwt | 18.9 [17.5, 20.4] | 0.630 | 16.0 | – | – |
| QRS onset | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 7.4 [6.8, 8.5] | 0.772 | 6.0 | – | – |
| QRS end | Bayesian fusion, 12SL-trained (OSET) | 7.4 [6.9, 8.0] | 0.860 | 6.0 | – | – |
| QRS end | Per-beat median (OSET) | 7.4 [6.9, 8.1] | 0.858 | 6.0 | – | – |
| QRS end | Average beat (OSET) | 7.5 [7.0, 8.1] | 0.858 | 6.0 | – | – |
| QRS end | wavedet reimplementation (OSET) | 9.5 [8.9, 10.2] | 0.818 | 6.0 | – | – |
| QRS end | LSIM (OSET) | 10.7 [9.7, 11.7] | 0.754 | 6.0 | – | – |
| QRS end | wavedet, ecg-kit 1.0 (original MATLAB code) | 9.8 [9.1, 10.5] | 0.793 | 6.0 | – | – |
| QRS end | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 9.8 [9.1, 10.5] | 0.790 | 6.0 | – | – |
| QRS end | NeuroKit2 0.3.0 ecg_delineate, dwt | 13.8 [12.6, 15.1] | 0.533 | 10.0 | – | – |
| QRS end | NeuroKit2 0.3.0 ecg_delineate, cwt | 13.3 [12.5, 14.1] | 0.598 | 16.0 | – | – |
| QRS end | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 7.4 [6.9, 8.0] | 0.860 | 6.0 | – | – |
| T peak | Bayesian fusion, 12SL-trained (OSET) | 4.5 [3.9, 5.4] | 0.844 | 2.0 | – | – |
| T peak | Per-beat median (OSET) | 4.5 [3.9, 5.5] | 0.843 | 2.0 | – | – |
| T peak | Average beat (OSET) | 4.7 [4.0, 5.7] | 0.840 | 2.0 | – | – |
| T peak | wavedet reimplementation (OSET) | 4.6 [3.9, 5.7] | 0.864 | 2.0 | – | – |
| T peak | LSIM (OSET) | 4.6 [4.0, 5.3] | 0.873 | 2.0 | – | – |
| T peak | wavedet, ecg-kit 1.0 (original MATLAB code) | 3.3 [2.4, 6.8] | 0.813 | 2.0 | – | – |
| T peak | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 4.2 [2.5, 8.5] | 0.801 | 2.0 | – | – |
| T peak | NeuroKit2 0.3.0 ecg_delineate, dwt | 26.2 [19.7, 32.3] | 0.563 | 2.0 | – | – |
| T peak | NeuroKit2 0.3.0 ecg_delineate, cwt | 19.9 [17.0, 24.8] | 0.613 | 2.0 | – | – |
| T peak | NeuroKit2 0.3.0 ecg_delineate, peak | 28.0 [22.4, 34.6] | 0.549 | 2.0 | – | – |
| T peak | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 4.5 [3.9, 5.4] | 0.844 | 2.0 | – | – |
| T end | Bayesian fusion, 12SL-trained (OSET) | 11.1 [10.0, 12.4] | 0.843 | 8.0 | – | – |
| T end | Per-beat median (OSET) | 11.1 [10.1, 12.4] | 0.842 | 8.0 | – | – |
| T end | Average beat (OSET) | 11.1 [10.2, 12.3] | 0.848 | 8.0 | – | – |
| T end | wavedet reimplementation (OSET) | 10.9 [9.9, 12.2] | 0.827 | 8.0 | – | – |
| T end | LSIM (OSET) | 11.5 [10.3, 13.0] | 0.813 | 10.0 | – | – |
| T end | wavedet, ecg-kit 1.0 (original MATLAB code) | 11.1 [9.6, 13.6] | 0.788 | 8.0 | – | – |
| T end | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 13.9 [11.4, 17.1] | 0.761 | 8.0 | – | – |
| T end | NeuroKit2 0.3.0 ecg_delineate, dwt | 22.9 [19.3, 26.7] | 0.681 | 12.0 | – | – |
| T end | NeuroKit2 0.3.0 ecg_delineate, cwt | 18.8 [16.6, 22.2] | 0.659 | 8.0 | – | – |
| T end | NeuroKit2 0.3.0 ecg_delineate, peak | 32.9 [28.7, 37.2] | 0.586 | 22.0 | – | – |
| T end | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 11.1 [10.0, 12.4] | 0.843 | 8.0 | – | – |
| PR interval | Bayesian fusion, 12SL-trained (OSET) | 11.3 [10.4, 12.3] | 0.810 | 8.0 | – | – |
| PR interval | Per-beat median (OSET) | 11.3 [10.4, 12.3] | 0.810 | 8.0 | – | – |
| PR interval | Average beat (OSET) | 11.0 [10.2, 11.8] | 0.824 | 8.0 | – | – |
| PR interval | wavedet reimplementation (OSET) | 15.2 [13.8, 16.9] | 0.665 | 14.0 | – | – |
| PR interval | LSIM (OSET) | 16.1 [14.6, 17.7] | 0.641 | 12.0 | – | – |
| PR interval | wavedet, ecg-kit 1.0 (original MATLAB code) | 17.6 [15.6, 19.9] | 0.579 | 14.0 | – | – |
| PR interval | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 19.7 [17.5, 22.2] | 0.564 | 14.0 | – | – |
| PR interval | NeuroKit2 0.3.0 ecg_delineate, dwt | 40.6 [38.6, 42.6] | 0.387 | 62.0 | – | – |
| PR interval | NeuroKit2 0.3.0 ecg_delineate, cwt | 22.2 [19.7, 25.0] | 0.696 | 18.0 | – | – |
| PR interval | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 11.3 [10.4, 12.3] | 0.810 | 8.0 | – | – |
| P duration | Bayesian fusion, 12SL-trained (OSET) | 13.7 [12.7, 14.9] | 0.455 | 10.0 | – | – |
| P duration | Per-beat median (OSET) | 13.7 [12.7, 14.9] | 0.455 | 10.0 | – | – |
| P duration | Average beat (OSET) | 13.9 [12.9, 14.9] | 0.482 | 10.0 | – | – |
| P duration | wavedet reimplementation (OSET) | 16.9 [15.5, 18.2] | 0.336 | 12.0 | – | – |
| P duration | LSIM (OSET) | 21.5 [19.5, 23.5] | 0.324 | 14.0 | – | – |
| P duration | wavedet, ecg-kit 1.0 (original MATLAB code) | 18.8 [17.3, 20.4] | 0.292 | 10.0 | – | – |
| P duration | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 20.3 [18.6, 22.2] | 0.272 | 12.0 | – | – |
| P duration | NeuroKit2 0.3.0 ecg_delineate, dwt | 18.4 [17.0, 19.8] | 0.468 | 12.0 | – | – |
| P duration | NeuroKit2 0.3.0 ecg_delineate, cwt | 27.2 [25.8, 28.5] | 0.048 | 22.0 | – | – |
| P duration | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 13.7 [12.7, 14.9] | 0.455 | 10.0 | – | – |
| QRS duration | Bayesian fusion, 12SL-trained (OSET) | 11.7 [10.7, 13.1] | 0.689 | 10.0 | – | – |
| QRS duration | Per-beat median (OSET) | 11.7 [10.7, 13.1] | 0.689 | 10.0 | – | – |
| QRS duration | Average beat (OSET) | 11.6 [10.6, 12.8] | 0.673 | 10.0 | – | – |
| QRS duration | wavedet reimplementation (OSET) | 13.2 [12.3, 14.4] | 0.649 | 12.0 | – | – |
| QRS duration | LSIM (OSET) | 15.2 [13.9, 16.6] | 0.515 | 12.0 | – | – |
| QRS duration | wavedet, ecg-kit 1.0 (original MATLAB code) | 14.2 [13.1, 15.4] | 0.606 | 12.0 | – | – |
| QRS duration | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 14.1 [13.1, 15.3] | 0.599 | 12.0 | – | – |
| QRS duration | NeuroKit2 0.3.0 ecg_delineate, dwt | 39.7 [37.8, 41.4] | 0.231 | 65.0 | – | – |
| QRS duration | NeuroKit2 0.3.0 ecg_delineate, cwt | 32.3 [30.3, 34.5] | 0.129 | 32.0 | – | – |
| QRS duration | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 11.7 [10.7, 13.1] | 0.689 | 10.0 | – | – |
| QT interval | Bayesian fusion, 12SL-trained (OSET) | 14.7 [13.4, 16.5] | 0.779 | 12.0 | – | – |
| QT interval | Per-beat median (OSET) | 14.7 [13.4, 16.5] | 0.779 | 12.0 | – | – |
| QT interval | Average beat (OSET) | 14.5 [13.2, 16.2] | 0.787 | 12.0 | – | – |
| QT interval | wavedet reimplementation (OSET) | 15.2 [13.8, 16.8] | 0.766 | 12.0 | – | – |
| QT interval | LSIM (OSET) | 16.0 [14.6, 17.8] | 0.739 | 12.0 | – | – |
| QT interval | wavedet, ecg-kit 1.0 (original MATLAB code) | 16.8 [14.9, 19.0] | 0.730 | 12.0 | – | – |
| QT interval | wavedet, ecg-kit 1.0 (original MATLAB code), median baseline removed | 19.0 [16.7, 21.5] | 0.705 | 12.0 | – | – |
| QT interval | NeuroKit2 0.3.0 ecg_delineate, dwt | 47.7 [44.6, 51.1] | 0.505 | 52.0 | – | – |
| QT interval | NeuroKit2 0.3.0 ecg_delineate, cwt | 30.4 [28.2, 32.8] | 0.587 | 30.0 | – | – |
| QT interval | Bayesian fusion, Uni-G-trained, fitted on the PTB-XL v2 training pool (OSET) | 14.7 [13.4, 16.5] | 0.779 | 12.0 | – | – |

LaTeX: [secondary.tex](secondary.tex).
