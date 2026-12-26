# Delineation: PTB-XL against GE 12SL: strata

Appendix of [the report](report.md).

Per stratum of records and main method: the records of the stratum and those scored, the robust bias and robust SD of the per-record median errors and the pooled RMS, each with its 95 % record-bootstrap interval (B = 4000). The labels (diagnoses, SCP codes) and the reference's own heart rate and QRS duration only group the records; they select or tune nothing. A record can be in several strata. P-wave metrics (P onset, P peak, P end, PR, P duration) leave out the 91 records with atrial fibrillation or flutter (no P wave), and that stratum shows the other points only. Small strata are indicative only. Never bold.

- Heart rate (12SL's ventricular rate, from its mean RR): heart rate < 60 bpm (241 records); heart rate 60–100 bpm (1007 records); heart rate > 100 bpm (93 records); heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) (1110 records); heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) (231 records)
- Wide QRS and bundle branch block: SCP CLBBB, CRBBB or IVCD (102 records); 12SL QRS ≥ 120 ms (114 records); neither (12SL QRS < 120 ms, no such code) (1189 records)
- Rhythm and pacing: SCP AFIB or AFLT (P-wave metrics not reported) (91 records); SCP PACE (paced) (12 records); all scored records (1341 records)
- Size of the reference QT (equal-count bins of the records' reference QT): reference QT 238–366 ms (255 records); reference QT 366–386 ms (279 records); reference QT 386–402 ms (259 records); reference QT 402–422 ms (275 records); reference QT 422–614 ms (273 records)

## PR interval

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 238 | Per-beat median (OSET) | 229 | +0.0 [-2.0, +0.0] | 8.9 [5.9, 8.9] | 13.5 [8.7, 19.3] |
| Heart rate | heart rate < 60 bpm | 238 | Bayesian fusion, 12SL-trained (OSET) | 229 | -2.0 [-2.0, +0.0] | 8.9 [5.9, 8.9] | 13.5 [8.5, 19.7] |
| Heart rate | heart rate < 60 bpm | 238 | wavedet reimplementation (OSET) | 228 | +2.0 [+2.0, +4.0] | 8.9 [7.4, 11.9] | 15.3 [11.0, 20.0] |
| Heart rate | heart rate < 60 bpm | 238 | wavedet, ecg-kit 1.0 (original MATLAB code) | 192 | +2.0 [+2.0, +4.0] | 8.9 [5.9, 8.9] | 12.0 [9.2, 14.9] |
| Heart rate | heart rate < 60 bpm | 238 | NeuroKit2 0.3.0 ecg_delineate, dwt | 227 | -84.0 [-88.0, -78.0] | 26.7 [23.7, 32.6] | 86.7 [83.0, 90.2] |
| Heart rate | heart rate < 60 bpm | 238 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 232 | +1.0 [+0.0, +2.0] | 10.4 [8.9, 13.3] | 16.0 [11.5, 21.6] |
| Heart rate | heart rate 60–100 bpm | 950 | Per-beat median (OSET) | 928 | +2.0 [+0.0, +2.0] | 8.9 [5.9, 8.9] | 11.1 [9.4, 13.0] |
| Heart rate | heart rate 60–100 bpm | 950 | Bayesian fusion, 12SL-trained (OSET) | 928 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 8.9] | 10.3 [8.6, 12.3] |
| Heart rate | heart rate 60–100 bpm | 950 | wavedet reimplementation (OSET) | 925 | +4.0 [+2.0, +4.0] | 8.9 [8.9, 8.9] | 11.7 [10.1, 13.5] |
| Heart rate | heart rate 60–100 bpm | 950 | wavedet, ecg-kit 1.0 (original MATLAB code) | 765 | +4.0 [+4.0, +4.0] | 5.9 [5.9, 8.9] | 10.6 [9.3, 12.1] |
| Heart rate | heart rate 60–100 bpm | 950 | NeuroKit2 0.3.0 ecg_delineate, dwt | 927 | -72.0 [-76.0, -70.0] | 29.7 [26.7, 32.6] | 76.5 [74.6, 78.4] |
| Heart rate | heart rate 60–100 bpm | 950 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 935 | +4.0 [+4.0, +4.0] | 8.9 [8.9, 10.4] | 12.6 [11.6, 13.6] |
| Heart rate | heart rate > 100 bpm | 62 | Per-beat median (OSET) | 54 | -1.0 [-4.0, +4.0] | 10.4 [7.4, 14.8] | 11.7 [9.2, 14.1] |
| Heart rate | heart rate > 100 bpm | 62 | Bayesian fusion, 12SL-trained (OSET) | 54 | -2.0 [-7.0, +1.0] | 8.9 [7.4, 13.3] | 11.8 [9.1, 14.3] |
| Heart rate | heart rate > 100 bpm | 62 | wavedet reimplementation (OSET) | 54 | +0.0 [-2.0, +4.0] | 8.9 [5.9, 13.3] | 15.8 [10.7, 20.9] |
| Heart rate | heart rate > 100 bpm | 62 | wavedet, ecg-kit 1.0 (original MATLAB code) | 45 | +4.0 [-2.0, +6.0] | 8.9 [5.9, 11.9] | 10.9 [7.6, 14.1] |
| Heart rate | heart rate > 100 bpm | 62 | NeuroKit2 0.3.0 ecg_delineate, dwt | 56 | -67.0 [-70.0, -58.0] | 26.7 [14.8, 40.0] | 70.6 [62.7, 77.8] |
| Heart rate | heart rate > 100 bpm | 62 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 56 | +0.0 [-5.0, +5.5] | 11.9 [8.9, 16.3] | 15.3 [11.7, 18.9] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | Per-beat median (OSET) | 1039 | +0.0 [+0.0, +2.0] | 8.9 [5.9, 8.9] | 11.0 [8.9, 13.4] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | Bayesian fusion, 12SL-trained (OSET) | 1039 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 8.9] | 10.4 [8.2, 13.0] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | wavedet reimplementation (OSET) | 1037 | +4.0 [+2.0, +4.0] | 8.9 [8.9, 8.9] | 11.5 [10.2, 13.1] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | wavedet, ecg-kit 1.0 (original MATLAB code) | 860 | +4.0 [+4.0, +4.0] | 5.9 [5.9, 8.9] | 10.8 [9.5, 12.3] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1036 | -74.0 [-76.0, -72.0] | 29.7 [26.7, 32.6] | 78.6 [76.8, 80.4] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1048 | +4.0 [+3.0, +4.0] | 8.9 [8.9, 10.4] | 13.1 [11.7, 15.0] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | Per-beat median (OSET) | 172 | +0.0 [-2.0, +2.0] | 8.9 [5.9, 11.9] | 14.7 [10.9, 18.6] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | Bayesian fusion, 12SL-trained (OSET) | 172 | -2.0 [-4.0, +0.0] | 8.9 [5.9, 8.9] | 14.1 [10.6, 18.0] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | wavedet reimplementation (OSET) | 170 | +0.0 [-2.0, +2.0] | 8.9 [5.9, 11.9] | 18.2 [12.6, 24.0] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | wavedet, ecg-kit 1.0 (original MATLAB code) | 142 | +2.0 [+0.0, +4.0] | 8.9 [5.9, 8.9] | 11.4 [9.0, 13.8] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | NeuroKit2 0.3.0 ecg_delineate, dwt | 174 | -73.0 [-78.0, -68.0] | 31.1 [23.7, 38.5] | 76.2 [71.9, 80.5] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 175 | +0.0 [-2.0, +4.0] | 11.9 [8.9, 14.8] | 15.1 [12.9, 17.5] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | Per-beat median (OSET) | 80 | +0.0 [-4.0, +0.0] | 8.9 [5.9, 11.9] | 25.7 [12.1, 37.2] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | Bayesian fusion, 12SL-trained (OSET) | 80 | -1.0 [-5.0, +0.0] | 7.4 [5.9, 11.9] | 25.4 [11.3, 37.5] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | wavedet reimplementation (OSET) | 79 | +4.0 [+0.0, +6.0] | 11.9 [8.9, 14.8] | 13.9 [11.3, 16.5] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | wavedet, ecg-kit 1.0 (original MATLAB code) | 58 | +6.0 [+2.0, +8.0] | 8.9 [5.9, 11.9] | 12.0 [9.8, 14.1] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | NeuroKit2 0.3.0 ecg_delineate, dwt | 82 | -72.0 [-82.0, -60.0] | 41.5 [28.2, 60.8] | 79.0 [71.5, 85.8] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 83 | +2.0 [+0.0, +8.0] | 20.8 [11.9, 23.7] | 25.1 [17.0, 35.4] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | Per-beat median (OSET) | 88 | -2.0 [-4.0, +0.0] | 8.9 [5.9, 11.9] | 25.4 [13.2, 36.3] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | Bayesian fusion, 12SL-trained (OSET) | 88 | -4.0 [-5.0, +0.0] | 5.9 [5.9, 10.4] | 25.1 [12.6, 36.6] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | wavedet reimplementation (OSET) | 89 | +2.0 [+0.0, +4.0] | 8.9 [8.9, 11.9] | 14.6 [11.5, 17.7] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | wavedet, ecg-kit 1.0 (original MATLAB code) | 67 | +2.0 [+0.0, +6.0] | 8.9 [5.9, 11.9] | 11.0 [9.0, 13.0] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | NeuroKit2 0.3.0 ecg_delineate, dwt | 90 | -68.0 [-83.0, -58.0] | 44.5 [29.7, 50.4] | 77.3 [70.7, 83.6] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 92 | +4.0 [+0.0, +8.0] | 16.3 [13.3, 23.7] | 24.3 [16.6, 33.6] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | Per-beat median (OSET) | 1091 | +0.0 [+0.0, +2.0] | 8.9 [5.9, 8.9] | 9.6 [8.7, 10.7] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | Bayesian fusion, 12SL-trained (OSET) | 1091 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 8.9] | 9.0 [8.1, 10.1] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | wavedet reimplementation (OSET) | 1087 | +2.0 [+2.0, +4.0] | 8.9 [8.9, 8.9] | 12.4 [10.7, 14.3] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | wavedet, ecg-kit 1.0 (original MATLAB code) | 914 | +4.0 [+4.0, +4.0] | 5.9 [5.9, 8.9] | 10.9 [9.6, 12.3] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1087 | -74.0 [-76.0, -72.0] | 29.7 [26.7, 32.6] | 78.3 [76.5, 80.0] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1098 | +4.0 [+2.0, +4.0] | 8.9 [8.9, 10.4] | 12.0 [11.1, 12.9] |
| Rhythm and pacing | SCP PACE (paced) | 12 | Per-beat median (OSET) | 5 | +6.0 [-34.0, +34.0] | 41.5 [0.0, 41.5] | 25.2 [15.9, 32.2] |
| Rhythm and pacing | SCP PACE (paced) | 12 | Bayesian fusion, 12SL-trained (OSET) | 5 | +2.0 [-34.0, +38.0] | 41.5 [0.0, 53.4] | 26.6 [15.5, 34.3] |
| Rhythm and pacing | SCP PACE (paced) | 12 | wavedet reimplementation (OSET) | 6 | +9.0 [-27.0, +32.0] | 34.1 [0.0, 46.0] | 25.6 [16.2, 33.8] |
| Rhythm and pacing | SCP PACE (paced) | 12 | wavedet, ecg-kit 1.0 (original MATLAB code) | 4 | -13.0 [-24.0, +4.0] | 16.3 [0.0, 20.8] | 17.1 [3.2, 24.0] |
| Rhythm and pacing | SCP PACE (paced) | 12 | NeuroKit2 0.3.0 ecg_delineate, dwt | 6 | -87.0 [-116.0, -37.0] | 43.0 [0.0, 66.7] | 86.9 [58.6, 109.1] |
| Rhythm and pacing | SCP PACE (paced) | 12 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 7 | -6.0 [-22.0, +8.0] | 20.8 [0.0, 44.5] | 32.0 [9.7, 52.3] |
| Rhythm and pacing | all scored records | 1250 | Per-beat median (OSET) | 1211 | +0.0 [+0.0, +2.0] | 8.9 [5.9, 8.9] | 11.6 [9.7, 13.7] |
| Rhythm and pacing | all scored records | 1250 | Bayesian fusion, 12SL-trained (OSET) | 1211 | +0.0 [-2.0, +0.0] | 8.9 [5.9, 8.9] | 11.0 [9.1, 13.3] |
| Rhythm and pacing | all scored records | 1250 | wavedet reimplementation (OSET) | 1207 | +2.0 [+2.0, +4.0] | 8.9 [8.9, 8.9] | 12.6 [11.1, 14.4] |
| Rhythm and pacing | all scored records | 1250 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1002 | +4.0 [+4.0, +4.0] | 8.9 [5.9, 8.9] | 10.9 [9.8, 12.3] |
| Rhythm and pacing | all scored records | 1250 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1210 | -74.0 [-76.0, -72.0] | 29.7 [26.7, 32.6] | 78.3 [76.6, 79.9] |
| Rhythm and pacing | all scored records | 1250 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1223 | +4.0 [+2.0, +4.0] | 10.4 [8.9, 11.9] | 13.4 [12.1, 15.0] |
| Size of the reference QT | reference QT 238–366 ms | 211 | Per-beat median (OSET) | 204 | +0.0 [+0.0, +2.0] | 8.9 [5.9, 8.9] | 10.2 [8.5, 11.9] |
| Size of the reference QT | reference QT 238–366 ms | 211 | Bayesian fusion, 12SL-trained (OSET) | 204 | -1.0 [-2.0, +0.0] | 7.4 [5.9, 8.9] | 9.9 [8.2, 11.7] |
| Size of the reference QT | reference QT 238–366 ms | 211 | wavedet reimplementation (OSET) | 203 | +2.0 [+0.0, +2.0] | 5.9 [5.9, 8.9] | 15.1 [10.6, 20.1] |
| Size of the reference QT | reference QT 238–366 ms | 211 | wavedet, ecg-kit 1.0 (original MATLAB code) | 170 | +2.0 [+2.0, +4.0] | 5.9 [5.9, 8.9] | 9.5 [7.6, 11.9] |
| Size of the reference QT | reference QT 238–366 ms | 211 | NeuroKit2 0.3.0 ecg_delineate, dwt | 204 | -70.0 [-74.0, -66.0] | 32.6 [23.7, 35.6] | 74.2 [70.2, 78.2] |
| Size of the reference QT | reference QT 238–366 ms | 211 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 205 | +2.0 [+0.0, +4.0] | 10.4 [8.9, 11.9] | 11.9 [10.2, 13.5] |
| Size of the reference QT | reference QT 366–386 ms | 257 | Per-beat median (OSET) | 252 | +2.0 [+0.0, +2.0] | 8.9 [5.9, 8.9] | 10.7 [8.9, 12.8] |
| Size of the reference QT | reference QT 366–386 ms | 257 | Bayesian fusion, 12SL-trained (OSET) | 252 | +0.0 [-2.0, +0.0] | 8.9 [5.9, 8.9] | 9.4 [8.0, 10.9] |
| Size of the reference QT | reference QT 366–386 ms | 257 | wavedet reimplementation (OSET) | 250 | +2.0 [+2.0, +4.0] | 8.9 [5.9, 8.9] | 12.0 [9.3, 15.1] |
| Size of the reference QT | reference QT 366–386 ms | 257 | wavedet, ecg-kit 1.0 (original MATLAB code) | 195 | +4.0 [+2.0, +4.0] | 8.9 [5.9, 8.9] | 12.5 [8.9, 16.7] |
| Size of the reference QT | reference QT 366–386 ms | 257 | NeuroKit2 0.3.0 ecg_delineate, dwt | 252 | -76.0 [-78.0, -72.0] | 28.2 [23.7, 35.6] | 76.8 [73.4, 80.2] |
| Size of the reference QT | reference QT 366–386 ms | 257 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 254 | +4.0 [+2.0, +5.5] | 11.9 [8.9, 13.3] | 13.2 [11.6, 14.8] |
| Size of the reference QT | reference QT 386–402 ms | 250 | Per-beat median (OSET) | 246 | +2.0 [+0.0, +2.0] | 5.9 [5.9, 8.9] | 10.2 [7.4, 13.8] |
| Size of the reference QT | reference QT 386–402 ms | 250 | Bayesian fusion, 12SL-trained (OSET) | 246 | +0.0 [-1.0, +0.0] | 5.9 [5.9, 8.9] | 9.5 [6.7, 13.2] |
| Size of the reference QT | reference QT 386–402 ms | 250 | wavedet reimplementation (OSET) | 245 | +4.0 [+2.0, +6.0] | 8.9 [5.9, 8.9] | 10.8 [9.2, 12.7] |
| Size of the reference QT | reference QT 386–402 ms | 250 | wavedet, ecg-kit 1.0 (original MATLAB code) | 205 | +4.0 [+4.0, +6.0] | 5.9 [5.9, 8.9] | 10.4 [8.7, 12.2] |
| Size of the reference QT | reference QT 386–402 ms | 250 | NeuroKit2 0.3.0 ecg_delineate, dwt | 247 | -70.0 [-74.0, -68.0] | 23.7 [20.8, 29.7] | 76.0 [72.4, 79.6] |
| Size of the reference QT | reference QT 386–402 ms | 250 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 248 | +4.0 [+2.0, +6.0] | 8.9 [7.4, 10.4] | 11.7 [9.7, 13.9] |
| Size of the reference QT | reference QT 402–422 ms | 266 | Per-beat median (OSET) | 260 | +0.0 [+0.0, +2.0] | 8.9 [5.9, 8.9] | 12.3 [8.5, 17.0] |
| Size of the reference QT | reference QT 402–422 ms | 266 | Bayesian fusion, 12SL-trained (OSET) | 260 | +0.0 [-2.0, +0.0] | 5.9 [5.9, 8.9] | 11.8 [7.9, 16.5] |
| Size of the reference QT | reference QT 402–422 ms | 266 | wavedet reimplementation (OSET) | 261 | +4.0 [+2.0, +4.0] | 8.9 [8.9, 11.9] | 12.8 [9.4, 17.1] |
| Size of the reference QT | reference QT 402–422 ms | 266 | wavedet, ecg-kit 1.0 (original MATLAB code) | 228 | +4.0 [+4.0, +6.0] | 8.9 [5.9, 8.9] | 10.8 [9.2, 12.6] |
| Size of the reference QT | reference QT 402–422 ms | 266 | NeuroKit2 0.3.0 ecg_delineate, dwt | 258 | -78.0 [-82.0, -72.0] | 32.6 [26.7, 37.1] | 80.7 [77.0, 84.3] |
| Size of the reference QT | reference QT 402–422 ms | 266 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 262 | +4.0 [+2.0, +4.0] | 8.9 [5.9, 9.6] | 11.3 [10.1, 12.6] |
| Size of the reference QT | reference QT 422–614 ms | 266 | Per-beat median (OSET) | 249 | +0.0 [-2.0, +0.0] | 8.9 [5.9, 8.9] | 13.8 [9.1, 19.4] |
| Size of the reference QT | reference QT 422–614 ms | 266 | Bayesian fusion, 12SL-trained (OSET) | 249 | -2.0 [-2.0, +0.0] | 8.9 [5.9, 8.9] | 13.8 [8.8, 19.8] |
| Size of the reference QT | reference QT 422–614 ms | 266 | wavedet reimplementation (OSET) | 248 | +2.0 [+2.0, +4.0] | 8.9 [5.9, 8.9] | 12.6 [10.6, 14.7] |
| Size of the reference QT | reference QT 422–614 ms | 266 | wavedet, ecg-kit 1.0 (original MATLAB code) | 204 | +4.0 [+2.0, +5.0] | 7.4 [5.9, 8.9] | 10.9 [8.8, 13.6] |
| Size of the reference QT | reference QT 422–614 ms | 266 | NeuroKit2 0.3.0 ecg_delineate, dwt | 249 | -78.0 [-84.0, -72.0] | 32.6 [26.7, 38.5] | 82.5 [78.6, 86.2] |
| Size of the reference QT | reference QT 422–614 ms | 266 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 254 | +2.0 [+2.0, +4.0] | 11.9 [8.9, 13.3] | 17.7 [13.3, 22.9] |

## P duration

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 238 | Per-beat median (OSET) | 231 | -6.0 [-8.0, -4.0] | 11.9 [8.9, 14.8] | 20.6 [15.9, 25.4] |
| Heart rate | heart rate < 60 bpm | 238 | Bayesian fusion, 12SL-trained (OSET) | 231 | -4.0 [-4.0, -2.0] | 11.9 [8.9, 11.9] | 20.1 [15.0, 25.4] |
| Heart rate | heart rate < 60 bpm | 238 | wavedet reimplementation (OSET) | 230 | +5.0 [+4.0, +8.0] | 13.3 [8.9, 14.8] | 21.1 [16.9, 25.4] |
| Heart rate | heart rate < 60 bpm | 238 | wavedet, ecg-kit 1.0 (original MATLAB code) | 193 | +6.0 [+4.0, +8.0] | 11.9 [8.9, 14.8] | 18.5 [15.2, 21.7] |
| Heart rate | heart rate < 60 bpm | 238 | NeuroKit2 0.3.0 ecg_delineate, dwt | 233 | -2.0 [-4.0, +2.0] | 14.8 [11.9, 17.8] | 17.7 [15.6, 20.0] |
| Heart rate | heart rate < 60 bpm | 238 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 231 | +26.0 [+24.0, +28.0] | 11.9 [10.4, 14.8] | 34.0 [31.1, 37.0] |
| Heart rate | heart rate 60–100 bpm | 950 | Per-beat median (OSET) | 933 | -2.0 [-4.0, -2.0] | 11.9 [8.9, 11.9] | 16.6 [14.8, 18.8] |
| Heart rate | heart rate 60–100 bpm | 950 | Bayesian fusion, 12SL-trained (OSET) | 933 | +0.0 [-2.0, +0.0] | 8.9 [8.9, 11.9] | 15.9 [14.0, 18.0] |
| Heart rate | heart rate 60–100 bpm | 950 | wavedet reimplementation (OSET) | 927 | +6.0 [+6.0, +8.0] | 11.9 [11.9, 11.9] | 18.0 [16.1, 20.0] |
| Heart rate | heart rate 60–100 bpm | 950 | wavedet, ecg-kit 1.0 (original MATLAB code) | 766 | +8.0 [+6.0, +8.0] | 11.9 [8.9, 11.9] | 17.2 [15.5, 19.0] |
| Heart rate | heart rate 60–100 bpm | 950 | NeuroKit2 0.3.0 ecg_delineate, dwt | 938 | -8.0 [-10.0, -8.0] | 14.8 [14.8, 17.8] | 20.8 [19.6, 21.9] |
| Heart rate | heart rate 60–100 bpm | 950 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 929 | +29.0 [+28.0, +30.0] | 10.4 [10.4, 11.9] | 33.8 [32.6, 35.0] |
| Heart rate | heart rate > 100 bpm | 62 | Per-beat median (OSET) | 53 | -4.0 [-6.0, +2.0] | 14.8 [8.9, 17.8] | 13.8 [10.2, 17.2] |
| Heart rate | heart rate > 100 bpm | 62 | Bayesian fusion, 12SL-trained (OSET) | 53 | -2.0 [-6.0, +2.0] | 11.9 [8.9, 14.8] | 13.8 [9.7, 18.1] |
| Heart rate | heart rate > 100 bpm | 62 | wavedet reimplementation (OSET) | 53 | +4.0 [-2.0, +6.0] | 11.9 [8.9, 14.8] | 18.5 [12.2, 24.3] |
| Heart rate | heart rate > 100 bpm | 62 | wavedet, ecg-kit 1.0 (original MATLAB code) | 45 | +4.0 [+0.0, +10.0] | 8.9 [5.9, 14.8] | 16.4 [11.0, 22.0] |
| Heart rate | heart rate > 100 bpm | 62 | NeuroKit2 0.3.0 ecg_delineate, dwt | 54 | -6.0 [-10.0, -3.0] | 10.4 [5.9, 16.3] | 20.3 [14.7, 25.4] |
| Heart rate | heart rate > 100 bpm | 62 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 54 | +26.0 [+24.5, +31.0] | 11.9 [5.9, 18.5] | 39.0 [32.5, 45.8] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | Per-beat median (OSET) | 1046 | -4.0 [-4.0, -2.0] | 8.9 [8.9, 11.9] | 17.4 [15.5, 19.6] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | Bayesian fusion, 12SL-trained (OSET) | 1046 | -2.0 [-2.0, +0.0] | 8.9 [8.9, 11.9] | 16.8 [14.7, 19.0] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | wavedet reimplementation (OSET) | 1041 | +6.0 [+6.0, +8.0] | 11.9 [11.9, 11.9] | 18.4 [16.7, 20.3] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | wavedet, ecg-kit 1.0 (original MATLAB code) | 861 | +8.0 [+6.0, +8.0] | 11.9 [8.9, 11.9] | 17.8 [16.1, 19.5] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1052 | -8.0 [-8.0, -6.0] | 17.8 [14.8, 17.8] | 20.2 [19.2, 21.3] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1043 | +29.0 [+28.0, +30.0] | 10.4 [10.4, 11.9] | 33.8 [32.6, 35.0] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | Per-beat median (OSET) | 171 | -4.0 [-6.0, -2.0] | 11.9 [8.9, 14.8] | 16.8 [13.5, 20.2] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | Bayesian fusion, 12SL-trained (OSET) | 171 | -2.0 [-4.0, +0.0] | 11.9 [8.9, 11.9] | 16.0 [12.7, 19.5] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | wavedet reimplementation (OSET) | 169 | +4.0 [+0.0, +6.0] | 11.9 [8.9, 14.8] | 20.0 [14.4, 25.5] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | wavedet, ecg-kit 1.0 (original MATLAB code) | 143 | +4.0 [+2.0, +6.0] | 11.9 [8.9, 14.8] | 14.7 [12.3, 17.1] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | NeuroKit2 0.3.0 ecg_delineate, dwt | 173 | -8.0 [-10.0, -6.0] | 11.9 [11.9, 14.8] | 20.1 [17.2, 23.0] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 171 | +27.0 [+26.0, +30.0] | 11.9 [8.9, 14.8] | 35.9 [32.2, 39.6] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | Per-beat median (OSET) | 79 | -6.0 [-8.0, -4.0] | 17.8 [8.9, 20.8] | 25.9 [17.7, 35.2] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | Bayesian fusion, 12SL-trained (OSET) | 79 | -2.0 [-6.0, +0.0] | 14.8 [8.9, 20.8] | 25.0 [16.3, 34.7] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | wavedet reimplementation (OSET) | 78 | +7.0 [+2.0, +12.0] | 13.3 [8.9, 19.3] | 22.0 [16.6, 28.1] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | wavedet, ecg-kit 1.0 (original MATLAB code) | 59 | +10.0 [+4.0, +12.0] | 14.8 [8.9, 20.8] | 23.2 [16.3, 30.4] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | NeuroKit2 0.3.0 ecg_delineate, dwt | 80 | -12.0 [-16.0, -2.0] | 20.8 [14.8, 26.7] | 24.9 [21.1, 28.6] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 80 | +28.0 [+26.0, +32.5] | 14.8 [9.6, 22.2] | 34.7 [30.6, 38.9] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | Per-beat median (OSET) | 87 | -4.0 [-6.0, +0.0] | 17.8 [11.9, 23.7] | 30.4 [19.4, 40.7] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | Bayesian fusion, 12SL-trained (OSET) | 87 | -2.0 [-6.0, +2.0] | 17.8 [11.9, 20.8] | 29.1 [17.8, 39.4] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | wavedet reimplementation (OSET) | 87 | +4.0 [+0.0, +8.0] | 14.8 [11.9, 20.8] | 20.3 [14.9, 26.4] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | wavedet, ecg-kit 1.0 (original MATLAB code) | 67 | +6.0 [+0.0, +12.0] | 14.8 [8.9, 20.8] | 22.1 [15.8, 28.8] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | NeuroKit2 0.3.0 ecg_delineate, dwt | 88 | -12.0 [-18.0, -8.0] | 17.8 [14.8, 26.7] | 25.6 [21.9, 29.3] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 88 | +28.5 [+24.0, +34.0] | 17.8 [13.3, 22.2] | 34.3 [30.5, 38.1] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | Per-beat median (OSET) | 1098 | -4.0 [-4.0, -2.0] | 8.9 [8.9, 11.9] | 15.8 [14.4, 17.3] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | Bayesian fusion, 12SL-trained (OSET) | 1098 | -2.0 [-2.0, +0.0] | 8.9 [8.9, 11.9] | 15.3 [13.7, 16.9] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | wavedet reimplementation (OSET) | 1092 | +6.0 [+6.0, +8.0] | 11.9 [11.9, 11.9] | 18.5 [16.7, 20.4] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | wavedet, ecg-kit 1.0 (original MATLAB code) | 916 | +8.0 [+6.0, +8.0] | 11.9 [8.9, 11.9] | 17.0 [15.5, 18.6] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1104 | -8.0 [-8.0, -6.0] | 14.8 [14.8, 17.8] | 19.6 [18.5, 20.6] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1093 | +28.0 [+28.0, +30.0] | 11.9 [10.4, 11.9] | 34.1 [32.9, 35.4] |
| Rhythm and pacing | SCP PACE (paced) | 12 | Per-beat median (OSET) | 5 | +0.0 [-46.0, +40.0] | 32.6 [0.0, 59.3] | 29.5 [12.4, 39.9] |
| Rhythm and pacing | SCP PACE (paced) | 12 | Bayesian fusion, 12SL-trained (OSET) | 5 | +2.0 [-44.0, +40.0] | 32.6 [0.0, 56.3] | 28.4 [11.0, 38.7] |
| Rhythm and pacing | SCP PACE (paced) | 12 | wavedet reimplementation (OSET) | 6 | -7.0 [-26.0, +20.0] | 22.2 [0.0, 38.5] | 22.0 [13.8, 28.1] |
| Rhythm and pacing | SCP PACE (paced) | 12 | wavedet, ecg-kit 1.0 (original MATLAB code) | 4 | -6.0 [-32.0, +10.0] | 22.2 [0.0, 29.7] | 19.9 [9.1, 28.2] |
| Rhythm and pacing | SCP PACE (paced) | 12 | NeuroKit2 0.3.0 ecg_delineate, dwt | 6 | -20.0 [-62.0, +13.0] | 34.1 [0.0, 71.2] | 41.3 [23.8, 54.8] |
| Rhythm and pacing | SCP PACE (paced) | 12 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 6 | +16.0 [-3.0, +48.5] | 28.2 [0.0, 43.0] | 30.2 [13.2, 41.3] |
| Rhythm and pacing | all scored records | 1250 | Per-beat median (OSET) | 1217 | -4.0 [-4.0, -2.0] | 8.9 [8.9, 11.9] | 17.4 [15.6, 19.3] |
| Rhythm and pacing | all scored records | 1250 | Bayesian fusion, 12SL-trained (OSET) | 1217 | -2.0 [-2.0, +0.0] | 8.9 [8.9, 11.9] | 16.7 [14.9, 18.7] |
| Rhythm and pacing | all scored records | 1250 | wavedet reimplementation (OSET) | 1210 | +6.0 [+6.0, +8.0] | 11.9 [11.9, 11.9] | 18.6 [16.9, 20.4] |
| Rhythm and pacing | all scored records | 1250 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1004 | +8.0 [+6.0, +8.0] | 11.9 [8.9, 11.9] | 17.4 [16.0, 18.9] |
| Rhythm and pacing | all scored records | 1250 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1225 | -8.0 [-8.0, -6.0] | 14.8 [14.8, 17.8] | 20.2 [19.2, 21.2] |
| Rhythm and pacing | all scored records | 1250 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1214 | +28.0 [+28.0, +30.0] | 11.9 [10.4, 13.3] | 34.1 [32.9, 35.2] |
| Size of the reference QT | reference QT 238–366 ms | 211 | Per-beat median (OSET) | 204 | -4.0 [-6.0, -2.0] | 11.9 [8.9, 11.9] | 13.0 [11.5, 14.6] |
| Size of the reference QT | reference QT 238–366 ms | 211 | Bayesian fusion, 12SL-trained (OSET) | 204 | -2.0 [-4.0, +0.0] | 8.9 [8.9, 11.9] | 12.5 [10.7, 14.2] |
| Size of the reference QT | reference QT 238–366 ms | 211 | wavedet reimplementation (OSET) | 203 | +4.0 [+2.0, +6.0] | 11.9 [8.9, 14.8] | 18.3 [14.1, 22.9] |
| Size of the reference QT | reference QT 238–366 ms | 211 | wavedet, ecg-kit 1.0 (original MATLAB code) | 170 | +4.0 [+4.0, +6.0] | 8.9 [8.9, 11.9] | 14.6 [12.0, 17.4] |
| Size of the reference QT | reference QT 238–366 ms | 211 | NeuroKit2 0.3.0 ecg_delineate, dwt | 205 | -8.0 [-10.0, -6.0] | 11.9 [11.9, 14.8] | 19.5 [16.8, 22.3] |
| Size of the reference QT | reference QT 238–366 ms | 211 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 202 | +28.0 [+26.0, +30.0] | 11.9 [8.9, 14.1] | 34.2 [31.2, 37.4] |
| Size of the reference QT | reference QT 366–386 ms | 257 | Per-beat median (OSET) | 253 | -2.0 [-4.0, +0.0] | 11.9 [8.9, 11.9] | 16.3 [13.9, 18.9] |
| Size of the reference QT | reference QT 366–386 ms | 257 | Bayesian fusion, 12SL-trained (OSET) | 253 | +0.0 [-2.0, +0.0] | 11.9 [8.9, 11.9] | 15.3 [12.9, 17.9] |
| Size of the reference QT | reference QT 366–386 ms | 257 | wavedet reimplementation (OSET) | 250 | +6.0 [+4.0, +8.0] | 11.9 [8.9, 13.3] | 16.5 [13.8, 19.5] |
| Size of the reference QT | reference QT 366–386 ms | 257 | wavedet, ecg-kit 1.0 (original MATLAB code) | 196 | +8.0 [+5.0, +8.0] | 8.9 [8.9, 11.9] | 17.5 [13.5, 21.7] |
| Size of the reference QT | reference QT 366–386 ms | 257 | NeuroKit2 0.3.0 ecg_delineate, dwt | 254 | -8.0 [-10.0, -6.0] | 14.8 [11.9, 17.8] | 19.2 [17.3, 21.1] |
| Size of the reference QT | reference QT 366–386 ms | 257 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 250 | +28.0 [+27.0, +31.0] | 11.9 [8.9, 14.1] | 34.9 [32.6, 37.4] |
| Size of the reference QT | reference QT 386–402 ms | 250 | Per-beat median (OSET) | 246 | -2.0 [-4.0, -2.0] | 8.9 [8.9, 11.9] | 16.3 [13.3, 19.4] |
| Size of the reference QT | reference QT 386–402 ms | 250 | Bayesian fusion, 12SL-trained (OSET) | 246 | +0.0 [-2.0, +0.0] | 8.9 [7.4, 11.9] | 15.3 [12.3, 18.6] |
| Size of the reference QT | reference QT 386–402 ms | 250 | wavedet reimplementation (OSET) | 244 | +6.0 [+6.0, +8.0] | 11.9 [8.9, 11.9] | 17.6 [14.6, 20.7] |
| Size of the reference QT | reference QT 386–402 ms | 250 | wavedet, ecg-kit 1.0 (original MATLAB code) | 204 | +8.0 [+6.0, +8.0] | 11.9 [8.9, 11.9] | 16.7 [13.7, 20.1] |
| Size of the reference QT | reference QT 386–402 ms | 250 | NeuroKit2 0.3.0 ecg_delineate, dwt | 248 | -8.0 [-8.0, -6.0] | 14.8 [11.9, 17.8] | 18.7 [16.7, 20.7] |
| Size of the reference QT | reference QT 386–402 ms | 250 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 248 | +29.0 [+28.0, +30.5] | 10.4 [7.4, 11.9] | 34.5 [31.9, 37.1] |
| Size of the reference QT | reference QT 402–422 ms | 266 | Per-beat median (OSET) | 263 | -4.0 [-4.0, -2.0] | 8.9 [8.9, 11.9] | 15.9 [13.6, 18.3] |
| Size of the reference QT | reference QT 402–422 ms | 266 | Bayesian fusion, 12SL-trained (OSET) | 263 | -2.0 [-2.0, +0.0] | 11.9 [8.9, 11.9] | 15.5 [13.0, 18.2] |
| Size of the reference QT | reference QT 402–422 ms | 266 | wavedet reimplementation (OSET) | 264 | +8.0 [+4.0, +10.0] | 11.9 [11.9, 14.8] | 19.0 [15.6, 22.7] |
| Size of the reference QT | reference QT 402–422 ms | 266 | wavedet, ecg-kit 1.0 (original MATLAB code) | 229 | +8.0 [+6.0, +10.0] | 11.9 [8.9, 14.8] | 18.0 [15.7, 20.3] |
| Size of the reference QT | reference QT 402–422 ms | 266 | NeuroKit2 0.3.0 ecg_delineate, dwt | 265 | -8.0 [-10.0, -4.0] | 17.8 [14.8, 20.8] | 22.0 [19.6, 24.4] |
| Size of the reference QT | reference QT 402–422 ms | 266 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 265 | +28.0 [+26.0, +30.0] | 11.9 [10.4, 14.8] | 31.7 [29.9, 33.5] |
| Size of the reference QT | reference QT 422–614 ms | 266 | Per-beat median (OSET) | 251 | -4.0 [-6.0, -2.0] | 11.9 [8.9, 11.9] | 23.0 [17.2, 28.7] |
| Size of the reference QT | reference QT 422–614 ms | 266 | Bayesian fusion, 12SL-trained (OSET) | 251 | -2.0 [-2.0, +0.0] | 11.9 [8.9, 11.9] | 22.5 [16.6, 28.3] |
| Size of the reference QT | reference QT 422–614 ms | 266 | wavedet reimplementation (OSET) | 249 | +6.0 [+4.0, +10.0] | 11.9 [11.9, 14.8] | 21.4 [17.0, 25.7] |
| Size of the reference QT | reference QT 422–614 ms | 266 | wavedet, ecg-kit 1.0 (original MATLAB code) | 205 | +8.0 [+6.0, +10.0] | 11.9 [8.9, 14.8] | 19.4 [15.7, 23.2] |
| Size of the reference QT | reference QT 422–614 ms | 266 | NeuroKit2 0.3.0 ecg_delineate, dwt | 253 | -8.0 [-10.0, -4.0] | 20.8 [17.8, 23.7] | 21.2 [19.1, 23.3] |
| Size of the reference QT | reference QT 422–614 ms | 266 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 249 | +29.0 [+26.0, +31.0] | 13.3 [11.9, 16.3] | 35.0 [32.4, 37.9] |

## QRS duration

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 241 | Per-beat median (OSET) | 241 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 5.9] | 8.6 [5.9, 11.5] |
| Heart rate | heart rate < 60 bpm | 241 | Bayesian fusion, 12SL-trained (OSET) | 241 | +0.0 [-2.0, +0.0] | 5.9 [5.9, 5.9] | 7.3 [5.8, 9.2] |
| Heart rate | heart rate < 60 bpm | 241 | wavedet reimplementation (OSET) | 241 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 8.9] | 18.8 [17.6, 20.2] |
| Heart rate | heart rate < 60 bpm | 241 | wavedet, ecg-kit 1.0 (original MATLAB code) | 241 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 8.9] | 18.7 [17.6, 19.7] |
| Heart rate | heart rate < 60 bpm | 241 | NeuroKit2 0.3.0 ecg_delineate, dwt | 233 | +92.0 [+88.0, +98.0] | 26.7 [23.7, 29.7] | 94.7 [91.2, 98.2] |
| Heart rate | heart rate < 60 bpm | 241 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 241 | +26.0 [+24.0, +30.0] | 14.8 [11.9, 14.8] | 30.1 [28.6, 31.6] |
| Heart rate | heart rate 60–100 bpm | 1007 | Per-beat median (OSET) | 1007 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 5.9] | 8.9 [7.1, 10.9] |
| Heart rate | heart rate 60–100 bpm | 1007 | Bayesian fusion, 12SL-trained (OSET) | 1007 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 5.9] | 8.1 [6.3, 10.3] |
| Heart rate | heart rate 60–100 bpm | 1007 | wavedet reimplementation (OSET) | 1007 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 8.9] | 18.8 [18.2, 19.3] |
| Heart rate | heart rate 60–100 bpm | 1007 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1006 | +18.0 [+18.0, +18.0] | 5.9 [5.9, 8.9] | 18.9 [18.4, 19.5] |
| Heart rate | heart rate 60–100 bpm | 1007 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1003 | +72.0 [+70.0, +74.0] | 32.6 [29.7, 35.6] | 74.9 [73.0, 76.7] |
| Heart rate | heart rate 60–100 bpm | 1007 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1007 | +29.0 [+28.0, +30.0] | 13.3 [11.9, 14.8] | 32.1 [31.3, 32.9] |
| Heart rate | heart rate > 100 bpm | 93 | Per-beat median (OSET) | 93 | +2.0 [+2.0, +4.0] | 5.9 [3.0, 5.9] | 10.5 [6.2, 14.3] |
| Heart rate | heart rate > 100 bpm | 93 | Bayesian fusion, 12SL-trained (OSET) | 93 | +2.0 [+0.0, +4.0] | 5.9 [3.0, 5.9] | 10.4 [5.8, 14.5] |
| Heart rate | heart rate > 100 bpm | 93 | wavedet reimplementation (OSET) | 93 | +18.0 [+16.0, +20.0] | 5.9 [5.9, 8.9] | 20.6 [18.4, 23.0] |
| Heart rate | heart rate > 100 bpm | 93 | wavedet, ecg-kit 1.0 (original MATLAB code) | 93 | +18.0 [+16.0, +20.0] | 8.9 [5.9, 8.9] | 20.5 [18.6, 22.6] |
| Heart rate | heart rate > 100 bpm | 93 | NeuroKit2 0.3.0 ecg_delineate, dwt | 92 | +52.0 [+46.0, +59.0] | 29.7 [20.8, 35.6] | 58.8 [53.5, 64.0] |
| Heart rate | heart rate > 100 bpm | 93 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 93 | +36.0 [+32.0, +38.0] | 14.8 [10.4, 17.8] | 37.3 [34.6, 39.7] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | Per-beat median (OSET) | 1110 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 5.9] | 8.5 [7.0, 10.2] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | Bayesian fusion, 12SL-trained (OSET) | 1110 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 5.9] | 7.8 [6.3, 9.8] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | wavedet reimplementation (OSET) | 1110 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 8.9] | 18.6 [18.1, 19.2] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1110 | +18.0 [+18.0, +18.0] | 5.9 [5.9, 8.9] | 18.8 [18.3, 19.4] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1098 | +76.0 [+74.0, +78.0] | 32.6 [29.7, 35.6] | 80.1 [78.2, 81.8] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1110 | +28.0 [+28.0, +30.0] | 14.8 [11.9, 14.8] | 31.3 [30.6, 32.1] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | Per-beat median (OSET) | 231 | +2.0 [+2.0, +2.0] | 5.9 [3.0, 5.9] | 11.2 [7.2, 15.0] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | Bayesian fusion, 12SL-trained (OSET) | 231 | +2.0 [+0.0, +2.0] | 5.9 [3.0, 5.9] | 9.6 [6.7, 12.4] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | wavedet reimplementation (OSET) | 231 | +18.0 [+16.0, +20.0] | 5.9 [5.9, 8.9] | 20.2 [18.8, 21.7] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | wavedet, ecg-kit 1.0 (original MATLAB code) | 230 | +18.0 [+18.0, +20.0] | 5.9 [5.9, 8.9] | 19.6 [18.6, 20.7] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | NeuroKit2 0.3.0 ecg_delineate, dwt | 230 | +60.0 [+54.0, +68.0] | 32.6 [26.7, 38.5] | 65.8 [62.3, 69.1] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 231 | +34.0 [+32.0, +36.0] | 11.9 [11.8, 14.8] | 35.6 [34.0, 37.2] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | Per-beat median (OSET) | 102 | +2.0 [+0.0, +4.0] | 5.9 [5.9, 8.9] | 16.2 [11.5, 20.8] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | Bayesian fusion, 12SL-trained (OSET) | 102 | +2.0 [+0.0, +4.0] | 5.9 [5.9, 8.9] | 15.0 [10.3, 19.4] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | wavedet reimplementation (OSET) | 102 | +20.0 [+17.0, +22.0] | 8.9 [5.9, 11.9] | 23.7 [20.7, 26.9] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | wavedet, ecg-kit 1.0 (original MATLAB code) | 101 | +20.0 [+20.0, +22.0] | 5.9 [3.0, 8.9] | 22.0 [20.0, 24.3] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | NeuroKit2 0.3.0 ecg_delineate, dwt | 102 | +56.0 [+42.0, +64.0] | 41.5 [34.1, 56.3] | 65.9 [59.0, 72.6] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 102 | +14.0 [+7.5, +22.0] | 23.7 [17.8, 28.2] | 25.0 [21.9, 28.0] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | Per-beat median (OSET) | 114 | +2.0 [+0.0, +4.0] | 5.9 [5.9, 8.9] | 17.5 [12.2, 22.7] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | Bayesian fusion, 12SL-trained (OSET) | 114 | +2.0 [+0.0, +2.0] | 5.9 [5.9, 8.9] | 14.9 [10.5, 18.9] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | wavedet reimplementation (OSET) | 114 | +18.0 [+14.0, +20.0] | 11.9 [8.9, 14.8] | 23.2 [20.0, 26.4] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | wavedet, ecg-kit 1.0 (original MATLAB code) | 113 | +20.0 [+18.0, +22.0] | 8.9 [5.9, 11.9] | 21.6 [19.6, 23.7] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | NeuroKit2 0.3.0 ecg_delineate, dwt | 114 | +45.0 [+32.0, +52.0] | 48.9 [32.6, 53.4] | 59.9 [53.6, 66.0] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 114 | +2.5 [+0.0, +6.0] | 17.0 [13.3, 20.8] | 18.1 [15.7, 20.5] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | Per-beat median (OSET) | 1189 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 5.9] | 7.6 [6.1, 9.3] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | Bayesian fusion, 12SL-trained (OSET) | 1189 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 5.9] | 7.2 [5.7, 9.1] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | wavedet reimplementation (OSET) | 1189 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 5.9] | 18.4 [18.0, 18.8] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1189 | +18.0 [+18.0, +18.0] | 5.9 [5.9, 5.9] | 18.6 [18.2, 19.1] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1176 | +76.0 [+74.0, +78.0] | 32.6 [29.7, 35.6] | 79.4 [77.7, 81.1] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1189 | +30.0 [+30.0, +32.0] | 11.9 [11.9, 14.8] | 33.1 [32.4, 33.8] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | Per-beat median (OSET) | 91 | +2.0 [+0.0, +4.0] | 5.9 [3.0, 8.9] | 14.4 [8.0, 20.8] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | Bayesian fusion, 12SL-trained (OSET) | 91 | +2.0 [+0.0, +2.0] | 5.9 [3.0, 8.9] | 11.8 [7.5, 15.8] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | wavedet reimplementation (OSET) | 91 | +18.0 [+16.0, +20.0] | 8.9 [5.9, 11.9] | 20.5 [18.2, 22.9] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | wavedet, ecg-kit 1.0 (original MATLAB code) | 91 | +18.0 [+16.0, +20.0] | 5.9 [5.9, 8.9] | 19.9 [18.2, 21.6] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | NeuroKit2 0.3.0 ecg_delineate, dwt | 91 | +50.0 [+44.0, +58.0] | 29.7 [23.7, 38.5] | 59.7 [53.3, 66.3] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 91 | +34.0 [+30.0, +36.0] | 17.8 [10.4, 20.8] | 36.7 [34.0, 39.4] |
| Rhythm and pacing | SCP PACE (paced) | 12 | Per-beat median (OSET) | 12 | +2.0 [-9.0, +11.0] | 16.3 [3.0, 20.8] | 27.7 [7.8, 46.0] |
| Rhythm and pacing | SCP PACE (paced) | 12 | Bayesian fusion, 12SL-trained (OSET) | 12 | -1.0 [-12.0, +4.0] | 11.9 [3.0, 16.3] | 10.7 [6.1, 14.8] |
| Rhythm and pacing | SCP PACE (paced) | 12 | wavedet reimplementation (OSET) | 12 | +2.0 [-5.0, +19.0] | 14.8 [3.0, 20.8] | 12.9 [8.6, 16.4] |
| Rhythm and pacing | SCP PACE (paced) | 12 | wavedet, ecg-kit 1.0 (original MATLAB code) | 12 | +19.0 [+14.0, +22.0] | 5.9 [1.5, 10.4] | 18.9 [15.9, 21.5] |
| Rhythm and pacing | SCP PACE (paced) | 12 | NeuroKit2 0.3.0 ecg_delineate, dwt | 12 | +22.0 [+4.0, +40.0] | 26.7 [8.9, 66.7] | 48.6 [25.0, 69.7] |
| Rhythm and pacing | SCP PACE (paced) | 12 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 12 | +13.0 [-7.5, +22.0] | 19.3 [5.9, 43.7] | 25.3 [17.5, 31.8] |
| Rhythm and pacing | all scored records | 1341 | Per-beat median (OSET) | 1341 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 5.9] | 9.0 [7.5, 10.6] |
| Rhythm and pacing | all scored records | 1341 | Bayesian fusion, 12SL-trained (OSET) | 1341 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 5.9] | 8.1 [6.7, 9.9] |
| Rhythm and pacing | all scored records | 1341 | wavedet reimplementation (OSET) | 1341 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 8.9] | 18.9 [18.4, 19.4] |
| Rhythm and pacing | all scored records | 1341 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1340 | +18.0 [+18.0, +18.0] | 5.9 [5.9, 8.9] | 19.0 [18.5, 19.5] |
| Rhythm and pacing | all scored records | 1341 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1328 | +74.0 [+72.0, +76.0] | 32.6 [29.7, 35.6] | 77.8 [76.2, 79.4] |
| Rhythm and pacing | all scored records | 1341 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1341 | +30.0 [+28.0, +30.0] | 14.8 [11.9, 14.8] | 32.1 [31.4, 32.8] |
| Size of the reference QT | reference QT 238–366 ms | 255 | Per-beat median (OSET) | 255 | +2.0 [+0.0, +2.0] | 5.9 [5.9, 5.9] | 9.7 [6.3, 13.3] |
| Size of the reference QT | reference QT 238–366 ms | 255 | Bayesian fusion, 12SL-trained (OSET) | 255 | +2.0 [+0.0, +2.0] | 5.9 [3.0, 5.9] | 8.2 [5.8, 10.5] |
| Size of the reference QT | reference QT 238–366 ms | 255 | wavedet reimplementation (OSET) | 255 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 8.9] | 19.6 [18.5, 20.8] |
| Size of the reference QT | reference QT 238–366 ms | 255 | wavedet, ecg-kit 1.0 (original MATLAB code) | 255 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 8.9] | 19.4 [18.4, 20.5] |
| Size of the reference QT | reference QT 238–366 ms | 255 | NeuroKit2 0.3.0 ecg_delineate, dwt | 254 | +66.0 [+60.0, +70.0] | 31.1 [26.7, 38.5] | 70.4 [66.7, 73.9] |
| Size of the reference QT | reference QT 238–366 ms | 255 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 255 | +34.0 [+32.0, +36.0] | 11.9 [8.9, 14.8] | 35.9 [34.4, 37.4] |
| Size of the reference QT | reference QT 366–386 ms | 279 | Per-beat median (OSET) | 279 | +0.0 [+0.0, +2.0] | 5.9 [3.0, 5.9] | 5.7 [4.8, 6.7] |
| Size of the reference QT | reference QT 366–386 ms | 279 | Bayesian fusion, 12SL-trained (OSET) | 279 | +0.0 [+0.0, +0.0] | 5.9 [3.0, 5.9] | 5.5 [4.7, 6.5] |
| Size of the reference QT | reference QT 366–386 ms | 279 | wavedet reimplementation (OSET) | 279 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 5.9] | 18.1 [17.4, 18.8] |
| Size of the reference QT | reference QT 366–386 ms | 279 | wavedet, ecg-kit 1.0 (original MATLAB code) | 279 | +18.0 [+16.0, +18.0] | 5.9 [3.0, 5.9] | 18.4 [17.7, 19.1] |
| Size of the reference QT | reference QT 366–386 ms | 279 | NeuroKit2 0.3.0 ecg_delineate, dwt | 278 | +72.0 [+68.0, +76.0] | 31.1 [23.7, 35.6] | 75.6 [72.4, 78.9] |
| Size of the reference QT | reference QT 366–386 ms | 279 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 279 | +30.0 [+28.0, +32.0] | 11.9 [8.9, 14.8] | 33.0 [31.6, 34.5] |
| Size of the reference QT | reference QT 386–402 ms | 259 | Per-beat median (OSET) | 259 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 5.9] | 8.8 [5.4, 13.1] |
| Size of the reference QT | reference QT 386–402 ms | 259 | Bayesian fusion, 12SL-trained (OSET) | 259 | +0.0 [-2.0, +0.0] | 5.9 [3.0, 5.9] | 9.7 [5.1, 15.0] |
| Size of the reference QT | reference QT 386–402 ms | 259 | wavedet reimplementation (OSET) | 259 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 8.9] | 18.4 [17.5, 19.3] |
| Size of the reference QT | reference QT 386–402 ms | 259 | wavedet, ecg-kit 1.0 (original MATLAB code) | 259 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 8.9] | 18.5 [17.5, 19.5] |
| Size of the reference QT | reference QT 386–402 ms | 259 | NeuroKit2 0.3.0 ecg_delineate, dwt | 257 | +74.0 [+70.0, +78.0] | 26.7 [20.8, 32.6] | 76.4 [72.8, 79.9] |
| Size of the reference QT | reference QT 386–402 ms | 259 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 259 | +28.0 [+27.0, +30.0] | 14.8 [11.9, 14.8] | 31.0 [29.5, 32.4] |
| Size of the reference QT | reference QT 402–422 ms | 275 | Per-beat median (OSET) | 275 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 5.9] | 8.6 [6.1, 11.7] |
| Size of the reference QT | reference QT 402–422 ms | 275 | Bayesian fusion, 12SL-trained (OSET) | 275 | +0.0 [-2.0, +0.0] | 5.9 [5.9, 5.9] | 6.1 [5.5, 6.8] |
| Size of the reference QT | reference QT 402–422 ms | 275 | wavedet reimplementation (OSET) | 275 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 8.9] | 18.3 [17.4, 19.0] |
| Size of the reference QT | reference QT 402–422 ms | 275 | wavedet, ecg-kit 1.0 (original MATLAB code) | 275 | +18.0 [+18.0, +18.0] | 8.9 [5.9, 8.9] | 18.8 [17.9, 19.6] |
| Size of the reference QT | reference QT 402–422 ms | 275 | NeuroKit2 0.3.0 ecg_delineate, dwt | 272 | +76.0 [+72.0, +83.0] | 35.6 [29.7, 40.0] | 81.3 [77.7, 85.0] |
| Size of the reference QT | reference QT 402–422 ms | 275 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 275 | +28.0 [+26.0, +30.0] | 14.8 [11.9, 14.8] | 31.1 [29.5, 32.6] |
| Size of the reference QT | reference QT 422–614 ms | 273 | Per-beat median (OSET) | 273 | +0.0 [+0.0, +2.0] | 5.9 [5.9, 5.9] | 11.4 [8.7, 13.9] |
| Size of the reference QT | reference QT 422–614 ms | 273 | Bayesian fusion, 12SL-trained (OSET) | 273 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 5.9] | 10.2 [7.9, 12.5] |
| Size of the reference QT | reference QT 422–614 ms | 273 | wavedet reimplementation (OSET) | 273 | +16.0 [+16.0, +18.0] | 8.9 [5.9, 8.9] | 20.1 [18.5, 21.8] |
| Size of the reference QT | reference QT 422–614 ms | 273 | wavedet, ecg-kit 1.0 (original MATLAB code) | 272 | +18.0 [+16.0, +18.0] | 8.9 [5.9, 8.9] | 19.8 [18.4, 21.5] |
| Size of the reference QT | reference QT 422–614 ms | 273 | NeuroKit2 0.3.0 ecg_delineate, dwt | 267 | +80.0 [+76.0, +86.0] | 35.6 [29.7, 41.5] | 84.0 [80.2, 87.7] |
| Size of the reference QT | reference QT 422–614 ms | 273 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 273 | +24.0 [+22.0, +27.0] | 20.8 [14.8, 20.8] | 29.3 [27.8, 30.8] |

## QT interval

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 241 | Per-beat median (OSET) | 239 | -2.0 [-4.0, +0.0] | 8.9 [8.9, 11.9] | 18.9 [12.4, 25.0] |
| Heart rate | heart rate < 60 bpm | 241 | Bayesian fusion, 12SL-trained (OSET) | 239 | -2.0 [-2.0, +0.0] | 8.9 [5.9, 8.9] | 17.2 [11.3, 22.8] |
| Heart rate | heart rate < 60 bpm | 241 | wavedet reimplementation (OSET) | 239 | +6.0 [+6.0, +10.0] | 8.9 [8.9, 8.9] | 20.1 [15.9, 24.5] |
| Heart rate | heart rate < 60 bpm | 241 | wavedet, ecg-kit 1.0 (original MATLAB code) | 241 | +8.0 [+6.0, +10.0] | 8.9 [8.9, 11.9] | 19.9 [16.2, 23.7] |
| Heart rate | heart rate < 60 bpm | 241 | NeuroKit2 0.3.0 ecg_delineate, dwt | 239 | +64.0 [+60.0, +68.0] | 26.7 [23.7, 35.6] | 70.3 [66.6, 73.9] |
| Heart rate | heart rate < 60 bpm | 241 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 214 | +53.5 [+39.0, +68.0] | 67.5 [58.6, 76.4] | 71.9 [66.1, 77.6] |
| Heart rate | heart rate 60–100 bpm | 1007 | Per-beat median (OSET) | 1003 | +0.0 [+0.0, +2.0] | 8.9 [8.9, 8.9] | 13.3 [11.8, 14.8] |
| Heart rate | heart rate 60–100 bpm | 1007 | Bayesian fusion, 12SL-trained (OSET) | 1003 | +0.0 [+0.0, +0.0] | 8.9 [8.9, 8.9] | 12.2 [10.7, 13.9] |
| Heart rate | heart rate 60–100 bpm | 1007 | wavedet reimplementation (OSET) | 999 | +8.0 [+8.0, +10.0] | 8.9 [8.9, 8.9] | 22.3 [19.8, 24.7] |
| Heart rate | heart rate 60–100 bpm | 1007 | wavedet, ecg-kit 1.0 (original MATLAB code) | 998 | +8.0 [+8.0, +10.0] | 8.9 [8.9, 8.9] | 21.7 [19.2, 24.2] |
| Heart rate | heart rate 60–100 bpm | 1007 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1000 | +44.0 [+40.0, +46.0] | 38.5 [35.6, 44.5] | 54.7 [52.8, 56.6] |
| Heart rate | heart rate 60–100 bpm | 1007 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1001 | +4.0 [+3.0, +6.0] | 17.8 [14.8, 19.3] | 40.4 [37.9, 43.0] |
| Heart rate | heart rate > 100 bpm | 93 | Per-beat median (OSET) | 92 | +4.0 [+4.0, +8.0] | 11.9 [8.9, 14.8] | 19.2 [14.9, 23.5] |
| Heart rate | heart rate > 100 bpm | 93 | Bayesian fusion, 12SL-trained (OSET) | 92 | +4.0 [+2.0, +7.0] | 11.9 [8.9, 14.8] | 17.9 [14.4, 21.3] |
| Heart rate | heart rate > 100 bpm | 93 | wavedet reimplementation (OSET) | 92 | +13.0 [+6.0, +16.0] | 19.3 [14.8, 25.2] | 26.8 [23.1, 30.3] |
| Heart rate | heart rate > 100 bpm | 93 | wavedet, ecg-kit 1.0 (original MATLAB code) | 92 | +12.0 [+6.0, +17.0] | 19.3 [14.8, 26.7] | 26.6 [22.8, 30.3] |
| Heart rate | heart rate > 100 bpm | 93 | NeuroKit2 0.3.0 ecg_delineate, dwt | 91 | +10.0 [-4.0, +30.0] | 50.4 [38.5, 68.2] | 53.0 [46.7, 59.4] |
| Heart rate | heart rate > 100 bpm | 93 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 93 | +6.0 [+2.0, +9.0] | 14.8 [10.4, 22.2] | 26.0 [21.3, 30.4] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | Per-beat median (OSET) | 1106 | +0.0 [+0.0, +0.0] | 8.9 [8.9, 8.9] | 14.6 [12.6, 16.7] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | Bayesian fusion, 12SL-trained (OSET) | 1106 | +0.0 [+0.0, +0.0] | 8.9 [5.9, 8.9] | 13.3 [11.3, 15.3] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | wavedet reimplementation (OSET) | 1104 | +8.0 [+8.0, +8.0] | 8.9 [8.9, 8.9] | 20.5 [18.2, 22.8] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1104 | +8.0 [+8.0, +8.0] | 8.9 [8.9, 8.9] | 19.9 [17.8, 22.0] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1102 | +49.0 [+46.0, +52.0] | 37.1 [35.6, 41.5] | 59.0 [57.3, 60.7] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1077 | +6.0 [+4.0, +8.0] | 20.8 [19.3, 25.2] | 49.3 [46.8, 51.9] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | Per-beat median (OSET) | 228 | +4.0 [+2.0, +6.0] | 11.9 [8.9, 11.9] | 16.2 [13.6, 18.6] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | Bayesian fusion, 12SL-trained (OSET) | 228 | +2.0 [+0.0, +4.0] | 8.9 [8.9, 11.9] | 15.2 [12.9, 17.5] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | wavedet reimplementation (OSET) | 226 | +12.0 [+10.0, +14.0] | 14.8 [11.9, 17.8] | 29.3 [25.0, 33.6] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | wavedet, ecg-kit 1.0 (original MATLAB code) | 227 | +12.0 [+10.0, +14.0] | 11.9 [11.9, 14.8] | 29.2 [24.4, 34.1] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | NeuroKit2 0.3.0 ecg_delineate, dwt | 228 | +30.0 [+21.0, +36.0] | 43.0 [35.6, 50.4] | 50.9 [47.1, 54.9] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 231 | +6.0 [+4.0, +8.0] | 14.8 [11.9, 17.8] | 28.1 [23.7, 32.6] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | Per-beat median (OSET) | 100 | +2.0 [-1.0, +4.0] | 10.4 [5.9, 14.8] | 16.5 [12.3, 21.1] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | Bayesian fusion, 12SL-trained (OSET) | 100 | -2.0 [-2.0, +2.0] | 10.4 [5.9, 11.9] | 15.2 [10.5, 20.4] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | wavedet reimplementation (OSET) | 99 | +8.0 [+6.0, +12.0] | 11.9 [8.9, 17.8] | 23.2 [18.4, 27.9] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | wavedet, ecg-kit 1.0 (original MATLAB code) | 100 | +8.0 [+6.0, +12.0] | 13.3 [8.9, 16.3] | 23.1 [17.9, 28.3] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | NeuroKit2 0.3.0 ecg_delineate, dwt | 100 | +31.0 [+9.0, +46.0] | 54.9 [41.5, 62.3] | 57.6 [50.8, 64.2] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 100 | +4.5 [-4.0, +10.0] | 35.6 [23.7, 45.2] | 41.8 [34.4, 49.0] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | Per-beat median (OSET) | 111 | +2.0 [+0.0, +4.0] | 11.9 [8.9, 14.8] | 20.1 [14.3, 26.6] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | Bayesian fusion, 12SL-trained (OSET) | 111 | -2.0 [-4.0, +2.0] | 11.9 [8.9, 14.8] | 19.7 [13.5, 26.2] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | wavedet reimplementation (OSET) | 110 | +6.0 [+4.0, +10.0] | 17.8 [11.9, 22.2] | 29.3 [21.8, 36.2] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | wavedet, ecg-kit 1.0 (original MATLAB code) | 112 | +8.0 [+6.0, +12.0] | 14.8 [11.9, 17.8] | 26.5 [20.5, 32.3] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | NeuroKit2 0.3.0 ecg_delineate, dwt | 112 | +27.0 [+12.0, +41.0] | 51.9 [41.5, 60.8] | 55.5 [49.0, 61.7] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 111 | -4.0 [-8.0, +6.0] | 29.7 [23.7, 46.0] | 40.1 [34.1, 46.3] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | Per-beat median (OSET) | 1185 | +0.0 [+0.0, +2.0] | 8.9 [8.9, 8.9] | 14.1 [12.4, 16.0] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | Bayesian fusion, 12SL-trained (OSET) | 1185 | +0.0 [+0.0, +0.0] | 8.9 [8.9, 8.9] | 12.8 [11.2, 14.6] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | wavedet reimplementation (OSET) | 1182 | +8.0 [+8.0, +10.0] | 8.9 [8.9, 8.9] | 21.5 [19.4, 23.7] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1181 | +8.0 [+8.0, +10.0] | 8.9 [8.9, 8.9] | 21.4 [19.3, 23.6] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1180 | +46.0 [+44.0, +50.0] | 38.5 [35.6, 41.5] | 58.0 [56.2, 59.7] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1160 | +6.0 [+5.0, +8.0] | 19.3 [17.8, 22.2] | 46.9 [44.2, 49.4] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | Per-beat median (OSET) | 91 | +6.0 [+4.0, +8.0] | 11.9 [8.9, 17.8] | 27.8 [18.1, 37.3] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | Bayesian fusion, 12SL-trained (OSET) | 91 | +4.0 [+2.0, +6.0] | 14.8 [8.9, 17.8] | 24.6 [16.3, 32.8] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | wavedet reimplementation (OSET) | 90 | +12.0 [+5.0, +17.0] | 20.8 [16.3, 26.7] | 31.6 [24.2, 39.3] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | wavedet, ecg-kit 1.0 (original MATLAB code) | 89 | +12.0 [+10.0, +16.0] | 20.8 [14.8, 26.7] | 29.1 [23.2, 35.2] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | NeuroKit2 0.3.0 ecg_delineate, dwt | 91 | +4.0 [-10.0, +18.0] | 53.4 [41.5, 68.2] | 50.9 [43.9, 57.8] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 87 | +18.0 [+14.0, +28.0] | 28.2 [17.8, 37.1] | 45.8 [37.9, 53.8] |
| Rhythm and pacing | SCP PACE (paced) | 12 | Per-beat median (OSET) | 12 | +1.0 [-23.0, +20.0] | 35.6 [8.9, 53.4] | 30.2 [19.0, 40.8] |
| Rhythm and pacing | SCP PACE (paced) | 12 | Bayesian fusion, 12SL-trained (OSET) | 12 | -14.0 [-28.0, +12.0] | 28.2 [5.9, 47.4] | 28.7 [18.2, 39.5] |
| Rhythm and pacing | SCP PACE (paced) | 12 | wavedet reimplementation (OSET) | 12 | -14.0 [-24.0, +17.0] | 17.8 [3.0, 60.8] | 44.5 [19.7, 66.8] |
| Rhythm and pacing | SCP PACE (paced) | 12 | wavedet, ecg-kit 1.0 (original MATLAB code) | 12 | +5.0 [-5.0, +18.0] | 16.3 [3.0, 29.7] | 22.1 [10.9, 31.7] |
| Rhythm and pacing | SCP PACE (paced) | 12 | NeuroKit2 0.3.0 ecg_delineate, dwt | 12 | -7.0 [-21.0, +44.0] | 37.1 [7.4, 71.2] | 41.6 [24.5, 56.8] |
| Rhythm and pacing | SCP PACE (paced) | 12 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 12 | -12.0 [-42.0, +19.0] | 46.0 [14.8, 74.1] | 45.2 [29.0, 58.9] |
| Rhythm and pacing | all scored records | 1341 | Per-beat median (OSET) | 1334 | +0.0 [+0.0, +2.0] | 8.9 [8.9, 8.9] | 14.9 [13.2, 16.7] |
| Rhythm and pacing | all scored records | 1341 | Bayesian fusion, 12SL-trained (OSET) | 1334 | +0.0 [+0.0, +0.0] | 8.9 [8.9, 8.9] | 13.7 [12.0, 15.5] |
| Rhythm and pacing | all scored records | 1341 | wavedet reimplementation (OSET) | 1330 | +8.0 [+8.0, +10.0] | 8.9 [8.9, 8.9] | 22.2 [20.2, 24.2] |
| Rhythm and pacing | all scored records | 1341 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1331 | +8.0 [+8.0, +10.0] | 8.9 [8.9, 8.9] | 21.8 [19.8, 23.7] |
| Rhythm and pacing | all scored records | 1341 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1330 | +46.0 [+44.0, +48.0] | 38.5 [35.6, 44.5] | 57.7 [56.1, 59.3] |
| Rhythm and pacing | all scored records | 1341 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1308 | +6.0 [+5.0, +7.0] | 20.8 [17.8, 22.2] | 46.3 [43.9, 48.7] |
| Size of the reference QT | reference QT 238–366 ms | 255 | Per-beat median (OSET) | 255 | +4.0 [+2.0, +6.0] | 11.9 [8.9, 11.9] | 17.2 [14.3, 19.9] |
| Size of the reference QT | reference QT 238–366 ms | 255 | Bayesian fusion, 12SL-trained (OSET) | 255 | +4.0 [+2.0, +6.0] | 8.9 [8.9, 11.9] | 16.0 [13.7, 18.2] |
| Size of the reference QT | reference QT 238–366 ms | 255 | wavedet reimplementation (OSET) | 252 | +12.0 [+12.0, +14.0] | 11.9 [8.9, 13.3] | 27.6 [23.3, 31.9] |
| Size of the reference QT | reference QT 238–366 ms | 255 | wavedet, ecg-kit 1.0 (original MATLAB code) | 251 | +12.0 [+12.0, +14.0] | 11.9 [8.9, 11.9] | 28.0 [23.5, 32.6] |
| Size of the reference QT | reference QT 238–366 ms | 255 | NeuroKit2 0.3.0 ecg_delineate, dwt | 254 | +36.0 [+30.0, +44.0] | 41.5 [34.1, 47.5] | 53.9 [50.2, 57.5] |
| Size of the reference QT | reference QT 238–366 ms | 255 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 252 | +6.0 [+5.0, +8.0] | 11.9 [10.4, 15.6] | 34.3 [29.0, 39.4] |
| Size of the reference QT | reference QT 366–386 ms | 279 | Per-beat median (OSET) | 278 | +0.0 [+0.0, +2.0] | 8.9 [5.9, 8.9] | 11.3 [9.3, 13.4] |
| Size of the reference QT | reference QT 366–386 ms | 279 | Bayesian fusion, 12SL-trained (OSET) | 278 | +0.0 [+0.0, +2.0] | 5.9 [5.9, 8.9] | 9.8 [8.1, 11.4] |
| Size of the reference QT | reference QT 366–386 ms | 279 | wavedet reimplementation (OSET) | 278 | +8.0 [+8.0, +10.0] | 8.9 [5.9, 8.9] | 21.0 [16.9, 25.2] |
| Size of the reference QT | reference QT 366–386 ms | 279 | wavedet, ecg-kit 1.0 (original MATLAB code) | 277 | +8.0 [+8.0, +10.0] | 8.9 [5.9, 8.9] | 21.0 [16.5, 25.7] |
| Size of the reference QT | reference QT 366–386 ms | 279 | NeuroKit2 0.3.0 ecg_delineate, dwt | 279 | +46.0 [+40.0, +48.0] | 35.6 [29.7, 41.5] | 54.0 [50.9, 57.3] |
| Size of the reference QT | reference QT 366–386 ms | 279 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 278 | +4.0 [+2.0, +6.0] | 14.8 [11.9, 17.8] | 36.7 [32.2, 41.3] |
| Size of the reference QT | reference QT 386–402 ms | 259 | Per-beat median (OSET) | 258 | +1.0 [+0.0, +2.0] | 7.4 [5.9, 8.9] | 12.0 [9.1, 15.6] |
| Size of the reference QT | reference QT 386–402 ms | 259 | Bayesian fusion, 12SL-trained (OSET) | 258 | +0.0 [+0.0, +2.0] | 8.9 [5.9, 8.9] | 12.0 [7.9, 16.9] |
| Size of the reference QT | reference QT 386–402 ms | 259 | wavedet reimplementation (OSET) | 258 | +10.0 [+8.0, +10.0] | 8.9 [5.9, 8.9] | 19.0 [14.6, 23.6] |
| Size of the reference QT | reference QT 386–402 ms | 259 | wavedet, ecg-kit 1.0 (original MATLAB code) | 259 | +10.0 [+8.0, +12.0] | 8.9 [5.9, 8.9] | 16.4 [13.9, 19.1] |
| Size of the reference QT | reference QT 386–402 ms | 259 | NeuroKit2 0.3.0 ecg_delineate, dwt | 257 | +50.0 [+46.0, +54.0] | 29.7 [23.7, 38.5] | 56.7 [53.2, 60.0] |
| Size of the reference QT | reference QT 386–402 ms | 259 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 256 | +2.0 [+0.0, +6.0] | 14.8 [11.9, 17.8] | 37.7 [32.3, 42.6] |
| Size of the reference QT | reference QT 402–422 ms | 275 | Per-beat median (OSET) | 274 | +0.0 [-2.0, +0.0] | 8.9 [5.9, 8.9] | 18.2 [12.5, 23.7] |
| Size of the reference QT | reference QT 402–422 ms | 275 | Bayesian fusion, 12SL-trained (OSET) | 274 | -2.0 [-2.0, +0.0] | 8.9 [5.9, 8.9] | 15.7 [10.2, 20.8] |
| Size of the reference QT | reference QT 402–422 ms | 275 | wavedet reimplementation (OSET) | 273 | +6.0 [+6.0, +8.0] | 8.9 [8.9, 11.9] | 21.1 [16.5, 25.8] |
| Size of the reference QT | reference QT 402–422 ms | 275 | wavedet, ecg-kit 1.0 (original MATLAB code) | 273 | +8.0 [+6.0, +8.0] | 8.9 [8.9, 11.9] | 19.8 [15.9, 24.0] |
| Size of the reference QT | reference QT 402–422 ms | 275 | NeuroKit2 0.3.0 ecg_delineate, dwt | 274 | +50.0 [+42.0, +56.0] | 41.5 [35.6, 50.4] | 60.7 [57.0, 64.4] |
| Size of the reference QT | reference QT 402–422 ms | 275 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 267 | +6.0 [+2.0, +14.0] | 29.7 [22.2, 37.1] | 53.3 [47.6, 58.8] |
| Size of the reference QT | reference QT 422–614 ms | 273 | Per-beat median (OSET) | 269 | +0.0 [-2.0, +0.0] | 11.9 [8.9, 11.9] | 14.6 [12.5, 17.0] |
| Size of the reference QT | reference QT 422–614 ms | 273 | Bayesian fusion, 12SL-trained (OSET) | 269 | -2.0 [-4.0, -2.0] | 8.9 [8.9, 8.9] | 14.1 [11.5, 16.8] |
| Size of the reference QT | reference QT 422–614 ms | 273 | wavedet reimplementation (OSET) | 269 | +6.0 [+4.0, +8.0] | 11.9 [8.9, 11.9] | 21.9 [17.5, 26.5] |
| Size of the reference QT | reference QT 422–614 ms | 273 | wavedet, ecg-kit 1.0 (original MATLAB code) | 271 | +6.0 [+4.0, +8.0] | 8.9 [8.9, 11.9] | 22.1 [17.7, 26.9] |
| Size of the reference QT | reference QT 422–614 ms | 273 | NeuroKit2 0.3.0 ecg_delineate, dwt | 266 | +45.0 [+39.0, +52.0] | 48.9 [38.5, 56.3] | 62.6 [58.8, 66.5] |
| Size of the reference QT | reference QT 422–614 ms | 273 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 255 | +24.0 [+12.0, +49.0] | 54.9 [43.0, 68.2] | 63.0 [58.0, 68.1] |

**Figure.** The QT error against the size of the reference QT: the records in 5 equal-count bins of their reference QT (x: the bin's median), per main method the robust bias (left) and the pooled RMS (right) of the QT error (ms; method − reference) with their 95 % record-bootstrap intervals (bars). ![QT error against the reference QT](figures/strata_qt.png)

LaTeX: [strata.tex](strata.tex).
