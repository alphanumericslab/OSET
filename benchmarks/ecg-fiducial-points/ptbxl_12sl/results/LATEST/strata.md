# Delineation: PTB-XL against GE 12SL: strata

Appendix of [the report](report.md).

Per stratum of records and main method: the records of the stratum and those scored, the robust bias and robust SD of the per-record median errors and the pooled RMS, each with its 95 % record-bootstrap interval (B = 4000). The labels (diagnoses, SCP codes) and the reference's own heart rate and QRS duration only group the records; they select or tune nothing. A record can be in several strata. P-wave metrics (P onset, P peak, P end, PR, P duration) leave out the 84 records with atrial fibrillation or flutter (no P wave), and that stratum shows the other points only. Small strata are indicative only. Never bold.

- Heart rate (12SL's ventricular rate, from its mean RR): heart rate < 60 bpm (251 records); heart rate 60–100 bpm (1061 records); heart rate > 100 bpm (108 records); heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) (1134 records); heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) (286 records)
- Wide QRS and bundle branch block: SCP CLBBB, CRBBB or IVCD (127 records); 12SL QRS ≥ 120 ms (134 records); neither (12SL QRS < 120 ms, no such code) (1243 records)
- Rhythm and pacing: SCP AFIB or AFLT (P-wave metrics not reported) (84 records); SCP PACE (paced) (22 records); all scored records (1420 records)
- Size of the reference QT (equal-count bins of the records' reference QT): reference QT 180–364 ms (269 records); reference QT 364–386 ms (297 records); reference QT 386–402 ms (269 records); reference QT 402–424 ms (293 records); reference QT 424–654 ms (292 records)

## PR interval

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 246 | Per-beat median (OSET) | 238 | +0.0 [+0.0, +2.0] | 8.9 [5.9, 8.9] | 12.8 [7.8, 18.8] |
| Heart rate | heart rate < 60 bpm | 246 | Bayesian fusion, 12SL-trained (OSET) | 238 | +0.0 [-2.0, +0.0] | 5.9 [5.9, 8.9] | 12.5 [7.3, 18.6] |
| Heart rate | heart rate < 60 bpm | 246 | wavedet reimplementation (OSET) | 239 | +4.0 [+2.0, +6.0] | 8.9 [8.9, 11.9] | 10.3 [9.1, 11.6] |
| Heart rate | heart rate < 60 bpm | 246 | wavedet, ecg-kit 1.0 (original MATLAB code) | 206 | +6.0 [+4.0, +6.0] | 8.9 [5.9, 10.4] | 10.8 [9.4, 12.3] |
| Heart rate | heart rate < 60 bpm | 246 | NeuroKit2 0.3.0 ecg_delineate, dwt | 238 | -80.0 [-86.0, -76.0] | 29.7 [23.7, 35.6] | 84.0 [80.3, 87.6] |
| Heart rate | heart rate < 60 bpm | 246 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 241 | +4.0 [+3.0, +6.0] | 11.9 [8.9, 13.3] | 12.4 [10.9, 14.0] |
| Heart rate | heart rate 60–100 bpm | 1005 | Per-beat median (OSET) | 966 | +2.0 [+0.0, +2.0] | 5.9 [5.9, 8.9] | 11.9 [9.8, 14.4] |
| Heart rate | heart rate 60–100 bpm | 1005 | Bayesian fusion, 12SL-trained (OSET) | 966 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 8.9] | 11.5 [9.4, 13.9] |
| Heart rate | heart rate 60–100 bpm | 1005 | wavedet reimplementation (OSET) | 966 | +2.0 [+2.0, +4.0] | 8.9 [8.9, 8.9] | 13.5 [11.5, 15.7] |
| Heart rate | heart rate 60–100 bpm | 1005 | wavedet, ecg-kit 1.0 (original MATLAB code) | 772 | +4.0 [+4.0, +6.0] | 5.9 [5.9, 8.9] | 10.4 [9.5, 11.6] |
| Heart rate | heart rate 60–100 bpm | 1005 | NeuroKit2 0.3.0 ecg_delineate, dwt | 967 | -70.0 [-72.0, -68.0] | 29.7 [26.7, 32.6] | 74.3 [72.6, 76.1] |
| Heart rate | heart rate 60–100 bpm | 1005 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 979 | +4.0 [+3.0, +4.0] | 10.4 [8.9, 11.9] | 14.2 [12.6, 16.1] |
| Heart rate | heart rate > 100 bpm | 85 | Per-beat median (OSET) | 73 | +0.0 [-4.0, +2.0] | 11.9 [5.9, 14.8] | 13.5 [10.7, 16.1] |
| Heart rate | heart rate > 100 bpm | 85 | Bayesian fusion, 12SL-trained (OSET) | 73 | -2.0 [-4.0, +0.0] | 11.9 [5.9, 14.8] | 13.0 [10.1, 15.7] |
| Heart rate | heart rate > 100 bpm | 85 | wavedet reimplementation (OSET) | 75 | +2.0 [-2.0, +6.0] | 11.9 [8.9, 14.8] | 15.2 [11.8, 18.6] |
| Heart rate | heart rate > 100 bpm | 85 | wavedet, ecg-kit 1.0 (original MATLAB code) | 71 | +2.0 [-2.0, +6.0] | 11.9 [8.9, 14.8] | 14.5 [11.0, 17.7] |
| Heart rate | heart rate > 100 bpm | 85 | NeuroKit2 0.3.0 ecg_delineate, dwt | 75 | -78.0 [-90.0, -72.0] | 26.7 [20.8, 38.5] | 83.0 [77.0, 88.5] |
| Heart rate | heart rate > 100 bpm | 85 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 77 | -2.0 [-6.0, +2.0] | 14.8 [8.9, 17.8] | 19.8 [13.2, 26.8] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | Per-beat median (OSET) | 1051 | +2.0 [+0.0, +2.0] | 5.9 [5.9, 8.9] | 11.9 [9.4, 14.5] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | Bayesian fusion, 12SL-trained (OSET) | 1051 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 5.9] | 11.4 [9.0, 14.1] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | wavedet reimplementation (OSET) | 1051 | +4.0 [+2.0, +4.0] | 8.9 [8.9, 8.9] | 12.7 [10.8, 14.6] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | wavedet, ecg-kit 1.0 (original MATLAB code) | 857 | +4.0 [+4.0, +6.0] | 5.9 [5.9, 8.9] | 10.1 [9.4, 10.8] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1051 | -74.0 [-76.0, -72.0] | 29.7 [29.7, 32.6] | 76.7 [75.0, 78.5] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1064 | +4.0 [+4.0, +4.0] | 9.6 [8.9, 11.9] | 13.1 [11.9, 14.5] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | Per-beat median (OSET) | 226 | +1.0 [+0.0, +2.0] | 10.4 [8.9, 11.9] | 13.7 [10.6, 16.9] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | Bayesian fusion, 12SL-trained (OSET) | 226 | +0.0 [-2.0, +0.0] | 8.9 [7.4, 10.4] | 13.3 [10.3, 16.3] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | wavedet reimplementation (OSET) | 229 | +2.0 [+0.0, +2.0] | 8.9 [8.9, 11.9] | 15.0 [11.6, 18.4] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | wavedet, ecg-kit 1.0 (original MATLAB code) | 192 | +2.0 [+2.0, +4.0] | 8.9 [8.9, 11.9] | 13.6 [10.7, 16.8] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | NeuroKit2 0.3.0 ecg_delineate, dwt | 229 | -72.0 [-76.0, -68.0] | 29.7 [23.7, 32.6] | 76.9 [73.5, 80.1] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 233 | +0.0 [-2.0, +2.0] | 11.9 [8.9, 13.3] | 18.8 [14.3, 23.4] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | Per-beat median (OSET) | 100 | +0.0 [-2.0, +2.0] | 8.9 [5.9, 11.9] | 16.0 [10.9, 20.8] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | Bayesian fusion, 12SL-trained (OSET) | 100 | -2.0 [-2.0, +0.0] | 8.9 [5.9, 10.4] | 15.6 [9.9, 20.8] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | wavedet reimplementation (OSET) | 100 | +2.0 [+0.0, +4.0] | 11.9 [8.9, 11.9] | 15.3 [10.0, 21.6] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | wavedet, ecg-kit 1.0 (original MATLAB code) | 78 | +4.0 [+2.0, +6.0] | 8.9 [5.9, 11.9] | 10.4 [8.8, 12.0] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | NeuroKit2 0.3.0 ecg_delineate, dwt | 100 | -79.0 [-84.0, -74.0] | 26.7 [19.3, 34.1] | 82.9 [77.4, 88.2] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 103 | +2.0 [-1.0, +6.0] | 11.9 [8.9, 14.8] | 18.5 [12.1, 25.4] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | Per-beat median (OSET) | 92 | +2.0 [-1.0, +4.0] | 8.9 [7.4, 11.9] | 25.1 [14.8, 35.0] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | Bayesian fusion, 12SL-trained (OSET) | 92 | +0.0 [-2.0, +2.0] | 8.9 [7.4, 11.9] | 24.6 [14.5, 34.2] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | wavedet reimplementation (OSET) | 92 | +2.0 [+2.0, +6.0] | 11.9 [8.9, 14.8] | 22.6 [12.7, 32.4] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | wavedet, ecg-kit 1.0 (original MATLAB code) | 73 | +4.0 [+0.0, +8.0] | 8.9 [8.9, 11.9] | 12.4 [9.8, 15.4] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | NeuroKit2 0.3.0 ecg_delineate, dwt | 94 | -76.0 [-84.0, -68.0] | 32.6 [23.7, 44.5] | 81.8 [75.5, 88.3] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 99 | +6.0 [+4.0, +10.0] | 14.8 [11.9, 17.8] | 22.3 [16.0, 28.8] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | Per-beat median (OSET) | 1152 | +2.0 [+0.0, +2.0] | 5.9 [5.9, 8.9] | 10.6 [8.9, 12.6] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | Bayesian fusion, 12SL-trained (OSET) | 1152 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 8.9] | 10.2 [8.5, 12.3] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | wavedet reimplementation (OSET) | 1155 | +2.0 [+2.0, +4.0] | 8.9 [8.9, 8.9] | 12.1 [10.8, 13.5] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | wavedet, ecg-kit 1.0 (original MATLAB code) | 949 | +4.0 [+4.0, +6.0] | 8.9 [5.9, 8.9] | 10.7 [9.8, 11.7] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1153 | -72.0 [-76.0, -70.0] | 29.7 [29.7, 32.6] | 76.3 [74.7, 77.9] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1165 | +4.0 [+2.0, +4.0] | 10.4 [8.9, 11.9] | 13.5 [12.2, 14.9] |
| Rhythm and pacing | SCP PACE (paced) | 21 | Per-beat median (OSET) | 5 | +4.0 [-38.0, +48.0] | 47.4 [0.0, 62.3] | 31.7 [18.9, 42.0] |
| Rhythm and pacing | SCP PACE (paced) | 21 | Bayesian fusion, 12SL-trained (OSET) | 5 | +4.0 [-28.0, +46.0] | 44.5 [0.0, 47.4] | 29.2 [17.4, 39.2] |
| Rhythm and pacing | SCP PACE (paced) | 21 | wavedet reimplementation (OSET) | 5 | +10.0 [-16.0, +48.0] | 38.5 [0.0, 38.5] | 28.6 [10.5, 40.9] |
| Rhythm and pacing | SCP PACE (paced) | 21 | wavedet, ecg-kit 1.0 (original MATLAB code) | 3 | -4.0 [-14.0, +10.0] | 14.8 [0.0, 14.8] | 10.2 [4.0, 14.0] |
| Rhythm and pacing | SCP PACE (paced) | 21 | NeuroKit2 0.3.0 ecg_delineate, dwt | 3 | -18.0 [-84.0, -12.0] | 8.9 [0.0, 8.9] | 50.1 [12.0, 84.0] |
| Rhythm and pacing | SCP PACE (paced) | 21 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 6 | -14.5 [-59.0, +25.0] | 48.9 [0.0, 62.3] | 38.9 [19.3, 54.6] |
| Rhythm and pacing | all scored records | 1336 | Per-beat median (OSET) | 1277 | +2.0 [+0.0, +2.0] | 5.9 [5.9, 8.9] | 12.2 [10.1, 14.4] |
| Rhythm and pacing | all scored records | 1336 | Bayesian fusion, 12SL-trained (OSET) | 1277 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 8.9] | 11.8 [9.8, 14.0] |
| Rhythm and pacing | all scored records | 1336 | wavedet reimplementation (OSET) | 1280 | +2.0 [+2.0, +4.0] | 8.9 [8.9, 8.9] | 13.1 [11.5, 14.9] |
| Rhythm and pacing | all scored records | 1336 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1049 | +4.0 [+4.0, +6.0] | 8.9 [5.9, 8.9] | 10.8 [10.0, 11.8] |
| Rhythm and pacing | all scored records | 1336 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1280 | -74.0 [-76.0, -72.0] | 29.7 [26.7, 32.6] | 76.7 [75.2, 78.3] |
| Rhythm and pacing | all scored records | 1336 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1297 | +4.0 [+2.0, +4.0] | 10.4 [8.9, 11.9] | 14.3 [12.9, 15.8] |
| Size of the reference QT | reference QT 180–364 ms | 232 | Per-beat median (OSET) | 220 | +2.0 [+0.0, +2.0] | 8.9 [5.9, 8.9] | 11.2 [9.5, 13.0] |
| Size of the reference QT | reference QT 180–364 ms | 232 | Bayesian fusion, 12SL-trained (OSET) | 220 | +0.0 [-2.0, +0.0] | 8.9 [5.9, 8.9] | 10.7 [9.0, 12.5] |
| Size of the reference QT | reference QT 180–364 ms | 232 | wavedet reimplementation (OSET) | 222 | +2.0 [+0.0, +4.0] | 8.9 [8.9, 11.9] | 12.0 [10.4, 13.8] |
| Size of the reference QT | reference QT 180–364 ms | 232 | wavedet, ecg-kit 1.0 (original MATLAB code) | 184 | +4.0 [+2.0, +6.0] | 8.9 [5.9, 10.4] | 11.7 [9.9, 13.6] |
| Size of the reference QT | reference QT 180–364 ms | 232 | NeuroKit2 0.3.0 ecg_delineate, dwt | 221 | -70.0 [-74.0, -66.0] | 29.7 [23.7, 35.6] | 73.9 [70.2, 77.5] |
| Size of the reference QT | reference QT 180–364 ms | 232 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 223 | +2.0 [+0.0, +2.0] | 8.9 [8.9, 11.9] | 15.0 [12.0, 18.7] |
| Size of the reference QT | reference QT 364–386 ms | 284 | Per-beat median (OSET) | 277 | +2.0 [+0.0, +2.0] | 5.9 [5.9, 8.9] | 10.2 [7.7, 13.4] |
| Size of the reference QT | reference QT 364–386 ms | 284 | Bayesian fusion, 12SL-trained (OSET) | 277 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 8.9] | 10.0 [7.6, 12.9] |
| Size of the reference QT | reference QT 364–386 ms | 284 | wavedet reimplementation (OSET) | 276 | +2.0 [+0.0, +4.0] | 8.9 [7.4, 10.4] | 13.0 [9.8, 16.2] |
| Size of the reference QT | reference QT 364–386 ms | 284 | wavedet, ecg-kit 1.0 (original MATLAB code) | 222 | +4.0 [+2.0, +6.0] | 8.9 [5.9, 8.9] | 11.6 [9.1, 14.6] |
| Size of the reference QT | reference QT 364–386 ms | 284 | NeuroKit2 0.3.0 ecg_delineate, dwt | 276 | -72.0 [-78.0, -66.0] | 29.7 [23.7, 32.6] | 75.0 [72.0, 78.0] |
| Size of the reference QT | reference QT 364–386 ms | 284 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 280 | +4.0 [+2.0, +5.0] | 11.9 [8.9, 11.9] | 14.0 [10.7, 18.3] |
| Size of the reference QT | reference QT 386–402 ms | 262 | Per-beat median (OSET) | 253 | +0.0 [+0.0, +2.0] | 5.9 [5.9, 8.9] | 8.2 [7.2, 9.2] |
| Size of the reference QT | reference QT 386–402 ms | 262 | Bayesian fusion, 12SL-trained (OSET) | 253 | +0.0 [-2.0, +0.0] | 5.9 [5.9, 8.9] | 7.6 [6.8, 8.4] |
| Size of the reference QT | reference QT 386–402 ms | 262 | wavedet reimplementation (OSET) | 256 | +4.0 [+2.0, +4.0] | 8.9 [7.4, 10.4] | 11.7 [9.3, 14.5] |
| Size of the reference QT | reference QT 386–402 ms | 262 | wavedet, ecg-kit 1.0 (original MATLAB code) | 213 | +4.0 [+2.0, +6.0] | 8.9 [5.9, 8.9] | 10.1 [8.6, 11.7] |
| Size of the reference QT | reference QT 386–402 ms | 262 | NeuroKit2 0.3.0 ecg_delineate, dwt | 258 | -75.0 [-80.0, -70.0] | 31.1 [26.7, 37.1] | 77.8 [74.2, 81.2] |
| Size of the reference QT | reference QT 386–402 ms | 262 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 259 | +4.0 [+2.0, +5.0] | 8.9 [7.4, 10.4] | 12.4 [10.6, 14.4] |
| Size of the reference QT | reference QT 402–424 ms | 279 | Per-beat median (OSET) | 273 | +2.0 [+0.0, +2.0] | 5.9 [5.9, 8.9] | 10.7 [8.8, 12.6] |
| Size of the reference QT | reference QT 402–424 ms | 279 | Bayesian fusion, 12SL-trained (OSET) | 273 | +0.0 [-2.0, +2.0] | 5.9 [5.9, 8.9] | 10.6 [8.5, 12.9] |
| Size of the reference QT | reference QT 402–424 ms | 279 | wavedet reimplementation (OSET) | 272 | +4.0 [+2.0, +4.0] | 8.9 [7.4, 10.4] | 14.3 [10.7, 18.1] |
| Size of the reference QT | reference QT 402–424 ms | 279 | wavedet, ecg-kit 1.0 (original MATLAB code) | 216 | +5.0 [+4.0, +6.0] | 7.4 [5.9, 8.9] | 10.4 [9.1, 11.6] |
| Size of the reference QT | reference QT 402–424 ms | 279 | NeuroKit2 0.3.0 ecg_delineate, dwt | 270 | -72.0 [-78.0, -70.0] | 29.7 [23.7, 32.6] | 76.2 [72.8, 79.6] |
| Size of the reference QT | reference QT 402–424 ms | 279 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 275 | +4.0 [+4.0, +6.0] | 11.9 [8.9, 13.3] | 14.1 [12.3, 16.1] |
| Size of the reference QT | reference QT 424–654 ms | 279 | Per-beat median (OSET) | 254 | +0.0 [+0.0, +2.0] | 8.9 [5.9, 8.9] | 18.3 [11.2, 25.0] |
| Size of the reference QT | reference QT 424–654 ms | 279 | Bayesian fusion, 12SL-trained (OSET) | 254 | +0.0 [-2.0, +0.0] | 5.9 [5.9, 8.9] | 17.8 [10.6, 24.3] |
| Size of the reference QT | reference QT 424–654 ms | 279 | wavedet reimplementation (OSET) | 254 | +4.0 [+2.0, +4.0] | 8.9 [7.4, 11.9] | 14.1 [9.9, 19.5] |
| Size of the reference QT | reference QT 424–654 ms | 279 | wavedet, ecg-kit 1.0 (original MATLAB code) | 214 | +5.0 [+4.0, +6.0] | 7.4 [5.9, 8.9] | 10.3 [9.1, 11.7] |
| Size of the reference QT | reference QT 424–654 ms | 279 | NeuroKit2 0.3.0 ecg_delineate, dwt | 255 | -76.0 [-82.0, -72.0] | 32.6 [26.7, 35.6] | 80.5 [77.0, 84.2] |
| Size of the reference QT | reference QT 424–654 ms | 279 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 260 | +4.0 [+2.5, +6.0] | 11.9 [8.9, 12.6] | 15.7 [12.1, 19.6] |

## P duration

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 246 | Per-beat median (OSET) | 239 | -4.0 [-6.0, -4.0] | 11.9 [8.9, 14.8] | 18.7 [14.8, 22.9] |
| Heart rate | heart rate < 60 bpm | 246 | Bayesian fusion, 12SL-trained (OSET) | 239 | -2.0 [-4.0, +0.0] | 11.9 [8.9, 11.9] | 18.0 [13.8, 22.5] |
| Heart rate | heart rate < 60 bpm | 246 | wavedet reimplementation (OSET) | 239 | +6.0 [+6.0, +8.0] | 11.9 [8.9, 14.8] | 17.6 [15.0, 20.3] |
| Heart rate | heart rate < 60 bpm | 246 | wavedet, ecg-kit 1.0 (original MATLAB code) | 205 | +8.0 [+6.0, +10.0] | 11.9 [11.9, 14.8] | 16.8 [14.7, 18.9] |
| Heart rate | heart rate < 60 bpm | 246 | NeuroKit2 0.3.0 ecg_delineate, dwt | 241 | +0.0 [-2.0, +2.0] | 14.8 [11.9, 17.8] | 18.5 [16.6, 20.4] |
| Heart rate | heart rate < 60 bpm | 246 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 240 | +28.0 [+26.0, +30.0] | 11.9 [10.4, 14.8] | 33.6 [31.5, 35.7] |
| Heart rate | heart rate 60–100 bpm | 1005 | Per-beat median (OSET) | 963 | -4.0 [-4.0, -2.0] | 8.9 [8.9, 11.9] | 15.9 [14.1, 17.9] |
| Heart rate | heart rate 60–100 bpm | 1005 | Bayesian fusion, 12SL-trained (OSET) | 963 | -2.0 [-2.0, +0.0] | 8.9 [8.9, 11.9] | 15.5 [13.6, 17.5] |
| Heart rate | heart rate 60–100 bpm | 1005 | wavedet reimplementation (OSET) | 963 | +6.0 [+4.0, +6.0] | 11.9 [11.9, 11.9] | 17.9 [16.0, 19.8] |
| Heart rate | heart rate 60–100 bpm | 1005 | wavedet, ecg-kit 1.0 (original MATLAB code) | 772 | +6.0 [+6.0, +8.0] | 11.9 [11.8, 11.9] | 15.9 [14.7, 17.2] |
| Heart rate | heart rate 60–100 bpm | 1005 | NeuroKit2 0.3.0 ecg_delineate, dwt | 976 | -8.0 [-10.0, -6.0] | 14.8 [14.8, 17.8] | 21.3 [20.1, 22.5] |
| Heart rate | heart rate 60–100 bpm | 1005 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 964 | +29.0 [+28.0, +30.0] | 11.9 [10.4, 13.3] | 33.4 [32.3, 34.5] |
| Heart rate | heart rate > 100 bpm | 85 | Per-beat median (OSET) | 71 | -4.0 [-10.0, -2.0] | 14.8 [8.9, 20.8] | 19.8 [15.7, 23.8] |
| Heart rate | heart rate > 100 bpm | 85 | Bayesian fusion, 12SL-trained (OSET) | 71 | -2.0 [-6.0, +0.0] | 14.8 [8.9, 20.8] | 19.2 [15.0, 23.4] |
| Heart rate | heart rate > 100 bpm | 85 | wavedet reimplementation (OSET) | 72 | +4.0 [+2.0, +8.0] | 11.9 [8.9, 17.8] | 20.6 [15.7, 25.6] |
| Heart rate | heart rate > 100 bpm | 85 | wavedet, ecg-kit 1.0 (original MATLAB code) | 68 | +5.0 [+2.0, +8.0] | 10.4 [7.4, 17.8] | 19.3 [14.6, 24.6] |
| Heart rate | heart rate > 100 bpm | 85 | NeuroKit2 0.3.0 ecg_delineate, dwt | 73 | -10.0 [-14.0, -6.0] | 14.8 [8.9, 23.7] | 27.2 [20.5, 33.5] |
| Heart rate | heart rate > 100 bpm | 85 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 72 | +25.0 [+21.5, +29.0] | 16.3 [8.9, 19.3] | 34.2 [28.0, 40.6] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | Per-beat median (OSET) | 1049 | -4.0 [-4.0, -2.0] | 8.9 [8.9, 11.9] | 16.6 [14.8, 18.6] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | Bayesian fusion, 12SL-trained (OSET) | 1049 | -2.0 [-2.0, +0.0] | 8.9 [8.9, 11.9] | 16.1 [14.2, 18.1] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | wavedet reimplementation (OSET) | 1048 | +6.0 [+6.0, +8.0] | 11.9 [11.9, 11.9] | 18.0 [16.3, 19.8] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | wavedet, ecg-kit 1.0 (original MATLAB code) | 856 | +8.0 [+6.0, +8.0] | 11.9 [10.4, 11.9] | 16.2 [15.1, 17.4] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1061 | -6.0 [-6.0, -4.0] | 14.8 [14.8, 14.8] | 20.2 [19.1, 21.4] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1050 | +30.0 [+28.0, +30.0] | 11.9 [10.4, 13.3] | 33.8 [32.8, 34.9] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | Per-beat median (OSET) | 224 | -4.0 [-6.0, -4.0] | 11.9 [8.9, 13.3] | 17.1 [14.5, 19.9] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | Bayesian fusion, 12SL-trained (OSET) | 224 | -3.0 [-6.0, -2.0] | 10.4 [8.9, 14.8] | 16.8 [14.0, 19.7] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | wavedet reimplementation (OSET) | 226 | +2.0 [+0.0, +4.0] | 11.9 [8.9, 14.8] | 17.8 [14.6, 21.2] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | wavedet, ecg-kit 1.0 (original MATLAB code) | 189 | +4.0 [+2.0, +6.0] | 11.9 [8.9, 14.8] | 17.0 [14.3, 19.8] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | NeuroKit2 0.3.0 ecg_delineate, dwt | 229 | -12.0 [-14.0, -10.0] | 14.8 [14.8, 17.8] | 25.2 [22.2, 28.2] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 226 | +25.0 [+22.0, +27.5] | 12.6 [8.9, 14.8] | 31.9 [29.0, 35.1] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | Per-beat median (OSET) | 99 | -6.0 [-8.0, -2.0] | 14.8 [11.9, 20.8] | 25.1 [19.3, 31.3] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | Bayesian fusion, 12SL-trained (OSET) | 99 | -2.0 [-6.0, +2.0] | 14.8 [11.9, 20.8] | 24.4 [18.4, 30.3] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | wavedet reimplementation (OSET) | 99 | +6.0 [+2.0, +10.0] | 17.8 [11.9, 20.8] | 24.7 [18.7, 31.2] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | wavedet, ecg-kit 1.0 (original MATLAB code) | 78 | +5.0 [+3.0, +14.0] | 16.3 [11.9, 17.8] | 18.7 [13.6, 24.0] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | NeuroKit2 0.3.0 ecg_delineate, dwt | 102 | -16.0 [-24.0, -10.0] | 23.7 [16.3, 26.7] | 30.4 [25.8, 34.9] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 102 | +28.0 [+23.0, +32.0] | 17.8 [14.1, 22.2] | 35.0 [30.8, 39.5] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | Per-beat median (OSET) | 91 | -2.0 [-6.0, +0.0] | 17.8 [11.9, 20.8] | 31.2 [22.1, 40.1] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | Bayesian fusion, 12SL-trained (OSET) | 91 | -2.0 [-6.0, +4.0] | 17.8 [11.9, 20.8] | 31.0 [22.1, 39.9] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | wavedet reimplementation (OSET) | 90 | +6.0 [+2.0, +14.0] | 17.8 [11.9, 20.8] | 31.1 [21.7, 40.0] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | wavedet, ecg-kit 1.0 (original MATLAB code) | 72 | +9.0 [+4.0, +16.0] | 13.3 [11.9, 20.8] | 21.7 [16.3, 26.9] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | NeuroKit2 0.3.0 ecg_delineate, dwt | 96 | -12.0 [-17.0, -8.0] | 23.7 [17.8, 28.2] | 29.5 [24.5, 34.4] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 96 | +30.0 [+26.0, +34.0] | 17.0 [12.6, 20.8] | 36.6 [32.5, 40.9] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | Per-beat median (OSET) | 1149 | -4.0 [-4.0, -2.0] | 8.9 [8.9, 11.9] | 14.9 [13.5, 16.3] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | Bayesian fusion, 12SL-trained (OSET) | 1149 | -2.0 [-2.0, +0.0] | 8.9 [8.9, 11.9] | 14.4 [13.0, 15.9] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | wavedet reimplementation (OSET) | 1151 | +6.0 [+6.0, +6.0] | 11.9 [11.9, 11.9] | 16.5 [15.2, 17.8] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | wavedet, ecg-kit 1.0 (original MATLAB code) | 946 | +6.0 [+6.0, +8.0] | 11.9 [8.9, 11.9] | 15.9 [14.9, 17.1] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1161 | -6.0 [-8.0, -6.0] | 14.8 [14.8, 14.8] | 20.1 [19.0, 21.2] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1147 | +28.0 [+28.0, +30.0] | 11.9 [10.4, 13.3] | 33.2 [32.2, 34.2] |
| Rhythm and pacing | SCP PACE (paced) | 21 | Per-beat median (OSET) | 4 | -18.0 [-54.0, -2.0] | 16.3 [0.0, 31.3] | 30.2 [8.6, 47.1] |
| Rhythm and pacing | SCP PACE (paced) | 21 | Bayesian fusion, 12SL-trained (OSET) | 4 | -13.0 [-40.0, -2.0] | 11.9 [0.0, 23.8] | 22.3 [5.8, 34.9] |
| Rhythm and pacing | SCP PACE (paced) | 21 | wavedet reimplementation (OSET) | 4 | +2.0 [-16.0, +12.0] | 11.9 [0.0, 20.8] | 11.0 [6.3, 14.4] |
| Rhythm and pacing | SCP PACE (paced) | 21 | wavedet, ecg-kit 1.0 (original MATLAB code) | 3 | -8.0 [-16.0, +10.0] | 11.9 [0.0, 11.9] | 11.8 [8.0, 16.0] |
| Rhythm and pacing | SCP PACE (paced) | 21 | NeuroKit2 0.3.0 ecg_delineate, dwt | 6 | -16.0 [-59.0, -2.0] | 16.3 [0.0, 51.9] | 39.3 [11.0, 63.9] |
| Rhythm and pacing | SCP PACE (paced) | 21 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 6 | +23.5 [+16.0, +37.5] | 11.1 [0.0, 15.6] | 27.2 [19.0, 34.1] |
| Rhythm and pacing | all scored records | 1336 | Per-beat median (OSET) | 1273 | -4.0 [-4.0, -2.0] | 8.9 [8.9, 11.9] | 16.7 [15.1, 18.5] |
| Rhythm and pacing | all scored records | 1336 | Bayesian fusion, 12SL-trained (OSET) | 1273 | -2.0 [-2.0, +0.0] | 8.9 [8.9, 11.9] | 16.2 [14.6, 18.1] |
| Rhythm and pacing | all scored records | 1336 | wavedet reimplementation (OSET) | 1274 | +6.0 [+6.0, +6.0] | 11.9 [11.9, 11.9] | 18.0 [16.4, 19.6] |
| Rhythm and pacing | all scored records | 1336 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1045 | +6.0 [+6.0, +8.0] | 11.9 [11.9, 11.9] | 16.3 [15.3, 17.4] |
| Rhythm and pacing | all scored records | 1336 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1290 | -6.0 [-8.0, -6.0] | 14.8 [14.8, 17.8] | 21.2 [20.1, 22.3] |
| Rhythm and pacing | all scored records | 1336 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1276 | +28.0 [+28.0, +30.0] | 11.9 [11.9, 13.3] | 33.5 [32.5, 34.5] |
| Size of the reference QT | reference QT 180–364 ms | 232 | Per-beat median (OSET) | 218 | -2.0 [-4.0, -2.0] | 11.9 [8.9, 11.9] | 15.4 [13.3, 17.6] |
| Size of the reference QT | reference QT 180–364 ms | 232 | Bayesian fusion, 12SL-trained (OSET) | 218 | -1.0 [-2.0, +0.0] | 10.4 [8.9, 11.9] | 15.1 [12.8, 17.3] |
| Size of the reference QT | reference QT 180–364 ms | 232 | wavedet reimplementation (OSET) | 219 | +4.0 [+2.0, +6.0] | 8.9 [8.9, 11.9] | 15.9 [13.5, 18.4] |
| Size of the reference QT | reference QT 180–364 ms | 232 | wavedet, ecg-kit 1.0 (original MATLAB code) | 181 | +6.0 [+4.0, +6.0] | 11.9 [8.9, 14.8] | 16.0 [13.6, 18.6] |
| Size of the reference QT | reference QT 180–364 ms | 232 | NeuroKit2 0.3.0 ecg_delineate, dwt | 220 | -8.0 [-12.0, -4.0] | 17.8 [14.8, 20.8] | 22.9 [19.9, 26.2] |
| Size of the reference QT | reference QT 180–364 ms | 232 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 216 | +28.0 [+25.5, +30.0] | 11.9 [9.6, 14.8] | 34.0 [31.0, 36.9] |
| Size of the reference QT | reference QT 364–386 ms | 284 | Per-beat median (OSET) | 277 | -4.0 [-6.0, -2.0] | 11.9 [8.9, 11.9] | 13.5 [11.2, 16.0] |
| Size of the reference QT | reference QT 364–386 ms | 284 | Bayesian fusion, 12SL-trained (OSET) | 277 | -2.0 [-4.0, +0.0] | 11.9 [8.9, 11.9] | 13.0 [10.7, 15.6] |
| Size of the reference QT | reference QT 364–386 ms | 284 | wavedet reimplementation (OSET) | 276 | +4.0 [+4.0, +6.0] | 11.9 [10.4, 14.8] | 17.0 [13.7, 20.3] |
| Size of the reference QT | reference QT 364–386 ms | 284 | wavedet, ecg-kit 1.0 (original MATLAB code) | 222 | +6.0 [+4.0, +8.0] | 11.9 [8.9, 11.9] | 15.0 [12.8, 17.2] |
| Size of the reference QT | reference QT 364–386 ms | 284 | NeuroKit2 0.3.0 ecg_delineate, dwt | 280 | -8.0 [-10.0, -6.0] | 14.8 [11.9, 17.8] | 20.0 [18.0, 21.9] |
| Size of the reference QT | reference QT 364–386 ms | 284 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 278 | +27.0 [+26.0, +30.0] | 10.4 [8.9, 13.3] | 31.1 [29.6, 32.6] |
| Size of the reference QT | reference QT 386–402 ms | 262 | Per-beat median (OSET) | 252 | -2.0 [-4.0, -2.0] | 8.9 [7.4, 11.9] | 13.0 [11.3, 14.9] |
| Size of the reference QT | reference QT 386–402 ms | 262 | Bayesian fusion, 12SL-trained (OSET) | 252 | +0.0 [-2.0, +0.0] | 8.9 [7.4, 11.9] | 12.5 [10.6, 14.5] |
| Size of the reference QT | reference QT 386–402 ms | 262 | wavedet reimplementation (OSET) | 255 | +6.0 [+4.0, +8.0] | 11.9 [8.9, 11.9] | 15.9 [13.8, 17.9] |
| Size of the reference QT | reference QT 386–402 ms | 262 | wavedet, ecg-kit 1.0 (original MATLAB code) | 212 | +8.0 [+6.0, +10.0] | 8.9 [8.9, 11.9] | 16.6 [14.1, 19.1] |
| Size of the reference QT | reference QT 386–402 ms | 262 | NeuroKit2 0.3.0 ecg_delineate, dwt | 257 | -6.0 [-10.0, -6.0] | 14.8 [11.9, 14.8] | 17.9 [16.0, 19.6] |
| Size of the reference QT | reference QT 386–402 ms | 262 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 253 | +30.0 [+28.0, +32.0] | 11.9 [10.3, 13.3] | 34.9 [32.8, 37.3] |
| Size of the reference QT | reference QT 402–424 ms | 279 | Per-beat median (OSET) | 273 | -4.0 [-4.0, +0.0] | 8.9 [8.9, 11.9] | 17.7 [14.6, 21.0] |
| Size of the reference QT | reference QT 402–424 ms | 279 | Bayesian fusion, 12SL-trained (OSET) | 273 | +0.0 [-2.0, +0.0] | 8.9 [8.9, 11.9] | 17.2 [14.1, 20.4] |
| Size of the reference QT | reference QT 402–424 ms | 279 | wavedet reimplementation (OSET) | 272 | +8.0 [+6.0, +8.0] | 11.9 [8.9, 14.8] | 19.3 [16.3, 22.6] |
| Size of the reference QT | reference QT 402–424 ms | 279 | wavedet, ecg-kit 1.0 (original MATLAB code) | 216 | +8.0 [+6.0, +10.0] | 11.9 [8.9, 14.8] | 16.1 [14.5, 17.8] |
| Size of the reference QT | reference QT 402–424 ms | 279 | NeuroKit2 0.3.0 ecg_delineate, dwt | 275 | -6.0 [-8.0, -2.0] | 14.8 [11.9, 17.8] | 21.4 [18.8, 24.0] |
| Size of the reference QT | reference QT 402–424 ms | 279 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 271 | +30.0 [+28.0, +32.0] | 14.8 [11.9, 16.3] | 35.2 [33.0, 37.5] |
| Size of the reference QT | reference QT 424–654 ms | 279 | Per-beat median (OSET) | 253 | -6.0 [-8.0, -4.0] | 11.9 [8.9, 14.8] | 22.1 [16.9, 27.4] |
| Size of the reference QT | reference QT 424–654 ms | 279 | Bayesian fusion, 12SL-trained (OSET) | 253 | -4.0 [-6.0, -2.0] | 11.9 [8.9, 14.8] | 21.6 [16.2, 27.1] |
| Size of the reference QT | reference QT 424–654 ms | 279 | wavedet reimplementation (OSET) | 252 | +6.0 [+4.0, +8.0] | 11.9 [11.9, 14.8] | 21.0 [16.5, 25.8] |
| Size of the reference QT | reference QT 424–654 ms | 279 | wavedet, ecg-kit 1.0 (original MATLAB code) | 214 | +7.0 [+6.0, +9.0] | 13.3 [11.9, 14.8] | 17.8 [15.2, 20.7] |
| Size of the reference QT | reference QT 424–654 ms | 279 | NeuroKit2 0.3.0 ecg_delineate, dwt | 258 | -6.0 [-9.0, -4.0] | 17.8 [14.8, 20.8] | 23.6 [21.1, 26.1] |
| Size of the reference QT | reference QT 424–654 ms | 279 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 258 | +28.0 [+26.0, +29.0] | 13.3 [10.4, 14.8] | 32.3 [30.4, 34.3] |

## QRS duration

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 251 | Per-beat median (OSET) | 251 | +0.0 [-2.0, +0.0] | 5.9 [5.9, 5.9] | 7.5 [6.3, 8.8] |
| Heart rate | heart rate < 60 bpm | 251 | Bayesian fusion, 12SL-trained (OSET) | 251 | -2.0 [-2.0, +0.0] | 5.9 [5.9, 5.9] | 7.1 [6.0, 8.3] |
| Heart rate | heart rate < 60 bpm | 251 | wavedet reimplementation (OSET) | 251 | +14.0 [+14.0, +16.0] | 8.9 [8.9, 8.9] | 17.0 [16.0, 18.1] |
| Heart rate | heart rate < 60 bpm | 251 | wavedet, ecg-kit 1.0 (original MATLAB code) | 251 | +14.0 [+14.0, +16.0] | 8.9 [5.9, 8.9] | 17.8 [16.3, 19.7] |
| Heart rate | heart rate < 60 bpm | 251 | NeuroKit2 0.3.0 ecg_delineate, dwt | 243 | +92.0 [+90.0, +96.0] | 29.7 [23.7, 35.6] | 94.1 [90.6, 97.5] |
| Heart rate | heart rate < 60 bpm | 251 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 251 | +28.0 [+24.0, +28.0] | 11.9 [10.4, 14.8] | 29.7 [28.2, 31.2] |
| Heart rate | heart rate 60–100 bpm | 1061 | Per-beat median (OSET) | 1061 | +0.0 [+0.0, +2.0] | 5.9 [5.9, 5.9] | 9.5 [7.8, 11.4] |
| Heart rate | heart rate 60–100 bpm | 1061 | Bayesian fusion, 12SL-trained (OSET) | 1061 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 5.9] | 8.0 [6.9, 9.2] |
| Heart rate | heart rate 60–100 bpm | 1061 | wavedet reimplementation (OSET) | 1061 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 5.9] | 19.0 [18.5, 19.5] |
| Heart rate | heart rate 60–100 bpm | 1061 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1061 | +18.0 [+18.0, +18.0] | 5.9 [5.9, 5.9] | 19.6 [19.0, 20.2] |
| Heart rate | heart rate 60–100 bpm | 1061 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1054 | +68.0 [+66.0, +70.0] | 32.6 [29.7, 32.6] | 71.6 [69.9, 73.2] |
| Heart rate | heart rate 60–100 bpm | 1061 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1061 | +28.0 [+28.0, +30.0] | 11.9 [11.9, 14.8] | 32.2 [31.4, 33.0] |
| Heart rate | heart rate > 100 bpm | 108 | Per-beat median (OSET) | 108 | +2.0 [+0.0, +2.0] | 5.9 [3.0, 7.4] | 7.0 [5.9, 8.1] |
| Heart rate | heart rate > 100 bpm | 108 | Bayesian fusion, 12SL-trained (OSET) | 108 | +0.0 [+0.0, +2.0] | 5.9 [3.0, 5.9] | 7.0 [5.6, 8.2] |
| Heart rate | heart rate > 100 bpm | 108 | wavedet reimplementation (OSET) | 108 | +18.0 [+17.0, +20.0] | 5.9 [3.0, 7.4] | 19.2 [17.7, 20.8] |
| Heart rate | heart rate > 100 bpm | 108 | wavedet, ecg-kit 1.0 (original MATLAB code) | 107 | +18.0 [+18.0, +20.0] | 5.9 [5.9, 8.9] | 22.3 [18.6, 27.4] |
| Heart rate | heart rate > 100 bpm | 108 | NeuroKit2 0.3.0 ecg_delineate, dwt | 107 | +62.0 [+52.0, +68.0] | 32.6 [23.7, 41.5] | 67.0 [61.5, 72.4] |
| Heart rate | heart rate > 100 bpm | 108 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 108 | +32.0 [+32.0, +36.0] | 14.1 [11.1, 17.0] | 35.7 [33.3, 38.1] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | Per-beat median (OSET) | 1134 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 5.9] | 9.2 [7.6, 11.1] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | Bayesian fusion, 12SL-trained (OSET) | 1134 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 5.9] | 7.9 [6.9, 9.0] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | wavedet reimplementation (OSET) | 1134 | +16.0 [+16.0, +18.0] | 5.9 [5.9, 8.9] | 18.3 [17.8, 18.8] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1134 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 7.4] | 18.8 [18.3, 19.4] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1119 | +74.0 [+72.0, +76.0] | 32.6 [29.7, 35.6] | 77.7 [76.0, 79.4] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1134 | +28.0 [+26.0, +28.0] | 11.9 [11.9, 14.1] | 31.2 [30.5, 31.9] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | Per-beat median (OSET) | 286 | +2.0 [+0.0, +2.0] | 5.9 [5.9, 5.9] | 8.0 [6.2, 9.9] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | Bayesian fusion, 12SL-trained (OSET) | 286 | +0.0 [+0.0, +2.0] | 5.9 [3.0, 5.9] | 7.4 [5.7, 9.2] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | wavedet reimplementation (OSET) | 286 | +18.0 [+18.0, +20.0] | 5.9 [5.9, 5.9] | 20.1 [19.0, 21.3] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | wavedet, ecg-kit 1.0 (original MATLAB code) | 285 | +20.0 [+18.0, +20.0] | 5.9 [5.9, 8.9] | 22.0 [20.0, 24.5] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | NeuroKit2 0.3.0 ecg_delineate, dwt | 285 | +62.0 [+58.0, +66.0] | 29.7 [26.7, 32.6] | 66.7 [63.4, 69.7] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 286 | +32.0 [+32.0, +34.0] | 14.8 [11.9, 17.8] | 35.2 [33.7, 36.6] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | Per-beat median (OSET) | 127 | +4.0 [+2.0, +4.0] | 5.9 [3.0, 5.9] | 13.5 [9.0, 17.9] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | Bayesian fusion, 12SL-trained (OSET) | 127 | +2.0 [+2.0, +4.0] | 5.9 [5.9, 5.9] | 12.1 [8.2, 16.0] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | wavedet reimplementation (OSET) | 127 | +20.0 [+18.0, +22.0] | 8.9 [5.9, 11.9] | 23.0 [21.2, 25.0] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | wavedet, ecg-kit 1.0 (original MATLAB code) | 126 | +22.0 [+20.0, +22.0] | 8.9 [5.9, 10.4] | 26.4 [22.9, 30.5] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | NeuroKit2 0.3.0 ecg_delineate, dwt | 125 | +60.0 [+52.0, +64.0] | 35.6 [23.7, 41.5] | 66.5 [60.8, 72.2] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 127 | +16.0 [+8.0, +20.0] | 23.7 [17.8, 29.7] | 26.7 [23.8, 29.5] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | Per-beat median (OSET) | 134 | +4.0 [+2.0, +5.0] | 8.9 [5.9, 8.9] | 20.1 [13.1, 26.5] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | Bayesian fusion, 12SL-trained (OSET) | 134 | +2.0 [+0.0, +4.0] | 7.4 [5.9, 8.9] | 16.0 [11.7, 20.1] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | wavedet reimplementation (OSET) | 134 | +18.0 [+14.0, +20.0] | 11.9 [8.9, 14.8] | 23.0 [20.7, 25.5] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | wavedet, ecg-kit 1.0 (original MATLAB code) | 134 | +20.0 [+18.0, +22.0] | 8.9 [7.4, 11.9] | 25.8 [22.2, 29.9] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | NeuroKit2 0.3.0 ecg_delineate, dwt | 132 | +47.0 [+36.0, +54.0] | 47.4 [34.1, 56.3] | 58.7 [52.8, 64.4] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 134 | +5.0 [+0.0, +8.0] | 20.8 [17.8, 25.9] | 20.2 [17.9, 22.6] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | Per-beat median (OSET) | 1243 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 5.9] | 6.9 [6.3, 7.5] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | Bayesian fusion, 12SL-trained (OSET) | 1243 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 5.9] | 6.3 [5.8, 6.9] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | wavedet reimplementation (OSET) | 1243 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 5.9] | 18.0 [17.6, 18.4] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1243 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 5.9] | 18.6 [18.1, 19.1] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1229 | +74.0 [+72.0, +76.0] | 32.6 [29.7, 35.6] | 77.3 [75.7, 78.9] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1243 | +30.0 [+28.0, +30.0] | 11.9 [10.4, 13.3] | 32.9 [32.2, 33.6] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | Per-beat median (OSET) | 84 | +3.0 [+1.0, +5.0] | 7.4 [4.4, 8.9] | 12.7 [8.6, 16.6] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | Bayesian fusion, 12SL-trained (OSET) | 84 | +2.0 [+0.0, +4.0] | 5.9 [4.4, 8.9] | 10.8 [7.3, 14.5] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | wavedet reimplementation (OSET) | 84 | +18.0 [+16.0, +20.0] | 8.9 [5.9, 11.9] | 21.4 [18.8, 24.1] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | wavedet, ecg-kit 1.0 (original MATLAB code) | 83 | +20.0 [+18.0, +20.0] | 8.9 [5.9, 11.9] | 26.2 [20.9, 32.4] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | NeuroKit2 0.3.0 ecg_delineate, dwt | 84 | +48.0 [+44.0, +58.0] | 34.1 [23.7, 41.5] | 58.3 [51.9, 64.4] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 84 | +34.0 [+30.5, +36.0] | 16.3 [11.9, 19.3] | 36.5 [33.6, 39.2] |
| Rhythm and pacing | SCP PACE (paced) | 22 | Per-beat median (OSET) | 22 | -4.0 [-5.0, +8.0] | 11.9 [3.0, 20.8] | 34.6 [10.9, 53.3] |
| Rhythm and pacing | SCP PACE (paced) | 22 | Bayesian fusion, 12SL-trained (OSET) | 22 | -3.0 [-10.0, +6.0] | 13.3 [5.9, 22.2] | 22.4 [11.3, 33.1] |
| Rhythm and pacing | SCP PACE (paced) | 22 | wavedet reimplementation (OSET) | 22 | +1.0 [-7.0, +6.0] | 16.3 [5.9, 22.2] | 19.6 [10.5, 29.2] |
| Rhythm and pacing | SCP PACE (paced) | 22 | wavedet, ecg-kit 1.0 (original MATLAB code) | 22 | +16.0 [+14.0, +19.0] | 5.9 [3.0, 17.8] | 19.6 [16.3, 22.8] |
| Rhythm and pacing | SCP PACE (paced) | 22 | NeuroKit2 0.3.0 ecg_delineate, dwt | 22 | -5.0 [-11.0, +8.0] | 20.8 [8.9, 53.4] | 46.4 [23.9, 67.2] |
| Rhythm and pacing | SCP PACE (paced) | 22 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 22 | +5.0 [-10.0, +16.0] | 22.2 [10.4, 34.8] | 25.7 [17.5, 32.9] |
| Rhythm and pacing | all scored records | 1420 | Per-beat median (OSET) | 1420 | +0.0 [+0.0, +2.0] | 5.9 [5.9, 5.9] | 9.0 [7.6, 10.5] |
| Rhythm and pacing | all scored records | 1420 | Bayesian fusion, 12SL-trained (OSET) | 1420 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 5.9] | 7.8 [6.9, 8.7] |
| Rhythm and pacing | all scored records | 1420 | wavedet reimplementation (OSET) | 1420 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 8.9] | 18.7 [18.2, 19.1] |
| Rhythm and pacing | all scored records | 1420 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1419 | +18.0 [+18.0, +18.0] | 5.9 [5.9, 5.9] | 19.5 [18.9, 20.2] |
| Rhythm and pacing | all scored records | 1420 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1404 | +72.0 [+69.0, +74.0] | 32.6 [29.7, 35.6] | 75.6 [74.1, 77.1] |
| Rhythm and pacing | all scored records | 1420 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1420 | +28.0 [+28.0, +30.0] | 11.9 [11.9, 14.8] | 32.1 [31.4, 32.7] |
| Size of the reference QT | reference QT 180–364 ms | 269 | Per-beat median (OSET) | 269 | +2.0 [+0.0, +2.0] | 5.9 [3.0, 5.9] | 6.9 [5.9, 7.9] |
| Size of the reference QT | reference QT 180–364 ms | 269 | Bayesian fusion, 12SL-trained (OSET) | 269 | +0.0 [+0.0, +2.0] | 5.9 [3.0, 5.9] | 6.0 [5.3, 6.8] |
| Size of the reference QT | reference QT 180–364 ms | 269 | wavedet reimplementation (OSET) | 269 | +18.0 [+18.0, +18.0] | 5.9 [5.9, 5.9] | 19.1 [18.1, 20.0] |
| Size of the reference QT | reference QT 180–364 ms | 269 | wavedet, ecg-kit 1.0 (original MATLAB code) | 268 | +18.0 [+18.0, +20.0] | 5.9 [5.9, 8.9] | 20.8 [19.0, 23.3] |
| Size of the reference QT | reference QT 180–364 ms | 269 | NeuroKit2 0.3.0 ecg_delineate, dwt | 267 | +64.0 [+62.0, +66.0] | 32.6 [26.7, 35.6] | 68.2 [65.0, 71.4] |
| Size of the reference QT | reference QT 180–364 ms | 269 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 269 | +32.0 [+32.0, +34.0] | 13.3 [11.9, 14.8] | 35.6 [34.2, 37.0] |
| Size of the reference QT | reference QT 364–386 ms | 297 | Per-beat median (OSET) | 297 | +0.0 [+0.0, +2.0] | 5.9 [3.0, 5.9] | 7.0 [5.5, 8.7] |
| Size of the reference QT | reference QT 364–386 ms | 297 | Bayesian fusion, 12SL-trained (OSET) | 297 | +0.0 [+0.0, +0.0] | 5.9 [3.0, 5.9] | 6.7 [5.3, 8.3] |
| Size of the reference QT | reference QT 364–386 ms | 297 | wavedet reimplementation (OSET) | 297 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 8.9] | 18.9 [18.0, 19.9] |
| Size of the reference QT | reference QT 364–386 ms | 297 | wavedet, ecg-kit 1.0 (original MATLAB code) | 297 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 8.9] | 19.6 [18.5, 20.7] |
| Size of the reference QT | reference QT 364–386 ms | 297 | NeuroKit2 0.3.0 ecg_delineate, dwt | 295 | +72.0 [+66.0, +76.0] | 29.7 [26.7, 35.6] | 74.1 [71.0, 77.2] |
| Size of the reference QT | reference QT 364–386 ms | 297 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 297 | +30.0 [+28.0, +32.0] | 11.9 [10.4, 14.8] | 33.3 [31.9, 34.6] |
| Size of the reference QT | reference QT 386–402 ms | 269 | Per-beat median (OSET) | 269 | +0.0 [+0.0, +2.0] | 5.9 [5.9, 5.9] | 6.4 [5.7, 7.0] |
| Size of the reference QT | reference QT 386–402 ms | 269 | Bayesian fusion, 12SL-trained (OSET) | 269 | +0.0 [+0.0, +0.0] | 5.9 [5.9, 5.9] | 6.2 [5.5, 6.9] |
| Size of the reference QT | reference QT 386–402 ms | 269 | wavedet reimplementation (OSET) | 269 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 8.9] | 18.4 [17.7, 19.1] |
| Size of the reference QT | reference QT 386–402 ms | 269 | wavedet, ecg-kit 1.0 (original MATLAB code) | 269 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 8.9] | 18.8 [18.0, 19.5] |
| Size of the reference QT | reference QT 386–402 ms | 269 | NeuroKit2 0.3.0 ecg_delineate, dwt | 268 | +74.0 [+70.0, +77.0] | 29.7 [26.7, 35.6] | 76.7 [73.4, 79.8] |
| Size of the reference QT | reference QT 386–402 ms | 269 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 269 | +28.0 [+26.0, +30.0] | 11.9 [8.9, 11.9] | 31.1 [29.6, 32.5] |
| Size of the reference QT | reference QT 402–424 ms | 293 | Per-beat median (OSET) | 293 | +2.0 [+0.0, +2.0] | 5.9 [5.9, 5.9] | 9.5 [6.5, 12.5] |
| Size of the reference QT | reference QT 402–424 ms | 293 | Bayesian fusion, 12SL-trained (OSET) | 293 | +0.0 [+0.0, +2.0] | 5.9 [5.9, 5.9] | 9.0 [6.1, 11.8] |
| Size of the reference QT | reference QT 402–424 ms | 293 | wavedet reimplementation (OSET) | 293 | +16.0 [+16.0, +18.0] | 5.9 [5.9, 8.9] | 18.3 [17.4, 19.3] |
| Size of the reference QT | reference QT 402–424 ms | 293 | wavedet, ecg-kit 1.0 (original MATLAB code) | 293 | +18.0 [+16.0, +18.0] | 5.9 [5.9, 5.9] | 18.9 [17.9, 20.1] |
| Size of the reference QT | reference QT 402–424 ms | 293 | NeuroKit2 0.3.0 ecg_delineate, dwt | 287 | +76.0 [+70.0, +80.0] | 29.7 [26.7, 38.5] | 78.3 [74.7, 81.7] |
| Size of the reference QT | reference QT 402–424 ms | 293 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 293 | +28.0 [+26.0, +30.0] | 13.3 [11.9, 14.8] | 30.8 [29.4, 32.3] |
| Size of the reference QT | reference QT 424–654 ms | 292 | Per-beat median (OSET) | 292 | +0.0 [-1.0, +0.0] | 5.9 [5.9, 5.9] | 13.1 [9.0, 17.2] |
| Size of the reference QT | reference QT 424–654 ms | 292 | Bayesian fusion, 12SL-trained (OSET) | 292 | +0.0 [-2.0, +0.0] | 5.9 [5.9, 7.4] | 9.9 [8.0, 11.8] |
| Size of the reference QT | reference QT 424–654 ms | 292 | wavedet reimplementation (OSET) | 292 | +16.0 [+14.0, +17.0] | 8.9 [5.9, 10.4] | 18.5 [17.2, 20.0] |
| Size of the reference QT | reference QT 424–654 ms | 292 | wavedet, ecg-kit 1.0 (original MATLAB code) | 292 | +16.0 [+16.0, +18.0] | 8.9 [5.9, 8.9] | 19.3 [17.7, 21.1] |
| Size of the reference QT | reference QT 424–654 ms | 292 | NeuroKit2 0.3.0 ecg_delineate, dwt | 287 | +74.0 [+68.0, +78.0] | 41.5 [35.6, 47.4] | 79.9 [76.1, 83.5] |
| Size of the reference QT | reference QT 424–654 ms | 292 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 292 | +24.0 [+22.0, +26.0] | 14.8 [12.6, 17.8] | 29.4 [27.7, 31.0] |

## QT interval

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 251 | Per-beat median (OSET) | 249 | -2.0 [-4.0, +0.0] | 8.9 [8.9, 11.9] | 17.2 [12.8, 21.7] |
| Heart rate | heart rate < 60 bpm | 251 | Bayesian fusion, 12SL-trained (OSET) | 249 | -2.0 [-4.0, -2.0] | 8.9 [5.9, 8.9] | 15.0 [11.0, 19.2] |
| Heart rate | heart rate < 60 bpm | 251 | wavedet reimplementation (OSET) | 249 | +6.0 [+6.0, +8.0] | 8.9 [8.9, 11.9] | 23.0 [17.9, 27.7] |
| Heart rate | heart rate < 60 bpm | 251 | wavedet, ecg-kit 1.0 (original MATLAB code) | 248 | +6.0 [+4.0, +8.0] | 8.9 [8.9, 11.9] | 24.2 [18.7, 29.9] |
| Heart rate | heart rate < 60 bpm | 251 | NeuroKit2 0.3.0 ecg_delineate, dwt | 246 | +62.0 [+58.0, +68.0] | 29.7 [25.2, 38.5] | 69.9 [66.4, 73.4] |
| Heart rate | heart rate < 60 bpm | 251 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 229 | +62.0 [+42.0, +71.0] | 72.6 [59.3, 83.0] | 73.5 [68.1, 78.8] |
| Heart rate | heart rate 60–100 bpm | 1061 | Per-beat median (OSET) | 1057 | +0.0 [+0.0, +2.0] | 8.9 [8.9, 11.9] | 16.6 [14.3, 19.0] |
| Heart rate | heart rate 60–100 bpm | 1061 | Bayesian fusion, 12SL-trained (OSET) | 1057 | +0.0 [+0.0, +2.0] | 8.9 [8.9, 8.9] | 14.9 [12.6, 17.2] |
| Heart rate | heart rate 60–100 bpm | 1061 | wavedet reimplementation (OSET) | 1052 | +8.0 [+8.0, +10.0] | 8.9 [8.9, 11.9] | 23.4 [21.2, 25.6] |
| Heart rate | heart rate 60–100 bpm | 1061 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1053 | +10.0 [+8.0, +10.0] | 8.9 [8.9, 8.9] | 23.3 [21.0, 25.6] |
| Heart rate | heart rate 60–100 bpm | 1061 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1053 | +44.0 [+40.0, +46.0] | 35.6 [35.6, 41.5] | 55.9 [54.1, 57.8] |
| Heart rate | heart rate 60–100 bpm | 1061 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1057 | +6.0 [+4.0, +7.0] | 20.8 [17.8, 23.7] | 44.2 [41.7, 46.8] |
| Heart rate | heart rate > 100 bpm | 108 | Per-beat median (OSET) | 107 | +4.0 [+2.0, +6.0] | 11.9 [8.9, 14.8] | 22.7 [17.1, 28.2] |
| Heart rate | heart rate > 100 bpm | 108 | Bayesian fusion, 12SL-trained (OSET) | 107 | +2.0 [-2.0, +4.0] | 11.9 [8.9, 14.8] | 21.1 [16.6, 25.6] |
| Heart rate | heart rate > 100 bpm | 108 | wavedet reimplementation (OSET) | 107 | +10.0 [+6.0, +14.0] | 14.8 [8.9, 20.8] | 29.7 [24.7, 34.7] |
| Heart rate | heart rate > 100 bpm | 108 | wavedet, ecg-kit 1.0 (original MATLAB code) | 106 | +12.0 [+8.0, +12.0] | 16.3 [11.9, 25.2] | 30.4 [25.7, 35.0] |
| Heart rate | heart rate > 100 bpm | 108 | NeuroKit2 0.3.0 ecg_delineate, dwt | 107 | +18.0 [+4.0, +40.0] | 62.3 [44.5, 74.1] | 60.0 [53.6, 66.7] |
| Heart rate | heart rate > 100 bpm | 108 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 108 | +8.0 [+6.0, +12.5] | 20.8 [14.8, 25.9] | 29.9 [24.9, 34.6] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | Per-beat median (OSET) | 1129 | +0.0 [-2.0, +0.0] | 8.9 [8.9, 8.9] | 16.4 [14.3, 18.7] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | Bayesian fusion, 12SL-trained (OSET) | 1129 | +0.0 [-2.0, +0.0] | 8.9 [8.9, 8.9] | 14.6 [12.5, 16.8] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | wavedet reimplementation (OSET) | 1124 | +8.0 [+8.0, +8.0] | 8.9 [8.9, 8.9] | 22.1 [20.0, 24.3] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1124 | +8.0 [+8.0, +8.0] | 8.9 [8.9, 8.9] | 22.1 [19.8, 24.5] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1124 | +48.0 [+46.0, +52.0] | 37.1 [34.1, 38.5] | 59.5 [57.7, 61.2] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1109 | +7.0 [+6.0, +10.0] | 26.7 [23.7, 31.1] | 53.2 [50.6, 55.9] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | Per-beat median (OSET) | 284 | +4.0 [+4.0, +6.0] | 11.9 [8.9, 11.9] | 20.4 [16.2, 24.9] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | Bayesian fusion, 12SL-trained (OSET) | 284 | +2.0 [+2.0, +4.0] | 8.9 [8.9, 11.9] | 18.5 [14.9, 22.4] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | wavedet reimplementation (OSET) | 284 | +12.0 [+10.0, +14.0] | 11.9 [8.9, 14.8] | 29.9 [26.0, 33.7] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | wavedet, ecg-kit 1.0 (original MATLAB code) | 283 | +12.0 [+10.0, +14.0] | 11.9 [11.9, 14.8] | 30.6 [27.0, 34.2] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | NeuroKit2 0.3.0 ecg_delineate, dwt | 282 | +32.0 [+24.0, +40.0] | 44.5 [38.5, 51.9] | 56.8 [52.9, 60.7] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 285 | +8.0 [+6.0, +10.0] | 17.8 [16.3, 20.8] | 30.1 [26.8, 33.4] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | Per-beat median (OSET) | 126 | +0.0 [-2.0, +4.0] | 11.9 [8.9, 13.3] | 19.5 [13.5, 25.2] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | Bayesian fusion, 12SL-trained (OSET) | 126 | +0.0 [-2.0, +2.0] | 8.9 [5.9, 11.9] | 15.8 [12.0, 19.3] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | wavedet reimplementation (OSET) | 126 | +8.0 [+6.0, +12.0] | 11.9 [8.9, 14.8] | 29.0 [22.6, 35.3] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | wavedet, ecg-kit 1.0 (original MATLAB code) | 125 | +10.0 [+8.0, +12.0] | 11.9 [8.9, 14.8] | 31.0 [23.8, 38.4] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | NeuroKit2 0.3.0 ecg_delineate, dwt | 122 | +38.0 [+24.0, +48.0] | 46.0 [35.6, 65.2] | 64.1 [58.0, 70.1] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 126 | +6.0 [-2.5, +16.0] | 36.3 [25.2, 46.7] | 48.1 [40.3, 55.5] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | Per-beat median (OSET) | 134 | -2.0 [-4.0, +0.0] | 8.9 [8.9, 13.3] | 24.1 [17.9, 30.1] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | Bayesian fusion, 12SL-trained (OSET) | 134 | -4.0 [-6.0, +0.0] | 11.9 [8.9, 13.3] | 22.0 [16.3, 27.9] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | wavedet reimplementation (OSET) | 134 | +6.0 [+2.0, +8.0] | 17.8 [11.9, 20.8] | 29.0 [22.8, 35.0] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | wavedet, ecg-kit 1.0 (original MATLAB code) | 133 | +6.0 [+4.0, +8.0] | 11.9 [8.9, 17.8] | 28.5 [21.7, 35.5] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | NeuroKit2 0.3.0 ecg_delineate, dwt | 130 | +29.0 [+12.0, +40.0] | 66.7 [47.4, 75.6] | 66.9 [60.6, 72.7] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 132 | -3.5 [-8.0, +9.0] | 39.3 [31.1, 51.1] | 49.5 [42.0, 57.1] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | Per-beat median (OSET) | 1237 | +0.0 [+0.0, +2.0] | 8.9 [8.9, 11.9] | 16.4 [14.3, 18.6] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | Bayesian fusion, 12SL-trained (OSET) | 1237 | +0.0 [+0.0, +0.0] | 8.9 [8.9, 8.9] | 14.5 [12.5, 16.6] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | wavedet reimplementation (OSET) | 1232 | +8.0 [+8.0, +10.0] | 8.9 [8.9, 10.4] | 23.1 [21.0, 25.0] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1232 | +8.0 [+8.0, +10.0] | 8.9 [8.9, 11.9] | 23.3 [21.2, 25.4] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1234 | +48.0 [+46.0, +50.0] | 37.1 [35.6, 40.0] | 58.3 [56.7, 60.0] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1219 | +8.0 [+6.0, +10.0] | 23.7 [20.8, 26.7] | 49.4 [46.8, 51.8] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | Per-beat median (OSET) | 83 | +6.0 [+2.0, +8.0] | 11.9 [8.9, 14.8] | 26.7 [19.5, 33.8] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | Bayesian fusion, 12SL-trained (OSET) | 83 | +2.0 [+2.0, +6.0] | 11.9 [8.9, 17.8] | 27.0 [19.0, 34.5] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | wavedet reimplementation (OSET) | 83 | +12.0 [+6.0, +16.0] | 17.8 [14.8, 29.7] | 36.9 [28.9, 44.8] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | wavedet, ecg-kit 1.0 (original MATLAB code) | 82 | +15.0 [+8.0, +22.0] | 23.7 [17.8, 32.6] | 34.0 [27.7, 40.3] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | NeuroKit2 0.3.0 ecg_delineate, dwt | 80 | +8.0 [-12.0, +24.0] | 56.3 [43.0, 74.1] | 58.5 [50.3, 66.3] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 83 | +28.0 [+14.0, +46.0] | 41.5 [28.2, 60.8] | 63.7 [53.8, 72.9] |
| Rhythm and pacing | SCP PACE (paced) | 22 | Per-beat median (OSET) | 21 | -12.0 [-16.0, -4.0] | 11.9 [3.0, 32.6] | 30.3 [19.2, 39.4] |
| Rhythm and pacing | SCP PACE (paced) | 22 | Bayesian fusion, 12SL-trained (OSET) | 21 | -20.0 [-24.0, -16.0] | 8.9 [5.9, 29.7] | 31.2 [20.1, 40.5] |
| Rhythm and pacing | SCP PACE (paced) | 22 | wavedet reimplementation (OSET) | 21 | -18.0 [-26.0, -16.0] | 11.9 [3.0, 26.7] | 33.8 [18.9, 47.3] |
| Rhythm and pacing | SCP PACE (paced) | 22 | wavedet, ecg-kit 1.0 (original MATLAB code) | 21 | +0.0 [-10.0, +2.0] | 11.9 [3.0, 20.8] | 21.1 [8.5, 31.8] |
| Rhythm and pacing | SCP PACE (paced) | 22 | NeuroKit2 0.3.0 ecg_delineate, dwt | 21 | -24.0 [-46.0, -16.0] | 29.7 [11.9, 62.3] | 59.8 [38.9, 78.8] |
| Rhythm and pacing | SCP PACE (paced) | 22 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 21 | -17.0 [-28.0, +10.0] | 40.0 [14.8, 59.3] | 43.8 [29.2, 56.5] |
| Rhythm and pacing | all scored records | 1420 | Per-beat median (OSET) | 1413 | +0.0 [+0.0, +2.0] | 8.9 [8.9, 11.9] | 17.3 [15.3, 19.3] |
| Rhythm and pacing | all scored records | 1420 | Bayesian fusion, 12SL-trained (OSET) | 1413 | +0.0 [+0.0, +0.0] | 8.9 [8.9, 8.9] | 15.5 [13.6, 17.4] |
| Rhythm and pacing | all scored records | 1420 | wavedet reimplementation (OSET) | 1408 | +8.0 [+8.0, +10.0] | 8.9 [8.9, 11.9] | 23.9 [21.9, 25.8] |
| Rhythm and pacing | all scored records | 1420 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1407 | +8.0 [+8.0, +10.0] | 8.9 [8.9, 11.9] | 24.1 [22.1, 26.0] |
| Rhythm and pacing | all scored records | 1420 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1406 | +46.0 [+44.0, +48.0] | 38.5 [35.6, 41.5] | 58.9 [57.4, 60.6] |
| Rhythm and pacing | all scored records | 1420 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1394 | +8.0 [+6.0, +10.0] | 25.2 [20.8, 28.2] | 49.4 [47.0, 51.7] |
| Size of the reference QT | reference QT 180–364 ms | 269 | Per-beat median (OSET) | 267 | +4.0 [+2.0, +6.0] | 11.9 [8.9, 11.9] | 22.1 [16.7, 27.6] |
| Size of the reference QT | reference QT 180–364 ms | 269 | Bayesian fusion, 12SL-trained (OSET) | 267 | +4.0 [+2.0, +4.0] | 8.9 [8.9, 11.9] | 20.8 [15.6, 26.0] |
| Size of the reference QT | reference QT 180–364 ms | 269 | wavedet reimplementation (OSET) | 264 | +12.0 [+10.0, +14.0] | 11.9 [8.9, 11.9] | 30.4 [25.7, 34.9] |
| Size of the reference QT | reference QT 180–364 ms | 269 | wavedet, ecg-kit 1.0 (original MATLAB code) | 262 | +12.0 [+10.0, +14.0] | 11.9 [8.9, 14.8] | 31.8 [26.9, 36.5] |
| Size of the reference QT | reference QT 180–364 ms | 269 | NeuroKit2 0.3.0 ecg_delineate, dwt | 267 | +40.0 [+34.0, +48.0] | 41.5 [35.6, 47.4] | 54.0 [50.5, 57.5] |
| Size of the reference QT | reference QT 180–364 ms | 269 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 266 | +8.0 [+7.0, +10.0] | 17.0 [14.8, 20.8] | 38.3 [33.0, 43.3] |
| Size of the reference QT | reference QT 364–386 ms | 297 | Per-beat median (OSET) | 297 | +0.0 [+0.0, +2.0] | 8.9 [8.9, 11.9] | 15.1 [11.9, 18.3] |
| Size of the reference QT | reference QT 364–386 ms | 297 | Bayesian fusion, 12SL-trained (OSET) | 297 | +0.0 [+0.0, +2.0] | 8.9 [8.9, 8.9] | 12.1 [9.8, 14.5] |
| Size of the reference QT | reference QT 364–386 ms | 297 | wavedet reimplementation (OSET) | 296 | +8.0 [+8.0, +10.0] | 8.9 [7.4, 10.4] | 20.6 [17.4, 23.7] |
| Size of the reference QT | reference QT 364–386 ms | 297 | wavedet, ecg-kit 1.0 (original MATLAB code) | 296 | +8.0 [+8.0, +10.0] | 8.9 [7.4, 10.4] | 21.1 [18.0, 24.2] |
| Size of the reference QT | reference QT 364–386 ms | 297 | NeuroKit2 0.3.0 ecg_delineate, dwt | 296 | +46.0 [+40.0, +52.0] | 35.6 [29.7, 41.5] | 54.3 [51.1, 57.4] |
| Size of the reference QT | reference QT 364–386 ms | 297 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 296 | +4.0 [+2.0, +6.0] | 14.8 [11.9, 17.8] | 34.8 [30.0, 39.3] |
| Size of the reference QT | reference QT 386–402 ms | 269 | Per-beat median (OSET) | 267 | +0.0 [-2.0, +2.0] | 8.9 [8.9, 11.9] | 12.0 [10.0, 14.2] |
| Size of the reference QT | reference QT 386–402 ms | 269 | Bayesian fusion, 12SL-trained (OSET) | 267 | +0.0 [-2.0, +2.0] | 8.9 [5.9, 8.9] | 10.7 [8.7, 13.1] |
| Size of the reference QT | reference QT 386–402 ms | 269 | wavedet reimplementation (OSET) | 267 | +8.0 [+6.0, +10.0] | 8.9 [8.9, 11.9] | 19.0 [15.5, 22.5] |
| Size of the reference QT | reference QT 386–402 ms | 269 | wavedet, ecg-kit 1.0 (original MATLAB code) | 269 | +8.0 [+6.0, +10.0] | 8.9 [8.9, 11.9] | 20.5 [16.3, 24.9] |
| Size of the reference QT | reference QT 386–402 ms | 269 | NeuroKit2 0.3.0 ecg_delineate, dwt | 268 | +50.0 [+44.0, +54.0] | 32.6 [28.2, 38.6] | 58.9 [55.3, 62.3] |
| Size of the reference QT | reference QT 386–402 ms | 269 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 269 | +5.0 [+2.0, +9.0] | 22.2 [16.3, 28.2] | 45.8 [40.4, 50.6] |
| Size of the reference QT | reference QT 402–424 ms | 293 | Per-beat median (OSET) | 291 | +0.0 [-2.0, +2.0] | 8.9 [8.9, 11.9] | 12.8 [10.7, 14.9] |
| Size of the reference QT | reference QT 402–424 ms | 293 | Bayesian fusion, 12SL-trained (OSET) | 291 | +0.0 [-2.0, +0.0] | 8.9 [5.9, 8.9] | 11.5 [9.3, 13.6] |
| Size of the reference QT | reference QT 402–424 ms | 293 | wavedet reimplementation (OSET) | 291 | +8.0 [+6.0, +10.0] | 8.9 [8.9, 8.9] | 22.0 [17.7, 26.4] |
| Size of the reference QT | reference QT 402–424 ms | 293 | wavedet, ecg-kit 1.0 (original MATLAB code) | 291 | +8.0 [+6.0, +10.0] | 8.9 [8.9, 8.9] | 19.6 [15.5, 24.0] |
| Size of the reference QT | reference QT 402–424 ms | 293 | NeuroKit2 0.3.0 ecg_delineate, dwt | 291 | +48.0 [+44.0, +54.0] | 35.6 [32.6, 44.5] | 60.5 [57.0, 64.0] |
| Size of the reference QT | reference QT 402–424 ms | 293 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 289 | +8.0 [+4.0, +17.0] | 29.7 [23.7, 41.5] | 54.3 [49.3, 59.0] |
| Size of the reference QT | reference QT 424–654 ms | 292 | Per-beat median (OSET) | 291 | -2.0 [-4.0, +0.0] | 8.9 [8.9, 11.9] | 21.7 [17.1, 26.4] |
| Size of the reference QT | reference QT 424–654 ms | 292 | Bayesian fusion, 12SL-trained (OSET) | 291 | -2.0 [-4.0, -2.0] | 8.9 [8.9, 11.9] | 19.4 [15.2, 23.7] |
| Size of the reference QT | reference QT 424–654 ms | 292 | wavedet reimplementation (OSET) | 290 | +6.0 [+4.0, +8.0] | 11.9 [8.9, 14.8] | 26.0 [21.5, 30.4] |
| Size of the reference QT | reference QT 424–654 ms | 292 | wavedet, ecg-kit 1.0 (original MATLAB code) | 289 | +6.0 [+4.0, +8.0] | 8.9 [8.9, 11.9] | 25.8 [20.8, 30.7] |
| Size of the reference QT | reference QT 424–654 ms | 292 | NeuroKit2 0.3.0 ecg_delineate, dwt | 284 | +48.0 [+36.0, +52.0] | 47.4 [40.0, 56.3] | 66.1 [62.2, 70.0] |
| Size of the reference QT | reference QT 424–654 ms | 292 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 274 | +36.0 [+20.0, +47.0] | 65.2 [53.4, 74.1] | 67.2 [62.1, 72.1] |

**Figure.** The QT error against the size of the reference QT: the records in 5 equal-count bins of their reference QT (x: the bin's median), per main method the robust bias (left) and the pooled RMS (right) of the QT error (ms; method − reference) with their 95 % record-bootstrap intervals (bars). ![QT error against the reference QT](figures/strata_qt.png)

LaTeX: [strata.tex](strata.tex).
