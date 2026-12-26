# Delineation: PTB-XL against GE 12SL: strata

Appendix of [the report](report.md).

Per stratum of records and main method: the records of the stratum and those scored, the robust bias and robust SD of the per-record median errors and the pooled RMS, each with its 95 % record-bootstrap interval (B = 4000). The labels (diagnoses, SCP codes) and the reference's own heart rate and QRS duration only group the records; they select or tune nothing. A record can be in several strata. P-wave metrics (P onset, P peak, P end, PR, P duration) leave out the 84 records with atrial fibrillation or flutter (no P wave), and that stratum shows the other points only. Small strata are indicative only. Never bold.

- Heart rate (12SL's ventricular rate, from its mean RR): heart rate < 60 bpm (251 records); heart rate 60–100 bpm (1061 records); heart rate > 100 bpm (108 records); heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) (1134 records); heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) (286 records)
- Wide QRS and bundle branch block: SCP CLBBB, CRBBB or IVCD (127 records); 12SL QRS ≥ 120 ms (134 records); neither (12SL QRS < 120 ms, no such code) (1243 records)
- Rhythm and pacing: SCP AFIB or AFLT (P-wave metrics not reported) (84 records); SCP PACE (paced) (22 records); all scored records (1420 records)
- Size of the reference QT (equal-count bins of the records' reference QT): reference QT 250–364 ms (281 records); reference QT 364–386 ms (269 records); reference QT 386–404 ms (295 records); reference QT 404–426 ms (282 records); reference QT 426–598 ms (293 records)

## PR interval

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 246 | Per-beat median (OSET) | 236 | +2.0 [+0.0, +4.0] | 5.9 [5.9, 8.9] | 15.1 [10.9, 19.1] |
| Heart rate | heart rate < 60 bpm | 246 | Bayesian fusion, 12SL-trained (OSET) | 236 | +2.0 [+0.0, +2.0] | 5.9 [5.9, 8.9] | 14.2 [10.2, 18.3] |
| Heart rate | heart rate < 60 bpm | 246 | wavedet reimplementation (OSET) | 237 | +6.0 [+6.0, +8.0] | 5.9 [5.9, 8.9] | 15.2 [12.5, 17.9] |
| Heart rate | heart rate < 60 bpm | 246 | wavedet, ecg-kit 1.0 (original MATLAB code) | 204 | +8.0 [+6.0, +8.0] | 5.9 [5.9, 7.4] | 14.7 [11.4, 18.2] |
| Heart rate | heart rate < 60 bpm | 246 | NeuroKit2 0.3.0 ecg_delineate, dwt | 235 | -78.0 [-82.0, -74.0] | 29.7 [23.7, 35.6] | 81.1 [77.5, 84.9] |
| Heart rate | heart rate < 60 bpm | 246 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 238 | +7.5 [+6.0, +8.0] | 8.2 [6.7, 10.4] | 15.6 [13.2, 18.1] |
| Heart rate | heart rate 60–100 bpm | 1005 | Per-beat median (OSET) | 958 | +2.0 [+2.0, +4.0] | 5.9 [5.9, 8.9] | 15.9 [13.7, 18.2] |
| Heart rate | heart rate 60–100 bpm | 1005 | Bayesian fusion, 12SL-trained (OSET) | 958 | +2.0 [+0.0, +2.0] | 5.9 [5.9, 8.9] | 15.1 [12.8, 17.3] |
| Heart rate | heart rate 60–100 bpm | 1005 | wavedet reimplementation (OSET) | 959 | +4.0 [+4.0, +6.0] | 8.9 [5.9, 8.9] | 17.1 [14.9, 19.3] |
| Heart rate | heart rate 60–100 bpm | 1005 | wavedet, ecg-kit 1.0 (original MATLAB code) | 770 | +6.0 [+6.0, +6.0] | 5.9 [5.9, 5.9] | 14.5 [13.0, 16.0] |
| Heart rate | heart rate 60–100 bpm | 1005 | NeuroKit2 0.3.0 ecg_delineate, dwt | 964 | -68.0 [-70.0, -66.0] | 29.7 [26.7, 32.6] | 71.4 [69.6, 73.1] |
| Heart rate | heart rate 60–100 bpm | 1005 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 974 | +6.0 [+6.0, +6.0] | 8.9 [8.9, 8.9] | 16.6 [14.7, 18.7] |
| Heart rate | heart rate > 100 bpm | 85 | Per-beat median (OSET) | 72 | +4.0 [+2.0, +9.0] | 11.9 [8.9, 17.8] | 19.9 [14.7, 25.0] |
| Heart rate | heart rate > 100 bpm | 85 | Bayesian fusion, 12SL-trained (OSET) | 72 | +4.0 [+0.0, +8.0] | 11.9 [8.9, 17.8] | 19.1 [14.1, 24.0] |
| Heart rate | heart rate > 100 bpm | 85 | wavedet reimplementation (OSET) | 74 | +4.0 [+3.0, +10.0] | 11.9 [8.9, 16.3] | 23.2 [18.1, 28.0] |
| Heart rate | heart rate > 100 bpm | 85 | wavedet, ecg-kit 1.0 (original MATLAB code) | 70 | +7.0 [+4.0, +10.0] | 13.3 [8.9, 17.8] | 22.5 [17.4, 27.4] |
| Heart rate | heart rate > 100 bpm | 85 | NeuroKit2 0.3.0 ecg_delineate, dwt | 76 | -72.0 [-81.0, -64.0] | 31.1 [20.8, 38.5] | 74.4 [67.9, 80.4] |
| Heart rate | heart rate > 100 bpm | 85 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 78 | +4.0 [-2.0, +6.0] | 11.9 [8.9, 15.6] | 17.8 [13.5, 21.9] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | Per-beat median (OSET) | 1043 | +2.0 [+2.0, +2.0] | 5.9 [5.9, 8.9] | 15.2 [13.0, 17.4] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | Bayesian fusion, 12SL-trained (OSET) | 1043 | +2.0 [+0.0, +2.0] | 5.9 [5.9, 8.9] | 14.4 [12.2, 16.5] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | wavedet reimplementation (OSET) | 1044 | +6.0 [+4.0, +6.0] | 8.9 [5.9, 8.9] | 16.5 [14.5, 18.6] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | wavedet, ecg-kit 1.0 (original MATLAB code) | 853 | +6.0 [+6.0, +6.0] | 5.9 [5.9, 5.9] | 14.6 [13.1, 16.1] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1045 | -72.0 [-74.0, -68.0] | 29.7 [29.7, 32.6] | 74.2 [72.4, 75.9] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1057 | +6.0 [+6.0, +7.0] | 8.9 [8.9, 10.4] | 16.6 [14.8, 18.5] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | Per-beat median (OSET) | 223 | +4.0 [+4.0, +6.0] | 8.9 [8.9, 11.9] | 19.4 [15.6, 23.4] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | Bayesian fusion, 12SL-trained (OSET) | 223 | +2.0 [+2.0, +4.0] | 8.9 [5.9, 8.9] | 18.4 [14.7, 22.2] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | wavedet reimplementation (OSET) | 226 | +6.0 [+4.0, +6.0] | 8.9 [8.9, 11.9] | 20.2 [16.6, 23.8] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | wavedet, ecg-kit 1.0 (original MATLAB code) | 191 | +6.0 [+6.0, +8.0] | 8.9 [5.9, 8.9] | 17.7 [14.7, 20.6] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | NeuroKit2 0.3.0 ecg_delineate, dwt | 230 | -67.0 [-72.0, -62.0] | 28.2 [25.2, 32.6] | 70.1 [66.7, 73.4] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 233 | +4.0 [+4.0, +6.0] | 11.9 [8.9, 11.9] | 16.2 [14.0, 18.4] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | Per-beat median (OSET) | 96 | +2.0 [+0.0, +4.0] | 8.9 [5.9, 13.3] | 21.3 [15.6, 26.6] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | Bayesian fusion, 12SL-trained (OSET) | 96 | +2.0 [+0.0, +2.0] | 8.9 [5.9, 11.9] | 20.9 [14.7, 26.7] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | wavedet reimplementation (OSET) | 96 | +5.0 [+2.0, +6.0] | 10.4 [7.4, 14.8] | 24.4 [16.9, 32.0] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | wavedet, ecg-kit 1.0 (original MATLAB code) | 74 | +6.0 [+2.0, +8.0] | 8.9 [5.9, 13.3] | 21.9 [15.7, 27.6] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | NeuroKit2 0.3.0 ecg_delineate, dwt | 96 | -74.0 [-78.0, -66.0] | 26.7 [17.8, 37.1] | 76.9 [71.1, 82.7] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 100 | +6.0 [+3.5, +10.0] | 11.9 [8.9, 14.8] | 21.6 [16.8, 26.4] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | Per-beat median (OSET) | 89 | +2.0 [+0.0, +6.0] | 11.9 [8.9, 14.8] | 31.0 [20.5, 40.8] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | Bayesian fusion, 12SL-trained (OSET) | 89 | +0.0 [-2.0, +4.0] | 8.9 [5.9, 11.9] | 29.9 [19.6, 39.4] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | wavedet reimplementation (OSET) | 89 | +4.0 [+2.0, +6.0] | 11.9 [8.9, 14.8] | 31.4 [21.7, 40.6] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | wavedet, ecg-kit 1.0 (original MATLAB code) | 70 | +6.0 [+2.0, +9.0] | 10.4 [8.9, 14.8] | 25.1 [17.8, 31.6] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | NeuroKit2 0.3.0 ecg_delineate, dwt | 90 | -72.0 [-78.0, -63.0] | 32.6 [23.7, 44.5] | 77.0 [70.5, 83.5] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 95 | +10.0 [+4.0, +12.0] | 14.8 [10.4, 17.8] | 26.1 [19.8, 32.5] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | Per-beat median (OSET) | 1146 | +2.0 [+2.0, +4.0] | 5.9 [5.9, 8.9] | 14.3 [12.8, 15.9] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | Bayesian fusion, 12SL-trained (OSET) | 1146 | +2.0 [+1.0, +2.0] | 5.9 [5.9, 8.9] | 13.5 [12.0, 15.0] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | wavedet reimplementation (OSET) | 1150 | +6.0 [+4.0, +6.0] | 8.9 [5.9, 8.9] | 15.6 [14.1, 17.0] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | wavedet, ecg-kit 1.0 (original MATLAB code) | 949 | +6.0 [+6.0, +6.0] | 5.9 [5.9, 5.9] | 14.2 [13.0, 15.4] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1154 | -70.0 [-72.0, -68.0] | 29.7 [29.7, 32.6] | 73.2 [71.6, 74.8] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1164 | +6.0 [+6.0, +6.0] | 8.9 [8.9, 8.9] | 15.6 [14.0, 17.3] |
| Rhythm and pacing | SCP PACE (paced) | 21 | Per-beat median (OSET) | 3 | -18.0 [-58.0, +6.0] | 35.6 [0.0, 35.6] | 35.2 [6.0, 58.0] |
| Rhythm and pacing | SCP PACE (paced) | 21 | Bayesian fusion, 12SL-trained (OSET) | 3 | -16.0 [-48.0, +6.0] | 32.6 [0.0, 32.6] | 29.4 [6.0, 48.0] |
| Rhythm and pacing | SCP PACE (paced) | 21 | wavedet reimplementation (OSET) | 3 | -6.0 [-20.0, +12.0] | 20.8 [0.0, 20.8] | 13.9 [6.0, 20.0] |
| Rhythm and pacing | SCP PACE (paced) | 21 | wavedet, ecg-kit 1.0 (original MATLAB code) | 4 | +0.0 [-24.0, +12.0] | 11.9 [0.0, 20.9] | 13.7 [4.0, 20.9] |
| Rhythm and pacing | SCP PACE (paced) | 21 | NeuroKit2 0.3.0 ecg_delineate, dwt | 3 | -44.0 [-104.0, -10.0] | 50.4 [0.0, 50.4] | 65.5 [10.0, 104.0] |
| Rhythm and pacing | SCP PACE (paced) | 21 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 4 | -3.5 [-28.0, +20.0] | 23.0 [0.0, 24.0] | 18.2 [8.3, 24.9] |
| Rhythm and pacing | all scored records | 1336 | Per-beat median (OSET) | 1266 | +2.0 [+2.0, +4.0] | 5.9 [5.9, 8.9] | 16.0 [14.2, 18.0] |
| Rhythm and pacing | all scored records | 1336 | Bayesian fusion, 12SL-trained (OSET) | 1266 | +2.0 [+0.0, +2.0] | 5.9 [5.9, 8.9] | 15.2 [13.4, 17.1] |
| Rhythm and pacing | all scored records | 1336 | wavedet reimplementation (OSET) | 1270 | +6.0 [+4.0, +6.0] | 8.9 [5.9, 8.9] | 17.2 [15.5, 19.0] |
| Rhythm and pacing | all scored records | 1336 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1044 | +6.0 [+6.0, +6.0] | 5.9 [5.9, 5.9] | 15.2 [13.9, 16.5] |
| Rhythm and pacing | all scored records | 1336 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1275 | -70.0 [-72.0, -68.0] | 29.7 [29.7, 32.6] | 73.5 [71.9, 75.0] |
| Rhythm and pacing | all scored records | 1336 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1290 | +6.0 [+6.0, +6.0] | 8.9 [8.9, 8.9] | 16.5 [15.0, 18.2] |
| Size of the reference QT | reference QT 250–364 ms | 250 | Per-beat median (OSET) | 234 | +4.0 [+4.0, +6.0] | 8.9 [7.4, 8.9] | 16.0 [13.2, 18.9] |
| Size of the reference QT | reference QT 250–364 ms | 250 | Bayesian fusion, 12SL-trained (OSET) | 234 | +2.0 [+2.0, +4.0] | 8.9 [5.9, 8.9] | 15.7 [12.8, 18.5] |
| Size of the reference QT | reference QT 250–364 ms | 250 | wavedet reimplementation (OSET) | 234 | +4.0 [+4.0, +6.0] | 8.9 [5.9, 8.9] | 17.5 [14.7, 20.4] |
| Size of the reference QT | reference QT 250–364 ms | 250 | wavedet, ecg-kit 1.0 (original MATLAB code) | 198 | +6.0 [+6.0, +8.0] | 8.9 [5.9, 8.9] | 17.2 [14.3, 20.2] |
| Size of the reference QT | reference QT 250–364 ms | 250 | NeuroKit2 0.3.0 ecg_delineate, dwt | 238 | -64.0 [-70.0, -60.0] | 32.6 [26.7, 35.6] | 68.4 [64.9, 71.8] |
| Size of the reference QT | reference QT 250–364 ms | 250 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 241 | +4.0 [+2.0, +6.0] | 8.9 [8.9, 11.9] | 16.7 [13.7, 19.8] |
| Size of the reference QT | reference QT 364–386 ms | 251 | Per-beat median (OSET) | 246 | +2.0 [+2.0, +4.0] | 5.9 [4.4, 5.9] | 14.4 [10.2, 18.8] |
| Size of the reference QT | reference QT 364–386 ms | 251 | Bayesian fusion, 12SL-trained (OSET) | 246 | +2.0 [+0.0, +2.0] | 5.9 [4.4, 5.9] | 13.1 [9.0, 17.5] |
| Size of the reference QT | reference QT 364–386 ms | 251 | wavedet reimplementation (OSET) | 248 | +4.0 [+4.0, +6.0] | 5.9 [5.9, 8.9] | 15.9 [12.3, 19.5] |
| Size of the reference QT | reference QT 364–386 ms | 251 | wavedet, ecg-kit 1.0 (original MATLAB code) | 205 | +6.0 [+4.0, +6.0] | 5.9 [5.9, 5.9] | 13.4 [10.7, 16.0] |
| Size of the reference QT | reference QT 364–386 ms | 251 | NeuroKit2 0.3.0 ecg_delineate, dwt | 247 | -72.0 [-78.0, -64.0] | 26.7 [23.7, 35.6] | 73.0 [69.6, 76.2] |
| Size of the reference QT | reference QT 364–386 ms | 251 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 250 | +6.0 [+4.0, +7.0] | 8.9 [7.4, 10.4] | 14.4 [12.2, 16.8] |
| Size of the reference QT | reference QT 386–404 ms | 285 | Per-beat median (OSET) | 273 | +2.0 [+2.0, +4.0] | 8.9 [5.9, 8.9] | 16.1 [11.7, 21.7] |
| Size of the reference QT | reference QT 386–404 ms | 285 | Bayesian fusion, 12SL-trained (OSET) | 273 | +2.0 [+0.0, +2.0] | 5.9 [5.9, 8.9] | 14.8 [10.5, 20.1] |
| Size of the reference QT | reference QT 386–404 ms | 285 | wavedet reimplementation (OSET) | 277 | +6.0 [+4.0, +8.0] | 8.9 [5.9, 8.9] | 17.0 [12.9, 21.6] |
| Size of the reference QT | reference QT 386–404 ms | 285 | wavedet, ecg-kit 1.0 (original MATLAB code) | 221 | +6.0 [+6.0, +8.0] | 5.9 [5.9, 8.9] | 13.9 [11.5, 16.1] |
| Size of the reference QT | reference QT 386–404 ms | 285 | NeuroKit2 0.3.0 ecg_delineate, dwt | 275 | -70.0 [-74.0, -66.0] | 29.7 [26.7, 35.6] | 75.1 [71.7, 78.2] |
| Size of the reference QT | reference QT 386–404 ms | 285 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 278 | +6.0 [+5.0, +8.0] | 8.9 [8.2, 11.1] | 17.3 [13.2, 22.2] |
| Size of the reference QT | reference QT 404–426 ms | 269 | Per-beat median (OSET) | 260 | +2.0 [+0.0, +2.0] | 5.9 [5.9, 8.9] | 16.5 [12.4, 20.5] |
| Size of the reference QT | reference QT 404–426 ms | 269 | Bayesian fusion, 12SL-trained (OSET) | 260 | +0.0 [+0.0, +2.0] | 5.9 [5.9, 8.9] | 15.7 [11.6, 19.6] |
| Size of the reference QT | reference QT 404–426 ms | 269 | wavedet reimplementation (OSET) | 259 | +4.0 [+4.0, +6.0] | 8.9 [5.9, 8.9] | 17.6 [13.4, 21.9] |
| Size of the reference QT | reference QT 404–426 ms | 269 | wavedet, ecg-kit 1.0 (original MATLAB code) | 209 | +6.0 [+6.0, +8.0] | 5.9 [5.9, 8.9] | 14.9 [11.8, 18.2] |
| Size of the reference QT | reference QT 404–426 ms | 269 | NeuroKit2 0.3.0 ecg_delineate, dwt | 260 | -72.0 [-76.0, -66.0] | 29.7 [26.7, 35.6] | 73.4 [70.1, 76.7] |
| Size of the reference QT | reference QT 404–426 ms | 269 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 263 | +6.0 [+6.0, +8.0] | 8.9 [7.4, 10.4] | 16.3 [13.3, 19.7] |
| Size of the reference QT | reference QT 426–598 ms | 281 | Per-beat median (OSET) | 253 | +2.0 [+0.0, +4.0] | 8.9 [5.9, 8.9] | 16.9 [12.9, 20.8] |
| Size of the reference QT | reference QT 426–598 ms | 281 | Bayesian fusion, 12SL-trained (OSET) | 253 | +2.0 [+0.0, +2.0] | 8.9 [5.9, 8.9] | 16.3 [12.4, 20.2] |
| Size of the reference QT | reference QT 426–598 ms | 281 | wavedet reimplementation (OSET) | 252 | +6.0 [+6.0, +6.0] | 8.9 [5.9, 11.9] | 17.8 [14.3, 21.3] |
| Size of the reference QT | reference QT 426–598 ms | 281 | wavedet, ecg-kit 1.0 (original MATLAB code) | 211 | +8.0 [+6.0, +8.0] | 8.9 [5.9, 8.9] | 16.4 [13.1, 19.7] |
| Size of the reference QT | reference QT 426–598 ms | 281 | NeuroKit2 0.3.0 ecg_delineate, dwt | 255 | -72.0 [-76.0, -68.0] | 32.6 [26.7, 38.5] | 76.7 [72.9, 80.3] |
| Size of the reference QT | reference QT 426–598 ms | 281 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 258 | +8.0 [+6.0, +8.0] | 8.9 [8.2, 11.9] | 17.6 [14.6, 20.6] |

## P duration

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 246 | Per-beat median (OSET) | 236 | -7.0 [-8.0, -6.0] | 10.4 [8.9, 11.9] | 17.1 [14.5, 19.9] |
| Heart rate | heart rate < 60 bpm | 246 | Bayesian fusion, 12SL-trained (OSET) | 236 | -4.0 [-6.0, -2.0] | 8.9 [8.9, 11.9] | 16.3 [13.4, 19.2] |
| Heart rate | heart rate < 60 bpm | 246 | wavedet reimplementation (OSET) | 237 | +8.0 [+6.0, +8.0] | 11.9 [8.9, 11.9] | 17.2 [14.9, 19.6] |
| Heart rate | heart rate < 60 bpm | 246 | wavedet, ecg-kit 1.0 (original MATLAB code) | 204 | +8.0 [+6.0, +10.0] | 8.9 [8.9, 11.9] | 16.2 [13.5, 19.1] |
| Heart rate | heart rate < 60 bpm | 246 | NeuroKit2 0.3.0 ecg_delineate, dwt | 238 | +0.0 [-2.0, +2.0] | 14.8 [11.9, 17.8] | 18.6 [16.5, 20.5] |
| Heart rate | heart rate < 60 bpm | 246 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 237 | +26.0 [+26.0, +29.0] | 11.9 [8.9, 13.3] | 32.2 [30.1, 34.5] |
| Heart rate | heart rate 60–100 bpm | 1005 | Per-beat median (OSET) | 958 | -6.0 [-6.0, -4.0] | 8.9 [8.9, 8.9] | 17.6 [15.6, 19.7] |
| Heart rate | heart rate 60–100 bpm | 1005 | Bayesian fusion, 12SL-trained (OSET) | 958 | -4.0 [-4.0, -2.0] | 8.9 [8.9, 8.9] | 17.1 [15.1, 19.2] |
| Heart rate | heart rate 60–100 bpm | 1005 | wavedet reimplementation (OSET) | 960 | +4.0 [+4.0, +6.0] | 11.9 [8.9, 11.9] | 19.1 [17.0, 21.2] |
| Heart rate | heart rate 60–100 bpm | 1005 | wavedet, ecg-kit 1.0 (original MATLAB code) | 770 | +6.0 [+4.0, +6.0] | 8.9 [8.9, 11.9] | 16.6 [15.2, 18.1] |
| Heart rate | heart rate 60–100 bpm | 1005 | NeuroKit2 0.3.0 ecg_delineate, dwt | 974 | -8.0 [-10.0, -8.0] | 11.9 [11.9, 14.8] | 21.9 [20.6, 23.2] |
| Heart rate | heart rate 60–100 bpm | 1005 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 963 | +27.0 [+26.0, +28.0] | 10.4 [8.9, 11.9] | 33.9 [32.5, 35.2] |
| Heart rate | heart rate > 100 bpm | 85 | Per-beat median (OSET) | 72 | -2.0 [-6.0, +2.0] | 17.8 [11.9, 23.7] | 22.0 [17.0, 27.0] |
| Heart rate | heart rate > 100 bpm | 85 | Bayesian fusion, 12SL-trained (OSET) | 72 | -1.0 [-5.0, +4.0] | 16.3 [11.9, 23.7] | 21.7 [17.0, 26.3] |
| Heart rate | heart rate > 100 bpm | 85 | wavedet reimplementation (OSET) | 74 | +6.0 [+2.0, +12.0] | 17.8 [11.9, 25.2] | 24.4 [20.0, 28.8] |
| Heart rate | heart rate > 100 bpm | 85 | wavedet, ecg-kit 1.0 (original MATLAB code) | 70 | +6.0 [+2.0, +12.0] | 14.8 [10.4, 25.2] | 23.6 [19.1, 28.0] |
| Heart rate | heart rate > 100 bpm | 85 | NeuroKit2 0.3.0 ecg_delineate, dwt | 78 | -6.0 [-10.0, -4.0] | 13.3 [8.9, 23.7] | 26.9 [21.0, 33.1] |
| Heart rate | heart rate > 100 bpm | 85 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 77 | +28.0 [+24.0, +32.0] | 17.8 [11.9, 23.7] | 38.9 [33.2, 44.6] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | Per-beat median (OSET) | 1043 | -6.0 [-6.0, -6.0] | 8.9 [8.9, 8.9] | 17.5 [15.7, 19.4] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | Bayesian fusion, 12SL-trained (OSET) | 1043 | -4.0 [-4.0, -2.0] | 8.9 [8.9, 8.9] | 16.9 [15.0, 18.8] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | wavedet reimplementation (OSET) | 1045 | +6.0 [+4.0, +6.0] | 11.9 [8.9, 11.9] | 18.7 [16.9, 20.6] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | wavedet, ecg-kit 1.0 (original MATLAB code) | 853 | +6.0 [+6.0, +6.0] | 8.9 [8.9, 11.9] | 16.8 [15.3, 18.2] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1057 | -8.0 [-8.0, -6.0] | 14.8 [14.8, 14.8] | 21.3 [20.0, 22.5] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1092 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1047 | +27.0 [+26.0, +28.0] | 10.4 [8.9, 11.9] | 33.4 [32.2, 34.6] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | Per-beat median (OSET) | 223 | -2.0 [-4.0, -2.0] | 11.9 [8.9, 11.9] | 19.0 [15.6, 22.7] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | Bayesian fusion, 12SL-trained (OSET) | 223 | -2.0 [-4.0, +0.0] | 11.9 [8.9, 11.9] | 18.9 [15.4, 22.6] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | wavedet reimplementation (OSET) | 226 | +4.0 [+2.0, +6.0] | 11.9 [11.9, 14.8] | 20.7 [17.3, 24.5] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | wavedet, ecg-kit 1.0 (original MATLAB code) | 191 | +4.0 [+2.0, +6.0] | 11.9 [8.9, 14.8] | 18.6 [16.0, 21.3] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | NeuroKit2 0.3.0 ecg_delineate, dwt | 233 | -8.0 [-10.0, -6.0] | 14.8 [11.9, 17.8] | 23.3 [20.4, 26.4] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 244 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 230 | +27.5 [+26.0, +29.0] | 11.1 [8.9, 14.8] | 36.0 [33.0, 38.9] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | Per-beat median (OSET) | 96 | -6.0 [-9.0, -2.0] | 11.9 [8.9, 16.3] | 27.2 [20.9, 33.1] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | Bayesian fusion, 12SL-trained (OSET) | 96 | -4.0 [-6.0, -2.0] | 11.9 [8.9, 14.8] | 26.8 [20.2, 33.1] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | wavedet reimplementation (OSET) | 96 | +4.0 [+2.0, +10.0] | 14.8 [11.9, 20.8] | 27.5 [20.1, 34.9] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | wavedet, ecg-kit 1.0 (original MATLAB code) | 74 | +6.0 [+2.0, +10.0] | 11.9 [8.9, 17.8] | 23.3 [17.4, 29.2] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | NeuroKit2 0.3.0 ecg_delineate, dwt | 100 | -14.0 [-20.0, -8.0] | 20.8 [14.8, 26.7] | 27.3 [23.1, 31.8] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 107 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 100 | +26.5 [+24.5, +32.0] | 12.6 [8.9, 17.8] | 38.0 [32.8, 43.2] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | Per-beat median (OSET) | 89 | -4.0 [-8.0, -2.0] | 14.8 [8.9, 20.8] | 35.0 [26.1, 43.6] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | Bayesian fusion, 12SL-trained (OSET) | 89 | -4.0 [-6.0, +0.0] | 11.9 [8.9, 20.8] | 34.4 [25.4, 42.8] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | wavedet reimplementation (OSET) | 89 | +4.0 [+0.0, +10.0] | 17.8 [11.9, 23.7] | 33.7 [24.6, 42.5] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | wavedet, ecg-kit 1.0 (original MATLAB code) | 70 | +6.0 [+2.0, +10.0] | 14.8 [10.4, 20.8] | 25.4 [19.3, 31.1] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | NeuroKit2 0.3.0 ecg_delineate, dwt | 95 | -10.0 [-16.0, -8.0] | 17.8 [14.8, 23.7] | 26.2 [21.3, 31.2] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 118 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 95 | +28.0 [+24.0, +32.0] | 14.8 [10.4, 20.8] | 41.1 [34.8, 47.1] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | Per-beat median (OSET) | 1146 | -6.0 [-6.0, -4.0] | 8.9 [8.9, 11.9] | 15.9 [14.6, 17.1] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | Bayesian fusion, 12SL-trained (OSET) | 1146 | -4.0 [-4.0, -2.0] | 8.9 [8.9, 8.9] | 15.3 [14.0, 16.6] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | wavedet reimplementation (OSET) | 1151 | +4.0 [+4.0, +6.0] | 11.9 [8.9, 11.9] | 17.6 [16.3, 19.0] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | wavedet, ecg-kit 1.0 (original MATLAB code) | 949 | +6.0 [+6.0, +6.0] | 8.9 [8.9, 11.9] | 16.4 [15.2, 17.6] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1164 | -8.0 [-8.0, -6.0] | 14.8 [11.9, 14.8] | 21.0 [19.8, 22.1] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1184 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1151 | +27.0 [+26.0, +28.0] | 10.4 [8.9, 11.9] | 33.4 [32.3, 34.5] |
| Rhythm and pacing | SCP PACE (paced) | 21 | Per-beat median (OSET) | 3 | -48.0 [-86.0, -6.0] | 56.3 [0.0, 56.3] | 57.0 [6.0, 86.0] |
| Rhythm and pacing | SCP PACE (paced) | 21 | Bayesian fusion, 12SL-trained (OSET) | 3 | -42.0 [-72.0, -6.0] | 44.5 [0.0, 44.5] | 48.2 [6.0, 72.0] |
| Rhythm and pacing | SCP PACE (paced) | 21 | wavedet reimplementation (OSET) | 3 | -20.0 [-36.0, -16.0] | 5.9 [0.0, 5.9] | 25.5 [16.0, 36.0] |
| Rhythm and pacing | SCP PACE (paced) | 21 | wavedet, ecg-kit 1.0 (original MATLAB code) | 4 | -17.0 [-40.0, +32.0] | 19.3 [0.0, 38.5] | 28.4 [17.3, 36.2] |
| Rhythm and pacing | SCP PACE (paced) | 21 | NeuroKit2 0.3.0 ecg_delineate, dwt | 4 | -27.0 [-40.0, -4.0] | 14.8 [0.0, 22.2] | 28.2 [14.4, 37.1] |
| Rhythm and pacing | SCP PACE (paced) | 21 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 4 | +11.0 [-6.0, +100.0] | 13.3 [0.0, 66.7] | 50.7 [7.9, 86.7] |
| Rhythm and pacing | all scored records | 1336 | Per-beat median (OSET) | 1266 | -6.0 [-6.0, -4.0] | 8.9 [8.9, 11.9] | 17.8 [16.3, 19.5] |
| Rhythm and pacing | all scored records | 1336 | Bayesian fusion, 12SL-trained (OSET) | 1266 | -4.0 [-4.0, -2.0] | 8.9 [8.9, 10.4] | 17.3 [15.7, 18.9] |
| Rhythm and pacing | all scored records | 1336 | wavedet reimplementation (OSET) | 1271 | +4.0 [+4.0, +6.0] | 11.9 [8.9, 11.9] | 19.1 [17.5, 20.7] |
| Rhythm and pacing | all scored records | 1336 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1044 | +6.0 [+6.0, +6.0] | 11.9 [8.9, 11.9] | 17.1 [15.9, 18.3] |
| Rhythm and pacing | all scored records | 1336 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1290 | -8.0 [-8.0, -6.0] | 14.8 [11.9, 14.8] | 21.7 [20.5, 22.8] |
| Rhythm and pacing | all scored records | 1336 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1277 | +27.0 [+26.0, +28.0] | 10.4 [10.4, 11.9] | 33.9 [32.7, 35.1] |
| Size of the reference QT | reference QT 250–364 ms | 250 | Per-beat median (OSET) | 234 | -2.0 [-5.0, -2.0] | 11.9 [8.9, 11.9] | 15.9 [13.4, 18.4] |
| Size of the reference QT | reference QT 250–364 ms | 250 | Bayesian fusion, 12SL-trained (OSET) | 234 | -2.0 [-4.0, +0.0] | 11.9 [8.9, 11.9] | 16.3 [13.7, 18.9] |
| Size of the reference QT | reference QT 250–364 ms | 250 | wavedet reimplementation (OSET) | 234 | +4.0 [+4.0, +6.0] | 11.9 [8.9, 13.3] | 18.3 [15.7, 20.9] |
| Size of the reference QT | reference QT 250–364 ms | 250 | wavedet, ecg-kit 1.0 (original MATLAB code) | 198 | +6.0 [+4.0, +6.0] | 11.9 [8.9, 13.3] | 18.1 [15.3, 20.9] |
| Size of the reference QT | reference QT 250–364 ms | 250 | NeuroKit2 0.3.0 ecg_delineate, dwt | 241 | -6.0 [-8.0, -6.0] | 11.9 [8.9, 14.8] | 23.1 [20.0, 26.2] |
| Size of the reference QT | reference QT 250–364 ms | 250 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 238 | +27.5 [+26.0, +29.0] | 11.1 [8.9, 11.9] | 35.2 [32.4, 38.2] |
| Size of the reference QT | reference QT 364–386 ms | 251 | Per-beat median (OSET) | 246 | -6.0 [-6.0, -4.0] | 8.9 [5.9, 8.9] | 15.1 [11.7, 18.9] |
| Size of the reference QT | reference QT 364–386 ms | 251 | Bayesian fusion, 12SL-trained (OSET) | 246 | -4.0 [-4.0, -2.0] | 8.9 [5.9, 8.9] | 14.3 [10.9, 18.3] |
| Size of the reference QT | reference QT 364–386 ms | 251 | wavedet reimplementation (OSET) | 248 | +4.0 [+4.0, +6.0] | 8.9 [8.9, 11.9] | 18.1 [14.1, 22.1] |
| Size of the reference QT | reference QT 364–386 ms | 251 | wavedet, ecg-kit 1.0 (original MATLAB code) | 205 | +6.0 [+4.0, +6.0] | 8.9 [8.9, 11.9] | 15.2 [12.7, 17.8] |
| Size of the reference QT | reference QT 364–386 ms | 251 | NeuroKit2 0.3.0 ecg_delineate, dwt | 250 | -8.0 [-10.0, -6.0] | 11.9 [8.9, 14.8] | 20.7 [18.4, 23.0] |
| Size of the reference QT | reference QT 364–386 ms | 251 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 247 | +27.0 [+25.0, +28.0] | 10.4 [7.4, 11.9] | 31.3 [29.3, 33.6] |
| Size of the reference QT | reference QT 386–404 ms | 285 | Per-beat median (OSET) | 273 | -6.0 [-6.0, -4.0] | 8.9 [8.9, 11.9] | 16.9 [12.9, 21.4] |
| Size of the reference QT | reference QT 386–404 ms | 285 | Bayesian fusion, 12SL-trained (OSET) | 273 | -2.0 [-4.0, -2.0] | 8.9 [5.9, 8.9] | 15.7 [11.9, 20.3] |
| Size of the reference QT | reference QT 386–404 ms | 285 | wavedet reimplementation (OSET) | 278 | +5.0 [+4.0, +6.0] | 10.4 [8.9, 13.3] | 18.4 [14.9, 22.4] |
| Size of the reference QT | reference QT 386–404 ms | 285 | wavedet, ecg-kit 1.0 (original MATLAB code) | 221 | +6.0 [+4.0, +8.0] | 11.9 [8.9, 11.9] | 16.4 [14.2, 18.4] |
| Size of the reference QT | reference QT 386–404 ms | 285 | NeuroKit2 0.3.0 ecg_delineate, dwt | 278 | -8.0 [-10.0, -8.0] | 13.3 [11.9, 16.3] | 19.7 [17.8, 21.6] |
| Size of the reference QT | reference QT 386–404 ms | 285 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 275 | +28.0 [+26.0, +30.0] | 11.9 [8.9, 13.3] | 34.2 [31.9, 36.6] |
| Size of the reference QT | reference QT 404–426 ms | 269 | Per-beat median (OSET) | 260 | -6.0 [-8.0, -6.0] | 8.9 [8.9, 11.9] | 19.9 [16.2, 23.6] |
| Size of the reference QT | reference QT 404–426 ms | 269 | Bayesian fusion, 12SL-trained (OSET) | 260 | -4.0 [-6.0, -2.0] | 8.9 [8.9, 11.9] | 19.1 [15.3, 22.7] |
| Size of the reference QT | reference QT 404–426 ms | 269 | wavedet reimplementation (OSET) | 259 | +4.0 [+2.0, +6.0] | 11.9 [8.9, 11.9] | 21.2 [17.1, 25.6] |
| Size of the reference QT | reference QT 404–426 ms | 269 | wavedet, ecg-kit 1.0 (original MATLAB code) | 209 | +6.0 [+4.0, +6.0] | 8.9 [8.9, 11.9] | 17.3 [14.1, 20.6] |
| Size of the reference QT | reference QT 404–426 ms | 269 | NeuroKit2 0.3.0 ecg_delineate, dwt | 263 | -8.0 [-10.0, -4.0] | 17.8 [14.8, 17.8] | 23.7 [20.7, 26.8] |
| Size of the reference QT | reference QT 404–426 ms | 269 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 260 | +26.5 [+26.0, +28.5] | 11.1 [8.9, 12.6] | 33.4 [30.9, 35.9] |
| Size of the reference QT | reference QT 426–598 ms | 281 | Per-beat median (OSET) | 253 | -6.0 [-8.0, -6.0] | 11.9 [8.9, 14.8] | 20.5 [17.2, 23.9] |
| Size of the reference QT | reference QT 426–598 ms | 281 | Bayesian fusion, 12SL-trained (OSET) | 253 | -4.0 [-6.0, -2.0] | 11.9 [8.9, 14.8] | 20.1 [16.6, 23.6] |
| Size of the reference QT | reference QT 426–598 ms | 281 | wavedet reimplementation (OSET) | 252 | +8.0 [+6.0, +8.0] | 11.9 [10.4, 14.8] | 19.3 [16.9, 21.7] |
| Size of the reference QT | reference QT 426–598 ms | 281 | wavedet, ecg-kit 1.0 (original MATLAB code) | 211 | +8.0 [+6.0, +10.0] | 11.9 [8.9, 11.9] | 18.3 [15.4, 21.3] |
| Size of the reference QT | reference QT 426–598 ms | 281 | NeuroKit2 0.3.0 ecg_delineate, dwt | 258 | -4.0 [-6.0, -2.0] | 14.8 [14.8, 19.3] | 21.1 [18.8, 23.1] |
| Size of the reference QT | reference QT 426–598 ms | 281 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 257 | +26.0 [+25.0, +29.0] | 11.9 [10.4, 14.8] | 35.1 [32.3, 38.0] |

## QRS duration

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 251 | Per-beat median (OSET) | 251 | -2.0 [-2.0, +0.0] | 5.9 [5.9, 5.9] | 7.5 [6.6, 8.4] |
| Heart rate | heart rate < 60 bpm | 251 | Bayesian fusion, 12SL-trained (OSET) | 251 | -2.0 [-4.0, -2.0] | 5.9 [5.9, 5.9] | 7.4 [6.5, 8.3] |
| Heart rate | heart rate < 60 bpm | 251 | wavedet reimplementation (OSET) | 251 | +14.0 [+14.0, +16.0] | 5.9 [5.9, 8.9] | 16.2 [15.3, 17.1] |
| Heart rate | heart rate < 60 bpm | 251 | wavedet, ecg-kit 1.0 (original MATLAB code) | 251 | +14.0 [+14.0, +16.0] | 5.9 [5.9, 8.9] | 16.7 [15.5, 18.3] |
| Heart rate | heart rate < 60 bpm | 251 | NeuroKit2 0.3.0 ecg_delineate, dwt | 239 | +92.0 [+88.0, +96.0] | 32.6 [26.7, 35.6] | 92.2 [88.7, 95.7] |
| Heart rate | heart rate < 60 bpm | 251 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 251 | +26.0 [+24.0, +28.0] | 11.9 [8.9, 13.3] | 28.6 [27.0, 30.1] |
| Heart rate | heart rate 60–100 bpm | 1061 | Per-beat median (OSET) | 1059 | -2.0 [-2.0, +0.0] | 5.9 [5.9, 5.9] | 9.0 [7.7, 10.3] |
| Heart rate | heart rate 60–100 bpm | 1061 | Bayesian fusion, 12SL-trained (OSET) | 1060 | -2.0 [-2.0, -2.0] | 5.9 [5.9, 5.9] | 8.9 [7.5, 10.3] |
| Heart rate | heart rate 60–100 bpm | 1061 | wavedet reimplementation (OSET) | 1060 | +14.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 16.8 [16.3, 17.3] |
| Heart rate | heart rate 60–100 bpm | 1061 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1060 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 17.4 [16.9, 18.0] |
| Heart rate | heart rate 60–100 bpm | 1061 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1053 | +66.0 [+64.0, +68.0] | 32.6 [29.7, 32.6] | 69.7 [68.0, 71.3] |
| Heart rate | heart rate 60–100 bpm | 1061 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1060 | +26.0 [+26.0, +28.0] | 11.9 [11.9, 14.8] | 30.1 [29.3, 30.8] |
| Heart rate | heart rate > 100 bpm | 108 | Per-beat median (OSET) | 108 | -2.0 [-2.0, +0.0] | 5.9 [3.0, 7.4] | 9.4 [6.8, 12.5] |
| Heart rate | heart rate > 100 bpm | 108 | Bayesian fusion, 12SL-trained (OSET) | 108 | -2.0 [-2.0, +0.0] | 5.9 [3.0, 7.4] | 9.5 [6.8, 12.6] |
| Heart rate | heart rate > 100 bpm | 108 | wavedet reimplementation (OSET) | 108 | +14.0 [+14.0, +16.0] | 5.9 [4.4, 8.9] | 18.1 [16.4, 19.7] |
| Heart rate | heart rate > 100 bpm | 108 | wavedet, ecg-kit 1.0 (original MATLAB code) | 107 | +18.0 [+14.0, +18.0] | 5.9 [5.9, 8.9] | 21.2 [17.3, 26.6] |
| Heart rate | heart rate > 100 bpm | 108 | NeuroKit2 0.3.0 ecg_delineate, dwt | 107 | +60.0 [+52.0, +68.0] | 32.6 [26.7, 41.5] | 65.5 [60.0, 70.9] |
| Heart rate | heart rate > 100 bpm | 108 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 108 | +31.0 [+28.0, +34.0] | 13.3 [10.4, 17.8] | 33.8 [31.5, 36.1] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | Per-beat median (OSET) | 1132 | -2.0 [-2.0, -2.0] | 5.9 [5.9, 5.9] | 8.9 [7.7, 10.2] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | Bayesian fusion, 12SL-trained (OSET) | 1133 | -2.0 [-2.0, -2.0] | 5.9 [5.9, 5.9] | 8.8 [7.6, 10.2] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | wavedet reimplementation (OSET) | 1133 | +14.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 16.6 [16.1, 17.0] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1133 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 17.1 [16.6, 17.8] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1114 | +72.0 [+70.0, +74.0] | 32.6 [29.7, 35.6] | 75.9 [74.2, 77.5] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1133 | +26.0 [+26.0, +27.0] | 11.9 [11.9, 13.3] | 29.4 [28.7, 30.1] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | Per-beat median (OSET) | 286 | -2.0 [-2.0, +0.0] | 5.9 [4.4, 5.9] | 8.3 [6.8, 10.0] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | Bayesian fusion, 12SL-trained (OSET) | 286 | -2.0 [-2.0, +0.0] | 5.9 [5.9, 5.9] | 8.1 [6.5, 9.8] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | wavedet reimplementation (OSET) | 286 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 7.4] | 17.7 [16.7, 18.7] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | wavedet, ecg-kit 1.0 (original MATLAB code) | 285 | +16.0 [+16.0, +18.0] | 5.9 [5.9, 5.9] | 19.4 [17.6, 21.9] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | NeuroKit2 0.3.0 ecg_delineate, dwt | 285 | +60.0 [+56.0, +64.0] | 29.7 [26.7, 35.6] | 64.7 [61.5, 67.8] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 286 | +30.0 [+28.0, +32.0] | 14.8 [11.9, 17.8] | 32.9 [31.4, 34.3] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | Per-beat median (OSET) | 127 | +2.0 [+0.0, +4.0] | 8.9 [5.9, 8.9] | 12.9 [8.8, 17.0] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | Bayesian fusion, 12SL-trained (OSET) | 127 | +2.0 [+0.0, +4.0] | 8.9 [5.9, 8.9] | 11.6 [8.5, 15.0] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | wavedet reimplementation (OSET) | 127 | +18.0 [+16.0, +20.0] | 8.9 [8.9, 11.9] | 21.5 [20.0, 23.0] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | wavedet, ecg-kit 1.0 (original MATLAB code) | 126 | +20.0 [+18.0, +22.0] | 8.9 [5.9, 8.9] | 24.2 [21.1, 28.4] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | NeuroKit2 0.3.0 ecg_delineate, dwt | 123 | +58.0 [+52.0, +64.0] | 29.7 [20.8, 41.5] | 64.8 [59.4, 70.2] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 127 | +14.0 [+10.0, +20.0] | 20.8 [16.3, 26.7] | 25.8 [23.1, 28.4] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | Per-beat median (OSET) | 132 | +4.0 [+2.0, +6.0] | 8.9 [8.9, 11.9] | 18.7 [13.8, 23.3] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | Bayesian fusion, 12SL-trained (OSET) | 133 | +2.0 [+0.0, +4.0] | 8.9 [8.9, 11.9] | 18.4 [13.3, 23.2] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | wavedet reimplementation (OSET) | 133 | +18.0 [+16.0, +20.0] | 11.9 [8.9, 14.8] | 22.2 [20.4, 24.1] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | wavedet, ecg-kit 1.0 (original MATLAB code) | 133 | +20.0 [+18.0, +22.0] | 8.9 [5.9, 11.9] | 26.4 [22.9, 30.5] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | NeuroKit2 0.3.0 ecg_delineate, dwt | 129 | +48.0 [+40.0, +54.0] | 35.6 [26.7, 50.4] | 58.5 [53.0, 63.8] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 133 | +6.0 [+3.0, +11.0] | 20.8 [17.8, 23.7] | 21.7 [19.0, 24.4] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | Per-beat median (OSET) | 1243 | -2.0 [-2.0, -2.0] | 5.9 [5.9, 5.9] | 7.0 [6.5, 7.5] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | Bayesian fusion, 12SL-trained (OSET) | 1243 | -2.0 [-2.0, -2.0] | 5.9 [5.9, 5.9] | 6.9 [6.4, 7.4] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | wavedet reimplementation (OSET) | 1243 | +14.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 16.0 [15.7, 16.4] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1243 | +14.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 16.4 [16.0, 16.9] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1227 | +72.0 [+70.0, +74.0] | 32.6 [29.7, 35.6] | 75.3 [73.7, 76.9] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1243 | +28.0 [+27.0, +28.0] | 11.9 [11.9, 11.9] | 30.8 [30.1, 31.4] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | Per-beat median (OSET) | 84 | +0.0 [-2.0, +2.0] | 5.9 [5.9, 8.9] | 8.3 [6.8, 9.8] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | Bayesian fusion, 12SL-trained (OSET) | 84 | -2.0 [-4.0, +0.0] | 5.9 [4.4, 8.9] | 7.7 [6.4, 9.0] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | wavedet reimplementation (OSET) | 84 | +14.0 [+12.0, +16.0] | 8.9 [5.9, 10.4] | 16.6 [14.7, 18.6] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | wavedet, ecg-kit 1.0 (original MATLAB code) | 83 | +16.0 [+14.0, +18.0] | 5.9 [3.0, 8.9] | 21.2 [16.4, 27.6] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | NeuroKit2 0.3.0 ecg_delineate, dwt | 84 | +45.0 [+39.0, +56.0] | 34.1 [23.7, 40.0] | 55.2 [49.4, 61.1] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 84 | +28.0 [+23.5, +32.5] | 14.8 [11.1, 19.3] | 32.6 [29.8, 35.4] |
| Rhythm and pacing | SCP PACE (paced) | 22 | Per-beat median (OSET) | 20 | +2.0 [-5.0, +18.0] | 16.3 [7.4, 35.6] | 30.4 [15.0, 44.2] |
| Rhythm and pacing | SCP PACE (paced) | 22 | Bayesian fusion, 12SL-trained (OSET) | 21 | -2.0 [-8.0, +14.0] | 14.8 [5.9, 32.6] | 32.2 [14.4, 45.6] |
| Rhythm and pacing | SCP PACE (paced) | 22 | wavedet reimplementation (OSET) | 21 | +8.0 [-2.0, +10.0] | 14.8 [5.9, 20.8] | 18.9 [10.1, 27.0] |
| Rhythm and pacing | SCP PACE (paced) | 22 | wavedet, ecg-kit 1.0 (original MATLAB code) | 21 | +18.0 [+10.0, +24.0] | 14.8 [5.9, 26.7] | 30.7 [20.4, 39.7] |
| Rhythm and pacing | SCP PACE (paced) | 22 | NeuroKit2 0.3.0 ecg_delineate, dwt | 21 | +2.0 [-6.0, +40.0] | 32.6 [11.8, 62.3] | 47.6 [27.9, 66.3] |
| Rhythm and pacing | SCP PACE (paced) | 22 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 21 | +16.0 [+3.0, +18.0] | 17.8 [4.4, 35.6] | 26.9 [17.9, 36.0] |
| Rhythm and pacing | all scored records | 1420 | Per-beat median (OSET) | 1418 | -2.0 [-2.0, -1.0] | 5.9 [5.9, 5.9] | 8.8 [7.7, 9.9] |
| Rhythm and pacing | all scored records | 1420 | Bayesian fusion, 12SL-trained (OSET) | 1419 | -2.0 [-2.0, -2.0] | 5.9 [5.9, 5.9] | 8.7 [7.6, 9.8] |
| Rhythm and pacing | all scored records | 1420 | wavedet reimplementation (OSET) | 1419 | +14.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 16.8 [16.4, 17.2] |
| Rhythm and pacing | all scored records | 1420 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1418 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 17.6 [17.0, 18.4] |
| Rhythm and pacing | all scored records | 1420 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1399 | +70.0 [+68.0, +72.0] | 32.6 [29.7, 35.6] | 73.7 [72.2, 75.3] |
| Rhythm and pacing | all scored records | 1420 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1419 | +26.0 [+26.0, +28.0] | 11.9 [11.9, 14.8] | 30.1 [29.5, 30.8] |
| Size of the reference QT | reference QT 250–364 ms | 281 | Per-beat median (OSET) | 281 | -2.0 [-2.0, +0.0] | 5.9 [5.9, 5.9] | 7.6 [6.3, 9.2] |
| Size of the reference QT | reference QT 250–364 ms | 281 | Bayesian fusion, 12SL-trained (OSET) | 281 | -2.0 [-2.0, -2.0] | 5.9 [3.0, 5.9] | 7.5 [6.1, 9.1] |
| Size of the reference QT | reference QT 250–364 ms | 281 | wavedet reimplementation (OSET) | 281 | +14.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 16.5 [15.7, 17.4] |
| Size of the reference QT | reference QT 250–364 ms | 281 | wavedet, ecg-kit 1.0 (original MATLAB code) | 280 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 18.3 [16.4, 20.8] |
| Size of the reference QT | reference QT 250–364 ms | 281 | NeuroKit2 0.3.0 ecg_delineate, dwt | 278 | +60.0 [+56.0, +65.0] | 32.6 [26.7, 35.6] | 65.7 [62.5, 68.8] |
| Size of the reference QT | reference QT 250–364 ms | 281 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 281 | +30.0 [+28.0, +32.0] | 11.9 [10.4, 14.8] | 32.5 [31.1, 33.9] |
| Size of the reference QT | reference QT 364–386 ms | 269 | Per-beat median (OSET) | 269 | -2.0 [-2.0, +0.0] | 5.9 [5.9, 5.9] | 7.3 [5.9, 8.8] |
| Size of the reference QT | reference QT 364–386 ms | 269 | Bayesian fusion, 12SL-trained (OSET) | 269 | -2.0 [-2.0, -2.0] | 5.9 [5.9, 5.9] | 7.2 [5.9, 8.6] |
| Size of the reference QT | reference QT 364–386 ms | 269 | wavedet reimplementation (OSET) | 269 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 17.5 [16.5, 18.4] |
| Size of the reference QT | reference QT 364–386 ms | 269 | wavedet, ecg-kit 1.0 (original MATLAB code) | 269 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 17.8 [16.8, 19.0] |
| Size of the reference QT | reference QT 364–386 ms | 269 | NeuroKit2 0.3.0 ecg_delineate, dwt | 267 | +68.0 [+62.0, +72.0] | 29.7 [26.7, 35.6] | 71.0 [68.0, 74.0] |
| Size of the reference QT | reference QT 364–386 ms | 269 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 269 | +28.0 [+26.0, +30.0] | 13.3 [11.9, 14.8] | 31.1 [29.7, 32.6] |
| Size of the reference QT | reference QT 386–404 ms | 295 | Per-beat median (OSET) | 295 | -2.0 [-2.0, +0.0] | 5.9 [5.9, 5.9] | 6.4 [5.6, 7.2] |
| Size of the reference QT | reference QT 386–404 ms | 295 | Bayesian fusion, 12SL-trained (OSET) | 295 | -2.0 [-2.0, +0.0] | 5.9 [5.9, 5.9] | 6.4 [5.6, 7.3] |
| Size of the reference QT | reference QT 386–404 ms | 295 | wavedet reimplementation (OSET) | 295 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 16.5 [15.9, 17.2] |
| Size of the reference QT | reference QT 386–404 ms | 295 | wavedet, ecg-kit 1.0 (original MATLAB code) | 295 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 17.0 [16.3, 17.7] |
| Size of the reference QT | reference QT 386–404 ms | 295 | NeuroKit2 0.3.0 ecg_delineate, dwt | 294 | +72.0 [+68.0, +76.0] | 32.6 [26.7, 35.6] | 75.2 [72.0, 78.4] |
| Size of the reference QT | reference QT 386–404 ms | 295 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 295 | +26.0 [+26.0, +28.0] | 8.9 [8.9, 11.9] | 29.6 [28.3, 30.9] |
| Size of the reference QT | reference QT 404–426 ms | 282 | Per-beat median (OSET) | 281 | -2.0 [-2.0, +0.0] | 5.9 [5.9, 5.9] | 9.6 [6.9, 12.9] |
| Size of the reference QT | reference QT 404–426 ms | 282 | Bayesian fusion, 12SL-trained (OSET) | 282 | -2.0 [-2.0, -2.0] | 5.9 [5.9, 5.9] | 10.8 [7.3, 14.4] |
| Size of the reference QT | reference QT 404–426 ms | 282 | wavedet reimplementation (OSET) | 282 | +14.0 [+14.0, +16.0] | 5.9 [5.9, 7.4] | 17.4 [16.3, 18.5] |
| Size of the reference QT | reference QT 404–426 ms | 282 | wavedet, ecg-kit 1.0 (original MATLAB code) | 282 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 7.4] | 17.8 [16.6, 19.2] |
| Size of the reference QT | reference QT 404–426 ms | 282 | NeuroKit2 0.3.0 ecg_delineate, dwt | 276 | +70.0 [+66.0, +76.0] | 29.7 [25.2, 35.6] | 75.1 [71.6, 78.4] |
| Size of the reference QT | reference QT 404–426 ms | 282 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 282 | +24.5 [+23.0, +27.0] | 14.1 [11.9, 15.6] | 29.0 [27.5, 30.5] |
| Size of the reference QT | reference QT 426–598 ms | 293 | Per-beat median (OSET) | 292 | -2.0 [-2.0, +0.0] | 5.9 [5.9, 8.9] | 11.7 [9.2, 14.3] |
| Size of the reference QT | reference QT 426–598 ms | 293 | Bayesian fusion, 12SL-trained (OSET) | 292 | -2.0 [-4.0, -2.0] | 5.9 [5.9, 7.4] | 10.5 [8.4, 12.6] |
| Size of the reference QT | reference QT 426–598 ms | 293 | wavedet reimplementation (OSET) | 292 | +14.0 [+12.0, +15.0] | 5.9 [5.9, 8.9] | 16.1 [15.2, 17.0] |
| Size of the reference QT | reference QT 426–598 ms | 293 | wavedet, ecg-kit 1.0 (original MATLAB code) | 292 | +14.0 [+14.0, +16.0] | 5.9 [5.9, 8.9] | 17.3 [15.9, 18.9] |
| Size of the reference QT | reference QT 426–598 ms | 293 | NeuroKit2 0.3.0 ecg_delineate, dwt | 284 | +76.0 [+70.0, +82.0] | 38.5 [34.1, 46.0] | 80.5 [77.0, 84.1] |
| Size of the reference QT | reference QT 426–598 ms | 293 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 292 | +24.0 [+22.0, +26.0] | 14.8 [11.9, 16.3] | 28.3 [26.8, 29.8] |

## QT interval

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 251 | Per-beat median (OSET) | 250 | -6.0 [-8.0, -6.0] | 8.9 [5.9, 8.9] | 15.6 [11.8, 19.6] |
| Heart rate | heart rate < 60 bpm | 251 | Bayesian fusion, 12SL-trained (OSET) | 250 | -6.0 [-8.0, -6.0] | 5.9 [5.9, 8.9] | 14.2 [10.7, 18.0] |
| Heart rate | heart rate < 60 bpm | 251 | wavedet reimplementation (OSET) | 250 | +2.0 [+2.0, +4.0] | 8.9 [5.9, 8.9] | 20.3 [14.8, 25.1] |
| Heart rate | heart rate < 60 bpm | 251 | wavedet, ecg-kit 1.0 (original MATLAB code) | 249 | +2.0 [+2.0, +4.0] | 8.9 [5.9, 8.9] | 21.8 [15.8, 27.7] |
| Heart rate | heart rate < 60 bpm | 251 | NeuroKit2 0.3.0 ecg_delineate, dwt | 246 | +59.0 [+54.0, +63.0] | 28.2 [25.2, 35.6] | 66.7 [63.3, 70.0] |
| Heart rate | heart rate < 60 bpm | 251 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 233 | +62.0 [+44.0, +66.0] | 74.1 [60.8, 86.0] | 72.8 [67.4, 77.9] |
| Heart rate | heart rate 60–100 bpm | 1061 | Per-beat median (OSET) | 1057 | +0.0 [-2.0, +0.0] | 11.9 [8.9, 11.9] | 16.2 [14.0, 18.4] |
| Heart rate | heart rate 60–100 bpm | 1061 | Bayesian fusion, 12SL-trained (OSET) | 1058 | +0.0 [-2.0, +0.0] | 8.9 [8.9, 8.9] | 14.4 [12.1, 16.7] |
| Heart rate | heart rate 60–100 bpm | 1061 | wavedet reimplementation (OSET) | 1054 | +8.0 [+8.0, +8.0] | 11.9 [8.9, 11.9] | 23.0 [20.7, 25.1] |
| Heart rate | heart rate 60–100 bpm | 1061 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1054 | +8.0 [+8.0, +10.0] | 8.9 [8.9, 11.9] | 22.6 [20.4, 24.7] |
| Heart rate | heart rate 60–100 bpm | 1061 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1053 | +42.0 [+38.0, +44.0] | 38.5 [35.6, 41.5] | 54.9 [53.1, 56.7] |
| Heart rate | heart rate 60–100 bpm | 1061 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1057 | +5.0 [+4.0, +6.0] | 19.3 [17.8, 22.2] | 42.8 [40.3, 45.2] |
| Heart rate | heart rate > 100 bpm | 108 | Per-beat median (OSET) | 107 | +10.0 [+8.0, +12.0] | 8.9 [5.9, 11.9] | 21.8 [15.4, 28.2] |
| Heart rate | heart rate > 100 bpm | 108 | Bayesian fusion, 12SL-trained (OSET) | 107 | +8.0 [+6.0, +10.0] | 11.9 [8.9, 14.8] | 17.2 [13.3, 21.7] |
| Heart rate | heart rate > 100 bpm | 108 | wavedet reimplementation (OSET) | 107 | +16.0 [+12.0, +18.0] | 14.8 [11.9, 17.8] | 28.6 [24.2, 33.2] |
| Heart rate | heart rate > 100 bpm | 108 | wavedet, ecg-kit 1.0 (original MATLAB code) | 106 | +16.0 [+12.0, +19.0] | 17.8 [13.3, 22.2] | 29.4 [24.7, 33.9] |
| Heart rate | heart rate > 100 bpm | 108 | NeuroKit2 0.3.0 ecg_delineate, dwt | 107 | +26.0 [+6.0, +42.0] | 68.2 [50.4, 80.1] | 58.2 [53.3, 63.0] |
| Heart rate | heart rate > 100 bpm | 108 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 108 | +14.0 [+11.0, +16.5] | 14.8 [11.1, 18.5] | 29.2 [24.0, 34.0] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | Per-beat median (OSET) | 1130 | -3.0 [-4.0, -2.0] | 10.4 [8.9, 11.9] | 15.6 [13.5, 17.8] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | Bayesian fusion, 12SL-trained (OSET) | 1130 | -2.0 [-4.0, -2.0] | 8.9 [5.9, 8.9] | 13.3 [11.3, 15.5] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | wavedet reimplementation (OSET) | 1126 | +6.0 [+6.0, +6.0] | 8.9 [8.9, 8.9] | 20.9 [18.7, 23.1] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1125 | +6.0 [+6.0, +6.0] | 8.9 [8.9, 8.9] | 20.7 [18.4, 23.0] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1121 | +46.0 [+44.0, +48.0] | 35.6 [32.6, 41.5] | 57.3 [55.5, 58.9] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1134 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1112 | +6.0 [+4.0, +8.0] | 26.7 [22.2, 29.7] | 52.0 [49.4, 54.4] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | Per-beat median (OSET) | 284 | +10.0 [+8.0, +10.0] | 11.9 [8.9, 13.3] | 19.9 [16.7, 23.4] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | Bayesian fusion, 12SL-trained (OSET) | 285 | +8.0 [+6.0, +10.0] | 11.9 [8.9, 11.9] | 18.9 [15.0, 23.2] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | wavedet reimplementation (OSET) | 285 | +16.0 [+14.0, +18.0] | 11.9 [8.9, 14.8] | 29.8 [26.4, 33.4] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | wavedet, ecg-kit 1.0 (original MATLAB code) | 284 | +16.0 [+15.0, +18.0] | 11.9 [11.9, 14.8] | 30.7 [27.2, 34.2] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | NeuroKit2 0.3.0 ecg_delineate, dwt | 285 | +34.0 [+26.0, +42.0] | 47.4 [41.5, 53.4] | 57.8 [54.2, 61.2] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 286 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 286 | +12.0 [+9.0, +14.0] | 14.8 [11.9, 17.8] | 30.2 [26.4, 34.1] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | Per-beat median (OSET) | 126 | +4.0 [+2.0, +7.0] | 11.9 [8.9, 14.8] | 23.9 [15.6, 32.0] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | Bayesian fusion, 12SL-trained (OSET) | 126 | +4.0 [+1.0, +6.0] | 11.9 [8.9, 13.3] | 20.3 [13.1, 28.6] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | wavedet reimplementation (OSET) | 126 | +13.0 [+10.0, +16.0] | 13.3 [8.9, 14.8] | 25.6 [19.7, 31.8] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | wavedet, ecg-kit 1.0 (original MATLAB code) | 124 | +12.0 [+10.0, +16.0] | 11.9 [8.9, 16.3] | 25.1 [20.8, 29.5] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | NeuroKit2 0.3.0 ecg_delineate, dwt | 123 | +42.0 [+32.0, +50.0] | 47.4 [35.6, 62.3] | 65.4 [59.5, 71.2] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 127 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 124 | +10.0 [+4.0, +17.0] | 26.7 [20.8, 37.8] | 44.5 [37.3, 51.5] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | Per-beat median (OSET) | 134 | +4.0 [+2.0, +8.0] | 14.8 [11.9, 19.3] | 26.6 [18.8, 34.3] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | Bayesian fusion, 12SL-trained (OSET) | 134 | +3.0 [-2.0, +8.0] | 13.3 [11.9, 16.3] | 20.8 [14.4, 28.2] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | wavedet reimplementation (OSET) | 133 | +12.0 [+6.0, +14.0] | 14.8 [11.9, 17.8] | 25.5 [20.2, 31.1] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | wavedet, ecg-kit 1.0 (original MATLAB code) | 131 | +10.0 [+10.0, +16.0] | 14.8 [11.9, 17.8] | 24.7 [21.2, 28.2] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | NeuroKit2 0.3.0 ecg_delineate, dwt | 131 | +38.0 [+20.0, +44.0] | 50.4 [41.5, 65.2] | 64.2 [58.1, 70.0] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 134 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 131 | +9.0 [+2.0, +18.0] | 37.1 [26.7, 46.0] | 48.2 [40.6, 55.5] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | Per-beat median (OSET) | 1238 | -2.0 [-2.0, +0.0] | 11.9 [8.9, 11.9] | 15.2 [13.5, 16.8] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | Bayesian fusion, 12SL-trained (OSET) | 1239 | -2.0 [-2.0, -2.0] | 8.9 [8.9, 8.9] | 13.8 [12.0, 15.6] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | wavedet reimplementation (OSET) | 1236 | +6.0 [+6.0, +8.0] | 8.9 [8.9, 11.9] | 22.6 [20.6, 24.6] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1236 | +8.0 [+6.0, +8.0] | 11.9 [8.9, 11.9] | 22.7 [20.6, 24.8] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1233 | +46.0 [+42.0, +48.0] | 38.5 [32.6, 41.5] | 56.7 [55.0, 58.3] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1243 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1225 | +8.0 [+6.0, +10.0] | 23.7 [20.8, 26.7] | 48.6 [46.2, 51.0] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | Per-beat median (OSET) | 83 | +4.0 [+0.0, +6.0] | 11.9 [8.9, 14.8] | 23.3 [13.1, 32.8] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | Bayesian fusion, 12SL-trained (OSET) | 83 | +0.0 [-2.0, +2.0] | 8.9 [5.9, 14.8] | 21.1 [11.1, 29.9] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | wavedet reimplementation (OSET) | 83 | +10.0 [+4.0, +12.0] | 14.8 [11.9, 20.8] | 28.3 [19.1, 36.9] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | wavedet, ecg-kit 1.0 (original MATLAB code) | 82 | +10.0 [+4.0, +14.0] | 17.8 [13.3, 20.8] | 23.3 [18.9, 28.1] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | NeuroKit2 0.3.0 ecg_delineate, dwt | 80 | +3.0 [-18.0, +22.0] | 57.8 [41.5, 74.1] | 54.2 [46.7, 61.4] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 84 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 82 | +16.0 [+10.0, +37.0] | 31.1 [19.3, 52.6] | 55.9 [46.4, 65.1] |
| Rhythm and pacing | SCP PACE (paced) | 22 | Per-beat median (OSET) | 22 | +10.0 [-9.0, +24.0] | 26.7 [13.3, 41.5] | 34.2 [18.9, 49.5] |
| Rhythm and pacing | SCP PACE (paced) | 22 | Bayesian fusion, 12SL-trained (OSET) | 22 | +5.0 [-12.0, +16.0] | 20.8 [8.9, 35.6] | 24.1 [16.3, 32.1] |
| Rhythm and pacing | SCP PACE (paced) | 22 | wavedet reimplementation (OSET) | 22 | +1.0 [-14.0, +12.0] | 25.2 [11.9, 35.6] | 27.8 [16.7, 39.2] |
| Rhythm and pacing | SCP PACE (paced) | 22 | wavedet, ecg-kit 1.0 (original MATLAB code) | 22 | +11.0 [+0.0, +26.0] | 22.2 [8.9, 34.1] | 29.6 [19.9, 38.2] |
| Rhythm and pacing | SCP PACE (paced) | 22 | NeuroKit2 0.3.0 ecg_delineate, dwt | 22 | -12.0 [-30.0, +4.0] | 34.1 [17.8, 65.3] | 50.6 [33.0, 65.8] |
| Rhythm and pacing | SCP PACE (paced) | 22 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 22 | -4.0 [-9.5, +28.0] | 31.9 [5.9, 54.9] | 36.3 [25.0, 45.9] |
| Rhythm and pacing | all scored records | 1420 | Per-beat median (OSET) | 1414 | -2.0 [-2.0, +0.0] | 11.9 [8.9, 11.9] | 16.6 [14.8, 18.4] |
| Rhythm and pacing | all scored records | 1420 | Bayesian fusion, 12SL-trained (OSET) | 1415 | -2.0 [-2.0, +0.0] | 8.9 [8.9, 11.9] | 14.6 [12.8, 16.5] |
| Rhythm and pacing | all scored records | 1420 | wavedet reimplementation (OSET) | 1411 | +8.0 [+6.0, +8.0] | 11.9 [8.9, 11.9] | 23.0 [21.1, 24.9] |
| Rhythm and pacing | all scored records | 1420 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1409 | +8.0 [+6.0, +8.0] | 11.9 [8.9, 11.9] | 23.0 [21.2, 25.0] |
| Rhythm and pacing | all scored records | 1420 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1406 | +44.0 [+42.0, +46.0] | 38.5 [35.6, 41.5] | 57.4 [55.8, 58.9] |
| Rhythm and pacing | all scored records | 1420 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1398 | +8.0 [+6.0, +10.0] | 23.7 [22.2, 28.2] | 48.3 [46.0, 50.6] |
| Size of the reference QT | reference QT 250–364 ms | 281 | Per-beat median (OSET) | 279 | +8.0 [+6.0, +10.0] | 11.9 [8.9, 14.8] | 21.9 [16.6, 27.0] |
| Size of the reference QT | reference QT 250–364 ms | 281 | Bayesian fusion, 12SL-trained (OSET) | 280 | +6.0 [+6.0, +8.0] | 11.9 [8.9, 11.9] | 20.3 [14.8, 25.8] |
| Size of the reference QT | reference QT 250–364 ms | 281 | wavedet reimplementation (OSET) | 278 | +14.0 [+12.0, +16.0] | 11.9 [10.4, 14.8] | 28.3 [24.3, 32.2] |
| Size of the reference QT | reference QT 250–364 ms | 281 | wavedet, ecg-kit 1.0 (original MATLAB code) | 276 | +14.0 [+14.0, +16.0] | 14.8 [11.9, 14.8] | 28.7 [25.0, 32.4] |
| Size of the reference QT | reference QT 250–364 ms | 281 | NeuroKit2 0.3.0 ecg_delineate, dwt | 280 | +40.0 [+34.0, +48.0] | 43.0 [35.6, 48.9] | 54.8 [51.4, 58.1] |
| Size of the reference QT | reference QT 250–364 ms | 281 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 280 | +11.0 [+8.0, +14.0] | 16.3 [12.6, 19.3] | 36.7 [31.7, 41.8] |
| Size of the reference QT | reference QT 364–386 ms | 269 | Per-beat median (OSET) | 268 | -1.0 [-2.0, +0.0] | 10.4 [8.9, 11.9] | 15.9 [12.2, 19.7] |
| Size of the reference QT | reference QT 364–386 ms | 269 | Bayesian fusion, 12SL-trained (OSET) | 268 | +0.0 [-2.0, +2.0] | 8.9 [8.9, 11.9] | 13.7 [10.3, 17.2] |
| Size of the reference QT | reference QT 364–386 ms | 269 | wavedet reimplementation (OSET) | 268 | +8.0 [+6.0, +10.0] | 8.9 [8.9, 11.9] | 24.1 [19.7, 28.3] |
| Size of the reference QT | reference QT 364–386 ms | 269 | wavedet, ecg-kit 1.0 (original MATLAB code) | 269 | +8.0 [+6.0, +10.0] | 8.9 [5.9, 11.9] | 26.0 [20.9, 30.8] |
| Size of the reference QT | reference QT 364–386 ms | 269 | NeuroKit2 0.3.0 ecg_delineate, dwt | 268 | +44.0 [+38.0, +50.0] | 35.6 [29.7, 44.5] | 53.6 [50.4, 56.7] |
| Size of the reference QT | reference QT 364–386 ms | 269 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 268 | +2.0 [+0.5, +5.0] | 11.9 [10.4, 16.3] | 35.2 [29.9, 40.1] |
| Size of the reference QT | reference QT 386–404 ms | 295 | Per-beat median (OSET) | 294 | -2.0 [-2.0, +0.0] | 8.9 [8.9, 11.9] | 12.8 [10.3, 15.7] |
| Size of the reference QT | reference QT 386–404 ms | 295 | Bayesian fusion, 12SL-trained (OSET) | 294 | -2.0 [-2.0, +0.0] | 8.9 [5.9, 8.9] | 11.1 [8.4, 14.4] |
| Size of the reference QT | reference QT 386–404 ms | 295 | wavedet reimplementation (OSET) | 293 | +6.0 [+6.0, +8.0] | 8.9 [8.9, 8.9] | 19.4 [15.1, 23.8] |
| Size of the reference QT | reference QT 386–404 ms | 295 | wavedet, ecg-kit 1.0 (original MATLAB code) | 293 | +6.0 [+6.0, +8.0] | 8.9 [5.9, 8.9] | 16.9 [13.7, 20.2] |
| Size of the reference QT | reference QT 386–404 ms | 295 | NeuroKit2 0.3.0 ecg_delineate, dwt | 294 | +46.0 [+40.0, +50.0] | 38.5 [32.6, 44.5] | 57.8 [54.6, 61.2] |
| Size of the reference QT | reference QT 386–404 ms | 295 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 294 | +5.0 [+1.5, +9.0] | 20.8 [16.3, 26.7] | 42.9 [38.4, 47.4] |
| Size of the reference QT | reference QT 404–426 ms | 282 | Per-beat median (OSET) | 281 | -4.0 [-4.0, -2.0] | 8.9 [8.9, 11.9] | 13.7 [10.6, 17.5] |
| Size of the reference QT | reference QT 404–426 ms | 282 | Bayesian fusion, 12SL-trained (OSET) | 281 | -2.0 [-4.0, -2.0] | 8.9 [5.9, 8.9] | 11.0 [9.2, 12.9] |
| Size of the reference QT | reference QT 404–426 ms | 282 | wavedet reimplementation (OSET) | 281 | +6.0 [+4.0, +6.0] | 8.9 [8.9, 11.9] | 19.3 [15.3, 23.2] |
| Size of the reference QT | reference QT 404–426 ms | 282 | wavedet, ecg-kit 1.0 (original MATLAB code) | 281 | +6.0 [+4.0, +6.0] | 8.9 [5.9, 8.9] | 18.1 [14.8, 21.4] |
| Size of the reference QT | reference QT 404–426 ms | 282 | NeuroKit2 0.3.0 ecg_delineate, dwt | 277 | +46.0 [+38.0, +50.0] | 35.6 [29.7, 41.5] | 57.3 [53.9, 60.9] |
| Size of the reference QT | reference QT 404–426 ms | 282 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 279 | +3.0 [+0.0, +9.0] | 25.2 [17.8, 35.6] | 49.9 [45.1, 54.5] |
| Size of the reference QT | reference QT 426–598 ms | 293 | Per-beat median (OSET) | 292 | -4.0 [-6.0, -4.0] | 11.9 [8.9, 11.9] | 17.2 [14.1, 20.4] |
| Size of the reference QT | reference QT 426–598 ms | 293 | Bayesian fusion, 12SL-trained (OSET) | 292 | -6.0 [-6.0, -4.0] | 8.9 [5.9, 11.9] | 15.1 [12.2, 18.3] |
| Size of the reference QT | reference QT 426–598 ms | 293 | wavedet reimplementation (OSET) | 291 | +4.0 [+2.0, +6.0] | 11.9 [8.9, 11.9] | 23.1 [18.8, 27.2] |
| Size of the reference QT | reference QT 426–598 ms | 293 | wavedet, ecg-kit 1.0 (original MATLAB code) | 290 | +4.0 [+4.0, +6.0] | 11.9 [8.9, 11.9] | 23.9 [19.1, 28.6] |
| Size of the reference QT | reference QT 426–598 ms | 293 | NeuroKit2 0.3.0 ecg_delineate, dwt | 287 | +46.0 [+42.0, +50.0] | 41.5 [35.6, 50.4] | 62.5 [59.0, 66.1] |
| Size of the reference QT | reference QT 426–598 ms | 293 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 277 | +48.0 [+34.0, +62.0] | 72.6 [59.3, 77.1] | 69.0 [64.1, 73.9] |

**Figure.** The QT error against the size of the reference QT: the records in 5 equal-count bins of their reference QT (x: the bin's median), per main method the robust bias (left) and the pooled RMS (right) of the QT error (ms; method − reference) with their 95 % record-bootstrap intervals (bars). ![QT error against the reference QT](figures/strata_qt.png)

LaTeX: [strata.tex](strata.tex).
