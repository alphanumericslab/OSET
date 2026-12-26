# Delineation: PTB-XL against GE 12SL: strata

Appendix of [the report](report.md).

Per stratum of records and main method: the records of the stratum and those scored, the robust bias and robust SD of the per-record median errors and the pooled RMS, each with its 95 % record-bootstrap interval (B = 4000). The labels (diagnoses, SCP codes) and the reference's own heart rate and QRS duration only group the records; they select or tune nothing. A record can be in several strata. P-wave metrics (P onset, P peak, P end, PR, P duration) leave out the 91 records with atrial fibrillation or flutter (no P wave), and that stratum shows the other points only. Small strata are indicative only. Never bold.

- Heart rate (12SL's ventricular rate, from its mean RR): heart rate < 60 bpm (241 records); heart rate 60–100 bpm (1007 records); heart rate > 100 bpm (93 records); heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) (1110 records); heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) (231 records)
- Wide QRS and bundle branch block: SCP CLBBB, CRBBB or IVCD (102 records); 12SL QRS ≥ 120 ms (114 records); neither (12SL QRS < 120 ms, no such code) (1189 records)
- Rhythm and pacing: SCP AFIB or AFLT (P-wave metrics not reported) (91 records); SCP PACE (paced) (12 records); all scored records (1341 records)
- Size of the reference QT (equal-count bins of the records' reference QT): reference QT 244–366 ms (258 records); reference QT 366–386 ms (258 records); reference QT 386–402 ms (264 records); reference QT 402–424 ms (283 records); reference QT 424–608 ms (278 records)

## PR interval

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 238 | Per-beat median (OSET) | 226 | +2.0 [+1.0, +4.0] | 5.9 [5.9, 8.9] | 13.6 [10.7, 16.4] |
| Heart rate | heart rate < 60 bpm | 238 | wavedet reimplementation (OSET) | 225 | +6.0 [+4.0, +6.0] | 8.9 [5.9, 8.9] | 17.7 [14.3, 20.8] |
| Heart rate | heart rate < 60 bpm | 238 | wavedet, ecg-kit 1.0 (original MATLAB code) | 190 | +6.0 [+4.0, +8.0] | 8.9 [5.9, 8.9] | 16.2 [12.4, 19.7] |
| Heart rate | heart rate < 60 bpm | 238 | NeuroKit2 0.3.0 ecg_delineate, dwt | 223 | -78.0 [-84.0, -72.0] | 26.7 [23.7, 32.6] | 81.0 [77.5, 84.5] |
| Heart rate | heart rate < 60 bpm | 238 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 229 | +6.0 [+4.0, +6.0] | 8.9 [7.4, 10.4] | 15.6 [12.9, 18.3] |
| Heart rate | heart rate 60–100 bpm | 950 | Per-beat median (OSET) | 918 | +2.0 [+2.0, +2.0] | 5.9 [5.9, 5.9] | 14.2 [11.7, 16.7] |
| Heart rate | heart rate 60–100 bpm | 950 | wavedet reimplementation (OSET) | 914 | +4.0 [+4.0, +6.0] | 8.9 [5.9, 8.9] | 15.8 [13.2, 18.4] |
| Heart rate | heart rate 60–100 bpm | 950 | wavedet, ecg-kit 1.0 (original MATLAB code) | 760 | +6.0 [+6.0, +6.0] | 5.9 [5.9, 5.9] | 13.1 [11.7, 14.6] |
| Heart rate | heart rate 60–100 bpm | 950 | NeuroKit2 0.3.0 ecg_delineate, dwt | 915 | -70.0 [-72.0, -68.0] | 29.7 [26.7, 32.6] | 73.7 [71.8, 75.5] |
| Heart rate | heart rate 60–100 bpm | 950 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 922 | +6.0 [+4.5, +6.0] | 8.9 [7.4, 8.9] | 13.7 [12.6, 14.9] |
| Heart rate | heart rate > 100 bpm | 62 | Per-beat median (OSET) | 52 | +2.0 [-1.0, +6.0] | 10.4 [5.9, 14.8] | 19.0 [11.2, 26.7] |
| Heart rate | heart rate > 100 bpm | 62 | wavedet reimplementation (OSET) | 52 | +4.0 [+2.0, +8.0] | 8.9 [4.4, 16.3] | 21.3 [12.7, 29.4] |
| Heart rate | heart rate > 100 bpm | 62 | wavedet, ecg-kit 1.0 (original MATLAB code) | 44 | +4.0 [+4.0, +8.0] | 8.9 [3.0, 11.9] | 13.8 [9.8, 17.4] |
| Heart rate | heart rate > 100 bpm | 62 | NeuroKit2 0.3.0 ecg_delineate, dwt | 56 | -63.0 [-72.0, -57.0] | 40.0 [22.2, 47.4] | 73.3 [64.2, 82.0] |
| Heart rate | heart rate > 100 bpm | 62 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 56 | +3.5 [-0.5, +8.0] | 14.1 [8.9, 16.3] | 19.2 [13.2, 25.4] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | Per-beat median (OSET) | 1027 | +2.0 [+2.0, +2.0] | 5.9 [5.9, 5.9] | 13.2 [11.2, 15.5] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | wavedet reimplementation (OSET) | 1024 | +4.0 [+4.0, +6.0] | 8.9 [5.9, 8.9] | 15.4 [13.4, 17.5] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | wavedet, ecg-kit 1.0 (original MATLAB code) | 853 | +6.0 [+6.0, +6.0] | 5.9 [5.9, 8.9] | 13.5 [12.1, 15.1] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1021 | -72.0 [-74.0, -70.0] | 29.7 [26.7, 32.6] | 75.4 [73.7, 77.2] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1034 | +6.0 [+4.0, +6.0] | 8.9 [7.4, 8.9] | 14.0 [12.9, 15.1] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | Per-beat median (OSET) | 169 | +4.0 [+2.0, +6.0] | 8.9 [5.9, 8.9] | 19.7 [15.1, 24.3] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | wavedet reimplementation (OSET) | 167 | +6.0 [+4.0, +8.0] | 8.9 [5.9, 8.9] | 21.5 [15.6, 27.5] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | wavedet, ecg-kit 1.0 (original MATLAB code) | 141 | +6.0 [+4.0, +8.0] | 5.9 [5.9, 8.9] | 15.1 [12.1, 18.2] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | NeuroKit2 0.3.0 ecg_delineate, dwt | 173 | -68.0 [-72.0, -62.0] | 32.6 [23.7, 41.5] | 73.1 [68.6, 77.5] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 173 | +6.0 [+3.0, +6.0] | 8.9 [7.4, 11.9] | 16.6 [13.7, 19.7] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | Per-beat median (OSET) | 77 | +0.0 [-2.0, +6.0] | 11.9 [8.9, 14.8] | 30.8 [18.4, 42.3] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | wavedet reimplementation (OSET) | 76 | +6.0 [+2.0, +8.0] | 8.9 [5.9, 14.8] | 26.5 [16.5, 36.1] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | wavedet, ecg-kit 1.0 (original MATLAB code) | 56 | +8.0 [+4.0, +12.0] | 8.9 [5.9, 13.3] | 19.4 [14.0, 24.6] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | NeuroKit2 0.3.0 ecg_delineate, dwt | 81 | -68.0 [-76.0, -58.0] | 41.5 [29.7, 56.3] | 76.0 [68.4, 82.9] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 81 | +7.0 [+1.0, +10.0] | 16.3 [8.9, 19.3] | 24.3 [19.4, 28.9] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | Per-beat median (OSET) | 82 | +0.0 [-2.0, +4.0] | 8.9 [7.4, 13.3] | 29.3 [16.4, 40.6] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | wavedet reimplementation (OSET) | 82 | +4.0 [+2.0, +6.0] | 5.9 [5.9, 10.4] | 23.8 [13.5, 33.8] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | wavedet, ecg-kit 1.0 (original MATLAB code) | 64 | +4.0 [+4.0, +8.0] | 7.4 [4.4, 10.4] | 14.0 [10.8, 17.0] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | NeuroKit2 0.3.0 ecg_delineate, dwt | 86 | -70.0 [-77.0, -62.0] | 38.5 [28.2, 46.0] | 76.5 [69.9, 83.1] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 86 | +6.5 [+2.0, +10.0] | 11.9 [8.9, 19.3] | 21.6 [17.0, 26.1] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | Per-beat median (OSET) | 1082 | +2.0 [+2.0, +2.0] | 5.9 [5.9, 5.9] | 12.3 [10.9, 13.6] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | wavedet reimplementation (OSET) | 1078 | +4.0 [+4.0, +6.0] | 8.9 [5.9, 8.9] | 15.5 [13.5, 17.6] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | wavedet, ecg-kit 1.0 (original MATLAB code) | 909 | +6.0 [+6.0, +6.0] | 5.9 [5.9, 5.9] | 13.4 [12.0, 14.9] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1075 | -70.0 [-74.0, -70.0] | 29.7 [26.7, 32.6] | 75.1 [73.3, 76.7] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1088 | +6.0 [+4.0, +6.0] | 8.9 [7.4, 8.9] | 13.2 [12.2, 14.3] |
| Rhythm and pacing | SCP PACE (paced) | 12 | Per-beat median (OSET) | 4 | -2.0 [-18.0, +54.0] | 14.8 [0.0, 44.5] | 28.6 [4.5, 46.9] |
| Rhythm and pacing | SCP PACE (paced) | 12 | wavedet reimplementation (OSET) | 4 | -4.0 [-12.0, +60.0] | 8.9 [0.0, 50.4] | 30.9 [5.7, 52.1] |
| Rhythm and pacing | SCP PACE (paced) | 12 | wavedet, ecg-kit 1.0 (original MATLAB code) | 4 | -3.0 [-8.0, +36.0] | 5.9 [0.0, 31.1] | 18.7 [4.0, 31.3] |
| Rhythm and pacing | SCP PACE (paced) | 12 | NeuroKit2 0.3.0 ecg_delineate, dwt | 4 | -87.0 [-128.0, -70.0] | 25.2 [0.0, 43.0] | 96.2 [70.0, 116.6] |
| Rhythm and pacing | SCP PACE (paced) | 12 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 4 | +7.0 [+0.0, +16.0] | 8.9 [0.0, 10.4] | 10.0 [1.4, 14.1] |
| Rhythm and pacing | all scored records | 1250 | Per-beat median (OSET) | 1196 | +2.0 [+2.0, +2.0] | 5.9 [5.9, 5.9] | 14.3 [12.3, 16.3] |
| Rhythm and pacing | all scored records | 1250 | wavedet reimplementation (OSET) | 1191 | +4.0 [+4.0, +6.0] | 8.9 [5.9, 8.9] | 16.4 [14.3, 18.5] |
| Rhythm and pacing | all scored records | 1250 | wavedet, ecg-kit 1.0 (original MATLAB code) | 994 | +6.0 [+6.0, +6.0] | 5.9 [5.9, 5.9] | 13.8 [12.5, 15.2] |
| Rhythm and pacing | all scored records | 1250 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1194 | -70.0 [-74.0, -68.0] | 29.7 [26.7, 32.6] | 75.1 [73.4, 76.6] |
| Rhythm and pacing | all scored records | 1250 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1207 | +6.0 [+4.0, +6.0] | 8.9 [7.4, 8.9] | 14.4 [13.4, 15.4] |
| Size of the reference QT | reference QT 244–366 ms | 215 | Per-beat median (OSET) | 206 | +4.0 [+2.0, +4.0] | 5.9 [5.9, 8.9] | 14.5 [10.9, 18.1] |
| Size of the reference QT | reference QT 244–366 ms | 215 | wavedet reimplementation (OSET) | 205 | +6.0 [+4.0, +6.0] | 8.9 [5.9, 8.9] | 18.5 [13.6, 24.1] |
| Size of the reference QT | reference QT 244–366 ms | 215 | wavedet, ecg-kit 1.0 (original MATLAB code) | 173 | +6.0 [+6.0, +8.0] | 5.9 [5.9, 5.9] | 13.8 [11.3, 16.1] |
| Size of the reference QT | reference QT 244–366 ms | 215 | NeuroKit2 0.3.0 ecg_delineate, dwt | 207 | -66.0 [-70.0, -62.0] | 32.6 [26.7, 41.5] | 71.7 [67.4, 75.9] |
| Size of the reference QT | reference QT 244–366 ms | 215 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 209 | +5.0 [+4.0, +6.0] | 7.4 [5.9, 11.9] | 13.9 [11.6, 16.5] |
| Size of the reference QT | reference QT 366–386 ms | 240 | Per-beat median (OSET) | 235 | +2.0 [+2.0, +4.0] | 5.9 [5.9, 8.9] | 13.9 [10.4, 17.5] |
| Size of the reference QT | reference QT 366–386 ms | 240 | wavedet reimplementation (OSET) | 233 | +6.0 [+4.0, +6.0] | 5.9 [5.9, 8.9] | 13.6 [10.0, 17.2] |
| Size of the reference QT | reference QT 366–386 ms | 240 | wavedet, ecg-kit 1.0 (original MATLAB code) | 192 | +6.0 [+6.0, +7.0] | 5.9 [5.9, 8.9] | 11.6 [9.6, 13.8] |
| Size of the reference QT | reference QT 366–386 ms | 240 | NeuroKit2 0.3.0 ecg_delineate, dwt | 236 | -69.0 [-73.0, -64.0] | 25.2 [22.2, 31.1] | 71.2 [67.7, 74.4] |
| Size of the reference QT | reference QT 366–386 ms | 240 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 236 | +6.0 [+5.0, +8.0] | 8.9 [5.9, 9.6] | 13.5 [11.6, 15.4] |
| Size of the reference QT | reference QT 386–402 ms | 253 | Per-beat median (OSET) | 243 | +2.0 [+0.0, +2.0] | 5.9 [5.9, 8.9] | 12.0 [9.3, 14.5] |
| Size of the reference QT | reference QT 386–402 ms | 253 | wavedet reimplementation (OSET) | 242 | +4.0 [+4.0, +6.0] | 5.9 [5.9, 8.9] | 16.1 [11.2, 21.6] |
| Size of the reference QT | reference QT 386–402 ms | 253 | wavedet, ecg-kit 1.0 (original MATLAB code) | 199 | +6.0 [+4.0, +6.0] | 5.9 [5.9, 8.9] | 13.9 [10.4, 17.8] |
| Size of the reference QT | reference QT 386–402 ms | 253 | NeuroKit2 0.3.0 ecg_delineate, dwt | 242 | -75.0 [-78.0, -70.0] | 31.1 [23.7, 35.6] | 76.8 [73.1, 80.4] |
| Size of the reference QT | reference QT 386–402 ms | 253 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 244 | +5.0 [+4.0, +6.0] | 7.4 [5.9, 8.9] | 12.7 [10.4, 14.9] |
| Size of the reference QT | reference QT 402–424 ms | 275 | Per-beat median (OSET) | 266 | +2.0 [+2.0, +3.0] | 5.9 [5.9, 5.9] | 16.8 [10.5, 22.7] |
| Size of the reference QT | reference QT 402–424 ms | 275 | wavedet reimplementation (OSET) | 266 | +4.0 [+4.0, +6.0] | 8.9 [5.9, 8.9] | 15.7 [11.6, 20.5] |
| Size of the reference QT | reference QT 402–424 ms | 275 | wavedet, ecg-kit 1.0 (original MATLAB code) | 223 | +6.0 [+4.0, +8.0] | 5.9 [5.9, 8.9] | 13.2 [10.8, 15.5] |
| Size of the reference QT | reference QT 402–424 ms | 275 | NeuroKit2 0.3.0 ecg_delineate, dwt | 262 | -68.0 [-72.0, -64.0] | 29.7 [25.2, 35.6] | 74.0 [70.4, 77.4] |
| Size of the reference QT | reference QT 402–424 ms | 275 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 267 | +6.0 [+4.0, +6.0] | 8.9 [5.9, 8.9] | 14.2 [11.8, 16.5] |
| Size of the reference QT | reference QT 424–608 ms | 267 | Per-beat median (OSET) | 246 | +2.0 [+0.0, +4.0] | 5.9 [5.9, 8.9] | 13.7 [11.1, 16.4] |
| Size of the reference QT | reference QT 424–608 ms | 267 | wavedet reimplementation (OSET) | 245 | +4.0 [+4.0, +6.0] | 8.9 [5.9, 8.9] | 18.0 [14.8, 21.1] |
| Size of the reference QT | reference QT 424–608 ms | 267 | wavedet, ecg-kit 1.0 (original MATLAB code) | 207 | +6.0 [+4.0, +8.0] | 8.9 [5.9, 8.9] | 16.0 [12.6, 19.3] |
| Size of the reference QT | reference QT 424–608 ms | 267 | NeuroKit2 0.3.0 ecg_delineate, dwt | 247 | -78.0 [-84.0, -72.0] | 29.7 [23.7, 32.6] | 80.6 [77.1, 83.9] |
| Size of the reference QT | reference QT 424–608 ms | 267 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 251 | +4.0 [+4.0, +6.0] | 8.9 [8.9, 11.9] | 17.2 [14.6, 19.7] |

## P duration

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 238 | Per-beat median (OSET) | 226 | -6.0 [-6.0, -4.0] | 8.9 [8.9, 11.9] | 15.3 [13.3, 17.2] |
| Heart rate | heart rate < 60 bpm | 238 | wavedet reimplementation (OSET) | 225 | +4.0 [+2.0, +6.0] | 11.9 [8.9, 14.8] | 18.5 [15.4, 21.5] |
| Heart rate | heart rate < 60 bpm | 238 | wavedet, ecg-kit 1.0 (original MATLAB code) | 190 | +6.0 [+4.0, +8.0] | 11.9 [8.9, 14.8] | 17.8 [14.5, 21.0] |
| Heart rate | heart rate < 60 bpm | 238 | NeuroKit2 0.3.0 ecg_delineate, dwt | 229 | +0.0 [-4.0, +2.0] | 11.9 [11.9, 14.8] | 19.5 [16.7, 22.3] |
| Heart rate | heart rate < 60 bpm | 238 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 226 | +26.0 [+24.5, +28.0] | 8.9 [8.9, 12.6] | 33.3 [30.3, 36.3] |
| Heart rate | heart rate 60–100 bpm | 950 | Per-beat median (OSET) | 918 | -6.0 [-6.0, -4.0] | 8.9 [8.9, 8.9] | 16.2 [14.4, 18.2] |
| Heart rate | heart rate 60–100 bpm | 950 | wavedet reimplementation (OSET) | 914 | +4.0 [+4.0, +6.0] | 8.9 [8.9, 11.9] | 18.7 [16.3, 21.3] |
| Heart rate | heart rate 60–100 bpm | 950 | wavedet, ecg-kit 1.0 (original MATLAB code) | 761 | +6.0 [+6.0, +6.0] | 8.9 [8.9, 8.9] | 16.6 [14.8, 18.4] |
| Heart rate | heart rate 60–100 bpm | 950 | NeuroKit2 0.3.0 ecg_delineate, dwt | 922 | -8.0 [-10.0, -8.0] | 14.8 [11.9, 14.8] | 22.4 [21.1, 23.6] |
| Heart rate | heart rate 60–100 bpm | 950 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 913 | +28.0 [+26.0, +28.0] | 8.9 [8.9, 10.4] | 32.1 [30.8, 33.5] |
| Heart rate | heart rate > 100 bpm | 62 | Per-beat median (OSET) | 52 | -5.0 [-11.0, +0.0] | 13.3 [8.9, 16.3] | 19.8 [12.3, 27.1] |
| Heart rate | heart rate > 100 bpm | 62 | wavedet reimplementation (OSET) | 52 | +2.0 [-8.0, +6.0] | 17.8 [10.4, 20.8] | 20.6 [13.1, 27.7] |
| Heart rate | heart rate > 100 bpm | 62 | wavedet, ecg-kit 1.0 (original MATLAB code) | 44 | +3.0 [-2.0, +6.0] | 13.3 [5.9, 16.3] | 13.7 [9.7, 18.0] |
| Heart rate | heart rate > 100 bpm | 62 | NeuroKit2 0.3.0 ecg_delineate, dwt | 56 | -10.0 [-17.0, -6.0] | 14.8 [10.4, 20.8] | 23.4 [18.2, 28.1] |
| Heart rate | heart rate > 100 bpm | 62 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 56 | +25.5 [+23.0, +29.0] | 9.6 [5.9, 14.8] | 38.7 [31.1, 46.3] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | Per-beat median (OSET) | 1027 | -6.0 [-6.0, -6.0] | 8.9 [8.9, 8.9] | 15.2 [13.9, 16.8] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | wavedet reimplementation (OSET) | 1024 | +4.0 [+4.0, +6.0] | 11.9 [8.9, 11.9] | 17.8 [15.9, 19.8] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | wavedet, ecg-kit 1.0 (original MATLAB code) | 853 | +6.0 [+4.0, +6.0] | 8.9 [8.9, 11.9] | 16.3 [14.8, 17.9] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1034 | -8.0 [-8.0, -6.0] | 14.8 [11.9, 14.8] | 21.9 [20.7, 23.1] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1068 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1024 | +27.0 [+26.0, +28.0] | 10.4 [8.9, 10.4] | 31.7 [30.5, 32.9] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | Per-beat median (OSET) | 169 | -2.0 [-6.0, +0.0] | 11.9 [8.9, 14.8] | 21.6 [17.0, 26.4] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | wavedet reimplementation (OSET) | 167 | +6.0 [+4.0, +8.0] | 11.9 [8.9, 17.8] | 23.9 [17.8, 30.3] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | wavedet, ecg-kit 1.0 (original MATLAB code) | 142 | +6.0 [+6.0, +8.0] | 8.9 [5.9, 11.9] | 18.8 [14.4, 24.0] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | NeuroKit2 0.3.0 ecg_delineate, dwt | 173 | -6.0 [-10.0, -4.0] | 14.8 [11.9, 17.8] | 21.9 [18.8, 25.0] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 182 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 171 | +28.0 [+26.0, +30.0] | 11.9 [8.9, 14.8] | 38.2 [33.8, 42.6] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | Per-beat median (OSET) | 77 | -6.0 [-8.0, -2.0] | 14.8 [8.9, 20.8] | 28.3 [19.0, 37.9] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | wavedet reimplementation (OSET) | 76 | +8.0 [+4.0, +13.0] | 17.8 [11.9, 23.7] | 30.1 [21.5, 39.1] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | wavedet, ecg-kit 1.0 (original MATLAB code) | 57 | +10.0 [+6.0, +12.0] | 14.8 [8.9, 20.8] | 24.1 [19.1, 28.8] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | NeuroKit2 0.3.0 ecg_delineate, dwt | 81 | -6.0 [-16.0, -2.0] | 23.7 [14.8, 29.7] | 27.9 [23.4, 32.2] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 89 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 81 | +29.0 [+26.0, +33.0] | 19.3 [11.9, 23.7] | 41.7 [36.1, 47.3] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | Per-beat median (OSET) | 82 | -4.0 [-8.0, +0.0] | 14.8 [10.4, 20.8] | 29.5 [19.7, 38.9] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | wavedet reimplementation (OSET) | 82 | +6.0 [+2.0, +8.0] | 14.8 [8.9, 17.8] | 28.7 [18.1, 38.4] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | wavedet, ecg-kit 1.0 (original MATLAB code) | 65 | +8.0 [+4.0, +10.0] | 11.9 [8.8, 17.8] | 23.9 [16.6, 32.3] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | NeuroKit2 0.3.0 ecg_delineate, dwt | 86 | -6.0 [-14.0, -2.0] | 17.8 [13.3, 28.2] | 27.2 [22.6, 31.8] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 103 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 86 | +30.0 [+26.5, +32.5] | 17.8 [9.6, 23.7] | 42.1 [35.8, 48.4] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | Per-beat median (OSET) | 1082 | -6.0 [-6.0, -4.0] | 8.9 [8.9, 8.9] | 14.7 [13.7, 15.8] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | wavedet reimplementation (OSET) | 1078 | +4.0 [+4.0, +6.0] | 11.9 [8.9, 11.9] | 17.5 [15.7, 19.7] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | wavedet, ecg-kit 1.0 (original MATLAB code) | 909 | +6.0 [+4.0, +6.0] | 8.9 [8.9, 11.9] | 15.8 [14.3, 17.3] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1088 | -8.0 [-8.0, -6.0] | 14.8 [11.9, 14.8] | 21.3 [20.2, 22.4] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1113 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1076 | +27.0 [+26.0, +28.0] | 10.4 [8.9, 10.4] | 31.6 [30.5, 32.8] |
| Rhythm and pacing | SCP PACE (paced) | 12 | Per-beat median (OSET) | 4 | +15.0 [-34.0, +98.0] | 50.4 [0.0, 76.2] | 54.6 [17.3, 86.6] |
| Rhythm and pacing | SCP PACE (paced) | 12 | wavedet reimplementation (OSET) | 4 | +20.0 [-40.0, +114.0] | 60.8 [0.0, 86.7] | 64.0 [21.1, 100.7] |
| Rhythm and pacing | SCP PACE (paced) | 12 | wavedet, ecg-kit 1.0 (original MATLAB code) | 4 | +20.0 [-36.0, +112.0] | 57.8 [0.0, 85.1] | 62.5 [21.1, 98.7] |
| Rhythm and pacing | SCP PACE (paced) | 12 | NeuroKit2 0.3.0 ecg_delineate, dwt | 4 | -13.0 [-58.0, +86.0] | 47.4 [0.0, 88.0] | 54.4 [23.0, 76.2] |
| Rhythm and pacing | SCP PACE (paced) | 12 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 4 | +42.0 [+4.0, +130.0] | 35.6 [0.0, 73.2] | 71.8 [22.8, 113.7] |
| Rhythm and pacing | all scored records | 1250 | Per-beat median (OSET) | 1196 | -6.0 [-6.0, -4.0] | 8.9 [8.9, 8.9] | 16.2 [14.8, 17.8] |
| Rhythm and pacing | all scored records | 1250 | wavedet reimplementation (OSET) | 1191 | +4.0 [+4.0, +6.0] | 11.9 [8.9, 11.9] | 18.8 [16.8, 20.9] |
| Rhythm and pacing | all scored records | 1250 | wavedet, ecg-kit 1.0 (original MATLAB code) | 995 | +6.0 [+4.0, +6.0] | 8.9 [8.9, 11.9] | 16.7 [15.2, 18.2] |
| Rhythm and pacing | all scored records | 1250 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1207 | -8.0 [-8.0, -6.0] | 14.8 [11.9, 14.8] | 21.9 [20.8, 23.0] |
| Rhythm and pacing | all scored records | 1250 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1195 | +27.0 [+26.0, +28.0] | 10.4 [8.9, 10.4] | 32.7 [31.5, 33.9] |
| Size of the reference QT | reference QT 244–366 ms | 215 | Per-beat median (OSET) | 206 | -4.0 [-4.0, -2.0] | 8.9 [5.9, 11.9] | 16.0 [12.6, 19.4] |
| Size of the reference QT | reference QT 244–366 ms | 215 | wavedet reimplementation (OSET) | 205 | +6.0 [+4.0, +6.0] | 11.9 [8.9, 14.8] | 19.9 [15.2, 25.0] |
| Size of the reference QT | reference QT 244–366 ms | 215 | wavedet, ecg-kit 1.0 (original MATLAB code) | 173 | +6.0 [+6.0, +8.0] | 8.9 [5.9, 11.9] | 15.8 [13.0, 18.6] |
| Size of the reference QT | reference QT 244–366 ms | 215 | NeuroKit2 0.3.0 ecg_delineate, dwt | 209 | -6.0 [-8.0, -4.0] | 11.9 [8.9, 14.8] | 21.4 [18.6, 24.0] |
| Size of the reference QT | reference QT 244–366 ms | 215 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 205 | +28.0 [+26.0, +30.0] | 8.9 [7.4, 11.9] | 33.8 [31.0, 36.8] |
| Size of the reference QT | reference QT 366–386 ms | 240 | Per-beat median (OSET) | 235 | -4.0 [-6.0, -2.0] | 8.9 [5.9, 8.9] | 16.6 [12.8, 20.4] |
| Size of the reference QT | reference QT 366–386 ms | 240 | wavedet reimplementation (OSET) | 233 | +6.0 [+4.0, +6.0] | 8.9 [8.9, 11.9] | 18.6 [13.9, 23.2] |
| Size of the reference QT | reference QT 366–386 ms | 240 | wavedet, ecg-kit 1.0 (original MATLAB code) | 192 | +6.0 [+6.0, +8.0] | 5.9 [5.9, 8.9] | 16.1 [11.7, 20.9] |
| Size of the reference QT | reference QT 366–386 ms | 240 | NeuroKit2 0.3.0 ecg_delineate, dwt | 236 | -6.0 [-9.0, -6.0] | 11.9 [8.9, 14.8] | 19.3 [16.9, 21.7] |
| Size of the reference QT | reference QT 366–386 ms | 240 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 234 | +28.0 [+27.0, +30.0] | 8.9 [8.9, 11.9] | 34.9 [32.2, 38.0] |
| Size of the reference QT | reference QT 386–402 ms | 253 | Per-beat median (OSET) | 243 | -8.0 [-8.0, -6.0] | 8.9 [8.9, 11.9] | 14.9 [13.0, 16.8] |
| Size of the reference QT | reference QT 386–402 ms | 253 | wavedet reimplementation (OSET) | 242 | +4.0 [+2.0, +6.0] | 8.9 [8.9, 11.9] | 17.7 [13.0, 23.2] |
| Size of the reference QT | reference QT 386–402 ms | 253 | wavedet, ecg-kit 1.0 (original MATLAB code) | 200 | +5.0 [+4.0, +6.0] | 10.4 [8.9, 11.9] | 16.5 [12.6, 20.5] |
| Size of the reference QT | reference QT 386–402 ms | 253 | NeuroKit2 0.3.0 ecg_delineate, dwt | 244 | -10.0 [-14.0, -8.0] | 14.8 [11.9, 17.8] | 22.0 [19.9, 24.2] |
| Size of the reference QT | reference QT 386–402 ms | 253 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 243 | +26.0 [+25.0, +28.0] | 8.9 [8.9, 10.4] | 30.6 [28.3, 33.1] |
| Size of the reference QT | reference QT 402–424 ms | 275 | Per-beat median (OSET) | 266 | -6.0 [-8.0, -6.0] | 8.9 [8.9, 11.9] | 17.0 [13.3, 21.5] |
| Size of the reference QT | reference QT 402–424 ms | 275 | wavedet reimplementation (OSET) | 266 | +4.0 [+2.0, +6.0] | 11.9 [8.9, 13.3] | 18.6 [14.7, 23.0] |
| Size of the reference QT | reference QT 402–424 ms | 275 | wavedet, ecg-kit 1.0 (original MATLAB code) | 223 | +4.0 [+2.0, +6.0] | 8.9 [8.9, 11.9] | 15.5 [13.3, 17.6] |
| Size of the reference QT | reference QT 402–424 ms | 275 | NeuroKit2 0.3.0 ecg_delineate, dwt | 267 | -8.0 [-12.0, -6.0] | 14.8 [11.9, 20.8] | 22.6 [20.4, 24.8] |
| Size of the reference QT | reference QT 402–424 ms | 275 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 266 | +26.0 [+25.0, +28.0] | 8.9 [7.4, 10.4] | 30.3 [28.4, 32.6] |
| Size of the reference QT | reference QT 424–608 ms | 267 | Per-beat median (OSET) | 246 | -6.0 [-8.0, -4.0] | 8.9 [8.9, 11.9] | 16.5 [14.6, 18.2] |
| Size of the reference QT | reference QT 424–608 ms | 267 | wavedet reimplementation (OSET) | 245 | +4.0 [+2.0, +6.0] | 11.9 [11.9, 14.8] | 19.2 [16.5, 21.9] |
| Size of the reference QT | reference QT 424–608 ms | 267 | wavedet, ecg-kit 1.0 (original MATLAB code) | 207 | +6.0 [+4.0, +8.0] | 11.9 [8.9, 14.8] | 19.2 [16.2, 22.1] |
| Size of the reference QT | reference QT 424–608 ms | 267 | NeuroKit2 0.3.0 ecg_delineate, dwt | 251 | -6.0 [-8.0, -2.0] | 17.8 [14.8, 20.8] | 23.6 [20.9, 26.4] |
| Size of the reference QT | reference QT 424–608 ms | 267 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 247 | +26.0 [+24.0, +28.0] | 11.9 [8.9, 14.8] | 34.0 [31.0, 37.0] |

## QRS duration

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 241 | Per-beat median (OSET) | 241 | -2.0 [-2.0, +0.0] | 5.9 [5.9, 5.9] | 8.2 [6.7, 9.9] |
| Heart rate | heart rate < 60 bpm | 241 | wavedet reimplementation (OSET) | 241 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 8.9] | 17.0 [15.9, 18.2] |
| Heart rate | heart rate < 60 bpm | 241 | wavedet, ecg-kit 1.0 (original MATLAB code) | 241 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 8.9] | 16.8 [15.9, 17.7] |
| Heart rate | heart rate < 60 bpm | 241 | NeuroKit2 0.3.0 ecg_delineate, dwt | 235 | +90.0 [+88.0, +96.0] | 29.7 [23.7, 32.6] | 94.0 [90.4, 97.5] |
| Heart rate | heart rate < 60 bpm | 241 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 241 | +26.0 [+24.0, +27.0] | 14.8 [11.9, 17.8] | 28.8 [27.3, 30.4] |
| Heart rate | heart rate 60–100 bpm | 1007 | Per-beat median (OSET) | 1007 | -2.0 [-2.0, +0.0] | 5.9 [5.9, 5.9] | 9.7 [8.0, 11.5] |
| Heart rate | heart rate 60–100 bpm | 1007 | wavedet reimplementation (OSET) | 1007 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 17.3 [16.6, 18.1] |
| Heart rate | heart rate 60–100 bpm | 1007 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1006 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 17.6 [16.7, 18.8] |
| Heart rate | heart rate 60–100 bpm | 1007 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1004 | +70.0 [+66.0, +70.0] | 32.6 [29.7, 35.6] | 73.1 [71.2, 75.0] |
| Heart rate | heart rate 60–100 bpm | 1007 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1007 | +26.0 [+26.0, +28.0] | 11.9 [11.9, 14.8] | 30.3 [29.5, 31.1] |
| Heart rate | heart rate > 100 bpm | 93 | Per-beat median (OSET) | 93 | +0.0 [-2.0, +0.0] | 5.9 [3.0, 8.9] | 11.6 [8.2, 14.9] |
| Heart rate | heart rate > 100 bpm | 93 | wavedet reimplementation (OSET) | 93 | +14.0 [+12.0, +16.0] | 8.9 [5.9, 8.9] | 18.8 [16.7, 21.0] |
| Heart rate | heart rate > 100 bpm | 93 | wavedet, ecg-kit 1.0 (original MATLAB code) | 93 | +16.0 [+14.0, +18.0] | 5.9 [5.9, 8.9] | 18.3 [16.6, 20.2] |
| Heart rate | heart rate > 100 bpm | 93 | NeuroKit2 0.3.0 ecg_delineate, dwt | 92 | +51.0 [+44.0, +57.0] | 28.2 [22.2, 34.1] | 56.7 [51.3, 61.9] |
| Heart rate | heart rate > 100 bpm | 93 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 93 | +32.0 [+28.0, +34.0] | 13.3 [10.4, 16.3] | 34.7 [32.2, 37.1] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | Per-beat median (OSET) | 1110 | -2.0 [-2.0, -2.0] | 5.9 [5.9, 5.9] | 9.5 [7.9, 11.2] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | wavedet reimplementation (OSET) | 1110 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 17.3 [16.6, 18.0] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1110 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 17.6 [16.7, 18.6] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1101 | +74.0 [+72.0, +76.0] | 32.6 [29.7, 35.6] | 78.6 [76.9, 80.4] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1110 | +26.0 [+26.0, +27.0] | 14.8 [11.9, 14.8] | 29.7 [28.9, 30.5] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | Per-beat median (OSET) | 231 | -2.0 [-2.0, +0.0] | 5.9 [5.9, 5.9] | 10.2 [7.7, 12.6] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | wavedet reimplementation (OSET) | 231 | +14.0 [+14.0, +16.0] | 5.9 [5.9, 8.9] | 17.8 [16.5, 19.2] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | wavedet, ecg-kit 1.0 (original MATLAB code) | 230 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 8.9] | 17.3 [16.3, 18.3] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | NeuroKit2 0.3.0 ecg_delineate, dwt | 230 | +60.0 [+53.0, +64.0] | 32.6 [26.7, 37.1] | 63.5 [60.0, 66.8] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 231 | +30.0 [+28.0, +32.0] | 11.9 [8.9, 14.8] | 33.3 [31.7, 34.8] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | Per-beat median (OSET) | 102 | +2.0 [+0.0, +4.0] | 8.9 [7.4, 11.9] | 16.2 [12.3, 20.0] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | wavedet reimplementation (OSET) | 102 | +18.0 [+16.0, +20.0] | 8.9 [5.9, 11.9] | 23.2 [20.5, 25.9] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | wavedet, ecg-kit 1.0 (original MATLAB code) | 101 | +18.0 [+16.0, +20.0] | 8.9 [5.9, 11.9] | 21.6 [19.8, 23.5] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | NeuroKit2 0.3.0 ecg_delineate, dwt | 102 | +55.0 [+40.0, +63.0] | 46.0 [32.6, 56.3] | 65.6 [58.6, 72.4] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 102 | +16.0 [+9.5, +20.0] | 23.7 [17.8, 28.9] | 25.2 [22.2, 28.0] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | Per-beat median (OSET) | 114 | +2.0 [+2.0, +4.0] | 8.9 [5.9, 14.8] | 23.1 [17.2, 28.4] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | wavedet reimplementation (OSET) | 114 | +17.0 [+14.0, +20.0] | 13.3 [8.9, 14.8] | 26.9 [22.9, 30.7] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | wavedet, ecg-kit 1.0 (original MATLAB code) | 113 | +20.0 [+16.0, +22.0] | 8.9 [5.9, 11.9] | 27.3 [22.4, 32.5] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | NeuroKit2 0.3.0 ecg_delineate, dwt | 114 | +47.0 [+35.0, +56.0] | 43.0 [34.1, 51.9] | 61.6 [55.4, 67.5] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 114 | +6.5 [+4.0, +12.0] | 22.2 [16.3, 26.7] | 21.6 [17.8, 25.7] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | Per-beat median (OSET) | 1189 | -2.0 [-2.0, -2.0] | 5.9 [5.9, 5.9] | 7.0 [6.1, 8.2] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | wavedet reimplementation (OSET) | 1189 | +14.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 16.1 [15.7, 16.4] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1189 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 16.3 [15.9, 16.7] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1179 | +72.0 [+70.0, +76.0] | 32.6 [29.7, 35.6] | 77.6 [75.9, 79.3] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1189 | +28.0 [+27.0, +28.0] | 11.9 [11.9, 13.3] | 30.9 [30.3, 31.6] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | Per-beat median (OSET) | 91 | -2.0 [-2.0, +0.0] | 5.9 [5.9, 8.9] | 13.1 [8.9, 17.0] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | wavedet reimplementation (OSET) | 91 | +14.0 [+10.0, +16.0] | 8.9 [5.9, 11.9] | 18.1 [15.7, 20.5] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | wavedet, ecg-kit 1.0 (original MATLAB code) | 91 | +14.0 [+12.0, +16.0] | 8.9 [5.9, 11.9] | 17.3 [15.4, 19.2] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | NeuroKit2 0.3.0 ecg_delineate, dwt | 91 | +50.0 [+42.0, +54.0] | 29.7 [20.8, 38.5] | 57.0 [50.3, 63.7] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 91 | +30.0 [+26.0, +32.0] | 13.3 [8.9, 17.8] | 33.1 [30.6, 35.7] |
| Rhythm and pacing | SCP PACE (paced) | 12 | Per-beat median (OSET) | 12 | +15.0 [-3.0, +67.0] | 31.1 [5.9, 59.3] | 49.2 [28.8, 65.2] |
| Rhythm and pacing | SCP PACE (paced) | 12 | wavedet reimplementation (OSET) | 12 | +16.0 [+6.0, +61.0] | 28.2 [5.9, 49.0] | 43.1 [23.5, 58.3] |
| Rhythm and pacing | SCP PACE (paced) | 12 | wavedet, ecg-kit 1.0 (original MATLAB code) | 12 | +26.0 [+16.0, +74.0] | 20.8 [5.9, 56.3] | 54.3 [30.6, 73.2] |
| Rhythm and pacing | SCP PACE (paced) | 12 | NeuroKit2 0.3.0 ecg_delineate, dwt | 12 | +39.0 [+23.0, +75.0] | 41.5 [7.4, 66.7] | 62.3 [40.1, 83.9] |
| Rhythm and pacing | SCP PACE (paced) | 12 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 12 | +33.0 [+14.0, +41.5] | 16.3 [5.2, 32.6] | 40.0 [24.7, 56.0] |
| Rhythm and pacing | all scored records | 1341 | Per-beat median (OSET) | 1341 | -2.0 [-2.0, -2.0] | 5.9 [5.9, 5.9] | 9.6 [8.2, 11.1] |
| Rhythm and pacing | all scored records | 1341 | wavedet reimplementation (OSET) | 1341 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 17.4 [16.8, 18.0] |
| Rhythm and pacing | all scored records | 1341 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1340 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 17.5 [16.8, 18.4] |
| Rhythm and pacing | all scored records | 1341 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1331 | +72.0 [+70.0, +74.0] | 35.6 [32.6, 35.6] | 76.3 [74.7, 77.9] |
| Rhythm and pacing | all scored records | 1341 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1341 | +26.0 [+26.0, +28.0] | 13.3 [11.9, 14.8] | 30.3 [29.6, 31.1] |
| Size of the reference QT | reference QT 244–366 ms | 258 | Per-beat median (OSET) | 258 | +0.0 [-2.0, +0.0] | 5.9 [4.4, 5.9] | 8.3 [6.5, 10.1] |
| Size of the reference QT | reference QT 244–366 ms | 258 | wavedet reimplementation (OSET) | 258 | +14.0 [+14.0, +16.0] | 5.9 [5.9, 7.4] | 17.1 [16.2, 18.1] |
| Size of the reference QT | reference QT 244–366 ms | 258 | wavedet, ecg-kit 1.0 (original MATLAB code) | 258 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 16.8 [15.9, 17.6] |
| Size of the reference QT | reference QT 244–366 ms | 258 | NeuroKit2 0.3.0 ecg_delineate, dwt | 257 | +62.0 [+56.0, +66.0] | 32.6 [29.7, 41.5] | 67.5 [63.7, 71.2] |
| Size of the reference QT | reference QT 244–366 ms | 258 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 258 | +30.0 [+28.0, +32.0] | 11.9 [10.4, 14.8] | 33.1 [31.6, 34.7] |
| Size of the reference QT | reference QT 366–386 ms | 258 | Per-beat median (OSET) | 258 | -2.0 [-2.0, +0.0] | 5.9 [4.4, 5.9] | 6.9 [5.3, 9.0] |
| Size of the reference QT | reference QT 366–386 ms | 258 | wavedet reimplementation (OSET) | 258 | +14.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 16.1 [15.3, 16.9] |
| Size of the reference QT | reference QT 366–386 ms | 258 | wavedet, ecg-kit 1.0 (original MATLAB code) | 258 | +14.0 [+14.0, +16.0] | 5.9 [4.4, 5.9] | 16.3 [15.5, 17.1] |
| Size of the reference QT | reference QT 366–386 ms | 258 | NeuroKit2 0.3.0 ecg_delineate, dwt | 258 | +68.0 [+64.0, +70.0] | 29.7 [23.7, 32.6] | 71.1 [67.9, 74.3] |
| Size of the reference QT | reference QT 366–386 ms | 258 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 258 | +26.0 [+24.0, +28.0] | 11.9 [8.9, 13.3] | 30.2 [28.7, 31.6] |
| Size of the reference QT | reference QT 386–402 ms | 264 | Per-beat median (OSET) | 264 | -2.0 [-2.0, +0.0] | 5.9 [5.9, 5.9] | 10.0 [6.2, 13.8] |
| Size of the reference QT | reference QT 386–402 ms | 264 | wavedet reimplementation (OSET) | 264 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 5.9] | 16.8 [15.9, 17.8] |
| Size of the reference QT | reference QT 386–402 ms | 264 | wavedet, ecg-kit 1.0 (original MATLAB code) | 263 | +16.0 [+16.0, +16.0] | 5.9 [5.9, 5.9] | 16.6 [15.8, 17.3] |
| Size of the reference QT | reference QT 386–402 ms | 264 | NeuroKit2 0.3.0 ecg_delineate, dwt | 262 | +72.0 [+70.0, +78.0] | 29.7 [25.2, 37.1] | 76.7 [72.9, 80.3] |
| Size of the reference QT | reference QT 386–402 ms | 264 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 264 | +28.0 [+26.0, +30.0] | 11.9 [9.6, 14.8] | 30.4 [28.9, 31.9] |
| Size of the reference QT | reference QT 402–424 ms | 283 | Per-beat median (OSET) | 283 | -2.0 [-2.0, +0.0] | 5.9 [5.9, 5.9] | 10.6 [6.9, 14.1] |
| Size of the reference QT | reference QT 402–424 ms | 283 | wavedet reimplementation (OSET) | 283 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 8.9] | 18.1 [16.7, 19.6] |
| Size of the reference QT | reference QT 402–424 ms | 283 | wavedet, ecg-kit 1.0 (original MATLAB code) | 283 | +16.0 [+14.0, +16.0] | 5.9 [5.9, 8.9] | 18.9 [17.0, 21.2] |
| Size of the reference QT | reference QT 402–424 ms | 283 | NeuroKit2 0.3.0 ecg_delineate, dwt | 279 | +72.0 [+70.0, +76.0] | 38.5 [29.7, 41.5] | 77.3 [73.6, 80.9] |
| Size of the reference QT | reference QT 402–424 ms | 283 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 283 | +26.0 [+24.0, +28.0] | 14.8 [13.3, 17.8] | 29.3 [27.8, 30.8] |
| Size of the reference QT | reference QT 424–608 ms | 278 | Per-beat median (OSET) | 278 | -2.0 [-2.0, -2.0] | 5.9 [5.9, 7.4] | 11.4 [8.8, 14.2] |
| Size of the reference QT | reference QT 424–608 ms | 278 | wavedet reimplementation (OSET) | 278 | +14.0 [+14.0, +16.0] | 5.9 [5.9, 8.9] | 18.5 [16.7, 20.8] |
| Size of the reference QT | reference QT 424–608 ms | 278 | wavedet, ecg-kit 1.0 (original MATLAB code) | 278 | +14.0 [+14.0, +16.0] | 5.9 [5.9, 8.9] | 18.8 [16.6, 21.7] |
| Size of the reference QT | reference QT 424–608 ms | 278 | NeuroKit2 0.3.0 ecg_delineate, dwt | 275 | +84.0 [+78.0, +86.0] | 32.6 [26.7, 38.5] | 86.4 [82.8, 89.9] |
| Size of the reference QT | reference QT 424–608 ms | 278 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 278 | +24.0 [+22.0, +26.0] | 17.8 [14.8, 19.3] | 28.7 [26.9, 30.6] |

## QT interval

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 241 | Per-beat median (OSET) | 239 | -6.0 [-8.0, -6.0] | 8.9 [5.9, 8.9] | 16.5 [11.8, 21.5] |
| Heart rate | heart rate < 60 bpm | 241 | wavedet reimplementation (OSET) | 239 | +4.0 [+2.0, +4.0] | 8.9 [5.9, 8.9] | 16.6 [11.9, 22.2] |
| Heart rate | heart rate < 60 bpm | 241 | wavedet, ecg-kit 1.0 (original MATLAB code) | 241 | +4.0 [+2.0, +4.0] | 8.9 [5.9, 8.9] | 17.3 [12.9, 21.8] |
| Heart rate | heart rate < 60 bpm | 241 | NeuroKit2 0.3.0 ecg_delineate, dwt | 239 | +60.0 [+56.0, +64.0] | 26.7 [23.7, 32.6] | 66.1 [62.5, 69.5] |
| Heart rate | heart rate < 60 bpm | 241 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 222 | +56.0 [+42.0, +66.0] | 71.2 [60.8, 83.0] | 72.3 [66.9, 77.6] |
| Heart rate | heart rate 60–100 bpm | 1007 | Per-beat median (OSET) | 1004 | +0.0 [-2.0, +0.0] | 8.9 [8.9, 11.9] | 13.8 [12.0, 15.7] |
| Heart rate | heart rate 60–100 bpm | 1007 | wavedet reimplementation (OSET) | 1000 | +8.0 [+8.0, +8.0] | 8.9 [8.9, 8.9] | 21.4 [19.0, 23.8] |
| Heart rate | heart rate 60–100 bpm | 1007 | wavedet, ecg-kit 1.0 (original MATLAB code) | 999 | +8.0 [+8.0, +8.0] | 8.9 [8.9, 8.9] | 20.9 [18.4, 23.4] |
| Heart rate | heart rate 60–100 bpm | 1007 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1003 | +42.0 [+40.0, +46.0] | 38.5 [35.6, 41.5] | 54.0 [52.2, 55.9] |
| Heart rate | heart rate 60–100 bpm | 1007 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1004 | +4.0 [+2.0, +5.5] | 17.8 [14.8, 19.3] | 40.0 [37.5, 42.6] |
| Heart rate | heart rate > 100 bpm | 93 | Per-beat median (OSET) | 92 | +10.0 [+8.0, +13.0] | 8.9 [5.9, 11.9] | 17.6 [14.7, 20.6] |
| Heart rate | heart rate > 100 bpm | 93 | wavedet reimplementation (OSET) | 92 | +15.0 [+10.0, +20.0] | 19.3 [14.8, 26.7] | 27.7 [23.6, 31.8] |
| Heart rate | heart rate > 100 bpm | 93 | wavedet, ecg-kit 1.0 (original MATLAB code) | 92 | +16.0 [+12.0, +22.0] | 17.8 [13.3, 22.2] | 27.1 [23.0, 31.0] |
| Heart rate | heart rate > 100 bpm | 93 | NeuroKit2 0.3.0 ecg_delineate, dwt | 91 | +14.0 [-4.0, +28.0] | 56.3 [44.5, 74.1] | 53.9 [47.8, 59.7] |
| Heart rate | heart rate > 100 bpm | 93 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 93 | +12.0 [+8.0, +14.0] | 11.9 [8.9, 14.8] | 20.8 [16.9, 24.8] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | Per-beat median (OSET) | 1107 | -2.0 [-4.0, -2.0] | 8.9 [8.9, 8.9] | 13.7 [12.0, 15.4] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | wavedet reimplementation (OSET) | 1105 | +6.0 [+6.0, +6.0] | 8.9 [8.9, 8.9] | 18.3 [15.9, 20.5] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1105 | +6.0 [+6.0, +8.0] | 8.9 [8.9, 8.9] | 17.8 [15.7, 20.0] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1104 | +46.0 [+44.0, +50.0] | 38.5 [32.6, 41.5] | 57.1 [55.4, 58.9] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 1110 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1089 | +4.0 [+2.0, +6.0] | 20.8 [17.8, 25.2] | 49.3 [46.7, 51.8] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | Per-beat median (OSET) | 228 | +8.0 [+6.0, +8.0] | 8.9 [8.9, 11.9] | 18.1 [14.0, 22.9] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | wavedet reimplementation (OSET) | 226 | +16.0 [+14.0, +18.0] | 11.9 [8.9, 14.8] | 31.6 [27.2, 36.1] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | wavedet, ecg-kit 1.0 (original MATLAB code) | 227 | +16.0 [+14.0, +18.0] | 11.9 [11.9, 14.8] | 31.4 [26.7, 36.3] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | NeuroKit2 0.3.0 ecg_delineate, dwt | 229 | +30.0 [+22.0, +42.0] | 47.4 [38.5, 53.4] | 52.6 [48.9, 56.1] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 231 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 230 | +10.0 [+8.0, +12.0] | 11.9 [8.9, 13.3] | 26.2 [21.4, 30.8] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | Per-beat median (OSET) | 100 | +4.0 [+0.0, +8.0] | 11.9 [8.9, 14.8] | 14.2 [12.0, 16.3] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | wavedet reimplementation (OSET) | 99 | +10.0 [+8.0, +14.0] | 14.8 [11.9, 17.8] | 20.7 [17.4, 24.2] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | wavedet, ecg-kit 1.0 (original MATLAB code) | 100 | +10.0 [+8.0, +14.0] | 13.3 [8.9, 17.8] | 20.9 [16.9, 25.0] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | NeuroKit2 0.3.0 ecg_delineate, dwt | 101 | +34.0 [+16.0, +48.0] | 53.4 [38.5, 62.3] | 58.4 [51.7, 64.7] |
| Wide QRS and bundle branch block | SCP CLBBB, CRBBB or IVCD | 102 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 100 | +8.0 [+2.5, +13.0] | 26.7 [20.0, 35.6] | 38.1 [30.4, 45.2] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | Per-beat median (OSET) | 111 | +4.0 [+2.0, +8.0] | 11.9 [8.9, 14.8] | 19.6 [14.5, 24.5] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | wavedet reimplementation (OSET) | 110 | +10.0 [+8.0, +14.0] | 14.8 [10.4, 17.8] | 25.0 [18.8, 31.7] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | wavedet, ecg-kit 1.0 (original MATLAB code) | 112 | +12.0 [+10.0, +16.0] | 14.8 [10.4, 17.8] | 23.6 [19.8, 27.4] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | NeuroKit2 0.3.0 ecg_delineate, dwt | 113 | +34.0 [+20.0, +50.0] | 53.4 [38.5, 62.3] | 58.0 [52.1, 63.8] |
| Wide QRS and bundle branch block | 12SL QRS ≥ 120 ms | 114 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 112 | +4.5 [+1.0, +11.5] | 30.4 [23.0, 38.5] | 37.2 [30.7, 43.7] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | Per-beat median (OSET) | 1186 | -2.0 [-2.0, +0.0] | 8.9 [8.9, 11.9] | 14.1 [12.4, 16.0] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | wavedet reimplementation (OSET) | 1183 | +6.0 [+6.0, +8.0] | 8.9 [8.9, 8.9] | 20.9 [18.6, 23.1] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1182 | +8.0 [+6.0, +8.0] | 8.9 [8.9, 8.9] | 20.6 [18.4, 22.8] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1182 | +46.0 [+42.0, +48.0] | 35.6 [32.6, 41.5] | 56.2 [54.5, 57.9] |
| Wide QRS and bundle branch block | neither (12SL QRS < 120 ms, no such code) | 1189 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1170 | +6.0 [+4.0, +8.0] | 20.8 [17.8, 23.7] | 47.0 [44.4, 49.5] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | Per-beat median (OSET) | 91 | +2.0 [-2.0, +6.0] | 11.9 [8.9, 14.8] | 15.5 [12.4, 18.6] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | wavedet reimplementation (OSET) | 91 | +4.0 [+2.0, +8.0] | 17.8 [11.9, 23.7] | 27.1 [19.0, 36.0] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | wavedet, ecg-kit 1.0 (original MATLAB code) | 90 | +8.0 [+5.0, +10.0] | 14.8 [10.4, 20.8] | 24.8 [17.2, 34.4] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | NeuroKit2 0.3.0 ecg_delineate, dwt | 91 | -8.0 [-18.0, +12.0] | 62.3 [41.5, 74.1] | 52.4 [45.6, 59.2] |
| Rhythm and pacing | SCP AFIB or AFLT (P-wave metrics not reported) | 91 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 90 | +14.0 [+10.5, +21.0] | 17.8 [13.3, 26.7] | 40.5 [32.4, 48.7] |
| Rhythm and pacing | SCP PACE (paced) | 12 | Per-beat median (OSET) | 12 | +9.0 [-1.0, +41.0] | 22.2 [5.9, 51.9] | 40.3 [16.7, 57.1] |
| Rhythm and pacing | SCP PACE (paced) | 12 | wavedet reimplementation (OSET) | 12 | +9.0 [+2.0, +16.0] | 10.4 [3.0, 25.2] | 40.2 [8.6, 67.6] |
| Rhythm and pacing | SCP PACE (paced) | 12 | wavedet, ecg-kit 1.0 (original MATLAB code) | 12 | +29.0 [+17.0, +33.0] | 7.4 [1.5, 17.8] | 27.1 [21.7, 31.3] |
| Rhythm and pacing | SCP PACE (paced) | 12 | NeuroKit2 0.3.0 ecg_delineate, dwt | 12 | +23.0 [+8.0, +55.0] | 43.0 [8.9, 65.2] | 48.5 [29.2, 64.8] |
| Rhythm and pacing | SCP PACE (paced) | 12 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 12 | +8.0 [-4.0, +32.0] | 31.1 [5.9, 51.9] | 32.3 [20.3, 43.7] |
| Rhythm and pacing | all scored records | 1341 | Per-beat median (OSET) | 1335 | +0.0 [-2.0, +0.0] | 11.9 [8.9, 11.9] | 14.6 [13.0, 16.3] |
| Rhythm and pacing | all scored records | 1341 | wavedet reimplementation (OSET) | 1331 | +8.0 [+6.0, +8.0] | 8.9 [8.9, 8.9] | 21.1 [19.1, 23.1] |
| Rhythm and pacing | all scored records | 1341 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1332 | +8.0 [+8.0, +8.0] | 8.9 [8.9, 8.9] | 20.8 [18.7, 22.8] |
| Rhythm and pacing | all scored records | 1341 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1333 | +46.0 [+42.0, +48.0] | 38.5 [35.6, 41.5] | 56.4 [54.8, 57.9] |
| Rhythm and pacing | all scored records | 1341 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 1319 | +6.0 [+5.0, +8.0] | 20.8 [19.3, 23.7] | 46.1 [43.8, 48.5] |
| Size of the reference QT | reference QT 244–366 ms | 258 | Per-beat median (OSET) | 257 | +6.0 [+4.0, +8.0] | 11.9 [8.9, 14.8] | 18.1 [14.2, 22.7] |
| Size of the reference QT | reference QT 244–366 ms | 258 | wavedet reimplementation (OSET) | 255 | +12.0 [+12.0, +14.0] | 11.9 [8.9, 14.8] | 28.5 [23.8, 33.1] |
| Size of the reference QT | reference QT 244–366 ms | 258 | wavedet, ecg-kit 1.0 (original MATLAB code) | 254 | +14.0 [+12.0, +14.0] | 11.9 [10.4, 14.8] | 29.6 [24.4, 34.9] |
| Size of the reference QT | reference QT 244–366 ms | 258 | NeuroKit2 0.3.0 ecg_delineate, dwt | 257 | +36.0 [+28.0, +44.0] | 44.5 [35.6, 50.4] | 53.9 [50.1, 57.4] |
| Size of the reference QT | reference QT 244–366 ms | 258 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 256 | +10.0 [+6.0, +12.0] | 14.8 [11.9, 16.3] | 33.6 [28.1, 38.9] |
| Size of the reference QT | reference QT 366–386 ms | 258 | Per-beat median (OSET) | 257 | +0.0 [-2.0, +0.0] | 8.9 [8.9, 11.9] | 11.7 [9.8, 13.6] |
| Size of the reference QT | reference QT 366–386 ms | 258 | wavedet reimplementation (OSET) | 257 | +8.0 [+6.0, +8.0] | 8.9 [5.9, 8.9] | 21.0 [16.2, 25.9] |
| Size of the reference QT | reference QT 366–386 ms | 258 | wavedet, ecg-kit 1.0 (original MATLAB code) | 258 | +8.0 [+8.0, +10.0] | 8.9 [5.9, 8.9] | 20.7 [16.0, 25.5] |
| Size of the reference QT | reference QT 366–386 ms | 258 | NeuroKit2 0.3.0 ecg_delineate, dwt | 257 | +44.0 [+40.0, +50.0] | 29.7 [23.7, 35.6] | 50.2 [47.3, 53.0] |
| Size of the reference QT | reference QT 366–386 ms | 258 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 257 | +2.0 [+0.0, +4.0] | 11.9 [10.4, 14.8] | 35.1 [30.4, 39.8] |
| Size of the reference QT | reference QT 386–402 ms | 264 | Per-beat median (OSET) | 262 | -2.0 [-2.0, +0.0] | 8.9 [7.4, 11.9] | 14.2 [10.0, 18.7] |
| Size of the reference QT | reference QT 386–402 ms | 264 | wavedet reimplementation (OSET) | 261 | +8.0 [+6.0, +8.0] | 8.9 [5.9, 8.9] | 18.6 [13.9, 23.2] |
| Size of the reference QT | reference QT 386–402 ms | 264 | wavedet, ecg-kit 1.0 (original MATLAB code) | 261 | +8.0 [+6.0, +8.0] | 8.9 [5.9, 8.9] | 17.8 [13.5, 22.5] |
| Size of the reference QT | reference QT 386–402 ms | 264 | NeuroKit2 0.3.0 ecg_delineate, dwt | 264 | +48.0 [+42.0, +52.0] | 35.6 [29.7, 41.5] | 55.0 [51.7, 58.2] |
| Size of the reference QT | reference QT 386–402 ms | 264 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 263 | +4.0 [+0.0, +6.0] | 14.8 [11.9, 20.8] | 38.4 [33.2, 43.5] |
| Size of the reference QT | reference QT 402–424 ms | 283 | Per-beat median (OSET) | 282 | -2.0 [-4.0, -1.0] | 8.9 [8.9, 10.4] | 13.1 [10.5, 15.8] |
| Size of the reference QT | reference QT 402–424 ms | 283 | wavedet reimplementation (OSET) | 282 | +6.0 [+4.0, +6.0] | 8.9 [7.4, 10.4] | 16.2 [12.8, 19.6] |
| Size of the reference QT | reference QT 402–424 ms | 283 | wavedet, ecg-kit 1.0 (original MATLAB code) | 282 | +6.0 [+4.0, +6.0] | 8.9 [5.9, 8.9] | 13.7 [11.6, 15.8] |
| Size of the reference QT | reference QT 402–424 ms | 283 | NeuroKit2 0.3.0 ecg_delineate, dwt | 282 | +45.0 [+40.0, +50.0] | 40.0 [32.6, 47.4] | 57.3 [53.7, 60.9] |
| Size of the reference QT | reference QT 402–424 ms | 283 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 279 | +3.0 [+0.0, +6.0] | 22.2 [17.8, 29.7] | 48.2 [43.1, 53.5] |
| Size of the reference QT | reference QT 424–608 ms | 278 | Per-beat median (OSET) | 277 | -4.0 [-6.0, -4.0] | 11.9 [8.9, 11.9] | 15.2 [12.3, 18.7] |
| Size of the reference QT | reference QT 424–608 ms | 278 | wavedet reimplementation (OSET) | 276 | +4.0 [+4.0, +6.0] | 8.9 [8.9, 11.9] | 19.9 [15.6, 24.5] |
| Size of the reference QT | reference QT 424–608 ms | 278 | wavedet, ecg-kit 1.0 (original MATLAB code) | 277 | +4.0 [+4.0, +6.0] | 8.9 [5.9, 11.9] | 19.6 [16.0, 22.9] |
| Size of the reference QT | reference QT 424–608 ms | 278 | NeuroKit2 0.3.0 ecg_delineate, dwt | 273 | +48.0 [+44.0, +58.0] | 41.5 [32.6, 50.4] | 64.0 [60.1, 67.6] |
| Size of the reference QT | reference QT 424–608 ms | 278 | ECGDeli, precomputed by PTB-XL+ (Pilia et al.) | 264 | +42.0 [+22.0, +57.0] | 65.2 [53.4, 72.6] | 66.5 [61.3, 71.2] |

**Figure.** The QT error against the size of the reference QT: the records in 5 equal-count bins of their reference QT (x: the bin's median), per main method the robust bias (left) and the pooled RMS (right) of the QT error (ms; method − reference) with their 95 % record-bootstrap intervals (bars). ![QT error against the reference QT](figures/strata_qt.png)

LaTeX: [strata.tex](strata.tex).
