# Delineation: LUDB, across leads (cardiologists): strata

Appendix of [the report](report.md).

Per stratum of records and main method: the records of the stratum and those scored, the robust bias and robust SD of the per-record median errors and the pooled RMS, each with its 95 % record-bootstrap interval (B = 4000). The labels (diagnoses, SCP codes) and the reference's own heart rate and QRS duration only group the records; they select or tune nothing. A record can be in several strata. P-wave metrics (P onset, P peak, P end, PR, P duration) leave out the 10 records with atrial fibrillation or flutter (no P wave), and that stratum shows the other points only. Small strata are indicative only. Never bold.

- Heart rate (from the reference beats): heart rate < 60 bpm (28 records); heart rate 60–100 bpm (71 records); heart rate > 100 bpm (1 record); heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) (92 records); heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) (8 records)
- Wide QRS and bundle branch block: diagnosis: complete LBBB or RBBB, or intraventricular conduction delay (6 records); reference QRS ≥ 120 ms (across leads) (62 records); neither (reference QRS < 120 ms, no such diagnosis) (36 records)
- Rhythm and pacing: diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) (10 records); diagnosis: pacing (paced) (7 records); all scored records (100 records)
- Size of the reference QT (equal-count bins of the records' reference QT): reference QT 334–398 ms (20 records); reference QT 398–421 ms (20 records); reference QT 421–438 ms (20 records); reference QT 438–476 ms (20 records); reference QT 476–568 ms (20 records)

## P onset

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 28 | Per-beat median (OSET) | 27 | +12.0 [+10.0, +16.0] | 3.0 [3.0, 14.8] | 30.1 [21.5, 38.6] |
| Heart rate | heart rate < 60 bpm | 28 | Bayesian fusion, 12SL-trained (OSET) | 27 | +16.0 [+14.0, +19.0] | 3.0 [1.5, 11.9] | 32.4 [24.0, 41.0] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet reimplementation (OSET) | 27 | +0.0 [-2.0, +10.0] | 5.9 [3.0, 17.8] | 25.7 [14.5, 35.7] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet, ecg-kit 1.0 (original MATLAB code) | 27 | -1.0 [-2.0, +2.0] | 4.4 [1.5, 10.4] | 26.4 [14.9, 35.8] |
| Heart rate | heart rate < 60 bpm | 28 | NeuroKit2 0.3.0 ecg_delineate, dwt | 27 | +6.0 [+5.0, +12.0] | 3.0 [1.5, 11.9] | 31.8 [21.6, 41.1] |
| Heart rate | heart rate 60–100 bpm | 62 | Per-beat median (OSET) | 58 | +12.5 [+12.0, +14.5] | 6.7 [3.7, 8.9] | 23.3 [20.2, 26.9] |
| Heart rate | heart rate 60–100 bpm | 62 | Bayesian fusion, 12SL-trained (OSET) | 58 | +17.5 [+15.5, +19.0] | 5.2 [3.0, 8.2] | 26.4 [23.5, 29.8] |
| Heart rate | heart rate 60–100 bpm | 62 | wavedet reimplementation (OSET) | 57 | +4.0 [+2.0, +6.0] | 5.9 [4.4, 10.4] | 17.7 [14.8, 20.8] |
| Heart rate | heart rate 60–100 bpm | 62 | wavedet, ecg-kit 1.0 (original MATLAB code) | 59 | +1.0 [+0.0, +4.0] | 5.9 [3.0, 8.9] | 18.4 [15.0, 22.2] |
| Heart rate | heart rate 60–100 bpm | 62 | NeuroKit2 0.3.0 ecg_delineate, dwt | 59 | +14.0 [+12.0, +18.0] | 8.9 [5.9, 11.9] | 26.9 [23.3, 30.4] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 85 | Per-beat median (OSET) | 80 | +12.5 [+12.0, +14.0] | 5.2 [3.0, 8.2] | 25.3 [21.7, 29.3] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 85 | Bayesian fusion, 12SL-trained (OSET) | 80 | +16.5 [+15.5, +18.0] | 4.4 [3.0, 6.7] | 28.1 [24.8, 32.0] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 85 | wavedet reimplementation (OSET) | 79 | +3.0 [+2.0, +6.0] | 7.4 [5.9, 11.9] | 20.1 [15.9, 24.7] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 85 | wavedet, ecg-kit 1.0 (original MATLAB code) | 81 | +1.0 [+0.0, +2.0] | 5.9 [4.4, 8.9] | 21.0 [16.7, 25.4] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 85 | NeuroKit2 0.3.0 ecg_delineate, dwt | 81 | +12.0 [+10.0, +16.0] | 8.9 [5.9, 13.3] | 27.7 [23.9, 31.8] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 5 | Per-beat median (OSET) | 5 | +11.0 [+8.0, +20.0] | 4.4 [0.0, 4.4] | 24.7 [13.9, 32.3] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 5 | Bayesian fusion, 12SL-trained (OSET) | 5 | +15.0 [+12.0, +26.0] | 4.4 [0.0, 7.4] | 27.8 [18.5, 34.2] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 5 | wavedet reimplementation (OSET) | 5 | +3.0 [-2.0, +22.0] | 7.4 [0.0, 7.4] | 20.4 [11.8, 25.7] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 5 | wavedet, ecg-kit 1.0 (original MATLAB code) | 5 | +0.0 [-4.0, +20.0] | 3.0 [0.0, 7.4] | 16.9 [8.0, 22.3] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 5 | NeuroKit2 0.3.0 ecg_delineate, dwt | 5 | +10.0 [+8.0, +44.0] | 3.0 [0.0, 23.7] | 33.5 [16.1, 44.0] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 3 | Per-beat median (OSET) | 3 | +12.0 [+8.0, +12.0] | 0.0 [0.0, 0.0] | 16.8 [13.9, 19.1] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 3 | Bayesian fusion, 12SL-trained (OSET) | 3 | +14.0 [+13.0, +14.0] | 0.0 [0.0, 0.0] | 19.0 [15.8, 20.7] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 3 | wavedet reimplementation (OSET) | 3 | -4.0 [-4.0, -2.0] | 0.0 [0.0, 0.0] | 8.7 [5.3, 10.1] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 3 | wavedet, ecg-kit 1.0 (original MATLAB code) | 3 | +1.0 [-2.0, +5.0] | 4.4 [0.0, 4.4] | 10.1 [4.8, 13.5] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 3 | NeuroKit2 0.3.0 ecg_delineate, dwt | 3 | +7.0 [+4.0, +10.0] | 4.4 [0.0, 4.4] | 14.3 [7.7, 17.9] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 54 | Per-beat median (OSET) | 49 | +14.0 [+12.0, +17.0] | 5.9 [3.0, 11.9] | 28.5 [23.5, 33.7] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 54 | Bayesian fusion, 12SL-trained (OSET) | 49 | +18.0 [+16.0, +21.0] | 5.9 [3.0, 10.4] | 31.3 [26.6, 36.3] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 54 | wavedet reimplementation (OSET) | 48 | +4.0 [+3.0, +8.5] | 8.9 [5.9, 14.8] | 23.5 [17.8, 29.5] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 54 | wavedet, ecg-kit 1.0 (original MATLAB code) | 50 | +2.0 [+1.0, +6.5] | 8.9 [5.2, 12.6] | 24.4 [18.4, 30.4] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 54 | NeuroKit2 0.3.0 ecg_delineate, dwt | 50 | +16.0 [+12.0, +24.0] | 14.8 [8.9, 17.0] | 32.0 [26.9, 36.8] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 35 | Per-beat median (OSET) | 35 | +12.0 [+9.0, +13.0] | 5.9 [3.0, 7.4] | 20.0 [17.1, 23.0] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 35 | Bayesian fusion, 12SL-trained (OSET) | 35 | +15.0 [+14.0, +17.0] | 4.4 [3.0, 5.9] | 23.2 [20.3, 26.1] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 35 | wavedet reimplementation (OSET) | 35 | +2.0 [+0.0, +5.0] | 5.9 [3.0, 7.4] | 14.6 [11.7, 17.5] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 35 | wavedet, ecg-kit 1.0 (original MATLAB code) | 35 | +0.0 [-2.0, +1.0] | 3.0 [1.5, 5.9] | 14.7 [11.6, 17.7] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 35 | NeuroKit2 0.3.0 ecg_delineate, dwt | 35 | +9.0 [+8.0, +12.0] | 5.9 [3.0, 8.9] | 22.2 [17.6, 27.0] |
| Rhythm and pacing | diagnosis: pacing (paced) | 4 | Per-beat median (OSET) | 0 | – | – | – |
| Rhythm and pacing | diagnosis: pacing (paced) | 4 | Bayesian fusion, 12SL-trained (OSET) | 0 | – | – | – |
| Rhythm and pacing | diagnosis: pacing (paced) | 4 | wavedet reimplementation (OSET) | 0 | – | – | – |
| Rhythm and pacing | diagnosis: pacing (paced) | 4 | wavedet, ecg-kit 1.0 (original MATLAB code) | 0 | – | – | – |
| Rhythm and pacing | diagnosis: pacing (paced) | 4 | NeuroKit2 0.3.0 ecg_delineate, dwt | 0 | – | – | – |
| Rhythm and pacing | all scored records | 90 | Per-beat median (OSET) | 85 | +12.0 [+12.0, +14.0] | 5.9 [3.0, 7.4] | 25.2 [21.9, 29.0] |
| Rhythm and pacing | all scored records | 90 | Bayesian fusion, 12SL-trained (OSET) | 85 | +16.0 [+15.0, +18.0] | 4.4 [3.0, 7.4] | 28.1 [24.9, 31.7] |
| Rhythm and pacing | all scored records | 90 | wavedet reimplementation (OSET) | 84 | +3.0 [+2.0, +5.0] | 7.4 [5.9, 10.4] | 20.1 [16.2, 24.3] |
| Rhythm and pacing | all scored records | 90 | wavedet, ecg-kit 1.0 (original MATLAB code) | 86 | +1.0 [+0.0, +2.0] | 5.9 [4.4, 8.2] | 20.7 [16.6, 24.9] |
| Rhythm and pacing | all scored records | 90 | NeuroKit2 0.3.0 ecg_delineate, dwt | 86 | +12.0 [+10.0, +16.0] | 8.9 [5.9, 12.6] | 28.3 [24.6, 31.9] |
| Size of the reference QT | reference QT 334–398 ms | 19 | Per-beat median (OSET) | 19 | +11.0 [+8.0, +12.0] | 4.4 [1.5, 5.9] | 17.8 [14.3, 21.4] |
| Size of the reference QT | reference QT 334–398 ms | 19 | Bayesian fusion, 12SL-trained (OSET) | 19 | +14.0 [+13.0, +18.0] | 3.0 [1.5, 5.9] | 21.5 [18.0, 24.9] |
| Size of the reference QT | reference QT 334–398 ms | 19 | wavedet reimplementation (OSET) | 18 | +3.0 [-2.0, +5.5] | 4.4 [1.5, 8.2] | 14.3 [10.4, 17.9] |
| Size of the reference QT | reference QT 334–398 ms | 19 | wavedet, ecg-kit 1.0 (original MATLAB code) | 19 | +1.0 [-2.0, +4.0] | 5.9 [3.0, 8.9] | 17.8 [10.8, 25.1] |
| Size of the reference QT | reference QT 334–398 ms | 19 | NeuroKit2 0.3.0 ecg_delineate, dwt | 19 | +10.0 [+8.0, +18.0] | 5.9 [3.0, 11.9] | 22.3 [17.2, 27.4] |
| Size of the reference QT | reference QT 398–421 ms | 18 | Per-beat median (OSET) | 18 | +12.0 [+9.5, +16.0] | 5.9 [2.2, 11.1] | 19.6 [15.8, 23.3] |
| Size of the reference QT | reference QT 398–421 ms | 18 | Bayesian fusion, 12SL-trained (OSET) | 18 | +16.0 [+13.5, +20.0] | 5.9 [2.2, 8.9] | 22.9 [19.3, 26.7] |
| Size of the reference QT | reference QT 398–421 ms | 18 | wavedet reimplementation (OSET) | 18 | +1.0 [-2.0, +8.0] | 7.4 [3.0, 11.9] | 13.5 [9.5, 17.3] |
| Size of the reference QT | reference QT 398–421 ms | 18 | wavedet, ecg-kit 1.0 (original MATLAB code) | 18 | +1.5 [-0.5, +8.0] | 5.9 [2.2, 11.9] | 14.3 [10.7, 17.8] |
| Size of the reference QT | reference QT 398–421 ms | 18 | NeuroKit2 0.3.0 ecg_delineate, dwt | 18 | +14.0 [+8.0, +19.5] | 9.6 [4.4, 14.1] | 28.2 [19.3, 36.1] |
| Size of the reference QT | reference QT 421–438 ms | 18 | Per-beat median (OSET) | 17 | +14.0 [+10.0, +19.0] | 7.4 [3.0, 13.3] | 29.5 [21.5, 37.3] |
| Size of the reference QT | reference QT 421–438 ms | 18 | Bayesian fusion, 12SL-trained (OSET) | 17 | +18.0 [+14.0, +21.0] | 5.9 [3.0, 11.9] | 32.1 [24.5, 39.5] |
| Size of the reference QT | reference QT 421–438 ms | 18 | wavedet reimplementation (OSET) | 17 | +3.0 [+0.0, +8.0] | 7.4 [1.5, 11.9] | 23.0 [15.4, 29.6] |
| Size of the reference QT | reference QT 421–438 ms | 18 | wavedet, ecg-kit 1.0 (original MATLAB code) | 18 | +0.0 [-2.5, +5.0] | 5.2 [2.2, 11.9] | 21.4 [14.3, 29.2] |
| Size of the reference QT | reference QT 421–438 ms | 18 | NeuroKit2 0.3.0 ecg_delineate, dwt | 18 | +12.0 [+8.5, +20.0] | 5.9 [3.0, 12.6] | 31.9 [23.5, 39.0] |
| Size of the reference QT | reference QT 438–476 ms | 20 | Per-beat median (OSET) | 20 | +14.5 [+12.5, +17.0] | 3.7 [1.5, 10.4] | 24.0 [19.9, 28.0] |
| Size of the reference QT | reference QT 438–476 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | +18.5 [+15.5, +21.5] | 5.9 [2.2, 10.4] | 26.5 [22.9, 29.8] |
| Size of the reference QT | reference QT 438–476 ms | 20 | wavedet reimplementation (OSET) | 20 | +3.5 [+0.0, +9.0] | 8.2 [3.7, 12.6] | 15.8 [12.3, 18.9] |
| Size of the reference QT | reference QT 438–476 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | +1.5 [-1.5, +4.0] | 5.2 [2.2, 10.4] | 19.7 [13.8, 26.1] |
| Size of the reference QT | reference QT 438–476 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | +11.0 [+7.0, +17.0] | 8.9 [3.7, 17.0] | 23.5 [18.5, 27.7] |
| Size of the reference QT | reference QT 476–568 ms | 15 | Per-beat median (OSET) | 11 | +31.0 [+12.0, +34.0] | 10.4 [1.5, 31.1] | 38.7 [26.1, 52.0] |
| Size of the reference QT | reference QT 476–568 ms | 15 | Bayesian fusion, 12SL-trained (OSET) | 11 | +33.0 [+14.0, +42.0] | 13.3 [3.0, 32.6] | 41.8 [29.2, 55.1] |
| Size of the reference QT | reference QT 476–568 ms | 15 | wavedet reimplementation (OSET) | 11 | +17.0 [-3.0, +30.0] | 19.3 [1.5, 37.1] | 35.7 [19.7, 49.9] |
| Size of the reference QT | reference QT 476–568 ms | 15 | wavedet, ecg-kit 1.0 (original MATLAB code) | 11 | +8.0 [+0.0, +16.0] | 11.9 [0.0, 23.7] | 34.1 [14.8, 49.8] |
| Size of the reference QT | reference QT 476–568 ms | 15 | NeuroKit2 0.3.0 ecg_delineate, dwt | 11 | +28.0 [+9.0, +36.0] | 14.8 [1.5, 29.7] | 39.0 [24.5, 52.7] |

## P end

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 28 | Per-beat median (OSET) | 27 | -9.0 [-12.0, -6.0] | 8.9 [3.0, 11.9] | 14.0 [10.3, 17.7] |
| Heart rate | heart rate < 60 bpm | 28 | Bayesian fusion, 12SL-trained (OSET) | 27 | -4.0 [-6.0, +0.0] | 8.9 [3.0, 11.9] | 10.3 [7.1, 13.4] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet reimplementation (OSET) | 27 | -13.0 [-18.0, -10.0] | 10.4 [4.4, 14.8] | 17.6 [13.9, 21.6] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet, ecg-kit 1.0 (original MATLAB code) | 27 | -12.0 [-18.0, -10.0] | 5.9 [3.0, 11.9] | 20.1 [15.0, 25.3] |
| Heart rate | heart rate < 60 bpm | 28 | NeuroKit2 0.3.0 ecg_delineate, dwt | 27 | -8.0 [-20.0, -2.0] | 11.9 [4.4, 25.2] | 27.6 [18.6, 36.7] |
| Heart rate | heart rate 60–100 bpm | 62 | Per-beat median (OSET) | 58 | -11.0 [-12.0, -8.0] | 7.4 [4.4, 10.4] | 21.7 [15.9, 28.1] |
| Heart rate | heart rate 60–100 bpm | 62 | Bayesian fusion, 12SL-trained (OSET) | 58 | -5.0 [-6.0, -2.0] | 7.4 [4.4, 10.4] | 18.2 [12.1, 25.1] |
| Heart rate | heart rate 60–100 bpm | 62 | wavedet reimplementation (OSET) | 57 | -12.0 [-15.0, -10.0] | 5.9 [4.4, 10.4] | 23.3 [17.1, 29.8] |
| Heart rate | heart rate 60–100 bpm | 62 | wavedet, ecg-kit 1.0 (original MATLAB code) | 59 | -14.0 [-17.0, -12.0] | 7.4 [4.4, 8.9] | 25.5 [19.7, 31.1] |
| Heart rate | heart rate 60–100 bpm | 62 | NeuroKit2 0.3.0 ecg_delineate, dwt | 59 | -13.0 [-18.0, -10.0] | 11.9 [7.4, 16.3] | 27.2 [21.6, 32.6] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 85 | Per-beat median (OSET) | 80 | -10.0 [-12.0, -8.0] | 7.4 [4.4, 10.4] | 20.2 [15.3, 25.9] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 85 | Bayesian fusion, 12SL-trained (OSET) | 80 | -4.5 [-6.0, -2.0] | 6.7 [4.4, 10.4] | 16.8 [11.4, 22.9] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 85 | wavedet reimplementation (OSET) | 79 | -13.0 [-15.0, -10.0] | 7.4 [4.4, 11.9] | 22.3 [17.3, 27.9] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 85 | wavedet, ecg-kit 1.0 (original MATLAB code) | 81 | -14.0 [-16.0, -12.0] | 5.9 [4.4, 8.9] | 24.4 [19.6, 29.3] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 85 | NeuroKit2 0.3.0 ecg_delineate, dwt | 81 | -13.0 [-18.0, -10.0] | 13.3 [8.9, 16.3] | 27.2 [22.4, 31.9] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 5 | Per-beat median (OSET) | 5 | -6.0 [-26.0, +0.0] | 8.9 [0.0, 17.8] | 17.3 [5.2, 25.9] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 5 | Bayesian fusion, 12SL-trained (OSET) | 5 | +0.0 [-19.0, +6.0] | 8.9 [0.0, 17.8] | 14.0 [4.9, 21.0] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 5 | wavedet reimplementation (OSET) | 5 | -10.0 [-27.0, -4.0] | 3.0 [0.0, 11.9] | 18.7 [8.4, 27.0] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 5 | wavedet, ecg-kit 1.0 (original MATLAB code) | 5 | -8.0 [-38.0, -3.0] | 5.9 [0.0, 13.3] | 22.9 [8.5, 35.1] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 5 | NeuroKit2 0.3.0 ecg_delineate, dwt | 5 | -4.0 [-53.0, -2.0] | 3.0 [0.0, 8.9] | 28.1 [5.8, 45.0] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 3 | Per-beat median (OSET) | 3 | -8.0 [-20.0, -6.0] | 3.0 [0.0, 3.0] | 12.7 [7.9, 18.6] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 3 | Bayesian fusion, 12SL-trained (OSET) | 3 | -2.0 [-15.0, +0.0] | 3.0 [0.0, 3.0] | 8.5 [3.4, 13.9] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 3 | wavedet reimplementation (OSET) | 3 | -10.0 [-20.0, -10.0] | 0.0 [0.0, 0.0] | 14.2 [11.6, 18.6] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 3 | wavedet, ecg-kit 1.0 (original MATLAB code) | 3 | -12.0 [-20.0, -10.0] | 3.0 [0.0, 3.0] | 15.8 [10.5, 21.7] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 3 | NeuroKit2 0.3.0 ecg_delineate, dwt | 3 | -19.0 [-41.0, -2.0] | 25.2 [0.0, 25.2] | 29.6 [5.0, 43.0] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 54 | Per-beat median (OSET) | 49 | -12.0 [-18.0, -9.0] | 8.9 [5.9, 13.3] | 24.1 [17.6, 31.5] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 54 | Bayesian fusion, 12SL-trained (OSET) | 49 | -6.0 [-12.0, -3.0] | 8.9 [5.9, 13.3] | 20.5 [13.4, 28.1] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 54 | wavedet reimplementation (OSET) | 48 | -14.0 [-19.0, -11.0] | 10.4 [5.9, 13.3] | 26.3 [19.3, 33.4] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 54 | wavedet, ecg-kit 1.0 (original MATLAB code) | 50 | -17.5 [-20.0, -12.0] | 9.6 [5.9, 13.3] | 29.1 [22.8, 35.3] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 54 | NeuroKit2 0.3.0 ecg_delineate, dwt | 50 | -18.0 [-22.0, -11.0] | 13.3 [9.6, 20.0] | 31.3 [24.8, 37.7] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 35 | Per-beat median (OSET) | 35 | -8.0 [-11.0, -4.0] | 5.9 [3.0, 8.9] | 12.2 [10.0, 14.3] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 35 | Bayesian fusion, 12SL-trained (OSET) | 35 | -2.0 [-5.0, +0.0] | 5.9 [3.0, 8.9] | 8.9 [7.2, 10.6] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 35 | wavedet reimplementation (OSET) | 35 | -10.0 [-13.0, -8.0] | 5.9 [3.0, 8.9] | 14.5 [12.4, 16.4] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 35 | wavedet, ecg-kit 1.0 (original MATLAB code) | 35 | -12.0 [-14.0, -9.0] | 5.9 [3.0, 8.9] | 15.3 [13.3, 17.2] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 35 | NeuroKit2 0.3.0 ecg_delineate, dwt | 35 | -8.0 [-13.0, -4.0] | 8.9 [5.9, 14.8] | 19.1 [14.5, 24.2] |
| Rhythm and pacing | diagnosis: pacing (paced) | 4 | Per-beat median (OSET) | 0 | – | – | – |
| Rhythm and pacing | diagnosis: pacing (paced) | 4 | Bayesian fusion, 12SL-trained (OSET) | 0 | – | – | – |
| Rhythm and pacing | diagnosis: pacing (paced) | 4 | wavedet reimplementation (OSET) | 0 | – | – | – |
| Rhythm and pacing | diagnosis: pacing (paced) | 4 | wavedet, ecg-kit 1.0 (original MATLAB code) | 0 | – | – | – |
| Rhythm and pacing | diagnosis: pacing (paced) | 4 | NeuroKit2 0.3.0 ecg_delineate, dwt | 0 | – | – | – |
| Rhythm and pacing | all scored records | 90 | Per-beat median (OSET) | 85 | -10.0 [-12.0, -8.0] | 7.4 [4.4, 10.4] | 19.9 [15.4, 25.4] |
| Rhythm and pacing | all scored records | 90 | Bayesian fusion, 12SL-trained (OSET) | 85 | -4.0 [-6.0, -2.0] | 7.4 [4.4, 10.4] | 16.5 [11.6, 22.3] |
| Rhythm and pacing | all scored records | 90 | wavedet reimplementation (OSET) | 84 | -12.0 [-14.0, -10.0] | 5.9 [4.4, 10.4] | 22.0 [17.1, 27.0] |
| Rhythm and pacing | all scored records | 90 | wavedet, ecg-kit 1.0 (original MATLAB code) | 86 | -13.0 [-15.0, -12.0] | 7.4 [4.4, 8.9] | 24.3 [19.8, 28.9] |
| Rhythm and pacing | all scored records | 90 | NeuroKit2 0.3.0 ecg_delineate, dwt | 86 | -13.0 [-17.5, -10.0] | 13.3 [9.6, 17.0] | 27.3 [22.6, 32.0] |
| Size of the reference QT | reference QT 334–398 ms | 19 | Per-beat median (OSET) | 19 | -6.0 [-10.0, -4.0] | 3.0 [1.5, 8.9] | 12.8 [8.8, 16.9] |
| Size of the reference QT | reference QT 334–398 ms | 19 | Bayesian fusion, 12SL-trained (OSET) | 19 | +0.0 [-4.0, +2.0] | 5.9 [3.0, 8.9] | 9.6 [6.0, 13.2] |
| Size of the reference QT | reference QT 334–398 ms | 19 | wavedet reimplementation (OSET) | 18 | -10.0 [-13.0, -6.0] | 5.9 [2.2, 8.9] | 13.7 [10.6, 16.9] |
| Size of the reference QT | reference QT 334–398 ms | 19 | wavedet, ecg-kit 1.0 (original MATLAB code) | 19 | -12.0 [-14.0, -8.0] | 5.9 [1.5, 11.9] | 18.8 [12.4, 26.3] |
| Size of the reference QT | reference QT 334–398 ms | 19 | NeuroKit2 0.3.0 ecg_delineate, dwt | 19 | -8.0 [-13.0, -4.0] | 7.4 [3.0, 11.9] | 16.7 [10.9, 22.6] |
| Size of the reference QT | reference QT 398–421 ms | 18 | Per-beat median (OSET) | 18 | -10.5 [-14.5, -7.0] | 6.7 [2.2, 10.4] | 16.4 [12.9, 19.3] |
| Size of the reference QT | reference QT 398–421 ms | 18 | Bayesian fusion, 12SL-trained (OSET) | 18 | -5.0 [-8.5, -2.0] | 5.9 [1.5, 9.6] | 12.5 [9.3, 15.3] |
| Size of the reference QT | reference QT 398–421 ms | 18 | wavedet reimplementation (OSET) | 18 | -14.0 [-17.0, -10.0] | 5.9 [3.0, 11.1] | 24.3 [15.8, 34.1] |
| Size of the reference QT | reference QT 398–421 ms | 18 | wavedet, ecg-kit 1.0 (original MATLAB code) | 18 | -15.0 [-19.0, -11.0] | 7.4 [3.0, 10.4] | 23.9 [16.3, 33.2] |
| Size of the reference QT | reference QT 398–421 ms | 18 | NeuroKit2 0.3.0 ecg_delineate, dwt | 18 | -8.0 [-16.0, -4.0] | 8.9 [3.7, 17.8] | 24.5 [16.4, 32.6] |
| Size of the reference QT | reference QT 421–438 ms | 18 | Per-beat median (OSET) | 17 | -8.0 [-18.0, -6.0] | 8.9 [3.0, 16.3] | 27.6 [11.8, 42.2] |
| Size of the reference QT | reference QT 421–438 ms | 18 | Bayesian fusion, 12SL-trained (OSET) | 17 | -2.0 [-12.0, +0.0] | 8.9 [3.0, 14.8] | 24.9 [8.1, 39.7] |
| Size of the reference QT | reference QT 421–438 ms | 18 | wavedet reimplementation (OSET) | 17 | -11.0 [-18.0, -6.0] | 8.9 [3.0, 14.8] | 28.1 [13.2, 42.1] |
| Size of the reference QT | reference QT 421–438 ms | 18 | wavedet, ecg-kit 1.0 (original MATLAB code) | 18 | -16.0 [-24.0, -11.0] | 9.6 [4.4, 19.3] | 32.4 [19.7, 43.7] |
| Size of the reference QT | reference QT 421–438 ms | 18 | NeuroKit2 0.3.0 ecg_delineate, dwt | 18 | -14.0 [-24.5, -7.0] | 15.6 [5.9, 28.2] | 31.4 [18.4, 40.6] |
| Size of the reference QT | reference QT 438–476 ms | 20 | Per-beat median (OSET) | 20 | -12.0 [-16.0, -8.5] | 5.9 [3.0, 14.8] | 21.2 [13.4, 29.1] |
| Size of the reference QT | reference QT 438–476 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | -6.0 [-10.0, -2.5] | 7.4 [3.7, 14.8] | 17.5 [9.5, 25.1] |
| Size of the reference QT | reference QT 438–476 ms | 20 | wavedet reimplementation (OSET) | 20 | -14.0 [-21.0, -10.0] | 8.2 [3.0, 16.3] | 22.1 [15.1, 28.8] |
| Size of the reference QT | reference QT 438–476 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -12.0 [-20.0, -10.0] | 5.9 [1.5, 13.3] | 23.3 [16.3, 29.8] |
| Size of the reference QT | reference QT 438–476 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -18.0 [-24.0, -10.0] | 13.3 [5.9, 25.2] | 33.4 [21.1, 45.0] |
| Size of the reference QT | reference QT 476–568 ms | 15 | Per-beat median (OSET) | 11 | -20.0 [-23.0, -8.0] | 5.9 [1.5, 17.8] | 20.8 [16.1, 25.3] |
| Size of the reference QT | reference QT 476–568 ms | 15 | Bayesian fusion, 12SL-trained (OSET) | 11 | -14.0 [-17.0, -2.0] | 5.9 [1.5, 17.8] | 15.6 [11.4, 19.6] |
| Size of the reference QT | reference QT 476–568 ms | 15 | wavedet reimplementation (OSET) | 11 | -18.0 [-23.0, -10.0] | 11.9 [1.5, 16.3] | 19.8 [16.0, 23.5] |
| Size of the reference QT | reference QT 476–568 ms | 15 | wavedet, ecg-kit 1.0 (original MATLAB code) | 11 | -14.0 [-22.0, -10.0] | 7.4 [1.5, 13.3] | 19.9 [16.3, 23.5] |
| Size of the reference QT | reference QT 476–568 ms | 15 | NeuroKit2 0.3.0 ecg_delineate, dwt | 11 | -23.0 [-34.0, -18.0] | 7.4 [1.5, 19.3] | 30.6 [22.7, 39.2] |

## QRS onset

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 28 | Per-beat median (OSET) | 28 | +10.0 [+7.0, +12.0] | 5.9 [3.0, 8.2] | 13.6 [11.1, 16.2] |
| Heart rate | heart rate < 60 bpm | 28 | Bayesian fusion, 12SL-trained (OSET) | 28 | +14.0 [+11.0, +16.0] | 5.9 [3.0, 7.4] | 16.3 [14.0, 18.9] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet reimplementation (OSET) | 28 | +5.0 [+2.0, +7.5] | 4.4 [3.0, 7.4] | 9.6 [7.1, 12.2] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet, ecg-kit 1.0 (original MATLAB code) | 28 | +5.0 [+2.0, +6.0] | 4.4 [2.2, 6.7] | 10.0 [7.8, 12.5] |
| Heart rate | heart rate < 60 bpm | 28 | NeuroKit2 0.3.0 ecg_delineate, dwt | 28 | -67.0 [-75.0, -49.0] | 20.0 [8.9, 48.9] | 71.1 [60.2, 82.1] |
| Heart rate | heart rate 60–100 bpm | 71 | Per-beat median (OSET) | 71 | +10.0 [+8.0, +12.0] | 5.9 [4.4, 7.4] | 14.9 [13.5, 16.1] |
| Heart rate | heart rate 60–100 bpm | 71 | Bayesian fusion, 12SL-trained (OSET) | 71 | +15.0 [+14.0, +18.0] | 7.4 [4.4, 7.4] | 18.8 [17.2, 20.5] |
| Heart rate | heart rate 60–100 bpm | 71 | wavedet reimplementation (OSET) | 71 | +6.0 [+4.0, +8.0] | 5.9 [4.4, 8.9] | 12.2 [10.4, 14.1] |
| Heart rate | heart rate 60–100 bpm | 71 | wavedet, ecg-kit 1.0 (original MATLAB code) | 71 | +6.0 [+4.0, +8.0] | 5.9 [4.4, 8.9] | 12.2 [10.6, 13.8] |
| Heart rate | heart rate 60–100 bpm | 71 | NeuroKit2 0.3.0 ecg_delineate, dwt | 71 | -40.0 [-52.0, -31.0] | 38.5 [25.2, 48.9] | 55.2 [49.7, 60.5] |
| Heart rate | heart rate > 100 bpm | 1 | Per-beat median (OSET) | 1 | +16.0 | – | 19.1 |
| Heart rate | heart rate > 100 bpm | 1 | Bayesian fusion, 12SL-trained (OSET) | 1 | +18.0 | – | 20.6 |
| Heart rate | heart rate > 100 bpm | 1 | wavedet reimplementation (OSET) | 1 | +4.0 | – | 12.5 |
| Heart rate | heart rate > 100 bpm | 1 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1 | +3.0 | – | 13.1 |
| Heart rate | heart rate > 100 bpm | 1 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1 | -69.0 | – | 66.4 |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | Per-beat median (OSET) | 92 | +10.0 [+9.0, +12.0] | 5.9 [3.7, 6.7] | 14.9 [13.7, 16.1] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | Bayesian fusion, 12SL-trained (OSET) | 92 | +14.0 [+14.0, +16.0] | 5.9 [4.4, 7.4] | 18.4 [17.0, 19.9] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | wavedet reimplementation (OSET) | 92 | +6.0 [+4.0, +7.0] | 5.9 [4.4, 7.4] | 11.6 [10.0, 13.4] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | wavedet, ecg-kit 1.0 (original MATLAB code) | 92 | +6.0 [+4.0, +6.0] | 5.9 [3.7, 6.7] | 11.8 [10.3, 13.4] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | NeuroKit2 0.3.0 ecg_delineate, dwt | 92 | -48.0 [-59.5, -36.0] | 40.8 [28.2, 48.9] | 60.1 [54.6, 65.5] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | Per-beat median (OSET) | 8 | +11.0 [+3.0, +16.0] | 6.7 [0.0, 11.9] | 12.9 [8.9, 16.1] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | Bayesian fusion, 12SL-trained (OSET) | 8 | +18.0 [+10.0, +19.0] | 3.7 [0.0, 7.4] | 17.6 [13.8, 20.6] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | wavedet reimplementation (OSET) | 8 | +6.0 [-1.0, +13.5] | 9.6 [0.7, 14.1] | 11.9 [7.8, 15.4] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | wavedet, ecg-kit 1.0 (original MATLAB code) | 8 | +5.5 [-2.0, +8.0] | 6.7 [0.0, 11.9] | 11.2 [8.8, 13.2] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | NeuroKit2 0.3.0 ecg_delineate, dwt | 8 | -59.0 [-67.0, -18.5] | 13.3 [1.5, 48.9] | 54.7 [40.6, 65.0] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 6 | Per-beat median (OSET) | 6 | +10.0 [+8.0, +18.5] | 3.0 [0.0, 8.2] | 13.1 [9.0, 17.3] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 6 | Bayesian fusion, 12SL-trained (OSET) | 6 | +14.0 [+10.0, +23.5] | 5.9 [0.0, 10.4] | 16.6 [11.3, 22.1] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 6 | wavedet reimplementation (OSET) | 6 | +6.0 [-1.0, +13.5] | 5.2 [0.0, 12.6] | 10.1 [6.7, 13.6] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 6 | wavedet, ecg-kit 1.0 (original MATLAB code) | 6 | +3.0 [-1.0, +12.5] | 5.2 [0.0, 10.4] | 10.8 [6.4, 15.0] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 6 | NeuroKit2 0.3.0 ecg_delineate, dwt | 6 | -56.0 [-100.0, +30.0] | 65.2 [0.0, 115.6] | 70.4 [44.6, 97.5] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | Per-beat median (OSET) | 62 | +12.0 [+10.0, +13.0] | 5.9 [3.7, 8.9] | 16.3 [14.8, 17.8] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | Bayesian fusion, 12SL-trained (OSET) | 62 | +17.0 [+16.0, +18.0] | 4.4 [3.0, 7.4] | 20.1 [18.4, 22.0] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | wavedet reimplementation (OSET) | 62 | +8.0 [+6.0, +10.0] | 5.9 [3.7, 8.2] | 13.4 [11.5, 15.4] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | wavedet, ecg-kit 1.0 (original MATLAB code) | 62 | +6.5 [+6.0, +8.0] | 5.2 [3.0, 8.2] | 13.6 [11.9, 15.3] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | NeuroKit2 0.3.0 ecg_delineate, dwt | 62 | -35.5 [-55.0, -20.0] | 43.7 [31.1, 51.9] | 58.2 [50.6, 65.5] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 36 | Per-beat median (OSET) | 36 | +8.5 [+7.5, +10.0] | 3.7 [1.5, 5.9] | 11.7 [10.5, 12.8] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 36 | Bayesian fusion, 12SL-trained (OSET) | 36 | +12.0 [+10.5, +14.0] | 3.0 [1.5, 5.9] | 15.1 [13.7, 16.6] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 36 | wavedet reimplementation (OSET) | 36 | +4.0 [+1.0, +5.0] | 5.9 [3.0, 5.9] | 8.1 [6.6, 10.0] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 36 | wavedet, ecg-kit 1.0 (original MATLAB code) | 36 | +2.5 [+2.0, +4.0] | 3.7 [2.2, 5.9] | 7.9 [6.8, 8.9] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 36 | NeuroKit2 0.3.0 ecg_delineate, dwt | 36 | -59.5 [-68.0, -45.0] | 24.5 [14.1, 38.5] | 61.4 [54.4, 68.0] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | Per-beat median (OSET) | 10 | +13.0 [-2.5, +18.0] | 8.9 [1.5, 23.7] | 19.0 [15.4, 21.9] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | Bayesian fusion, 12SL-trained (OSET) | 10 | +15.0 [+0.0, +22.5] | 11.9 [3.0, 31.1] | 22.5 [16.6, 29.4] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | wavedet reimplementation (OSET) | 10 | +8.0 [-4.0, +21.5] | 16.3 [3.0, 26.7] | 19.2 [13.5, 25.3] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | wavedet, ecg-kit 1.0 (original MATLAB code) | 10 | +6.0 [-4.0, +18.0] | 13.3 [3.7, 26.7] | 18.1 [13.1, 23.2] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | NeuroKit2 0.3.0 ecg_delineate, dwt | 10 | -40.0 [-64.0, +0.0] | 37.1 [5.2, 62.3] | 56.0 [44.5, 63.4] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | Per-beat median (OSET) | 7 | -23.0 [-24.0, -15.0] | 1.5 [0.0, 13.3] | 22.4 [19.8, 24.1] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | Bayesian fusion, 12SL-trained (OSET) | 7 | -11.0 [-14.0, -9.0] | 3.0 [0.0, 8.9] | 15.5 [12.2, 18.6] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | wavedet reimplementation (OSET) | 7 | -9.0 [-12.0, -4.0] | 4.4 [0.0, 13.3] | 18.9 [12.5, 25.7] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | wavedet, ecg-kit 1.0 (original MATLAB code) | 7 | -12.0 [-15.0, -6.0] | 5.9 [0.0, 17.8] | 19.2 [14.2, 25.0] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | NeuroKit2 0.3.0 ecg_delineate, dwt | 7 | -28.0 [-48.0, -19.0] | 13.3 [0.0, 29.7] | 52.3 [37.7, 63.6] |
| Rhythm and pacing | all scored records | 100 | Per-beat median (OSET) | 100 | +10.0 [+8.5, +12.0] | 5.9 [4.4, 7.4] | 14.7 [13.5, 15.8] |
| Rhythm and pacing | all scored records | 100 | Bayesian fusion, 12SL-trained (OSET) | 100 | +14.0 [+14.0, +16.5] | 5.9 [4.4, 7.4] | 18.3 [17.0, 19.7] |
| Rhythm and pacing | all scored records | 100 | wavedet reimplementation (OSET) | 100 | +6.0 [+4.0, +7.5] | 5.9 [4.4, 7.4] | 11.7 [10.2, 13.3] |
| Rhythm and pacing | all scored records | 100 | wavedet, ecg-kit 1.0 (original MATLAB code) | 100 | +6.0 [+4.0, +6.0] | 5.9 [4.4, 6.7] | 11.7 [10.4, 13.1] |
| Rhythm and pacing | all scored records | 100 | NeuroKit2 0.3.0 ecg_delineate, dwt | 100 | -50.0 [-60.0, -36.0] | 37.1 [25.9, 47.4] | 59.5 [54.4, 64.6] |
| Size of the reference QT | reference QT 334–398 ms | 20 | Per-beat median (OSET) | 20 | +12.0 [+8.0, +13.5] | 5.2 [1.5, 6.7] | 13.1 [11.3, 14.8] |
| Size of the reference QT | reference QT 334–398 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | +16.0 [+13.0, +18.0] | 3.0 [1.5, 5.9] | 17.2 [15.5, 18.7] |
| Size of the reference QT | reference QT 334–398 ms | 20 | wavedet reimplementation (OSET) | 20 | +5.5 [+4.0, +8.5] | 4.4 [1.5, 6.7] | 9.6 [7.9, 11.4] |
| Size of the reference QT | reference QT 334–398 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | +6.0 [+2.5, +8.0] | 3.7 [2.2, 5.9] | 9.5 [7.9, 11.1] |
| Size of the reference QT | reference QT 334–398 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -37.0 [-55.0, -11.5] | 40.8 [16.3, 53.4] | 52.0 [41.8, 60.7] |
| Size of the reference QT | reference QT 398–421 ms | 20 | Per-beat median (OSET) | 20 | +9.5 [+7.0, +11.5] | 5.2 [1.5, 8.9] | 14.1 [11.5, 16.6] |
| Size of the reference QT | reference QT 398–421 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | +13.5 [+10.0, +16.5] | 5.2 [2.2, 9.6] | 16.6 [14.1, 19.1] |
| Size of the reference QT | reference QT 398–421 ms | 20 | wavedet reimplementation (OSET) | 20 | +3.5 [+0.0, +6.5] | 5.2 [1.5, 7.4] | 9.0 [6.9, 10.9] |
| Size of the reference QT | reference QT 398–421 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | +3.0 [+2.0, +5.0] | 4.4 [1.5, 6.7] | 10.0 [7.4, 12.4] |
| Size of the reference QT | reference QT 398–421 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -64.0 [-68.0, -45.5] | 17.8 [5.9, 46.7] | 60.4 [51.4, 68.2] |
| Size of the reference QT | reference QT 421–438 ms | 20 | Per-beat median (OSET) | 20 | +10.0 [+7.5, +14.0] | 5.9 [3.0, 10.4] | 14.1 [11.1, 17.2] |
| Size of the reference QT | reference QT 421–438 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | +14.0 [+11.5, +20.0] | 8.9 [3.0, 11.9] | 18.7 [15.3, 21.8] |
| Size of the reference QT | reference QT 421–438 ms | 20 | wavedet reimplementation (OSET) | 20 | +6.0 [+2.0, +11.0] | 8.2 [3.0, 11.9] | 12.0 [8.8, 14.8] |
| Size of the reference QT | reference QT 421–438 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | +4.0 [+0.5, +8.0] | 6.7 [3.0, 10.4] | 11.8 [9.3, 14.4] |
| Size of the reference QT | reference QT 421–438 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -46.0 [-59.0, -35.0] | 21.5 [9.6, 40.0] | 51.2 [43.1, 57.5] |
| Size of the reference QT | reference QT 438–476 ms | 20 | Per-beat median (OSET) | 20 | +12.0 [+8.5, +14.0] | 5.9 [2.9, 7.4] | 14.4 [12.1, 16.7] |
| Size of the reference QT | reference QT 438–476 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | +16.5 [+14.5, +19.0] | 4.4 [2.2, 5.9] | 19.6 [17.4, 21.9] |
| Size of the reference QT | reference QT 438–476 ms | 20 | wavedet reimplementation (OSET) | 20 | +8.0 [+6.0, +10.0] | 4.4 [1.5, 8.2] | 12.0 [9.5, 14.4] |
| Size of the reference QT | reference QT 438–476 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | +7.0 [+6.0, +10.0] | 4.4 [1.5, 5.9] | 12.2 [9.7, 14.8] |
| Size of the reference QT | reference QT 438–476 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -69.5 [-80.5, -43.0] | 22.2 [8.9, 57.1] | 69.6 [58.7, 78.6] |
| Size of the reference QT | reference QT 476–568 ms | 20 | Per-beat median (OSET) | 20 | +10.0 [+0.0, +12.0] | 11.1 [3.0, 23.7] | 17.7 [15.0, 20.2] |
| Size of the reference QT | reference QT 476–568 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | +14.0 [+4.0, +17.0] | 9.6 [3.0, 22.2] | 19.5 [15.5, 24.4] |
| Size of the reference QT | reference QT 476–568 ms | 20 | wavedet reimplementation (OSET) | 20 | +6.0 [-1.0, +10.0] | 8.9 [4.4, 14.8] | 15.3 [10.1, 20.0] |
| Size of the reference QT | reference QT 476–568 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | +5.0 [-1.0, +8.5] | 8.9 [3.7, 16.3] | 15.0 [10.7, 18.9] |
| Size of the reference QT | reference QT 476–568 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -31.5 [-52.0, -13.0] | 37.1 [13.3, 68.2] | 65.3 [47.2, 82.4] |

## QRS end

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 28 | Per-beat median (OSET) | 28 | -11.5 [-20.0, -8.0] | 9.6 [4.4, 12.6] | 17.7 [15.1, 20.0] |
| Heart rate | heart rate < 60 bpm | 28 | Bayesian fusion, 12SL-trained (OSET) | 28 | -9.5 [-18.0, -6.0] | 9.6 [4.4, 13.3] | 16.3 [13.7, 18.6] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet reimplementation (OSET) | 28 | -8.0 [-14.5, -4.0] | 8.9 [4.4, 12.6] | 15.2 [12.5, 17.7] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet, ecg-kit 1.0 (original MATLAB code) | 28 | -8.0 [-15.0, -4.5] | 9.6 [5.2, 12.6] | 15.0 [12.3, 17.5] |
| Heart rate | heart rate < 60 bpm | 28 | NeuroKit2 0.3.0 ecg_delineate, dwt | 28 | -7.0 [-12.0, -2.0] | 10.4 [5.9, 14.8] | 18.3 [14.3, 22.1] |
| Heart rate | heart rate 60–100 bpm | 71 | Per-beat median (OSET) | 71 | -12.0 [-13.0, -10.0] | 5.9 [4.4, 7.4] | 16.6 [14.6, 18.6] |
| Heart rate | heart rate 60–100 bpm | 71 | Bayesian fusion, 12SL-trained (OSET) | 71 | -10.0 [-12.0, -8.0] | 5.9 [4.4, 8.9] | 15.5 [13.5, 17.6] |
| Heart rate | heart rate 60–100 bpm | 71 | wavedet reimplementation (OSET) | 71 | -6.0 [-8.0, -5.0] | 5.9 [4.4, 8.9] | 13.7 [11.7, 15.8] |
| Heart rate | heart rate 60–100 bpm | 71 | wavedet, ecg-kit 1.0 (original MATLAB code) | 71 | -7.0 [-8.0, -4.0] | 7.4 [4.4, 10.4] | 14.0 [12.1, 16.0] |
| Heart rate | heart rate 60–100 bpm | 71 | NeuroKit2 0.3.0 ecg_delineate, dwt | 71 | -14.0 [-16.0, -12.0] | 8.9 [5.9, 11.9] | 21.2 [18.5, 24.0] |
| Heart rate | heart rate > 100 bpm | 1 | Per-beat median (OSET) | 1 | -11.0 | – | 12.0 |
| Heart rate | heart rate > 100 bpm | 1 | Bayesian fusion, 12SL-trained (OSET) | 1 | -10.0 | – | 10.4 |
| Heart rate | heart rate > 100 bpm | 1 | wavedet reimplementation (OSET) | 1 | -2.0 | – | 6.0 |
| Heart rate | heart rate > 100 bpm | 1 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1 | -2.0 | – | 5.5 |
| Heart rate | heart rate > 100 bpm | 1 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1 | -16.0 | – | 18.0 |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | Per-beat median (OSET) | 92 | -12.0 [-14.0, -10.0] | 5.9 [4.4, 9.6] | 17.3 [15.7, 19.1] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | Bayesian fusion, 12SL-trained (OSET) | 92 | -10.0 [-12.0, -8.0] | 5.9 [5.9, 9.6] | 16.1 [14.4, 17.9] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | wavedet reimplementation (OSET) | 92 | -7.0 [-8.0, -5.0] | 7.4 [5.2, 10.4] | 14.5 [12.7, 16.2] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | wavedet, ecg-kit 1.0 (original MATLAB code) | 92 | -7.0 [-8.5, -5.0] | 7.4 [5.9, 10.4] | 14.4 [12.7, 16.0] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | NeuroKit2 0.3.0 ecg_delineate, dwt | 92 | -12.0 [-15.5, -10.0] | 8.9 [5.9, 11.9] | 21.1 [18.6, 23.6] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | Per-beat median (OSET) | 8 | -6.5 [-12.0, -4.0] | 4.4 [0.0, 7.4] | 11.4 [8.4, 13.7] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | Bayesian fusion, 12SL-trained (OSET) | 8 | -5.5 [-12.0, -2.0] | 5.9 [0.7, 7.4] | 10.9 [7.4, 13.6] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | wavedet reimplementation (OSET) | 8 | -3.0 [-9.0, +3.0] | 8.2 [0.0, 8.9] | 9.6 [5.9, 13.0] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | wavedet, ecg-kit 1.0 (original MATLAB code) | 8 | -4.0 [-9.0, +4.0] | 7.4 [0.0, 10.4] | 12.2 [7.1, 16.4] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | NeuroKit2 0.3.0 ecg_delineate, dwt | 8 | -10.5 [-18.0, +1.0] | 11.9 [0.7, 14.8] | 15.6 [10.0, 19.6] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 6 | Per-beat median (OSET) | 6 | -10.0 [-19.5, -3.0] | 8.2 [0.0, 14.1] | 15.9 [9.3, 22.0] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 6 | Bayesian fusion, 12SL-trained (OSET) | 6 | -8.0 [-17.5, -3.0] | 5.2 [0.0, 11.9] | 14.9 [8.1, 20.6] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 6 | wavedet reimplementation (OSET) | 6 | -5.5 [-16.0, +0.0] | 5.9 [0.0, 13.3] | 14.2 [4.8, 20.4] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 6 | wavedet, ecg-kit 1.0 (original MATLAB code) | 6 | -3.5 [-13.5, +0.5] | 5.9 [0.0, 11.9] | 15.2 [4.9, 20.9] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 6 | NeuroKit2 0.3.0 ecg_delineate, dwt | 6 | -18.0 [-24.0, -12.0] | 8.9 [0.0, 8.9] | 22.5 [18.0, 26.8] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | Per-beat median (OSET) | 62 | -13.5 [-16.0, -11.0] | 6.7 [4.4, 10.4] | 18.7 [16.6, 20.8] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | Bayesian fusion, 12SL-trained (OSET) | 62 | -12.5 [-14.0, -10.5] | 8.2 [5.9, 10.4] | 17.6 [15.5, 19.8] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | wavedet reimplementation (OSET) | 62 | -8.0 [-12.0, -6.0] | 8.2 [5.2, 11.1] | 15.8 [13.6, 18.0] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | wavedet, ecg-kit 1.0 (original MATLAB code) | 62 | -9.0 [-14.0, -7.0] | 8.9 [6.7, 11.1] | 15.9 [13.9, 18.0] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | NeuroKit2 0.3.0 ecg_delineate, dwt | 62 | -16.0 [-20.5, -15.0] | 8.9 [5.9, 11.1] | 23.8 [21.2, 26.7] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 36 | Per-beat median (OSET) | 36 | -8.0 [-10.5, -7.0] | 5.9 [3.0, 7.4] | 13.0 [11.2, 14.8] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 36 | Bayesian fusion, 12SL-trained (OSET) | 36 | -6.0 [-9.0, -5.0] | 5.9 [3.0, 7.4] | 11.5 [9.8, 13.3] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 36 | wavedet reimplementation (OSET) | 36 | -4.0 [-6.0, -2.0] | 5.9 [3.0, 7.4] | 10.0 [8.0, 12.0] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 36 | wavedet, ecg-kit 1.0 (original MATLAB code) | 36 | -4.0 [-6.0, -2.0] | 5.9 [3.0, 7.4] | 10.1 [8.1, 12.0] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 36 | NeuroKit2 0.3.0 ecg_delineate, dwt | 36 | -6.0 [-8.0, -2.5] | 5.9 [3.0, 8.9] | 13.1 [10.0, 16.2] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | Per-beat median (OSET) | 10 | -10.5 [-14.0, -4.0] | 5.9 [0.7, 11.9] | 15.9 [11.3, 21.9] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | Bayesian fusion, 12SL-trained (OSET) | 10 | -9.0 [-13.0, -5.0] | 5.9 [1.5, 11.9] | 15.3 [10.0, 21.6] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | wavedet reimplementation (OSET) | 10 | -6.5 [-12.0, -2.0] | 5.9 [1.5, 12.6] | 14.3 [8.5, 20.5] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | wavedet, ecg-kit 1.0 (original MATLAB code) | 10 | -4.5 [-10.0, -2.0] | 5.2 [1.5, 10.4] | 14.6 [8.5, 20.1] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | NeuroKit2 0.3.0 ecg_delineate, dwt | 10 | -17.0 [-33.0, -12.0] | 10.4 [1.5, 24.5] | 25.2 [18.4, 32.5] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | Per-beat median (OSET) | 7 | -9.0 [-11.0, -5.0] | 4.4 [0.0, 10.4] | 17.5 [11.1, 22.6] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | Bayesian fusion, 12SL-trained (OSET) | 7 | -5.0 [-10.0, +0.0] | 7.4 [0.0, 13.3] | 16.3 [10.4, 21.0] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | wavedet reimplementation (OSET) | 7 | -5.0 [-8.0, -1.0] | 4.4 [0.0, 16.3] | 16.5 [10.3, 21.4] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | wavedet, ecg-kit 1.0 (original MATLAB code) | 7 | -4.0 [-8.0, -3.0] | 1.5 [0.0, 16.3] | 15.7 [10.8, 20.1] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | NeuroKit2 0.3.0 ecg_delineate, dwt | 7 | -26.0 [-33.0, -14.0] | 14.8 [0.0, 14.8] | 33.0 [27.4, 37.3] |
| Rhythm and pacing | all scored records | 100 | Per-beat median (OSET) | 100 | -11.5 [-13.5, -10.0] | 6.7 [4.4, 8.9] | 16.8 [15.2, 18.4] |
| Rhythm and pacing | all scored records | 100 | Bayesian fusion, 12SL-trained (OSET) | 100 | -10.0 [-12.0, -8.0] | 5.9 [5.9, 8.9] | 15.6 [14.0, 17.2] |
| Rhythm and pacing | all scored records | 100 | wavedet reimplementation (OSET) | 100 | -6.5 [-8.0, -5.0] | 6.7 [5.2, 9.6] | 14.0 [12.3, 15.7] |
| Rhythm and pacing | all scored records | 100 | wavedet, ecg-kit 1.0 (original MATLAB code) | 100 | -7.0 [-8.5, -5.0] | 7.4 [5.9, 10.4] | 14.2 [12.6, 15.7] |
| Rhythm and pacing | all scored records | 100 | NeuroKit2 0.3.0 ecg_delineate, dwt | 100 | -12.0 [-15.5, -10.0] | 8.9 [7.4, 11.9] | 20.6 [18.3, 22.9] |
| Size of the reference QT | reference QT 334–398 ms | 20 | Per-beat median (OSET) | 20 | -10.0 [-13.0, -8.5] | 4.4 [2.2, 5.9] | 12.4 [10.7, 13.9] |
| Size of the reference QT | reference QT 334–398 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | -10.0 [-11.0, -6.0] | 5.9 [1.5, 5.9] | 11.2 [9.5, 12.8] |
| Size of the reference QT | reference QT 334–398 ms | 20 | wavedet reimplementation (OSET) | 20 | -3.0 [-6.0, -1.5] | 4.4 [2.2, 8.2] | 9.4 [7.1, 11.7] |
| Size of the reference QT | reference QT 334–398 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -2.5 [-7.5, -2.0] | 5.2 [1.5, 10.4] | 10.6 [8.0, 13.1] |
| Size of the reference QT | reference QT 334–398 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -11.0 [-14.0, -6.0] | 7.4 [1.5, 8.2] | 13.1 [10.6, 15.3] |
| Size of the reference QT | reference QT 398–421 ms | 20 | Per-beat median (OSET) | 20 | -10.0 [-14.0, -6.0] | 5.9 [3.0, 11.9] | 15.3 [12.6, 17.7] |
| Size of the reference QT | reference QT 398–421 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | -8.0 [-13.0, -4.0] | 5.9 [3.0, 11.9] | 14.1 [11.3, 16.6] |
| Size of the reference QT | reference QT 398–421 ms | 20 | wavedet reimplementation (OSET) | 20 | -5.5 [-8.0, -2.0] | 6.7 [3.0, 11.9] | 12.1 [9.3, 14.7] |
| Size of the reference QT | reference QT 398–421 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -6.0 [-10.5, -0.5] | 8.9 [2.2, 11.9] | 12.1 [9.6, 14.4] |
| Size of the reference QT | reference QT 398–421 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -9.0 [-15.0, -6.0] | 9.6 [4.4, 16.3] | 18.3 [13.9, 22.5] |
| Size of the reference QT | reference QT 421–438 ms | 20 | Per-beat median (OSET) | 20 | -13.0 [-16.0, -9.5] | 7.4 [2.2, 13.3] | 17.0 [13.9, 20.1] |
| Size of the reference QT | reference QT 421–438 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | -12.0 [-15.0, -7.5] | 8.9 [3.0, 13.3] | 16.0 [13.0, 19.0] |
| Size of the reference QT | reference QT 421–438 ms | 20 | wavedet reimplementation (OSET) | 20 | -9.5 [-12.0, -6.5] | 6.7 [3.0, 11.9] | 14.6 [11.5, 17.5] |
| Size of the reference QT | reference QT 421–438 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -8.5 [-15.0, -6.0] | 6.7 [2.2, 11.9] | 15.3 [11.9, 18.6] |
| Size of the reference QT | reference QT 421–438 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -11.5 [-18.5, -7.0] | 11.1 [5.2, 15.6] | 20.9 [15.1, 27.0] |
| Size of the reference QT | reference QT 438–476 ms | 20 | Per-beat median (OSET) | 20 | -14.5 [-20.5, -10.0] | 9.6 [3.7, 13.3] | 19.5 [16.0, 23.1] |
| Size of the reference QT | reference QT 438–476 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | -12.5 [-18.5, -8.0] | 9.6 [4.4, 11.9] | 18.3 [14.8, 22.0] |
| Size of the reference QT | reference QT 438–476 ms | 20 | wavedet reimplementation (OSET) | 20 | -11.0 [-17.5, -7.0] | 10.4 [4.4, 13.3] | 16.9 [13.1, 21.0] |
| Size of the reference QT | reference QT 438–476 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -11.5 [-16.0, -7.5] | 8.2 [4.4, 12.6] | 16.4 [12.8, 20.0] |
| Size of the reference QT | reference QT 438–476 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -16.5 [-22.0, -8.5] | 10.4 [3.0, 19.3] | 22.7 [17.8, 27.2] |
| Size of the reference QT | reference QT 476–568 ms | 20 | Per-beat median (OSET) | 20 | -10.0 [-16.0, -7.0] | 7.4 [3.7, 12.6] | 19.8 [14.9, 24.7] |
| Size of the reference QT | reference QT 476–568 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | -7.5 [-14.0, -5.0] | 8.9 [3.0, 13.3] | 18.6 [13.5, 23.4] |
| Size of the reference QT | reference QT 476–568 ms | 20 | wavedet reimplementation (OSET) | 20 | -5.5 [-9.0, -4.0] | 5.2 [2.2, 11.1] | 16.7 [11.8, 21.3] |
| Size of the reference QT | reference QT 476–568 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -5.0 [-9.5, -3.0] | 5.9 [2.2, 12.6] | 16.3 [11.9, 20.5] |
| Size of the reference QT | reference QT 476–568 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -19.0 [-23.0, -13.0] | 10.4 [4.4, 15.6] | 27.1 [22.0, 31.8] |

## T end

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 28 | Per-beat median (OSET) | 28 | -9.5 [-16.0, -5.5] | 9.6 [4.4, 13.3] | 25.2 [18.2, 33.1] |
| Heart rate | heart rate < 60 bpm | 28 | Bayesian fusion, 12SL-trained (OSET) | 28 | -6.0 [-10.0, -2.5] | 6.7 [3.0, 11.1] | 23.6 [16.2, 31.9] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet reimplementation (OSET) | 28 | -8.0 [-11.5, -6.5] | 7.4 [3.0, 12.6] | 23.9 [17.7, 30.6] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet, ecg-kit 1.0 (original MATLAB code) | 28 | -8.0 [-13.0, -5.0] | 8.9 [4.4, 14.1] | 25.0 [18.9, 31.5] |
| Heart rate | heart rate < 60 bpm | 28 | NeuroKit2 0.3.0 ecg_delineate, dwt | 28 | -31.5 [-45.0, -26.5] | 15.6 [5.9, 28.9] | 50.0 [41.0, 58.7] |
| Heart rate | heart rate 60–100 bpm | 71 | Per-beat median (OSET) | 71 | -9.0 [-12.0, -6.0] | 7.4 [5.9, 14.8] | 32.5 [25.3, 39.4] |
| Heart rate | heart rate 60–100 bpm | 71 | Bayesian fusion, 12SL-trained (OSET) | 71 | -6.0 [-10.0, -2.0] | 8.9 [5.9, 14.8] | 31.7 [24.4, 38.7] |
| Heart rate | heart rate 60–100 bpm | 71 | wavedet reimplementation (OSET) | 71 | -8.0 [-10.0, -5.0] | 8.9 [5.9, 11.9] | 36.3 [27.9, 44.6] |
| Heart rate | heart rate 60–100 bpm | 71 | wavedet, ecg-kit 1.0 (original MATLAB code) | 71 | -6.0 [-9.0, -4.0] | 8.9 [5.9, 13.3] | 37.4 [29.7, 44.9] |
| Heart rate | heart rate 60–100 bpm | 71 | NeuroKit2 0.3.0 ecg_delineate, dwt | 71 | -30.0 [-35.0, -26.0] | 11.9 [7.4, 20.8] | 55.7 [47.8, 63.2] |
| Heart rate | heart rate > 100 bpm | 1 | Per-beat median (OSET) | 1 | +28.0 | – | 29.3 |
| Heart rate | heart rate > 100 bpm | 1 | Bayesian fusion, 12SL-trained (OSET) | 1 | +12.0 | – | 14.4 |
| Heart rate | heart rate > 100 bpm | 1 | wavedet reimplementation (OSET) | 1 | -2.0 | – | 8.8 |
| Heart rate | heart rate > 100 bpm | 1 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1 | +0.0 | – | 17.7 |
| Heart rate | heart rate > 100 bpm | 1 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1 | -128.0 | – | 126.6 |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | Per-beat median (OSET) | 92 | -9.0 [-12.0, -8.0] | 8.2 [5.9, 11.9] | 31.5 [25.0, 38.1] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | Bayesian fusion, 12SL-trained (OSET) | 92 | -6.0 [-8.0, -4.0] | 8.9 [5.9, 11.9] | 30.7 [23.9, 37.5] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | wavedet reimplementation (OSET) | 92 | -8.0 [-10.0, -6.0] | 8.9 [5.9, 11.9] | 34.5 [26.6, 42.0] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | wavedet, ecg-kit 1.0 (original MATLAB code) | 92 | -7.0 [-8.5, -5.5] | 10.4 [5.9, 11.9] | 35.7 [28.5, 42.7] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | NeuroKit2 0.3.0 ecg_delineate, dwt | 92 | -30.0 [-34.0, -27.5] | 11.9 [8.2, 17.8] | 54.1 [47.3, 60.6] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | Per-beat median (OSET) | 8 | -7.0 [-26.0, +2.0] | 10.4 [0.0, 46.0] | 26.2 [15.6, 34.3] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | Bayesian fusion, 12SL-trained (OSET) | 8 | -6.0 [-32.0, +2.0] | 19.3 [1.5, 28.2] | 23.3 [11.6, 30.4] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | wavedet reimplementation (OSET) | 8 | -9.0 [-34.0, -2.0] | 10.4 [0.0, 32.6] | 26.8 [11.4, 38.1] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | wavedet, ecg-kit 1.0 (original MATLAB code) | 8 | -6.0 [-26.0, +0.0] | 8.9 [0.0, 20.8] | 26.5 [15.8, 34.2] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | NeuroKit2 0.3.0 ecg_delineate, dwt | 8 | -45.0 [-84.0, -23.0] | 33.4 [3.0, 69.7] | 63.6 [40.6, 84.3] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 6 | Per-beat median (OSET) | 6 | -7.5 [-47.0, +3.0] | 15.6 [0.0, 38.5] | 32.6 [14.9, 51.6] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 6 | Bayesian fusion, 12SL-trained (OSET) | 6 | -21.0 [-52.0, +0.5] | 31.9 [0.0, 37.8] | 36.5 [19.0, 53.1] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 6 | wavedet reimplementation (OSET) | 6 | -31.0 [-57.5, -2.5] | 37.8 [0.0, 41.5] | 44.9 [21.7, 61.3] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 6 | wavedet, ecg-kit 1.0 (original MATLAB code) | 6 | -14.5 [-64.0, -1.5] | 19.3 [0.0, 48.9] | 40.8 [20.7, 56.8] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 6 | NeuroKit2 0.3.0 ecg_delineate, dwt | 6 | -47.5 [-82.0, -28.5] | 24.5 [0.0, 48.2] | 58.3 [37.4, 79.6] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | Per-beat median (OSET) | 62 | -10.0 [-15.0, -8.0] | 8.9 [5.9, 16.3] | 36.0 [28.1, 44.0] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | Bayesian fusion, 12SL-trained (OSET) | 62 | -8.0 [-12.0, -4.0] | 11.9 [7.4, 16.3] | 34.8 [26.7, 42.8] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | wavedet reimplementation (OSET) | 62 | -8.0 [-12.0, -6.0] | 8.9 [5.9, 14.8] | 39.3 [29.9, 48.8] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | wavedet, ecg-kit 1.0 (original MATLAB code) | 62 | -8.0 [-12.0, -6.0] | 10.4 [5.9, 16.3] | 40.1 [31.6, 48.6] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | NeuroKit2 0.3.0 ecg_delineate, dwt | 62 | -34.0 [-45.0, -29.0] | 17.8 [9.6, 31.9] | 60.4 [52.5, 68.2] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 36 | Per-beat median (OSET) | 36 | -8.0 [-10.5, -5.0] | 8.2 [4.4, 11.1] | 20.7 [14.6, 26.9] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 36 | Bayesian fusion, 12SL-trained (OSET) | 36 | -3.5 [-6.0, -2.0] | 5.2 [3.0, 8.9] | 18.7 [12.1, 25.8] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 36 | wavedet reimplementation (OSET) | 36 | -7.5 [-10.0, -4.0] | 7.4 [3.0, 10.4] | 19.7 [12.9, 27.2] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 36 | wavedet, ecg-kit 1.0 (original MATLAB code) | 36 | -6.0 [-7.5, -2.0] | 8.2 [3.0, 11.1] | 23.0 [14.7, 31.0] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 36 | NeuroKit2 0.3.0 ecg_delineate, dwt | 36 | -26.0 [-31.0, -24.0] | 8.9 [4.4, 11.9] | 45.7 [34.7, 56.5] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | Per-beat median (OSET) | 10 | -29.0 [-36.0, -10.0] | 13.3 [3.0, 37.1] | 39.4 [30.3, 49.6] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | Bayesian fusion, 12SL-trained (OSET) | 10 | -23.5 [-38.0, -12.0] | 13.3 [0.7, 35.6] | 37.4 [28.6, 47.4] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | wavedet reimplementation (OSET) | 10 | -24.0 [-54.0, -6.0] | 29.7 [4.4, 55.6] | 51.9 [33.5, 70.3] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | wavedet, ecg-kit 1.0 (original MATLAB code) | 10 | -15.5 [-39.0, +0.0] | 19.3 [3.7, 60.8] | 48.1 [35.9, 60.5] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | NeuroKit2 0.3.0 ecg_delineate, dwt | 10 | -64.5 [-104.0, -49.0] | 38.5 [5.9, 57.8] | 77.5 [61.5, 95.7] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | Per-beat median (OSET) | 7 | -8.0 [-25.0, +0.0] | 11.9 [0.0, 22.2] | 36.2 [27.3, 45.3] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | Bayesian fusion, 12SL-trained (OSET) | 7 | -4.0 [-21.0, +2.0] | 8.9 [0.0, 10.4] | 33.8 [26.5, 41.1] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | wavedet reimplementation (OSET) | 7 | -8.0 [-22.0, -4.0] | 8.9 [0.0, 8.9] | 34.7 [28.1, 41.4] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | wavedet, ecg-kit 1.0 (original MATLAB code) | 7 | -10.0 [-19.0, +4.0] | 13.3 [0.0, 20.8] | 43.9 [33.5, 54.2] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | NeuroKit2 0.3.0 ecg_delineate, dwt | 7 | -30.0 [-54.0, -22.0] | 11.9 [0.0, 47.4] | 52.2 [43.7, 60.8] |
| Rhythm and pacing | all scored records | 100 | Per-beat median (OSET) | 100 | -9.0 [-11.0, -7.0] | 8.2 [5.9, 11.9] | 31.0 [25.0, 36.9] |
| Rhythm and pacing | all scored records | 100 | Bayesian fusion, 12SL-trained (OSET) | 100 | -6.0 [-8.0, -3.5] | 8.9 [5.9, 11.9] | 29.9 [23.7, 35.8] |
| Rhythm and pacing | all scored records | 100 | wavedet reimplementation (OSET) | 100 | -8.0 [-10.0, -6.0] | 8.9 [5.9, 11.9] | 33.7 [26.7, 40.6] |
| Rhythm and pacing | all scored records | 100 | wavedet, ecg-kit 1.0 (original MATLAB code) | 100 | -6.5 [-8.5, -5.5] | 9.6 [5.9, 11.9] | 34.7 [28.4, 41.2] |
| Rhythm and pacing | all scored records | 100 | NeuroKit2 0.3.0 ecg_delineate, dwt | 100 | -30.0 [-34.0, -28.0] | 11.9 [8.9, 19.3] | 55.2 [48.7, 61.4] |
| Size of the reference QT | reference QT 334–398 ms | 20 | Per-beat median (OSET) | 20 | -7.0 [-9.5, -4.0] | 4.4 [3.0, 8.9] | 20.6 [13.6, 26.9] |
| Size of the reference QT | reference QT 334–398 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | -2.0 [-5.0, -0.5] | 4.4 [1.5, 7.4] | 18.6 [10.6, 25.3] |
| Size of the reference QT | reference QT 334–398 ms | 20 | wavedet reimplementation (OSET) | 20 | -4.0 [-10.0, -2.0] | 8.2 [3.0, 9.6] | 19.7 [12.2, 26.7] |
| Size of the reference QT | reference QT 334–398 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -3.5 [-8.0, +0.0] | 5.9 [3.0, 11.9] | 20.8 [12.8, 28.0] |
| Size of the reference QT | reference QT 334–398 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -24.0 [-27.0, -22.0] | 5.2 [1.5, 7.4] | 38.8 [29.2, 50.7] |
| Size of the reference QT | reference QT 398–421 ms | 20 | Per-beat median (OSET) | 20 | -7.0 [-13.0, -4.0] | 8.2 [3.0, 13.3] | 17.1 [13.8, 19.9] |
| Size of the reference QT | reference QT 398–421 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | -4.0 [-8.0, -1.0] | 5.9 [3.0, 10.4] | 15.3 [12.1, 18.1] |
| Size of the reference QT | reference QT 398–421 ms | 20 | wavedet reimplementation (OSET) | 20 | -6.0 [-10.0, -3.5] | 5.9 [3.0, 8.9] | 16.2 [12.7, 19.3] |
| Size of the reference QT | reference QT 398–421 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -5.5 [-7.5, -1.0] | 7.4 [2.2, 10.4] | 18.7 [14.1, 23.2] |
| Size of the reference QT | reference QT 398–421 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -29.0 [-31.5, -24.0] | 7.4 [3.0, 11.9] | 35.6 [31.0, 39.9] |
| Size of the reference QT | reference QT 421–438 ms | 20 | Per-beat median (OSET) | 20 | -8.0 [-11.0, -4.5] | 5.9 [3.0, 11.9] | 23.3 [16.1, 29.3] |
| Size of the reference QT | reference QT 421–438 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | -4.0 [-8.0, -0.5] | 5.9 [3.0, 15.6] | 21.8 [15.6, 26.9] |
| Size of the reference QT | reference QT 421–438 ms | 20 | wavedet reimplementation (OSET) | 20 | -7.0 [-9.0, -2.5] | 6.7 [3.0, 13.3] | 24.1 [15.6, 32.0] |
| Size of the reference QT | reference QT 421–438 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -6.0 [-10.0, -4.0] | 5.2 [2.2, 12.6] | 23.6 [16.6, 29.3] |
| Size of the reference QT | reference QT 421–438 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -28.5 [-39.0, -23.0] | 12.6 [5.2, 26.7] | 52.3 [38.0, 64.2] |
| Size of the reference QT | reference QT 438–476 ms | 20 | Per-beat median (OSET) | 20 | -14.0 [-18.0, -8.0] | 10.4 [5.2, 16.3] | 24.1 [18.8, 28.7] |
| Size of the reference QT | reference QT 438–476 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | -10.5 [-14.5, -6.0] | 9.6 [4.4, 14.8] | 21.8 [16.7, 26.1] |
| Size of the reference QT | reference QT 438–476 ms | 20 | wavedet reimplementation (OSET) | 20 | -11.0 [-14.0, -7.0] | 8.2 [3.0, 11.9] | 23.4 [17.1, 28.9] |
| Size of the reference QT | reference QT 438–476 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -8.0 [-13.0, -5.5] | 7.4 [3.0, 14.8] | 28.2 [20.1, 36.4] |
| Size of the reference QT | reference QT 438–476 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -45.0 [-69.0, -31.5] | 27.4 [9.6, 43.0] | 65.8 [50.8, 78.6] |
| Size of the reference QT | reference QT 476–568 ms | 20 | Per-beat median (OSET) | 20 | -31.5 [-54.5, -7.0] | 40.0 [12.6, 58.6] | 57.0 [42.4, 70.1] |
| Size of the reference QT | reference QT 476–568 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | -23.5 [-57.0, -5.5] | 35.6 [11.9, 62.3] | 56.8 [42.2, 69.6] |
| Size of the reference QT | reference QT 476–568 ms | 20 | wavedet reimplementation (OSET) | 20 | -24.0 [-56.5, -8.0] | 34.1 [11.9, 63.8] | 65.3 [50.0, 79.4] |
| Size of the reference QT | reference QT 476–568 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -26.5 [-60.5, -9.0] | 44.5 [17.0, 65.3] | 65.7 [51.6, 78.7] |
| Size of the reference QT | reference QT 476–568 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -67.0 [-96.5, -35.0] | 50.4 [20.8, 63.8] | 80.4 [67.6, 92.0] |

## QT interval

| Group | Stratum | Records in it | Method | Records scored | Robust bias (ms) [95 % CI] | Robust SD (ms) [95 % CI] | RMS (pooled) (ms) [95 % CI] |
|---|---|---|---|---|---|---|---|
| Heart rate | heart rate < 60 bpm | 28 | Per-beat median (OSET) | 28 | -20.0 [-25.5, -17.0] | 11.9 [5.9, 19.3] | 34.1 [26.5, 42.8] |
| Heart rate | heart rate < 60 bpm | 28 | Bayesian fusion, 12SL-trained (OSET) | 28 | -21.0 [-26.0, -18.0] | 11.1 [4.4, 16.3] | 34.7 [26.8, 43.9] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet reimplementation (OSET) | 28 | -14.0 [-18.0, -11.0] | 10.4 [4.4, 14.8] | 28.6 [22.0, 35.6] |
| Heart rate | heart rate < 60 bpm | 28 | wavedet, ecg-kit 1.0 (original MATLAB code) | 28 | -12.5 [-19.0, -9.0] | 10.4 [4.4, 20.0] | 29.8 [22.8, 37.6] |
| Heart rate | heart rate < 60 bpm | 28 | NeuroKit2 0.3.0 ecg_delineate, dwt | 28 | +25.0 [+6.5, +38.5] | 28.2 [14.1, 50.4] | 44.5 [36.2, 54.2] |
| Heart rate | heart rate 60–100 bpm | 71 | Per-beat median (OSET) | 71 | -20.0 [-22.0, -17.0] | 11.9 [8.9, 19.3] | 39.7 [33.3, 46.2] |
| Heart rate | heart rate 60–100 bpm | 71 | Bayesian fusion, 12SL-trained (OSET) | 71 | -20.0 [-24.0, -20.0] | 11.9 [8.9, 19.3] | 42.2 [35.6, 48.8] |
| Heart rate | heart rate 60–100 bpm | 71 | wavedet reimplementation (OSET) | 71 | -14.0 [-16.0, -12.0] | 11.9 [5.9, 16.3] | 37.6 [30.8, 44.5] |
| Heart rate | heart rate 60–100 bpm | 71 | wavedet, ecg-kit 1.0 (original MATLAB code) | 71 | -13.0 [-16.0, -10.0] | 10.4 [7.4, 16.3] | 38.8 [32.1, 45.5] |
| Heart rate | heart rate 60–100 bpm | 71 | NeuroKit2 0.3.0 ecg_delineate, dwt | 71 | -4.0 [-16.0, +12.0] | 38.5 [26.7, 51.9] | 51.7 [45.0, 58.3] |
| Heart rate | heart rate > 100 bpm | 1 | Per-beat median (OSET) | 1 | +11.0 | – | 14.9 |
| Heart rate | heart rate > 100 bpm | 1 | Bayesian fusion, 12SL-trained (OSET) | 1 | -7.0 | – | 9.9 |
| Heart rate | heart rate > 100 bpm | 1 | wavedet reimplementation (OSET) | 1 | -6.0 | – | 9.0 |
| Heart rate | heart rate > 100 bpm | 1 | wavedet, ecg-kit 1.0 (original MATLAB code) | 1 | -2.0 | – | 14.3 |
| Heart rate | heart rate > 100 bpm | 1 | NeuroKit2 0.3.0 ecg_delineate, dwt | 1 | -84.0 | – | 82.9 |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | Per-beat median (OSET) | 92 | -20.0 [-22.0, -18.0] | 11.9 [8.9, 17.8] | 39.0 [33.1, 45.3] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | Bayesian fusion, 12SL-trained (OSET) | 92 | -20.0 [-23.0, -18.0] | 11.9 [8.2, 16.3] | 41.0 [34.8, 47.5] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | wavedet reimplementation (OSET) | 92 | -14.0 [-16.0, -12.0] | 11.9 [5.9, 14.8] | 36.2 [29.8, 42.7] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | wavedet, ecg-kit 1.0 (original MATLAB code) | 92 | -12.5 [-15.5, -10.0] | 9.6 [7.4, 15.6] | 37.6 [31.5, 44.0] |
| Heart rate | heart rate ≤ 85.7 bpm (avg_post_ms window clear of the next beat) | 92 | NeuroKit2 0.3.0 ecg_delineate, dwt | 92 | +5.5 [-6.0, +15.0] | 37.8 [29.7, 48.9] | 49.7 [43.9, 55.4] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | Per-beat median (OSET) | 8 | -16.0 [-38.0, -2.0] | 17.8 [4.4, 35.6] | 32.3 [19.3, 42.6] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | Bayesian fusion, 12SL-trained (OSET) | 8 | -24.0 [-41.0, -10.0] | 20.8 [0.0, 23.7] | 34.7 [23.7, 42.9] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | wavedet reimplementation (OSET) | 8 | -20.0 [-36.0, -6.0] | 17.8 [0.0, 23.7] | 30.7 [20.0, 38.8] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | wavedet, ecg-kit 1.0 (original MATLAB code) | 8 | -14.0 [-29.5, -4.0] | 11.9 [1.5, 20.8] | 29.3 [19.3, 36.7] |
| Heart rate | heart rate > 85.7 bpm (the window capped by avg_post_rr_margin_ms) | 8 | NeuroKit2 0.3.0 ecg_delineate, dwt | 8 | -13.0 [-84.0, +30.0] | 57.8 [5.9, 84.5] | 57.8 [37.5, 74.8] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 6 | Per-beat median (OSET) | 6 | -15.0 [-61.0, -9.0] | 8.9 [0.0, 39.3] | 38.7 [19.7, 58.1] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 6 | Bayesian fusion, 12SL-trained (OSET) | 6 | -30.5 [-69.0, -16.5] | 20.8 [0.0, 36.3] | 45.6 [27.7, 62.7] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 6 | wavedet reimplementation (OSET) | 6 | -30.0 [-65.0, -11.5] | 27.4 [0.0, 38.5] | 42.1 [26.2, 55.3] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 6 | wavedet, ecg-kit 1.0 (original MATLAB code) | 6 | -15.5 [-74.0, -8.5] | 10.4 [0.0, 48.2] | 43.3 [22.1, 59.1] |
| Wide QRS and bundle branch block | diagnosis: complete LBBB or RBBB, or intraventricular conduction delay | 6 | NeuroKit2 0.3.0 ecg_delineate, dwt | 6 | +11.5 [-107.0, +69.5] | 86.0 [0.0, 134.2] | 69.1 [40.6, 97.1] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | Per-beat median (OSET) | 62 | -21.5 [-26.0, -18.0] | 17.0 [9.6, 22.2] | 43.2 [35.9, 50.8] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | Bayesian fusion, 12SL-trained (OSET) | 62 | -23.0 [-32.0, -21.0] | 13.3 [9.6, 20.8] | 45.9 [38.5, 53.6] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | wavedet reimplementation (OSET) | 62 | -16.0 [-21.0, -14.0] | 11.9 [7.4, 17.8] | 41.0 [33.4, 48.8] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | wavedet, ecg-kit 1.0 (original MATLAB code) | 62 | -16.5 [-20.0, -13.0] | 13.3 [8.9, 20.8] | 42.0 [34.7, 49.6] |
| Wide QRS and bundle branch block | reference QRS ≥ 120 ms (across leads) | 62 | NeuroKit2 0.3.0 ecg_delineate, dwt | 62 | -6.5 [-17.0, +4.0] | 44.5 [25.9, 59.3] | 54.8 [47.5, 62.3] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 36 | Per-beat median (OSET) | 36 | -18.0 [-20.0, -15.0] | 8.9 [4.4, 15.6] | 29.3 [22.8, 35.9] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 36 | Bayesian fusion, 12SL-trained (OSET) | 36 | -18.0 [-20.0, -14.0] | 7.4 [4.4, 11.1] | 29.1 [22.3, 36.4] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 36 | wavedet reimplementation (OSET) | 36 | -11.0 [-12.0, -6.0] | 7.4 [3.0, 11.1] | 23.5 [16.6, 30.9] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 36 | wavedet, ecg-kit 1.0 (original MATLAB code) | 36 | -10.0 [-10.5, -6.0] | 7.4 [3.7, 11.9] | 26.0 [18.1, 33.8] |
| Wide QRS and bundle branch block | neither (reference QRS < 120 ms, no such diagnosis) | 36 | NeuroKit2 0.3.0 ecg_delineate, dwt | 36 | +24.0 [+8.0, +38.0] | 28.2 [17.8, 44.5] | 44.5 [37.1, 52.7] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | Per-beat median (OSET) | 10 | -31.0 [-58.5, -6.5] | 29.7 [10.4, 48.2] | 47.2 [36.8, 57.6] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | Bayesian fusion, 12SL-trained (OSET) | 10 | -39.0 [-68.0, -12.5] | 37.1 [3.0, 46.7] | 49.1 [39.4, 58.8] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | wavedet reimplementation (OSET) | 10 | -31.0 [-58.0, -6.0] | 38.5 [7.4, 63.8] | 47.2 [37.2, 57.0] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | wavedet, ecg-kit 1.0 (original MATLAB code) | 10 | -9.5 [-51.0, +8.0] | 31.9 [5.9, 75.6] | 46.2 [35.5, 56.7] |
| Rhythm and pacing | diagnosis: atrial fibrillation or flutter (P-wave metrics not reported) | 10 | NeuroKit2 0.3.0 ecg_delineate, dwt | 10 | -62.0 [-92.0, +4.0] | 63.0 [4.4, 87.5] | 68.7 [50.1, 87.4] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | Per-beat median (OSET) | 7 | +6.0 [-19.0, +22.0] | 23.7 [0.0, 29.7] | 35.3 [26.0, 43.2] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | Bayesian fusion, 12SL-trained (OSET) | 7 | +2.0 [-18.0, +12.0] | 14.8 [0.0, 20.8] | 32.1 [23.9, 39.1] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | wavedet reimplementation (OSET) | 7 | -4.0 [-18.0, +6.0] | 14.8 [0.0, 35.6] | 32.8 [23.9, 42.4] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | wavedet, ecg-kit 1.0 (original MATLAB code) | 7 | -2.0 [-8.0, +2.0] | 5.9 [0.0, 29.7] | 38.7 [31.0, 47.3] |
| Rhythm and pacing | diagnosis: pacing (paced) | 7 | NeuroKit2 0.3.0 ecg_delineate, dwt | 7 | -6.0 [-8.0, +10.0] | 3.0 [0.0, 34.1] | 48.3 [27.0, 69.2] |
| Rhythm and pacing | all scored records | 100 | Per-beat median (OSET) | 100 | -20.0 [-21.5, -18.0] | 11.9 [8.9, 17.8] | 38.3 [32.8, 43.9] |
| Rhythm and pacing | all scored records | 100 | Bayesian fusion, 12SL-trained (OSET) | 100 | -20.0 [-23.0, -20.0] | 11.9 [8.9, 16.3] | 40.4 [34.7, 46.2] |
| Rhythm and pacing | all scored records | 100 | wavedet reimplementation (OSET) | 100 | -14.0 [-16.0, -12.0] | 11.9 [6.7, 14.8] | 35.6 [29.9, 41.5] |
| Rhythm and pacing | all scored records | 100 | wavedet, ecg-kit 1.0 (original MATLAB code) | 100 | -12.5 [-16.0, -10.0] | 9.6 [7.4, 15.6] | 36.7 [31.1, 42.5] |
| Rhythm and pacing | all scored records | 100 | NeuroKit2 0.3.0 ecg_delineate, dwt | 100 | +4.5 [-6.0, +14.0] | 39.3 [31.9, 50.4] | 50.7 [45.1, 56.2] |
| Size of the reference QT | reference QT 334–398 ms | 20 | Per-beat median (OSET) | 20 | -19.0 [-20.0, -13.0] | 5.9 [1.5, 15.6] | 28.1 [21.0, 35.5] |
| Size of the reference QT | reference QT 334–398 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | -20.0 [-21.0, -14.5] | 6.7 [3.0, 11.9] | 28.9 [21.8, 36.5] |
| Size of the reference QT | reference QT 334–398 ms | 20 | wavedet reimplementation (OSET) | 20 | -12.0 [-15.0, -7.5] | 7.4 [3.0, 11.9] | 24.7 [17.1, 32.5] |
| Size of the reference QT | reference QT 334–398 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -10.0 [-14.5, -7.0] | 6.7 [3.0, 13.3] | 25.5 [16.3, 34.0] |
| Size of the reference QT | reference QT 334–398 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | +9.0 [-17.5, +20.5] | 37.1 [8.2, 52.6] | 42.6 [34.0, 51.0] |
| Size of the reference QT | reference QT 398–421 ms | 20 | Per-beat median (OSET) | 20 | -16.0 [-21.5, -11.0] | 8.9 [4.4, 17.8] | 26.4 [21.8, 30.3] |
| Size of the reference QT | reference QT 398–421 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | -18.0 [-21.0, -12.0] | 8.2 [3.7, 15.6] | 26.7 [22.0, 31.0] |
| Size of the reference QT | reference QT 398–421 ms | 20 | wavedet reimplementation (OSET) | 20 | -10.5 [-12.0, -5.0] | 7.4 [1.5, 14.8] | 21.1 [16.6, 25.2] |
| Size of the reference QT | reference QT 398–421 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -8.0 [-10.0, -4.0] | 7.4 [3.0, 13.3] | 21.9 [17.3, 26.1] |
| Size of the reference QT | reference QT 398–421 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | +28.5 [+7.0, +41.5] | 25.9 [10.4, 46.7] | 38.7 [33.4, 43.8] |
| Size of the reference QT | reference QT 421–438 ms | 20 | Per-beat median (OSET) | 20 | -19.0 [-24.0, -14.0] | 10.4 [4.4, 18.5] | 32.4 [25.0, 39.3] |
| Size of the reference QT | reference QT 421–438 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | -22.0 [-31.0, -16.0] | 11.9 [6.7, 23.7] | 35.1 [28.6, 40.6] |
| Size of the reference QT | reference QT 421–438 ms | 20 | wavedet reimplementation (OSET) | 20 | -14.0 [-21.5, -11.0] | 11.1 [4.4, 20.8] | 29.4 [22.8, 35.2] |
| Size of the reference QT | reference QT 421–438 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -12.5 [-17.5, -9.0] | 7.4 [3.7, 16.3] | 28.7 [22.6, 34.0] |
| Size of the reference QT | reference QT 421–438 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | +6.5 [-14.0, +32.5] | 40.8 [18.5, 57.1] | 45.6 [33.2, 58.1] |
| Size of the reference QT | reference QT 438–476 ms | 20 | Per-beat median (OSET) | 20 | -25.5 [-31.0, -18.0] | 11.9 [4.4, 17.8] | 34.1 [28.5, 39.0] |
| Size of the reference QT | reference QT 438–476 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | -31.0 [-33.0, -21.0] | 13.3 [3.0, 17.8] | 36.6 [31.5, 41.2] |
| Size of the reference QT | reference QT 438–476 ms | 20 | wavedet reimplementation (OSET) | 20 | -18.0 [-24.0, -14.5] | 8.9 [3.0, 11.9] | 29.4 [24.2, 34.1] |
| Size of the reference QT | reference QT 438–476 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -17.0 [-25.5, -14.5] | 10.4 [3.7, 15.6] | 34.1 [26.7, 41.8] |
| Size of the reference QT | reference QT 438–476 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | +1.0 [-14.0, +27.5] | 39.3 [17.8, 59.3] | 50.0 [38.2, 62.3] |
| Size of the reference QT | reference QT 476–568 ms | 20 | Per-beat median (OSET) | 20 | -37.0 [-67.5, -7.0] | 46.0 [17.8, 72.7] | 63.4 [48.3, 76.9] |
| Size of the reference QT | reference QT 476–568 ms | 20 | Bayesian fusion, 12SL-trained (OSET) | 20 | -35.0 [-72.0, -16.0] | 53.4 [8.9, 74.1] | 66.6 [50.7, 80.5] |
| Size of the reference QT | reference QT 476–568 ms | 20 | wavedet reimplementation (OSET) | 20 | -30.0 [-65.0, -9.0] | 46.0 [13.3, 72.6] | 62.8 [47.5, 76.4] |
| Size of the reference QT | reference QT 476–568 ms | 20 | wavedet, ecg-kit 1.0 (original MATLAB code) | 20 | -30.5 [-70.0, -7.0] | 45.2 [11.9, 71.2] | 63.9 [50.1, 77.0] |
| Size of the reference QT | reference QT 476–568 ms | 20 | NeuroKit2 0.3.0 ecg_delineate, dwt | 20 | -12.5 [-90.0, -3.5] | 94.9 [15.6, 116.4] | 75.2 [61.8, 87.6] |

**Figure.** The QT error against the size of the reference QT: the records in 5 equal-count bins of their reference QT (x: the bin's median), per main method the robust bias (left) and the pooled RMS (right) of the QT error (ms; method − reference) with their 95 % record-bootstrap intervals (bars). ![QT error against the reference QT](figures/strata_qt.png)

LaTeX: [strata.tex](strata.tex).
